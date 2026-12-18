## ============================================================================
## Linear fragments on the backsplice ends (for the circular-to-linear ratio)
##
## For circ_id = chr:start-end[:strand] (BED: start 0-based, end 1-based):
##   * start side: the fragment has an intron (CIGAR N) whose LAST base is the
##     base just before the circRNA (1-based position == BED start);
##   * end side: an intron whose FIRST base is the base just after the
##     circRNA (1-based position == end + 1).
## Soft-clipped backsplice reads and circRNA-internal reads have no intron at
## the boundary, so they are never counted. Fragments are counted once per
## end (mates merged by read name). See also R/Rscripts/bks_linear_read_count.R
## for the command-line wrapper.
## ============================================================================

## ---- circ_id parsing -----------------------------------------------------

#' Parse circRNA identifiers
#'
#' Accepts "chr:start-end" and "chr:start-end:strand" (strand in + - . *).
#' The regex is anchored at the end of the string, so chromosome names may
#' contain ":" or "-" (e.g. alt/HLA contigs).
#'
#' @param circ_ids Character vector of circRNA IDs (BED-like: 0-based start,
#'   1-based inclusive end).
#' @returns data.table with circ_id, chr, start0 (BED start = 1-based position
#'   of the last base BEFORE the circRNA), end (1-based last circRNA base) and
#'   strand ("+", "-" or "*").
#' @noRd
parse_circ_ids <- function(circ_ids) {
  circ_ids <- unique(as.character(circ_ids))
  m <- regmatches(circ_ids,
                  regexec("^(.+):([0-9]+)-([0-9]+)(?::([-+.*]))?$",
                          circ_ids, perl = TRUE))
  bad <- lengths(m) == 0L
  if (any(bad))
    stop("unparsable circ_id(s), e.g.: ",
         paste(utils::head(circ_ids[bad], 3), collapse = ", "), call. = FALSE)
  m <- do.call(rbind, m)
  strand <- m[, 5]
  strand[strand %in% c("", ".")] <- "*"     # unknown strand matches both
  circ <- data.table(circ_id = circ_ids,
                     chr     = m[, 2],
                     start0  = as.integer(m[, 3]),
                     end     = as.integer(m[, 4]),
                     strand  = strand)
  if (any(circ$end <= circ$start0))
    stop("circ_id with end <= start found", call. = FALSE)
  circ
}

## ---- per-fragment strand --------------------------------------------------

#' Strand of the transcript a read comes from
#'
#' Follows featureCounts' strandSpecific convention:
#' 0 = unstranded, 1 = forward (read 1 on the transcript strand, e.g. ligation
#' kits), 2 = reverse (read 1 on the opposite strand, e.g. dUTP/TruSeq
#' stranded). Mate 2 is flipped so both mates of a pair give the same answer.
#'
#' @param ga GAlignments with the "flag" metadata column.
#' @param strand_specific 0, 1 or 2.
#' @returns Character vector ("+", "-" or "*"), one value per read.
#' @noRd
.transcript_strand <- function(ga, strand_specific) {
  if (strand_specific == 0L)
    return(rep("*", length(ga)))
  s <- as.character(BiocGenerics::strand(ga))
  flag <- S4Vectors::mcols(ga)$flag
  is_mate2 <- bitwAnd(flag, 1L) > 0L & bitwAnd(flag, 128L) > 0L
  flip <- xor(is_mate2, strand_specific == 2L)
  s[flip] <- ifelse(s[flip] == "+", "-", "+")
  s
}

## ---- one BAM ---------------------------------------------------------------

#' Count linear fragments at the backsplice ends in one BAM file
#'
#' @param bam_file Path to a coordinate-sorted, indexed BAM.
#' @param circ Output of parse_circ_ids().
#' @param strand_specific 0, 1 or 2 (see .transcript_strand()).
#' @param count_unspliced Also count colinear unspliced blocks crossing the
#'   boundary.
#' @returns data.table: circ_id, lin_start, lin_end, lin_any (all circ_ids,
#'   zero-filled).
#' @noRd
count_bks_linear_one_bam <- function(bam_file, circ,
                                     strand_specific = 0L,
                                     count_unspliced = TRUE) {
  circ <- data.table::copy(circ)    # helper columns are added by reference

  ## Only reads touching a boundary base can satisfy the definition:
  ##  - an intron ending at start0 implies an aligned base at start0 + 1
  ##  - an intron starting at end + 1 implies an aligned base at end
  ##  - an unspliced block crossing a boundary covers those same bases.
  ## So reading only these 1-nt regions loses nothing and keeps memory low.
  ## Each READ is loaded on its own (no mate pairing): a fragment counts if
  ## any of its mates carries the junction; mates are merged by read name.
  regions <- GenomicRanges::reduce(GenomicRanges::GRanges(
    c(circ$chr, circ$chr),
    IRanges::IRanges(c(circ$start0 + 1L, circ$end), width = 1L)))
  ## skip sequences missing from the BAM header (scanBam would fail)
  bam_seqs <- names(Rsamtools::scanBamHeader(bam_file)[[1]]$targets)
  regions <- regions[as.character(GenomicRanges::seqnames(regions)) %in% bam_seqs]

  param <- Rsamtools::ScanBamParam(
    which = regions,
    what  = "flag",
    flag  = Rsamtools::scanBamFlag(isUnmappedQuery          = FALSE,
                                   isSecondaryAlignment     = FALSE,
                                   isSupplementaryAlignment = FALSE))
  ## an empty `which` would mean "the whole BAM": skip instead
  ga <- if (length(regions)) {
    GenomicAlignments::readGAlignments(bam_file, param = param,
                                       use.names = TRUE)
  } else {
    GenomicAlignments::GAlignments()
  }
  ## NB: a read overlapping several regions is returned once per region;
  ## duplicates disappear below because fragments are counted with uniqueN().

  hits <- data.table(circ_id = character(), qname = character(),
                     side = character())

  if (length(ga) > 0L) {
    tx_strand <- .transcript_strand(ga, strand_specific)
    qn <- names(ga)

    ## ---- spliced evidence: intron coordinates ------------------------------
    jx  <- GenomicAlignments::junctions(ga)    # one GRanges of introns per read
    rd  <- rep(seq_along(ga), lengths(jx))     # read index of each intron
    jx  <- unlist(jx, use.names = FALSE)
    introns <- data.table(qname     = qn[rd],
                          chr       = as.character(GenomicRanges::seqnames(jx)),
                          istart    = GenomicRanges::start(jx),
                          iend      = GenomicRanges::end(jx),
                          tx_strand = tx_strand[rd])
    ## one row per fragment and intron: a read returned for several regions,
    ## or two mates sharing a junction, add nothing to the counts
    introns <- unique(introns)

    ## Joins below: several circRNAs can share a backsplice site, so one
    ## intron may match many circRNAs (allow.cartesian = TRUE is intended).

    ## start side: intron LAST base == start0 (base before the circRNA)
    h_start <- introns[circ, on = .(chr, iend = start0), nomatch = NULL,
                       allow.cartesian = TRUE,
                       .(circ_id = i.circ_id, qname = x.qname,
                         tx_strand = x.tx_strand, circ_strand = i.strand)]
    ## end side: intron FIRST base == end + 1 (base after the circRNA)
    circ[, end_next := end + 1L]
    h_end <- introns[circ, on = .(chr, istart = end_next), nomatch = NULL,
                     allow.cartesian = TRUE,
                     .(circ_id = i.circ_id, qname = x.qname,
                       tx_strand = x.tx_strand, circ_strand = i.strand)]
    h <- rbind(h_start[, side := "start"], h_end[, side := "end"])

    ## ---- optional unspliced evidence: aligned block across the boundary --
    if (count_unspliced) {
      ## aligned blocks (M/=/X, deletions kept inside the block); N and soft
      ## clips split / end blocks, so a soft-clipped backsplice read never
      ## crosses the boundary
      bl  <- GenomicAlignments::grglist(ga)
      rb  <- rep(seq_along(ga), lengths(bl))
      bl  <- unlist(bl, use.names = FALSE)
      blocks <- data.table(qname     = qn[rb],
                           chr       = as.character(GenomicRanges::seqnames(bl)),
                           bstart    = GenomicRanges::start(bl),
                           bend      = GenomicRanges::end(bl),
                           tx_strand = tx_strand[rb])
      blocks <- unique(blocks)
      circ[, start_in := start0 + 1L]
      ## start side: block covers start0 AND start0 + 1
      u_start <- blocks[circ, on = .(chr, bstart <= start0, bend >= start_in),
                        nomatch = NULL, allow.cartesian = TRUE,
                        .(circ_id = i.circ_id, qname = x.qname,
                          tx_strand = x.tx_strand, circ_strand = i.strand)]
      ## end side: block covers end AND end + 1
      u_end <- blocks[circ, on = .(chr, bstart <= end, bend >= end_next),
                      nomatch = NULL, allow.cartesian = TRUE,
                      .(circ_id = i.circ_id, qname = x.qname,
                        tx_strand = x.tx_strand, circ_strand = i.strand)]
      h <- rbind(h, u_start[, side := "start"], u_end[, side := "end"])
    }

    ## ---- strand filter (no-op when unstranded or circ strand unknown) ----
    h <- h[tx_strand == "*" | circ_strand == "*" | tx_strand == circ_strand]
    hits <- h[, .(circ_id, qname, side)]
  }

  ## ---- fragments, not reads: count distinct read names --------------------
  cnt <- hits[, .(lin_start = uniqueN(qname[side == "start"]),
                  lin_end   = uniqueN(qname[side == "end"]),
                  lin_any   = uniqueN(qname)),            # union of both ends
              by = circ_id]
  cnt <- cnt[circ[, .(circ_id)], on = "circ_id"]          # keep all circRNAs
  for (v in c("lin_start", "lin_end", "lin_any"))
    set(cnt, which(is.na(cnt[[v]])), v, 0L)
  cnt[]
}

## ---- parallel runner -----------------------------------------------------

#' One counting job: one BAM file x one chromosome
#'
#' A top-level function, so that sending it to SLURM jobs does not drag along
#' the caller's environment.
#' @param job list(sample, bam, chr, idx): `idx` rows of `circ` to count, NULL
#'   for all circRNAs on `chr`.
#' @noRd
.lin_job <- function(job, circ, strand_specific, count_unspliced) {
  old <- data.table::setDTthreads(1L)     # one CPU per job
  on.exit(data.table::setDTthreads(old), add = TRUE)
  cc <- if (is.null(job$idx)) circ[circ$chr == job$chr] else circ[job$idx]
  tryCatch(
    count_bks_linear_one_bam(job$bam, cc,
                             strand_specific = strand_specific,
                             count_unspliced = count_unspliced
    )[, sample := job$sample],
    error = function(e)
      stop("sample ", job$sample, ", ", job$chr, ": ", conditionMessage(e),
           call. = FALSE))
}

#' Pick the BiocParallelParam from the user arguments
#' @noRd
.resolve_bpparam <- function(BPPARAM, scheduler, cpus, slurm_resources,
                             progress, n_samples) {
  if (!is.null(BPPARAM)) {
    if (!methods::is(BPPARAM, "BiocParallelParam"))
      stop("BPPARAM must be a BiocParallelParam", call. = FALSE)
    return(BPPARAM)
  }
  ccp2_bpparam(scheduler = scheduler, workers = cpus, n_samples = n_samples,
               slurm_resources = slurm_resources, progress = progress)
}

#' Run counting tasks in parallel, one job per BAM file x chromosome
#'
#' Smaller jobs give a finer progress bar, better load balance across workers
#' and lower peak memory (only one chromosome's boundary reads are in RAM per
#' worker). Results do not depend on how circRNAs are split into jobs: both
#' ends of a circRNA lie on the same chromosome and counts are computed per
#' circRNA.
#'
#' @param circ Output of parse_circ_ids() (extra columns are ignored).
#' @param tasks List of `list(sample, bam, idx)`: `idx` are the rows of `circ`
#'   to count in that BAM, NULL for all.
#' @param BPPARAM A BiocParallelParam (see ccp2_bpparam()).
#' @inheritParams count_bks_linear_reads
#' @returns Long data.table: sample, circ_id, lin_start, lin_end, lin_any.
#' @noRd
.run_lin_jobs <- function(circ, tasks, strand_specific, count_unspliced,
                          BPPARAM = BiocParallel::SerialParam(),
                          verbose = TRUE) {
  circ <- circ[, .(circ_id, chr, start0, end, strand)]
  jobs <- unlist(lapply(tasks, function(tk) {
    if (is.null(tk$idx)) {
      n_chr <- circ[, .N, by = chr]
      lapply(seq_len(nrow(n_chr)), function(i)
        list(sample = tk$sample, bam = tk$bam, chr = n_chr$chr[i],
             idx = NULL, n = n_chr$N[i]))
    } else {
      by_chr <- split(tk$idx, circ$chr[tk$idx])
      lapply(names(by_chr), function(ch)
        list(sample = tk$sample, bam = tk$bam, chr = ch,
             idx = by_chr[[ch]], n = length(by_chr[[ch]])))
    }
  }), recursive = FALSE, use.names = FALSE)
  if (!length(jobs))
    return(data.table(sample = character(), circ_id = character(),
                      lin_start = integer(), lin_end = integer(),
                      lin_any = integer()))
  ## largest jobs first, so that long jobs do not end up last
  jobs <- jobs[order(-vapply(jobs, `[[`, integer(1), "n"))]

  if (verbose)
    message(format(Sys.time(), "[%H:%M:%S] "), "Counting ",
            sum(vapply(jobs, `[[`, integer(1), "n")),
            " circRNA x sample pairs in ", length(tasks), " BAM files: ",
            length(jobs), " jobs on ", .bp_label(BPPARAM))
  t0 <- Sys.time()

  ## SLURM: start the back end here, so that the job logs are still there to
  ## report if a job fails (bplapply() would delete them)
  is_bt <- methods::is(BPPARAM, "BatchtoolsParam")
  if (is_bt && !BiocParallel::bpisup(BPPARAM)) {
    BiocParallel::bpstart(BPPARAM)
    on.exit(BiocParallel::bpstop(BPPARAM), add = TRUE)
  }
  res <- tryCatch(
    BiocParallel::bplapply(jobs, .lin_job,
                           circ = circ,
                           strand_specific = strand_specific,
                           count_unspliced = count_unspliced,
                           BPPARAM = BPPARAM),
    error = function(e) {
      if (is_bt)
        stop(conditionMessage(e), .slurm_failure_log(BPPARAM$registry),
             call. = FALSE)
      stop(e)
    })

  if (verbose)
    message(format(Sys.time(), "[%H:%M:%S] "), "Done in ",
            format(round(difftime(Sys.time(), t0), 1)))
  data.table::setcolorder(rbindlist(res), "sample")[]
}

## ---- many BAMs ---------------------------------------------------------------

#' Count linear fragments at the backsplice ends across BAM files
#'
#' Low-level counter used by [compute_lin_bks_counts()]; works on any set of
#' coordinate-sorted, indexed BAM files.
#'
#' @param circ_ids Character vector of circRNA IDs.
#' @param bam_files Paths of coordinate-sorted, indexed BAMs. Names, if given,
#'   are used as sample names; otherwise "_hisat2.bam"/".bam" is stripped from
#'   the file name.
#' @param strand_specific 0 (unstranded), 1 (forward) or 2 (reverse).
#' @param count_unspliced Also count fragments with an unspliced block
#'   crossing a backsplice end (pre-mRNA, intron retention, read-through);
#'   default `TRUE`, as in CirComPara2. `FALSE` counts only fragments
#'   linearly spliced on the ends.
#' @param cpus Number of parallel workers: forked processes on this machine,
#'   or SLURM jobs (see `scheduler`). Work is split into one task per BAM file
#'   and chromosome.
#' @param scheduler Where the tasks run: `"auto"` (default; with `cpus > 1`,
#'   SLURM jobs if `sbatch` and the batchtools package are available, R is
#'   not already running inside a SLURM job and more than 100 BAM files are
#'   counted, forked processes otherwise), `"multicore"`,
#'   `"slurm"` or `"serial"`. See [ccp2_bpparam()].
#' @param slurm_resources Named list of SLURM job resources (partition,
#'   memory, walltime, ...), see [ccp2_bpparam()].
#' @param BPPARAM Optional [BiocParallel::BiocParallelParam]; when given,
#'   `cpus`, `scheduler` and `slurm_resources` are ignored.
#' @param progress Show a progress bar (one step per BAM x chromosome job).
#' @param verbose Print start and end messages with timestamps.
#' @returns A list with `counts`, a wide `data.table` of `lin_any` (fragments
#'   at either end; `circ_id` + one column per sample), and `by_end`, a long
#'   `data.table` with `lin_start`, `lin_end` and `lin_any`.
#' @export
count_bks_linear_reads <- function(circ_ids, bam_files,
                                   strand_specific = 0L,
                                   count_unspliced = TRUE,
                                   cpus = 1L,
                                   progress = TRUE,
                                   verbose = TRUE,
                                   scheduler = "auto",
                                   slurm_resources = list(),
                                   BPPARAM = NULL) {
  strand_specific <- as.integer(strand_specific)
  stopifnot(strand_specific %in% 0:2)
  circ <- parse_circ_ids(circ_ids)

  if (is.null(names(bam_files)))
    names(bam_files) <- sub("([._]hisat2)?\\.bam$", "", basename(bam_files))
  if (anyDuplicated(names(bam_files)))
    stop("duplicated sample names", call. = FALSE)
  miss_idx <- !file.exists(paste0(bam_files, ".bai"))
  if (any(miss_idx))
    stop("BAM index (.bai) missing for: ",
         paste(bam_files[miss_idx], collapse = ", "), call. = FALSE)

  tasks <- lapply(names(bam_files), function(smp)
    list(sample = smp, bam = bam_files[[smp]], idx = NULL))
  bp <- .resolve_bpparam(BPPARAM, scheduler, cpus, slurm_resources, progress,
                         n_samples = length(tasks))
  res <- .run_lin_jobs(circ, tasks, strand_specific = strand_specific,
                       count_unspliced = count_unspliced, BPPARAM = bp,
                       verbose = verbose)

  ## one table per sample, circRNAs in input order
  res <- split(res, by = "sample", keep.by = FALSE)
  res <- lapply(res[names(bam_files)],
                function(r) r[circ[, .(circ_id)], on = "circ_id"])

  by_end <- rbindlist(res, idcol = "sample")
  counts <- dcast(by_end, circ_id ~ sample, value.var = "lin_any")
  ## keep input order of circRNAs and samples
  counts <- counts[circ[, .(circ_id)], on = "circ_id"]
  setcolorder(counts, c("circ_id", names(bam_files)))
  list(counts = counts, by_end = by_end[])
}

## ---- stored per-project counts ---------------------------------------------

## Counting-method tag written with stored counts. Bump it whenever the
## counting rule changes, so that old stored counts are not recycled.
.LIN_METHOD <- "junction_v1"
## File name of stored counts in a CirComPara2 project
.LIN_FILE <- "bks_lin_frag_counts.csv"

#' Write linear backsplice-end counts in the stored (recyclable) format
#'
#' Counts with [count_bks_linear_reads()] and writes a long table that
#' [compute_lin_bks_counts()] and [add_lin_bks_counts()] can recycle when
#' projects are combined. Meant to be run for each CirComPara2 project (e.g.
#' by `R/Rscripts/bks_linear_read_count.R`), on all circRNAs detected in it.
#'
#' Columns: `sample_id`, `circ_id`, `lin_start`, `lin_end`, `lin_any`, and the
#' counting settings `method`, `strand_specific`, `count_unspliced`, so that
#' counts made with other settings or another counting rule are never mixed.
#' All circRNA x sample pairs are written, zeros included: a missing pair
#' means "not counted", not zero.
#'
#' @param out_file Output path; a `.gz` suffix compresses it.
#' @inheritParams count_bks_linear_reads
#' @returns The written table, invisibly.
#' @seealso [read_lin_bks_counts()], [compute_lin_bks_counts()]
#' @export
write_lin_bks_counts <- function(circ_ids, bam_files,
                                 out_file = "bks_lin_frag_counts.csv",
                                 strand_specific = 0L,
                                 count_unspliced = TRUE,
                                 cpus = 1L, progress = TRUE,
                                 scheduler = "auto",
                                 slurm_resources = list(),
                                 BPPARAM = NULL) {
  res <- count_bks_linear_reads(circ_ids, bam_files,
                                strand_specific = strand_specific,
                                count_unspliced = count_unspliced,
                                cpus = cpus, progress = progress,
                                scheduler = scheduler,
                                slurm_resources = slurm_resources,
                                BPPARAM = BPPARAM)$by_end
  data.table::setnames(res, "sample", "sample_id")
  res[, `:=`(method          = .LIN_METHOD,
             strand_specific = as.integer(strand_specific),
             count_unspliced = count_unspliced)]
  data.table::fwrite(res, out_file)
  invisible(res[])
}

#' Read stored linear backsplice-end counts from CirComPara2 projects
#'
#' @param files CirComPara2 project directories (searched recursively) or the
#'   count files themselves.
#' @param pattern File-name pattern of the stored counts.
#' @returns A long `data.table` as written by [write_lin_bks_counts()], plus
#'   `file` (the source file); `NULL` if no file is found.
#' @export
read_lin_bks_counts <- function(
    files, pattern = "^bks_lin_frag_counts\\.csv(\\.gz)?$") {
  is_file <- utils::file_test("-f", files)
  found <- c(files[is_file],
             unlist(lapply(files[!is_file], dir, pattern = pattern,
                           full.names = TRUE, recursive = TRUE)))
  if (!length(found))
    return(NULL)
  data.table::rbindlist(lapply(found, function(f)
    data.table::fread(f, colClasses = list(character = c("sample_id",
                                                         "circ_id")))
    [, file := f]), use.names = TRUE, fill = TRUE)
}

#' Matching key of circRNA IDs for linear backsplice-end counts
#'
#' The key used to match circRNAs to stored linear counts (see
#' [read_lin_bks_counts()] and `recycle` in [compute_lin_bks_counts()]):
#' the coordinates only when the library is unstranded, because the counts do
#' not depend on the circRNA strand, which [combine_ccp2_runs()] may
#' re-assign; coordinates and strand otherwise.
#'
#' @param circ_ids circRNA IDs, *chr:start-end* or *chr:start-end:strand*
#'   (BED coordinates).
#' @param strand_specific Library strandedness, as in featureCounts: 0
#'   unstranded, 1 forward, 2 reverse.
#' @returns A character vector of keys, *chr:start-end* or
#'   *chr:start-end:strand*, named by and in the order of `circ_ids`.
#' @seealso [compute_lin_bks_counts()], [read_lin_bks_counts()]
#' @examples
#' lin_bks_key(c("chr1:1000-2000:+", "chr1:1000-2000:-"), 0)
#' lin_bks_key(c("chr1:1000-2000:+", "chr1:1000-2000:-"), 2)
#' @export
lin_bks_key <- function(circ_ids, strand_specific = 0L) {
  pc <- parse_circ_ids(circ_ids)   # unique IDs
  key <- paste0(pc$chr, ":", pc$start0, "-", pc$end)
  if (strand_specific > 0L)
    key <- paste0(key, ":", pc$strand)
  stats::setNames(key, pc$circ_id)[as.character(circ_ids)]
}

## Former internal name, called as ccp2tools:::.lin_key by ccp2_nf with
## ccp2tools <= 0.3.2
.lin_key <- lin_bks_key

## ---- CirComPara2 projects -------------------------------------------------

#' Count the fragments linearly spliced on the backsplice ends
#'
#' Finds the HISAT2 BAM files of CirComPara2 projects and counts, for each
#' circRNA, the fragments with an intron ending exactly before the circRNA
#' start or starting exactly after the circRNA end (see
#' [count_bks_linear_reads()]). Soft-clipped backsplice reads and
#' circRNA-internal reads are never counted.
#'
#' With `recycle = TRUE`, counts stored in the projects by
#' [write_lin_bks_counts()] are reused, and only the circRNA x sample pairs
#' missing from them (typically circRNAs detected in other projects) are
#' counted from the BAM files. Stored counts are reused only if made with the
#' same counting rule, `strand_specific` and `count_unspliced`; the result is
#' then identical to counting everything from scratch.
#'
#' @param files CirComPara2 project directories (searched recursively for
#'   `bam_pattern` and for stored counts), or BAM files.
#' @param circ_ids circRNA IDs, *chr:start-end* or *chr:start-end:strand*
#'   (BED coordinates).
#' @param is_stranded Kept for compatibility. The circRNA strand is taken from
#'   `circ_ids` and used only when `strand_specific > 0`.
#' @param is_paired_end Kept for compatibility. Fragments are identified by
#'   read name, so paired- and single-end data need no setting.
#' @param strand_specific Library strandedness, as in featureCounts: 0
#'   unstranded (default), 1 forward, 2 reverse (e.g. dUTP/TruSeq stranded).
#' @param count_unspliced Also count fragments with an unspliced block
#'   crossing a boundary (pre-mRNA, intron retention, read-through). Default
#'   `TRUE`, as in CirComPara2, so that the counts it stores are recycled.
#' @param groups Optional `data.frame` mapping sample chunks to samples, as in
#'   [combine_ccp2_runs()]: chunk names (BAM sample names) as row names, sample
#'   IDs in the first column. Chunk counts are summed per sample, which is
#'   exact because chunks hold different fragments.
#' @param bam_pattern Regular expression of the BAM file names, stripped to
#'   get the sample names.
#' @param progress Show a progress bar (one step per BAM file x chromosome).
#' @param recycle Reuse stored counts and count only the missing pairs
#'   (default `FALSE`).
#' @param samples Optional sample IDs (after `groups`) to return; other
#'   samples are neither counted nor returned.
#' @inheritParams count_bks_linear_reads
#'
#' @returns A `data.table` with `circ_id` (in the order of `circ_ids`) and one
#'   numeric column per sample: fragments linearly spliced at either end.
#' @seealso [count_bks_linear_reads()], [add_lin_bks_counts()],
#'   [write_lin_bks_counts()]
#' @export
compute_lin_bks_counts <- function(files,
                                   circ_ids,
                                   is_stranded = TRUE,
                                   is_paired_end = TRUE,
                                   cpus = 1,
                                   strand_specific = 0L,
                                   count_unspliced = TRUE,
                                   groups = NULL,
                                   bam_pattern = "_hisat2\\.bam$",
                                   progress = TRUE,
                                   recycle = FALSE,
                                   samples = NULL,
                                   scheduler = "auto",
                                   slurm_resources = list(),
                                   BPPARAM = NULL) {
  strand_specific <- as.integer(strand_specific)
  circ <- parse_circ_ids(circ_ids)          # unique, input order
  circ$key <- .lin_key(circ$circ_id, strand_specific)

  ## ---- locate the HISAT2 BAM files (named by chunk) ----------------------
  is_bam <- grepl("\\.bam$", files) & utils::file_test("-f", files)
  bam_files <- c(files[is_bam],
                 unlist(lapply(files[!is_bam], dir, pattern = bam_pattern,
                               full.names = TRUE, recursive = TRUE)))
  names(bam_files) <- sub("\\.bam$", "", sub(bam_pattern, "",
                                              basename(bam_files)))
  if (anyDuplicated(names(bam_files)))
    stop("duplicated BAM sample names: ",
         paste(unique(names(bam_files)[duplicated(names(bam_files))]),
               collapse = ", "), call. = FALSE)

  ## ---- recycle stored counts ---------------------------------------------
  stored <- NULL
  if (recycle && any(!is_bam)) {
    stored <- read_lin_bks_counts(files[!is_bam])
    if (!is.null(stored)) {
      same <- stored$method == .LIN_METHOD &
        stored$strand_specific == strand_specific &
        stored$count_unspliced == count_unspliced
      if (any(!same))
        message("Not recycling stored counts made with other settings in: ",
                paste(unique(stored$file[!same]), collapse = ", "))
      stored <- stored[same]
      ## NB: not inside stored[...], where `strand_specific` is a column
      stored$key <- .lin_key(stored$circ_id, strand_specific)
      stored <- stored[key %in% circ$key]
      ## circRNAs that differ only by strand share a key when unstranded:
      ## same key in one file is expected, in two files is a conflict
      dup <- duplicated(stored, by = c("sample_id", "key"))
      multi <- stored[, .(n = data.table::uniqueN(file)),
                      by = .(sample_id, key)][n > 1L]
      if (nrow(multi))
        warning("sample(s) stored in more than one file, using the first: ",
                paste(unique(multi$sample_id), collapse = ", "),
                call. = FALSE)
      stored <- stored[!dup, .(chunk = sample_id, key, lin_any)]
    }
  }

  ## ---- chunks to report ----------------------------------------------------
  chunks <- union(names(bam_files), stored$chunk)
  chunk2sample <- if (is.null(groups)) {
    stats::setNames(chunks, chunks)
  } else {
    stats::setNames(as.character(groups[, 1]), rownames(groups))
  }
  no_group <- setdiff(chunks, names(chunk2sample))
  if (length(no_group)) {
    if (is.null(samples))
      stop("chunks without a group: ", paste(no_group, collapse = ", "),
           call. = FALSE)
    chunks <- setdiff(chunks, no_group)   # not requested anyway
  }
  if (!is.null(samples))
    chunks <- chunks[chunk2sample[chunks] %in% samples]
  if (!length(chunks))
    stop("no BAM file or stored count found for the requested samples",
         call. = FALSE)

  ## ---- what is missing ------------------------------------------------------
  ## one row per chunk x key: unstranded, circRNAs that differ only by strand
  ## share a key, and are counted (and summed over chunks) once
  target <- data.table::CJ(chunk = chunks, key = unique(circ$key),
                           sorted = FALSE)
  if (!is.null(stored)) {
    target <- stored[target, on = c("chunk", "key")]
  } else {
    target[, lin_any := NA_integer_]
  }
  todo <- target[is.na(lin_any), .(key = list(key)), by = chunk]
  if (recycle)
    message("Recycled ", sum(!is.na(target$lin_any)), " of ", nrow(target),
            " circRNA x sample counts; counting the other ",
            sum(is.na(target$lin_any)), " in ", nrow(todo), " BAM files")

  no_bam <- setdiff(todo$chunk, names(bam_files))
  if (length(no_bam))
    stop("BAM file needed but not found for: ", paste(no_bam, collapse = ", "),
         call. = FALSE)

  if (nrow(todo)) {
    n_circ <- nrow(circ)
    tasks <- lapply(seq_len(nrow(todo)), function(i) {
      idx <- which(circ$key %in% todo$key[[i]])
      list(sample = todo$chunk[i], bam = bam_files[[todo$chunk[i]]],
           idx = if (length(idx) == n_circ) NULL else idx)
    })
    bp <- .resolve_bpparam(BPPARAM, scheduler, cpus, slurm_resources,
                           progress, n_samples = length(tasks))
    new <- .run_lin_jobs(circ, tasks, strand_specific = strand_specific,
                         count_unspliced = count_unspliced, BPPARAM = bp)
    new <- unique(new[circ, on = "circ_id", nomatch = NULL,
                      .(chunk = sample, key = i.key, new_any = lin_any)])
    target[new, on = c("chunk", "key"), lin_any := i.new_any]
  }

  ## ---- sum sample chunks (e.g. lanes) and reshape -----------------------------
  target[, sample_id := chunk2sample[chunk]]
  lin <- data.table::dcast(target, key ~ sample_id, value.var = "lin_any",
                           fun.aggregate = function(x) as.numeric(sum(x)))
  if (!is.null(groups))
    message("The linear counts of sample splits have been merged")
  lin <- lin[circ[, .(key, circ_id)], on = "key"][, key := NULL]
  smp <- unique(chunk2sample[chunks])
  data.table::setcolorder(lin, c("circ_id", smp))
  lin[]
}

## ---- update a combine_ccp2_runs() object -------------------------------------

#' Add backsplice linear counts to a combined CirComPara2 object
#'
#' Counts the fragments linearly spliced on the backsplice ends with
#' [compute_lin_bks_counts()] and stores them in `lin_read_count_mt`. Use it to
#' add (or recompute) the linear counts of an object made by
#' [combine_ccp2_runs()], e.g. one created with `merge_lin_bks = FALSE`.
#' [combine_ccp2_runs()] itself calls this function.
#'
#' All circRNAs of `circ_read_count_mt` are counted in all samples, also in
#' those where the circRNA was not detected. With `recycle = TRUE`, counts
#' stored in the projects by [write_lin_bks_counts()] are reused and only the
#' missing circRNA x sample pairs are counted.
#'
#' @param combined_prjs The list returned by [combine_ccp2_runs()], with
#'   `circ_read_count_mt`.
#' @param files The CirComPara2 project directories (or HISAT2 BAM files) of
#'   the samples in `combined_prjs`.
#' @param groups The sample-chunk `data.frame` used in [combine_ccp2_runs()],
#'   if any.
#' @param overwrite Replace existing linear counts (default `FALSE`: stop if
#'   `lin_read_count_mt` is already set).
#' @param recycle Reuse stored per-project counts (default `TRUE`).
#' @inheritParams compute_lin_bks_counts
#'
#' @returns `combined_prjs` with `lin_read_count_mt` set: a `data.table` with
#'   `circ_id` and the same samples, in the same order, as
#'   `circ_read_count_mt`. The counting settings are kept in its
#'   `"lin_count_params"` attribute.
#' @seealso [combine_ccp2_runs()], [compute_lin_bks_counts()]
#' @export
#'
#' @examples
#' \dontrun{
#' prjs <- c("/path/ccp2_run1", "/path/ccp2_run2")
#' combined <- combine_ccp2_runs(prjs, merge_lin_bks = FALSE)
#' ## later
#' combined <- add_lin_bks_counts(combined, prjs, cpus = 4)
#' }
add_lin_bks_counts <- function(combined_prjs,
                               files,
                               cpus = 1,
                               strand_specific = 0L,
                               count_unspliced = TRUE,
                               groups = NULL,
                               overwrite = FALSE,
                               progress = TRUE,
                               recycle = TRUE,
                               scheduler = "auto",
                               slurm_resources = list(),
                               BPPARAM = NULL) {
  circ_mt <- combined_prjs$circ_read_count_mt
  if (!data.table::is.data.table(circ_mt) || !"circ_id" %in% names(circ_mt))
    stop("combined_prjs has no circ_read_count_mt: run combine_ccp2_runs() ",
         "with merge_circs = TRUE", call. = FALSE)
  old <- combined_prjs$lin_read_count_mt
  has_old <- !is.null(old) && !(is.atomic(old) && length(old) == 1L &&
                                  is.na(old))
  if (has_old && !overwrite)
    stop("combined_prjs already has lin_read_count_mt; ",
         "use overwrite = TRUE to replace it", call. = FALSE)

  circ_samples <- setdiff(colnames(circ_mt), "circ_id")
  lin <- compute_lin_bks_counts(files,
                                circ_mt$circ_id,
                                cpus = cpus,
                                strand_specific = strand_specific,
                                count_unspliced = count_unspliced,
                                groups = groups,
                                progress = progress,
                                recycle = recycle,
                                samples = circ_samples,
                                scheduler = scheduler,
                                slurm_resources = slurm_resources,
                                BPPARAM = BPPARAM)

  ## same samples, in the same order, as the circRNA count matrix
  miss <- setdiff(circ_samples, colnames(lin))
  if (length(miss))
    stop("no HISAT2 BAM file or stored count found for samples: ",
         paste(miss, collapse = ", "), call. = FALSE)
  data.table::setcolorder(lin, c("circ_id", circ_samples))

  ## provenance: these counts differ from CirComPara2's ccp_bks_linexp.csv
  data.table::setattr(lin, "lin_count_params",
                      list(method          = .LIN_METHOD,
                           strand_specific = as.integer(strand_specific),
                           count_unspliced = count_unspliced))
  combined_prjs$lin_read_count_mt <- lin
  combined_prjs
}
