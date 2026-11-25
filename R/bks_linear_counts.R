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
                                     count_unspliced = FALSE) {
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

    ## start side: intron LAST base == start0 (base before the circRNA)
    h_start <- introns[circ, on = .(chr, iend = start0), nomatch = NULL,
                       .(circ_id = i.circ_id, qname = x.qname,
                         tx_strand = x.tx_strand, circ_strand = i.strand)]
    ## end side: intron FIRST base == end + 1 (base after the circRNA)
    circ[, end_next := end + 1L]
    h_end <- introns[circ, on = .(chr, istart = end_next), nomatch = NULL,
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
      circ[, start_in := start0 + 1L]
      ## start side: block covers start0 AND start0 + 1
      u_start <- blocks[circ, on = .(chr, bstart <= start0, bend >= start_in),
                        nomatch = NULL,
                        .(circ_id = i.circ_id, qname = x.qname,
                          tx_strand = x.tx_strand, circ_strand = i.strand)]
      ## end side: block covers end AND end + 1
      u_end <- blocks[circ, on = .(chr, bstart <= end, bend >= end_next),
                      nomatch = NULL,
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
#' @param count_unspliced Also count unspliced colinear fragments.
#' @param cpus Number of parallel workers (forked processes, via
#'   `BiocParallel::MulticoreParam()`; serial on Windows). Work is split into
#'   one job per BAM file and chromosome.
#' @param progress Show a progress bar (one step per BAM x chromosome job).
#' @param verbose Print start and end messages with timestamps.
#' @returns A list with `counts`, a wide `data.table` of `lin_any` (fragments
#'   at either end; `circ_id` + one column per sample), and `by_end`, a long
#'   `data.table` with `lin_start`, `lin_end` and `lin_any`.
#' @export
count_bks_linear_reads <- function(circ_ids, bam_files,
                                   strand_specific = 0L,
                                   count_unspliced = FALSE,
                                   cpus = 1L,
                                   progress = TRUE,
                                   verbose = TRUE) {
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

  ## ---- jobs: one per BAM x chromosome ------------------------------------
  ## Smaller jobs give a finer progress bar, better load balance across
  ## workers and lower peak memory (only one chromosome's boundary reads are
  ## in RAM per worker). Results are identical: both ends of a circRNA lie
  ## on the same chromosome and counts are computed per circRNA.
  circ_by_chr <- split(circ, by = "chr")
  ## largest chromosomes first, so that long jobs do not end up last
  circ_by_chr <- circ_by_chr[order(-vapply(circ_by_chr, nrow, integer(1)))]
  jobs <- data.table::CJ(sample = names(bam_files), chr = names(circ_by_chr),
                         sorted = FALSE)

  cpus <- max(1L, as.integer(cpus))
  bpparam <- if (cpus > 1L) {
    BiocParallel::MulticoreParam(workers = cpus, tasks = nrow(jobs),
                                 progressbar = progress)
  } else {
    BiocParallel::SerialParam(progressbar = progress)
  }
  if (verbose)
    message(format(Sys.time(), "[%H:%M:%S] "), "Counting ", nrow(circ),
            " circRNAs on ", length(circ_by_chr), " chromosomes in ",
            length(bam_files), " BAM files: ", nrow(jobs), " jobs on ",
            BiocParallel::bpnworkers(bpparam), " worker(s)")
  t0 <- Sys.time()

  res <- BiocParallel::bplapply(seq_len(nrow(jobs)), function(i) {
    smp <- jobs$sample[i]
    chr <- jobs$chr[i]
    tryCatch(
      count_bks_linear_one_bam(bam_files[[smp]], circ_by_chr[[chr]],
                               strand_specific = strand_specific,
                               count_unspliced = count_unspliced),
      error = function(e)
        stop("sample ", smp, ", ", chr, ": ", conditionMessage(e),
             call. = FALSE))
  }, BPPARAM = bpparam)

  if (verbose)
    message(format(Sys.time(), "[%H:%M:%S] "), "Done in ",
            format(round(difftime(Sys.time(), t0), 1)))

  ## back to one table per sample, circRNAs in input order
  res <- split(rbindlist(Map(function(r, smp) r[, sample := smp],
                             res, jobs$sample)), by = "sample", keep.by = FALSE)
  res <- lapply(res[names(bam_files)],
                function(r) r[circ[, .(circ_id)], on = "circ_id"])

  by_end <- rbindlist(res, idcol = "sample")
  counts <- dcast(by_end, circ_id ~ sample, value.var = "lin_any")
  ## keep input order of circRNAs and samples
  counts <- counts[circ[, .(circ_id)], on = "circ_id"]
  setcolorder(counts, c("circ_id", names(bam_files)))
  list(counts = counts, by_end = by_end[])
}

## ---- CirComPara2 projects -------------------------------------------------

#' Count the fragments linearly spliced on the backsplice ends
#'
#' Finds the HISAT2 BAM files of CirComPara2 projects and counts, for each
#' circRNA, the fragments with an intron ending exactly before the circRNA
#' start or starting exactly after the circRNA end (see
#' [count_bks_linear_reads()]). Soft-clipped backsplice reads and
#' circRNA-internal reads are never counted.
#'
#' @param files CirComPara2 project directories (searched recursively for
#'   `bam_pattern`), or BAM files.
#' @param circ_ids circRNA IDs, *chr:start-end* or *chr:start-end:strand*
#'   (BED coordinates).
#' @param is_stranded Kept for compatibility. The circRNA strand is taken from
#'   `circ_ids` and used only when `strand_specific > 0`.
#' @param is_paired_end Kept for compatibility. Fragments are identified by
#'   read name, so paired- and single-end data need no setting.
#' @param cpus Number of parallel workers (see [count_bks_linear_reads()]).
#' @param strand_specific Library strandedness, as in featureCounts: 0
#'   unstranded (default), 1 forward, 2 reverse (e.g. dUTP/TruSeq stranded).
#' @param count_unspliced Also count fragments with an unspliced block
#'   crossing a boundary (pre-mRNA, intron retention). Default `FALSE`.
#' @param groups Optional `data.frame` mapping sample chunks to samples, as in
#'   [combine_ccp2_runs()]: chunk names (BAM sample names) as row names, sample
#'   IDs in the first column. Chunk counts are summed per sample, which is
#'   exact because chunks hold different fragments.
#' @param bam_pattern Regular expression of the BAM file names, stripped to
#'   get the sample names.
#' @param progress Show a progress bar (one step per BAM file x chromosome).
#'
#' @returns A `data.table` with `circ_id` (in the order of `circ_ids`) and one
#'   numeric column per sample: fragments linearly spliced at either end.
#' @seealso [count_bks_linear_reads()], [combine_ccp2_runs()]
#' @export
compute_lin_bks_counts <- function(files,
                                   circ_ids,
                                   is_stranded = TRUE,
                                   is_paired_end = TRUE,
                                   cpus = 1,
                                   strand_specific = 0L,
                                   count_unspliced = FALSE,
                                   groups = NULL,
                                   bam_pattern = "_hisat2\\.bam$",
                                   progress = TRUE) {
  ## ---- locate the HISAT2 BAM files --------------------------------------
  is_bam <- grepl("\\.bam$", files) & utils::file_test("-f", files)
  bam_files <- if (all(is_bam)) {
    files
  } else {
    unlist(lapply(files, dir, pattern = bam_pattern,
                  full.names = TRUE, recursive = TRUE))
  }
  if (!length(bam_files))
    stop("no BAM file matching '", bam_pattern, "' found", call. = FALSE)
  names(bam_files) <- sub("\\.bam$", "", sub(bam_pattern, "",
                                              basename(bam_files)))
  message("Counting linearly spliced fragments on the backsplice ends of ",
          length(circ_ids), " circRNAs in ", length(bam_files),
          " BAM files...")

  lin <- count_bks_linear_reads(circ_ids, bam_files,
                                strand_specific = strand_specific,
                                count_unspliced = count_unspliced,
                                cpus = cpus,
                                progress = progress)$counts

  ## ---- sum sample chunks (e.g. lanes) -----------------------------------
  if (!is.null(groups)) {
    chunk2sample <- stats::setNames(as.character(groups[, 1]),
                                    rownames(groups))
    miss <- setdiff(names(bam_files), names(chunk2sample))
    if (length(miss))
      stop("BAM files without a group: ", paste(miss, collapse = ", "),
           call. = FALSE)
    long <- data.table::melt(lin, id.vars = "circ_id",
                             variable.name = "chunk",
                             value.name = "lin.reads",
                             variable.factor = FALSE)
    long[, sample_id := chunk2sample[chunk]]
    lin <- data.table::dcast(long, circ_id ~ sample_id,
                             value.var = "lin.reads", fun.aggregate = sum)
    lin <- lin[data.table::data.table(circ_id = unique(circ_ids)),
               on = "circ_id"]
    message("The linear counts of sample splits have been merged")
  }

  ## numeric, as merge_lin_bks_counts() (no integer overflow downstream)
  smp <- setdiff(names(lin), "circ_id")
  lin[, (smp) := lapply(.SD, as.numeric), .SDcols = smp]
  lin[]
}

## ---- update a combine_ccp2_runs() object -------------------------------------

#' Add backsplice linear counts to a combined CirComPara2 object
#'
#' Counts the fragments linearly spliced on the backsplice ends with
#' [compute_lin_bks_counts()] and stores them in `lin_read_count_mt`. Use it to
#' add (or recompute) the linear counts of an object made by
#' [combine_ccp2_runs()], e.g. one created with `merge_lin_bks = FALSE`.
#' [combine_ccp2_runs()] itself calls this function when
#' `recycle_existing_lincount = FALSE`.
#'
#' All circRNAs of `circ_read_count_mt` are counted in all samples, also in
#' those where the circRNA was not detected.
#'
#' @param combined_prjs The list returned by [combine_ccp2_runs()], with
#'   `circ_read_count_mt`.
#' @param files The CirComPara2 project directories (or HISAT2 BAM files) of
#'   the samples in `combined_prjs`.
#' @param groups The sample-chunk `data.frame` used in [combine_ccp2_runs()],
#'   if any.
#' @param overwrite Replace existing linear counts (default `FALSE`: stop if
#'   `lin_read_count_mt` is already set).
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
                               count_unspliced = FALSE,
                               groups = NULL,
                               overwrite = FALSE,
                               progress = TRUE) {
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

  lin <- compute_lin_bks_counts(files,
                                circ_mt$circ_id,
                                cpus = cpus,
                                strand_specific = strand_specific,
                                count_unspliced = count_unspliced,
                                groups = groups,
                                progress = progress)

  ## same samples, in the same order, as the circRNA count matrix
  circ_samples <- setdiff(colnames(circ_mt), "circ_id")
  miss <- setdiff(circ_samples, colnames(lin))
  if (length(miss))
    stop("no HISAT2 BAM file found for samples: ",
         paste(miss, collapse = ", "), call. = FALSE)
  extra <- setdiff(colnames(lin), c("circ_id", circ_samples))
  if (length(extra)) {
    message("Ignoring BAM files of samples without circRNA counts: ",
            paste(extra, collapse = ", "))
    lin[, (extra) := NULL]
  }
  data.table::setcolorder(lin, c("circ_id", circ_samples))

  ## provenance: these counts differ from CirComPara2's ccp_bks_linexp.csv
  data.table::setattr(lin, "lin_count_params",
                      list(method          = "junction_fragments",
                           strand_specific = as.integer(strand_specific),
                           count_unspliced = count_unspliced))
  combined_prjs$lin_read_count_mt <- lin
  combined_prjs
}
