#' Merge read statistics (preprocessing and alignments) of multiple CirComPara2
#' analyses
#'
#' @param prj_dirs a character vector of the CirComPara2 runs' directory paths
#'   to be merged.
#'   \code{read_statistics/read_stats_collect/processing_and_mapped_read_counts.csv}
#'   files will be retrieved from each directory of the \code{prj_dirs} list.
#' @param groups if the sequencing of a sample was split into multiple chunks,
#'   a data frame with the chunk names as rownames and one column with the
#'   sample each chunk belongs to; NULL (default) for no grouping. See
#'   [combine_ccp2_runs()].
#'
#' @return a \link{data.table} of read statistics, one row per sample
#' @export
#'
#' @examples \dontrun{
#' prj_dirs <- c("/ccp2_runs/SRR3162129/",
#'               "/ccp2_runs/SRR3162130")
#' read_stats <- merge_read_stats(prj_dirs)
#' }
#'
merge_read_stats <- function(prj_dirs, groups = NULL) {
  files <- file.path(
    prj_dirs,
    "read_statistics",
    "read_stats_collect",
    "processing_and_mapped_read_counts.csv"
  )

  message("Merging read statistic files:\n",
          paste0(files, collapse = "\n"))

  merged_stats <-
    data.table::rbindlist(sapply(
      X = files,
      FUN = function(f) {
        if (!file.exists(f)) {
          warning("Skipping non existing file ", f)
          data.table::data.table()
        } else {
          data.table::fread(f)
        }
      },
      simplify = FALSE,
      USE.NAMES = FALSE
    ), fill = TRUE)

  if (!is.null(groups)) {
    ## sum up read counts from the sample splits
    num_cols <-
      colnames(merged_stats)[!colnames(merged_stats) %in% c("Chunk", "Sample")]

    merged_stats <-
      data.table::merge.data.table(
        data.table::data.table(Sample = groups[, 1], Chunk = rownames(groups)),
        data.table::copy(merged_stats)[, Chunk := Sample][, Sample := NULL][],
        by = "Chunk"
      )[, lapply(.SD, function(x) {
        ## a chunk without circRNAs has no column of the circRNA methods: NA
        if (all(is.na(x))) x[1] else sum(x, na.rm = TRUE)
      }),
      by = Sample,
      .SDcols = num_cols]
  }

  merged_stats
}

#' Try to resolve strandedness ambiguities of the detected circRNAs
#'
#' @param strand_pattern a character in the form of
#'   "strand_reads_nMethods|strand_reads_nMethods". E.g. "+_30_6|-_26_1"
#' @param circ_methods (optional) the methods corresponding to the strand
#'   pattern, separated by an "@" character. It helps to solve some ambiguities.
#'   E.g: "CIRCexplorer2_bwa|CIRCexplorer2_star|CIRCexplorer2_tophat@dcc"
#'
#' @return "+", "-", or "." when the ambiguity cannot be resolved
#' @export
#'
#' @examples guess_strand("+_30_6|-_26_1") # "+"
#' guess_strand("+_30_6|-_36_1") # "-"
#' guess_strand("+_30_6|-_30_1") # "+"
#' guess_strand("+_30_1|-_30_1") # "."
#' guess_strand("+_30_6") # "+"
guess_strand <- function(strand_pattern, circ_methods = NULL) {
  pp <- strsplit(strand_pattern, "_|\\|")[[1]]
  ## if there was no ambiguous pattern, just return the strand
  if (length(pp) < 6)
    return(pp[1])
  ## return the strand with the largest read count
  if (as.integer(pp[2]) > as.integer(pp[5]))
    return(pp[1])
  if (as.integer(pp[2]) < as.integer(pp[5]))
    return(pp[4])
  ## if the number of reads is the same, then return the strand with the
  ## largest consensus among methods, "." if the ambiguity was not resolved
  if (as.integer(pp[2]) == as.integer(pp[5])) {
    if (as.integer(pp[3]) > as.integer(pp[6]))
      return(pp[1])
    if (as.integer(pp[3]) < as.integer(pp[6]))
      return(pp[4])
    if (as.integer(pp[3]) == as.integer(pp[6])) {
      if (!is.null(circ_methods)) {
        ## check methods to resolve ambiguities
        mm <- strsplit(circ_methods, "@")[[1]]
        ## do not select the strand given by dcc as it showed many discordant
        ## strand in previous tests
        ss <- c(pp[1], pp[4])[which(!grepl("dcc", mm))][1]
        ifelse(is.na(ss),
               return("."),
               return(ss))
      } else {
        return(".")
      }
    }
  }
}

#' Get circRNA BJR count expression matrix
#'
#' Compute the backsplice junction read (BJR) counts according to the
#' CirComPara2's framework. This function collect the results of one or more
#' CirComPara2 runs and merges the results.
#'
#' @param files the path of a CirComPara2 run, or a text file listing the paths
#'   of multiple CirComPara2 run to merge.
#' @param groups if the sequencing of a sample was split into multiple chunks,
#'   a data frame with the chunk names as rownames and one column with the
#'   sample each chunk belongs to; NULL (default) for no grouping. See
#'   [combine_ccp2_runs()].
#'
#' @return
#' A `data.table` with the following columns:
#' \itemize{
#'   \item \code{sample_id}: Sample identifier.
#'   \item \code{chr}, \code{start}, \code{end}, \code{strand}: Genomic coordinates and strand.
#'   \item \code{read.count}: Backsplice junction read count (BJR).
#'   \item \code{n_methods}: Number of circRNA-detection tools that commonly identified the circRNA.
#'   \item \code{circ_methods}: Names of the circRNA-detection tools that commonly identified the circRNA,
#'         in a bar-separated list, alphanumerically sorted.
#'         Example: \code{"CIRCexplorer2_bwa|ciri_out|dcc"}.
#'   \item \code{circ_id}: circRNA identifier composed as \code{chr:start-end:strand}.
#'   \item \code{strand_pattern}: For the circRNAs found on both strands, a string representing the number of reads
#'         and methods of each strand, in all the samples together; the strand was chosen from it.
#'         See also \link[ccp2tools:guess_strand]{guess_strand}.
#' }
#' @export
#'
#' @examples
merge_ccp_counts <- function(files, groups = NULL) {
  ccp_count_files <-
    sapply(files, function(f) {
      ifelse(
        R.utils::isFile(f),
        ## if not a file, assume it is a directory
        f,
        dir(
          path = f,
          pattern = "bks.counts.union.csv",
          full.names = TRUE,
          recursive = TRUE
        )
      )
    })

  message("Combining BJR counts from ",
          length(ccp_count_files),
          " projects...")
  ccp_counts <- data.table::rbindlist(sapply(ccp_count_files,
                                             data.table::fread,
                                             simplify = FALSE),
                                      use.names = TRUE)

  if(!"strand" %in% colnames(ccp_counts)) {
    ccp_counts[, strand := "*"]
  }

  if (nrow(ccp_counts) == 0) {
    ## no circRNA in any sample: fread() gives logical columns
    chr_cols <- c("sample_id", "chr", "strand", "circ_methods")
    ccp_counts[, (chr_cols) := lapply(.SD, as.character), .SDcols = chr_cols]
  }

  ## merge sample chunks
  if (!is.null(groups)) {
    message("Merging counts from sample splits...")

    ## sum up read counts from the sample splits
    ccp_counts <-
      data.table::merge.data.table(
        data.table::data.table(sample_id = groups[, 1],
                               Chunk = rownames(groups)),
        data.table::copy(ccp_counts)[, Chunk := sample_id
                                     ][, sample_id := NULL][],
        by = "Chunk"
      )[, .(read.count = sum(read.count),
            Methods = list(sort(unique(
              unlist(strsplit(circ_methods, "|",
                              fixed = TRUE))
            )))),
        by = .(sample_id, chr, start, end,
               strand)][, `:=`(
                 n_methods = length(unlist(Methods)),
                 circ_methods = paste0(unlist(Methods),
                                       collapse = "|")
               ),
               by = .(sample_id, chr, start, end,
                      strand)][, Methods := NULL][]

    message("Merged counts from sample splits")
  }

  ccp_counts[, circ_id := paste0(chr, ":", start, "-", end)]

  ## check strandedness inconsistencies and fix: the strand of a circRNA must
  ## be the same in all the samples
  ambig_strnd_candidates <-
    ccp_counts[, .(n_strands = data.table::uniqueN(strand)),
               by = circ_id][n_strands > 1, circ_id]

  if (length(ambig_strnd_candidates) > 0) {
    message(
      "Found ",
      length(ambig_strnd_candidates),
      " circRNAs with ambiguous strand assignment."
    )

    message("Trying to fix ambiguous strand circRNAs...")

    ambig_counts <- ccp_counts[circ_id %in% ambig_strnd_candidates]

    ## choose the strand from the reads and methods of all the samples
    ## (the two strands with most reads first, as guess_strand() compares two)
    strand_evidence <-
      ambig_counts[, .(
        read.count = sum(read.count),
        n_methods = data.table::uniqueN(unlist(strsplit(circ_methods, "|",
                                                        fixed = TRUE))),
        circ_methods = paste0(sort(unique(unlist(strsplit(circ_methods, "|",
                                                          fixed = TRUE)))),
                              collapse = "|")
      ), by = .(circ_id, strand)][order(circ_id, -read.count, -n_methods,
                                        strand)]
    guessed_strand <-
      strand_evidence[, .(
        strand_pattern = paste0(strand, "_", read.count, "_", n_methods,
                                collapse = "|"),
        circ_methods = paste0(circ_methods, collapse = "@")
      ), by = circ_id]
    guessed_strand[, strand := guess_strand(strand_pattern, circ_methods),
                   by = circ_id]

    circ_reads <-
      data.table::rbindlist(sapply(
        file.path(
          dirname(ccp_count_files),
          "bks.counts.collected_reads.csv"
        ),
        data.table::fread,
        simplify = FALSE
      ))[, circ_id := paste0(chr, ":",
                             start,
                             "-", end)][circ_id %in% ambig_strnd_candidates]

    if (!is.null(groups)) {
      ## merge sample chunks
      circ_reads <-
        data.table::merge.data.table(
          data.table::data.table(sample_id = groups[, 1],
                                 Chunk = rownames(groups)),
          circ_reads[, Chunk := sample_id][, sample_id := NULL],
          by = "Chunk"
        )[, Chunk := NULL][]
    }

    ## in each sample, count the read fragments irrespective of the alignment
    ## strand: a fragment can be reported on both strands
    uns_frags_count <-
      circ_reads[, .(read.count = data.table::uniqueN(read_id)),
                 by = .(sample_id, circ_id)]

    ## methods of both strands, in each sample
    fixed_strand <-
      ambig_counts[, .(Methods = list(sort(unique(
        unlist(strsplit(circ_methods, "|", fixed = TRUE))
      )))),
      by = .(sample_id, chr, start, end, circ_id)]
    fixed_strand[, `:=`(
      n_methods = lengths(Methods),
      circ_methods = vapply(Methods, paste0, character(1), collapse = "|")
    )][, Methods := NULL]

    fixed_strand <- merge(fixed_strand, uns_frags_count,
                          by = c("sample_id", "circ_id"))
    fixed_strand <- merge(fixed_strand,
                          guessed_strand[, .(circ_id, strand, strand_pattern)],
                          by = "circ_id")

    message(
      "Resolved ambiguous strand of ",
      nrow(guessed_strand[strand != "."]),
      " circRNAs."
    )

    ccp_counts <-
      data.table::rbindlist(list(ccp_counts[!circ_id %in%
                                              ambig_strnd_candidates],
                                 fixed_strand),
                            use.names = TRUE,
                            fill = TRUE)
  }
  message("Detected ", length(unique(ccp_counts$circ_id)), " circRNAs")

  ccp_counts
}

#' Merge the counts of the reads linearly spliced on the backsplice junctions
#'
#' @param files the paths of CirComPara2 runs to merge.
#' @param groups if the sequencing of a sample was split into multiple chunks,
#'   a data frame with the chunk names as rownames and one column with the
#'   sample each chunk belongs to; NULL (default) for no grouping. See
#'   [combine_ccp2_runs()].
#' @param ... not used
#'
#' @return
#' @export
#'
#' @examples
merge_lin_bks_counts <- function(files, groups = NULL, ...) {
  ## find the ccp_bks_linexp.csv files
  ccp_bks_linexp_files <-
    unlist(sapply(files,
                  function(f) {
                    dir(
                      path = f,
                      pattern = "ccp_bks_linexp.csv",
                      full.names = TRUE,
                      recursive = TRUE
                    )
                  },
                  simplify = TRUE,
                  USE.NAMES = FALSE))

  message(
    "Combining the reads linearly spliced on the backsplice ",
    "junctions from ",
    length(files),
    " projects..."
  )

  ccp_bks_linexp <-
    data.table::rbindlist(sapply(ccp_bks_linexp_files,
                                 data.table::fread,
                                 simplify = FALSE),
                          use.names = TRUE)

  if (!is.null(groups)) {
    ## sum up read counts from the sample splits
    ccp_bks_linexp <-
      data.table::merge.data.table(
        data.table::data.table(sample_id = groups[, 1],
                               Chunk = rownames(groups)),
        data.table::copy(ccp_bks_linexp)[, Chunk := sample_id
                                         ][, sample_id := NULL][],
        by = "Chunk"
      )[, .(lin.reads = sum(lin.reads)),
        by = .(sample_id, circ_id)]

    message("The backsplice-linearly-spliced read counts of sample splits ",
            "have been merged")
  }

  ## to return a matrix, if we use dcast, the code will break for very large
  ## data sets as it occurs into an integer overflow error.

  ## determine the whole set of circ_ids and samples
  circ_ids <- unique(ccp_bks_linexp$circ_id)
  samples <- unique(ccp_bks_linexp$sample_id)

  ## N.B.: (1) use double-precision floating-point numbers ('numeric')
  ## to avoid integer overflow when dealing with large data sets;
  ## (2) preallocate memory for the matrix as, in R, it is more efficient than
  ## growing the matrix
  ## TODO: use a sparse matrix object? See function sparsify() form
  ## the mltools package
  mat <-
    matrix(data = rep(NA,
                      times = as.numeric(length(circ_ids)) * as.numeric(length(samples))),
           nrow = length(circ_ids))
  rownames(mat) <- circ_ids
  colnames(mat) <- samples

  ## populate the matrix
  for(i in 1:length(samples)){

    mat[ccp_bks_linexp[sample_id == samples[i], circ_id], i] <-
      ccp_bks_linexp[sample_id == samples[i], lin.reads]

  }

  ## transform into a data.table object for retro-compatibility
  as.data.table(mat, keep.rownames = "circ_id")

}

#' Find circRNA host-gene(s)
#'
#' @param circ_ids a list of circRNA identifiers in the form of
#' *chr:start-end:strand*
#' @param gtf_gr a GenomicRanges object obtained from the Ensemble GTF gene
#'   annotation file (hint: use the \code{rtracklayer::import()} function)
#'
#' @return a data.table of the genes overlapping each circRNA, one row for each
#' overlap.
#'
#' @rawNamespace import(GenomicRanges, except = shift)
#' @export
#'
#' @examples
#' \dontrun{
#' get_circrna_host_genes("10:1000676-1000868:+",
#'                        rtracklayer::import("Homo_sapiens.GRCh38.108.gtf"))}
get_circrna_host_genes <- function(circ_ids, gtf_gr) {
  if (length(circ_ids) == 0) {
    ## no circRNA: same columns, no rows
    return(data.table::data.table(cbind(
      data.frame(queryHits = integer(), subjectHits = integer(),
                 circ_id = character()),
      data.frame(gtf_gr[gtf_gr$type == "gene"])[0, ]
    )))
  }

  circ_dt <-
    data.table::data.table(circ_id = circ_ids)[, data.table::tstrsplit(circ_id,
                                                                       ":|-"),
                                               by = circ_id][]
  cols <- c("circ_id", "chr", "start", "end")

  stranded <- FALSE
  ## is stranded?
  if (ncol(circ_dt) > 4) {
    ## fix "-" strand
    circ_dt[V4 == "", V4 := "-"]
    cols <- c(cols, "strand")
    stranded <- TRUE
  }
  colnames(circ_dt) <- cols

  circ_dt[, `:=`(start = as.integer(start),
                 end = as.integer(end))]

  circ_gr <-
    GenomicRanges::makeGRangesFromDataFrame(
      df = circ_dt,
      keep.extra.columns = TRUE,
      ignore.strand = !stranded,
      starts.in.df.are.0based = TRUE
    )

  message("Finding host-gene for ", length(circ_ids), " circRNAs...")
  hits <- GenomicRanges::findOverlaps(
    query = circ_gr,
    subject = gtf_gr[gtf_gr$type == "gene"],
    type = "any",
    select = "all",
    ignore.strand = !stranded
  )

  hits_df <- as.data.frame(hits)
  hits_df$circ_id <- circ_gr$circ_id[hits_df$queryHits]

  data.table::data.table(cbind(hits_df,
                               data.frame(gtf_gr[gtf_gr$type ==
                                                   "gene"])[hits_df$subjectHits,
                                                            ]))
}

#' Merge multiple CirComPara2 runs to get linear transcript/gene expression
#'
#' @param prj_paths the paths of the CirComPara2 runs to merge
#' @param groups if the sequencing of a sample was split into multiple chunks,
#'   a data frame with the chunk names as rownames and one column with the
#'   sample each chunk belongs to; NULL (default) for no grouping. See
#'   [combine_ccp2_runs()].
#' @param ... additional parameters used in tximport::tximport()
#'
#' @return
#' A named list with two elements:
#' \itemize{
#'   \item \code{txi}: A [tximport] object at transcript level.
#'   \item \code{tx2gene}: A table of transcript/gene IDs used in the \code{txi} object.
#' }
#'
#' @importFrom tximport tximport
#' @export
#'
#' @examples \dontrun{
#' prjs <- c("/home/user/CirComPara2/batch1",
#'           "/home/user/CirComPara2/batch2")
#'
#' ## get the linear transcripts' expression
#' trx_ls <- merge_lin_counts(prjs)
#'
#' trx <- trx_ls$txi
#'
#' ## get the linear gene expression#'
#' gnx <- tximport::summarizeToGene(trx_ls$txi, trx_ls$tx2gene)
#' }
merge_lin_counts <- function(prj_paths, groups = NULL, ...) {
  t_data_files <-
    unlist(sapply(prj_paths, function(f) {
      dir(
        path = f,
        pattern = "t_data.ctab",
        full.names = TRUE,
        recursive = TRUE
      )
    }))
  names(t_data_files) <-
    gsub(
      file.path(
        ".*",
        "samples",
        "([^/]+)",
        "processings",
        "stringtie",
        "ballgown_ctabs",
        "t_data.ctab"
      ),
      "\\1",
      t_data_files
    )

  tx2gene <-
    data.table::fread(c(t_data_files)[1],
                      data.table = FALSE)[, c(
                        "t_name",
                        "gene_id",
                        "gene_name",
                        "chr",
                        "start",
                        "end",
                        "strand",
                        "num_exons",
                        "length"
                      )]

  txi <- tximport::tximport(
    files = t_data_files,
    importer = data.table::fread,
    type = "stringtie",
    tx2gene = tx2gene,
    txIdCol = "t_name",
    geneIdCol = "gene_id",
    txOut = TRUE,
    ...
  )

  if (!is.null(groups)) {
    groups <-
      data.table::data.table(sample_id = groups[, 1], Chunk = rownames(groups))

    txi$abundance <-
      as.matrix(data.frame(
        data.table::dcast(
          data = data.table::merge.data.table(
            groups,
            data.table::melt(
              data.table::data.table(txi$abundance, keep.rownames = "trx_id"),
              id.vars = c("trx_id"),
              variable.name = "Chunk"
            ),
            by = "Chunk"
          )[, .(value = sum(value)), by = .(sample_id, trx_id)],
          formula = trx_id ~ sample_id,
          value.var = "value"
        ),
        row.names = "trx_id",
        check.names = FALSE
      ))

    txi$counts <-
      as.matrix(data.frame(
        data.table::dcast(
          data = data.table::merge.data.table(
            groups,
            data.table::melt(
              data.table::data.table(txi$counts, keep.rownames = "trx_id"),
              id.vars = c("trx_id"),
              variable.name = "Chunk"
            ),
            by = "Chunk"
          )[, .(value = sum(value)), by = .(sample_id, trx_id)],
          formula = trx_id ~ sample_id,
          value.var = "value"
        ),
        row.names = "trx_id",
        check.names = FALSE
      ))

    lengths_merged <-
      data.table::merge.data.table(
        groups,
        data.table::melt(
          data.table::data.table(txi$length, keep.rownames = "trx_id"),
          id.vars = c("trx_id"),
          variable.name = "Chunk"
        ),
        by = "Chunk"
      )[, .(value = mean(value),
            lengthDiffCheck = length(unique(value)) > 1),
        by = .(sample_id, trx_id)]

    if (any(lengths_merged$lengthDiffCheck)) {
      warning("Some transcript lenghts differ between merged sample splits.")
    }

    txi$length <-
      as.matrix(data.frame(
        data.table::dcast(
          data = lengths_merged,
          formula = trx_id ~ sample_id,
          value.var = "value"
        ),
        row.names = "trx_id",
        check.names = FALSE
      ))
  }

  list(txi = txi, tx2gene = tx2gene)
}

#' Combine the results of multiple CirComPara2 analyses
#'
#' @description
#' Merges the outputs of multiple [CirComPara2](https://github.com/egaffo/circompara2)
#' result files.
#'
#' Specifically, it:
#' \itemize{
#'   \item Combines circRNA expression data from all samples across different projects
#'         into a single expression matrix reporting backsplice junction read counts.
#'   \item Aggregates read counts for reads linearly spliced on the backsplice junctions.
#'   \item Merges the linear transcript/gene expression estimates.
#' }
#'
#' @param files a character indicating the path of the parent directory of the
#'   CirComPara2 runs to be combined. \code{files} child directories will be
#'   scan to search for the CirComPara2 results to merge (i.e. the circRNA
#'   backsplice read counts and linear read counts). \code{files} might also be
#'   one file listing either (1) directories, (2) bks.counts.union.csv files, or
#'   (3) a mix of directories and files.
#' @param merge_circs \code{TRUE} to get merged backsplice read count matrix and
#'   gene annotation of circRNAs (default: \code{TRUE})
#' @param merge_lin_bks \code{TRUE} indicates to merge the files reporting the
#'   number of reads linearly mapped into the backsplices (default: \code{TRUE})
#' @param merge_lin \code{TRUE} to get linear transcript/gene expression merged
#'   from the projects (default: \code{TRUE})
#' @param min_methods the minimum number of circRNA-detection methods a circRNA
#'   must be identified by. 2 by default.
#' @param min_reads the minimum number of backspliced reads a circRNA must have
#'   to be kept. 2 by default.
#' @param recycle_existing_lincount a logical indicating whether to use
#'   previously computed backsplice linear counts stored in the projects and
#'   only compute those missing, typically for circRNAs detected only in other
#'   projects (default: \code{TRUE}). With \code{lin_count_method =
#'   "junction"}, stored counts are the \code{bks_lin_frag_counts.csv} files
#'   written by [write_lin_bks_counts()]; projects without them are counted
#'   from their HISAT2 BAM files. If \code{FALSE}, all counts are recomputed.
#'   To add the counts later to an object made with \code{merge_lin_bks =
#'   FALSE}, call [add_lin_bks_counts()] on it.
#' @param lin_count_method \code{"junction"} (default): fragments linearly
#'   spliced on the backsplice ends, see [compute_lin_bks_counts()];
#'   \code{"ccp2_legacy"}: CirComPara2's own \code{ccp_bks_linexp.csv}
#'   counts (bedtools-based, read units), recycled as they are. The two
#'   methods give different numbers and are never mixed.
#' @param progress show a progress bar while counting the backsplice linear
#'   counts (default: \code{TRUE}).
#' @param strand_specific library strandedness used when
#'   \code{recycle_existing_lincount = FALSE}, as in featureCounts: 0
#'   unstranded (default), 1 forward, 2 reverse (e.g. dUTP/TruSeq stranded).
#'   Strand filtering applies only to circRNA IDs carrying a strand
#'   (\code{is_stranded = TRUE}).
#' @param lin_count_unspliced also count unspliced fragments crossing the
#'   backsplice ends (default: \code{TRUE}, as in CirComPara2). Stored counts
#'   are recycled only when made with the same setting (and the same
#'   \code{strand_specific}).
#' @param is_paired_end logical indicating if the linear alignments are
#'   paired-end (default: \code{TRUE})
#' @param cpus number of parallel workers used to count the backsplice linear
#'   reads: forked processes on this machine, or SLURM jobs (see
#'   \code{scheduler}). 1 by default.
#' @param scheduler where the backsplice linear read counting runs:
#'   \code{"auto"} (default: with \code{cpus > 1}, SLURM jobs if
#'   \code{sbatch} and the batchtools
#'   package are available, R is not already running inside a SLURM job and
#'   more than 100 samples are counted, forked processes otherwise), \code{"multicore"}, \code{"slurm"} or
#'   \code{"serial"}. See [ccp2_bpparam()].
#' @param slurm_resources named list of SLURM job resources (e.g.
#'   \code{partition}, \code{memory}, \code{walltime}), see [ccp2_bpparam()].
#' @param BPPARAM optional [BiocParallel::BiocParallelParam] for the
#'   backsplice linear read counting; overrides \code{cpus},
#'   \code{scheduler} and \code{slurm_resources}.
#' @param gtf_file the path of the Ensemble GTF gene annotation file;
#'   \code{auto} will use the GTF path from the vars.py file; \code{NULL} will
#'   skip this step.
#' @param is_stranded TRUE if circRNA strandedness has to be considered
#' @param groups if your sample sequencing was split into multiple chunks, for
#'   instance in more than one lane, and you want to merge the parts, use this
#'   option: provide a data frame with the chunk names as rownames (will be the
#'   names you find under the "samples" directory generated by CirComPara2) and
#'   one column that determines the grouping (f.i., the specimen)
#' @param ... additional parameters that will be passed to the [tximport::tximport()]
#'  function for linear gene expression
#' @return a list of six elements:
#'  \enumerate{
#'    \item {\code{circ_read_count_mt}}: the matrix of the merged samples'
#'    backspliced read counts, \code{merge_circs = TRUE}, \code{NA} otherwise.
#'    Samples without reliable circRNAs are kept, with 0 counts;
#'    \item {\code{lin_read_count_mt}}: the matrix of the merged samples'
#'    backsplice linear read counts if \code{merge_lin_bks = TRUE}, \code{NA}
#'    otherwise;
#'    \item {\code{circ_gene_anno}}: the circRNA host-gene annotation;
#'    \item {\code{lin_xpr}}: a list of two elements, namely the linear
#'    transcript expression as a [tximport::tximport()] result and the associated
#'    \code{tx2gene} data frame, if \code{merge_lin = TRUE}, \code{NA} otherwise;
#'    \item {\code{read_stats}}: a data frame with the merged read count
#'    statistics;
#'    \item {\code{gene_anno}}: the \link{GenomicRanges} representation of the gene
#'    annotation GTF file.
#'   }
#' @import data.table tximport
#' @rawNamespace import(GenomicRanges, except = shift)
#' @importFrom rtracklayer import
#' @export
#'
#' @seealso [to_summarized_experiment()]
#'
#' @examples \dontrun{
#'
#' ### Case 1. merge two projects
#' prjs <- c("/home/user/circompara2/samples_batch1",
#'            "/home/user/circompara2/samples_batch2")
#'
#' combined_prjs <- combine_ccp2_runs(prjs)
#'
#' ## read preprocessing and mapping statistics table
#' read_stats <- combined_prjs$read_stats
#'
#' ## circRNA BJR matrix
#' circrna_raw_counts <-
#'   data.frame(combined_prjs$circ_read_count_mt,
#'              row.names = "circ_id")
#'
#' ## compute the circular to linear expression proportions (a.k.a. CLPs)
#' clps <-
#'   data.table::dcast(merge(data.table::melt(combined_prjs$circ_read_count_mt,
#'                                            id.vars = "circ_id",
#'                                            variable.name = "sample_id",
#'                                            value.name = "BJR"),
#'                           data.table::melt(combined_prjs$lin_read_count_mt,
#'                                            id.vars = "circ_id",
#'                                            variable.name = "sample_id",
#'                                            value.name = "lin.reads"),
#'                            by = c("sample_id",
#'                                   "circ_id"))[, CLP := BJR/(BJR+lin.reads)],
#'                     formula = circ_id ~ sample_id, value.var = "CLP")
#'
#' ## get circRNA host-gene(s)
#' circrna_hosts <-
#'   unique(combined_prjs$circ_gene_anno[, .(circ_id, gene_id,
#'                                           gene_name)])[, lapply(.SD,
#'                                                         function(x){paste0(x,
#'                                                            collapse = "|")}),
#'                                                        by = circ_id]
#' ## prepare for differential gene expression analysis with DESeq2
#' gnx <- tximport::summarizeToGene(combined_prjs$lin_xpr$txi,
#'                                  combined_prjs$lin_xpr$tx2gene)
#' sampleTable <-
#'   data.frame(sample_id = colnames(combined_prjs$lin_xpr$txi$counts))
#' dds <- DESeq2::DESeqDataSetFromTximport(gnx, sampleTable, ~1)
#'
#' ### Case 2. merge two samples that were split into two lanes
#' prjs <- c("/home/user/circompara2/sample1_lane3",
#'           "/home/user/circompara2/sample1_lane4",
#'           "/home/user/circompara2/sample2_lane3",
#'           "/home/user/circompara2/sample2_lane4")
#'
#' groups <- data.frame(groups = c("sample1", "sample1", "sample2", "sample2"),
#'                      row.names = c("sample1_lane3", "sample1_lane4",
#'                                     "sample2_lane3", "sample2_lane4"))
#'
#' combined_prjs <- combine_ccp2_runs(prjs, groups = groups)
#'
#' }
combine_ccp2_runs <-
  function(files,
           merge_circs = TRUE,
           merge_lin_bks = TRUE,
           merge_lin = TRUE,
           min_methods = 2,
           min_reads = 2,
           recycle_existing_lincount = TRUE,
           is_paired_end = TRUE,
           is_stranded = TRUE,
           cpus = 1,
           strand_specific = 0L,
           lin_count_unspliced = TRUE,
           lin_count_method = c("junction", "ccp2_legacy"),
           progress = TRUE,
           gtf_file = "auto",
           groups = NULL,
           scheduler = "auto",
           slurm_resources = list(),
           BPPARAM = NULL,
           ...) {
    lin_count_method <- match.arg(lin_count_method)
    is_list_file <- FALSE ## TODO: determine automatically
    if (is_list_file) {
      ## 'files' might be one file listing either
      ## 1) the CCP2 project directories to merge,
      ## 2) the 'bks.counts.union.csv' files to merge, or
      ## 3) a mix of directories and files

      files <- readLines(files)
    }

    ## -------- merge read stats -------- ##
    read_stats <- NA
    message("Merging read statistics...")
    read_stats <- merge_read_stats(files, groups = groups)

    ## -------- parse annotation file -------- ##
    gtf_gr <- NULL  # stays NULL when gtf_file = NULL
    if (!is.null(gtf_file)) {

      if (gtf_file == "auto") {
        gtf_file <-
          gsub(" |\"|\'", "",
               strsplit(grep(
                 "ANNOTATION",
                 grep(
                   "^#",
                   readLines(file.path(files[1],
                                       "vars.py")),
                   invert = TRUE,
                   value = TRUE
                 ),
                 value = TRUE
               ), "=")[[1]][2])
        message("Using gene annotation from file ", gtf_file)
      }
      if (file.exists(gtf_file)) {
        message("Importing gene annotations...")
        gtf_gr <- rtracklayer::import(gtf_file)
      } else {
        warning("Annotation file ", gtf_file, " does not exists.")
      }
    }


    ## -------- merge backsplice junction read counts -------- ##
    ccp_counts_dt <- NA
    circ_gene_anno <- NA

    if (merge_circs) {
      ccp_counts <- merge_ccp_counts(files, groups = groups)

      if (is_stranded) {
        ## add strand to the circRNA identifier
        ccp_counts[, circ_id := paste0(circ_id, ":", strand),
                   by = .(circ_id, strand)]
      }

      ## Select relible circRNAs
      message(
        "Removing circRNAs detected with <= ",
        min_reads,
        " BJRs and by <= ",
        min_methods,
        " circRNA detection methods, in all samples..."
      )
      reliable_circ_ids <-
        ccp_counts[n_methods >= min_methods &
                     read.count >= min_reads,
                   unique(circ_id)]
      message(length(reliable_circ_ids), " reliable circRNAs were kept.")

      ## make the reliable circRNA expression matrix
      if (length(reliable_circ_ids) > 0) {
        ccp_counts_dt <-
          data.table::dcast(
            data = ccp_counts[circ_id %in% reliable_circ_ids],
            formula = circ_id ~ sample_id,
            value.var = "read.count",
            fill = 0
          )
      } else {
        ccp_counts_dt <- data.table::data.table(circ_id = character())
      }

      ## keep also the samples without reliable circRNAs, with 0 counts. The
      ## samples without any circRNA are only in the read statistics.
      samples <- unique(data.table::data.table(
        sample_id = c(ccp_counts$sample_id, read_stats$Sample)
      ))[order(sample_id)]
      samples <- as.character(samples$sample_id)
      no_circs <- setdiff(samples, colnames(ccp_counts_dt))
      if (length(no_circs) > 0) {
        message("Samples without reliable circRNAs (0 counts): ",
                paste(no_circs, collapse = ", "))
        ccp_counts_dt[, (no_circs) := 0L]
      }
      data.table::setcolorder(ccp_counts_dt, c("circ_id", samples))

      ## -------- compute circRNA host-gene annotation -------- ##
      if (!is.null(gtf_gr)) {
        circ_gene_anno <-
          get_circrna_host_genes(reliable_circ_ids, gtf_gr)
      }
    }


    ## -------- merge the linearly spliced reads on the BJ -------- ##

    lin_bks_counts <- NA
    no_reliable <- merge_circs && nrow(ccp_counts_dt) == 0
    if (merge_lin_bks && no_reliable) {
      ## nothing to count: empty matrix with the same samples
      lin_bks_counts <- data.table::copy(ccp_counts_dt)
    } else if (merge_lin_bks) {
      ## merge also the linear counts
      ## N.B. this might require to compute the linear counts for circRNAs not
      ## detected in the sample (but detected in other samples)
      message("Merging the linearly spliced read counts...")

      if (lin_count_method == "ccp2_legacy") {
        ## CirComPara2's own counts (ccp_bks_linexp.csv, bedtools-based): only
        ## recycled; circRNAs not counted in a project stay NA there
        if (!recycle_existing_lincount)
          stop("lin_count_method = 'ccp2_legacy' counts can only be recycled ",
               "(recycle_existing_lincount = TRUE)", call. = FALSE)
        message("Use of pre-computed linearly spliced read counts (legacy)")

        lin_bks_counts <-
          merge_lin_bks_counts(files, groups = groups)

        # ## here we have two choices:
        # ##   1) just overlook the linear bks reads of the circRNAs not detected
        # ##      in some samples (if circRNA expression is 0, then the CLR and
        # ##      CLP will be 0)
        # ##   2) calculate the lin bks reads of the missed circRNAs in their
        # ##      samples
        # compute_missing_linbks <- FALSE
        # if (compute_missing_linbks) {
        #
        #   ## get missed circRNAs in samples
        #   missed_bks <-
        #     data.table::melt(data = lin_bks_counts,
        #                      na.rm = FALSE,
        #                      id.vars = "circ_id",
        #                      variable.name = "sample_id",
        #                      value.name = "lin.reads")[is.na(lin.reads)]
        #
        #   if (nrow(missed_bks) > 0) {
        #     ## TODO
        #   }
        # }

        ## update circ_ids
        if (is_stranded) {
          if (merge_circs) {
            circid_map <-
              data.table::data.table(circ_id = ccp_counts_dt$circ_id)
            circid_map[, circ_id_s := circ_id][, circ_id := sub(":.$", "",
                                                                circ_id_s)]

            # TODO: check duplicate IDs
            # dups <- circid_map[, .N, by = circ_id][N > 1, circ_id]
            # circid_map[, .N, by = circ_id_s][N > 1]

            lin_bks_counts <-
              merge(
                circid_map,
                lin_bks_counts,
                all.x = TRUE,
                all.y = FALSE,
                by = "circ_id"
              )[, circ_id := circ_id_s][, circ_id_s := NULL][]
          } else {
            warning(
              "Merging the existing linearly-spliced-read-aligned-to-backsplice ",
              "counts accounting the strandedness is only available when",
              " merge_circs = TRUE. Strand information will not be ",
              "considered."
            )
          }
        }

        ## samples without circRNAs were not counted: NA
        if (merge_circs) {
          not_counted <- setdiff(samples, colnames(lin_bks_counts))
          if (length(not_counted) > 0)
            lin_bks_counts[, (not_counted) := NA_integer_]
          data.table::setcolorder(lin_bks_counts, c("circ_id", samples))
        }
      } else if (!merge_circs) {
        ## "junction": counted at the end by add_lin_bks_counts()
        ## (see R/bks_linear_counts.R)
        stop("lin_count_method = 'junction' requires merge_circs = TRUE: ",
             "the circRNAs to count come from the merged BJR counts",
             call. = FALSE)
      }
    }

    ## -------- merge the linear transcript/gene read counts -------- ##

    lin_xpr <- NA
    if (merge_lin) {
      lin_xpr <- merge_lin_counts(files, groups = groups, ...)
    }

    res <- list(
      circ_read_count_mt = ccp_counts_dt,
      lin_read_count_mt = lin_bks_counts,
      circ_gene_anno = circ_gene_anno,
      lin_xpr = lin_xpr,
      read_stats = read_stats,
      gene_anno = gtf_gr
    )

    ## -------- count the linear fragments on the backsplice ends -------- ##
    ## stored per-project counts are recycled (if recycle_existing_lincount)
    ## and only the missing circRNA x sample pairs are counted
    if (merge_lin_bks && lin_count_method == "junction" && !no_reliable)
      res <- add_lin_bks_counts(res, files,
                                cpus = cpus,
                                strand_specific = strand_specific,
                                count_unspliced = lin_count_unspliced,
                                groups = groups,
                                progress = progress,
                                recycle = recycle_existing_lincount,
                                scheduler = scheduler,
                                slurm_resources = slurm_resources,
                                BPPARAM = BPPARAM)

    ## -------- END -------- ##
    message("Done merging CirComPara2 projects!")
    res

  }
