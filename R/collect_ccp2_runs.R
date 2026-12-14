## ============================================================================
## Collect (combine) CirComPara2 runs from a script, without an interactive
## session: collect_ccp2_runs() saves everything to files, and
## collect_ccp2_runs_cli() is its command-line front end.
## ============================================================================

#' Read a list of CirComPara2 projects
#'
#' @param x Character vector of project directories, or the path of a text
#'   file listing them, one per line (empty lines and lines starting with "#"
#'   are skipped).
#' @noRd
.read_prj_list <- function(x) {
  if (length(x) == 1L && utils::file_test("-f", x)) {
    x <- trimws(readLines(x, warn = FALSE))
    x <- x[nzchar(x) & !startsWith(x, "#")]
  }
  if (!length(x))
    stop("no CirComPara2 project given", call. = FALSE)
  miss <- !utils::file_test("-d", x)
  if (any(miss))
    stop("project directories not found: ", paste(x[miss], collapse = ", "),
         call. = FALSE)
  normalizePath(x)
}

#' Read the sample-chunk groups
#'
#' @param x `NULL`, a `data.frame` as in [combine_ccp2_runs()], or a CSV/TSV
#'   file with a header and two columns: chunk name and sample ID.
#' @noRd
.read_groups <- function(x) {
  if (is.null(x) || is.data.frame(x))
    return(x)
  tab <- data.table::fread(x, colClasses = "character")
  if (ncol(tab) < 2L)
    stop("groups file must have two columns (chunk, sample): ", x,
         call. = FALSE)
  if (anyDuplicated(tab[[1]]))
    stop("duplicated chunk names in groups file ", x, call. = FALSE)
  data.frame(sample = tab[[2]], row.names = tab[[1]])
}

#' @noRd
.ts_message <- function(...) message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "),
                                     ...)

#' Save an R object atomically (no truncated file if the job is killed)
#' @noRd
.save_rds <- function(obj, file) {
  tmp <- paste0(file, ".tmp")
  saveRDS(obj, tmp)
  if (!file.rename(tmp, file))
    stop("cannot write ", file, call. = FALSE)
  file
}

#' Combine CirComPara2 runs and save the results to files
#'
#' A wrapper of [combine_ccp2_runs()] meant for non-interactive use: it writes
#' the combined object, the circRNA and gene `SummarizedExperiment`s and the
#' main tables to `out_dir`, so that long collections (e.g. when many
#' backsplice linear counts must be computed) can run in a terminal, under
#' `nohup`/`screen`, or as a SLURM job, with no RStudio session to keep open.
#' [collect_ccp2_runs_cli()] runs it from the command line.
#'
#' The backsplice linear read counting runs in parallel, as SLURM jobs when
#' SLURM is available (see `scheduler` in [combine_ccp2_runs()] and
#' [ccp2_bpparam()]).
#'
#' Files written (`<prefix>` is `prefix`):
#' * `<prefix>.rds`: the [combine_ccp2_runs()] list, with the call and the
#'   ccp2tools version in its `"ccp2tools_info"` attribute;
#' * `<prefix>_circrna_se.rds`, `<prefix>_gene_se.rds`,
#'   `<prefix>_trx_se.rds`: [to_summarized_experiment()] objects (if
#'   `save_se`; gene and transcript only when linear expression was merged);
#' * `<prefix>_circ_read_counts.csv.gz`, `<prefix>_lin_bks_read_counts.csv.gz`,
#'   `<prefix>_read_stats.csv` (if `save_tables`).
#'
#' @param prj_dirs CirComPara2 project directories, or a text file listing
#'   them one per line (lines starting with "#" are skipped).
#' @param out_dir Output directory (created if missing).
#' @param prefix Prefix of the output file names.
#' @param groups `NULL`, a `data.frame` as in [combine_ccp2_runs()], or a
#'   CSV/TSV file with a header and two columns: chunk (the sample names
#'   under the projects' "samples" directory) and sample ID.
#' @param save_se Also save `SummarizedExperiment` objects.
#' @param save_tables Also save the count and read-statistics tables.
#' @param overwrite Overwrite `<prefix>.rds` if it exists (default `FALSE`,
#'   to protect the results of a long run).
#' @param ... Passed to [combine_ccp2_runs()], e.g. `cpus`, `scheduler`,
#'   `slurm_resources`, `strand_specific`, `min_methods`, `min_reads`.
#' @returns The paths of the written files, invisibly.
#' @seealso [collect_ccp2_runs_cli()], [combine_ccp2_runs()]
#' @export
#'
#' @examples
#' \dontrun{
#' collect_ccp2_runs("projects.txt", out_dir = "combined",
#'                   cpus = 50, scheduler = "slurm",
#'                   slurm_resources = list(partition = "long"))
#' combined <- readRDS("combined/ccp2_combined.rds")
#' }
collect_ccp2_runs <- function(prj_dirs,
                              out_dir = ".",
                              prefix = "ccp2_combined",
                              groups = NULL,
                              save_se = TRUE,
                              save_tables = TRUE,
                              overwrite = FALSE,
                              ...) {
  t0 <- Sys.time()
  prj_dirs <- .read_prj_list(prj_dirs)
  groups <- .read_groups(groups)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out <- function(x) file.path(out_dir, paste0(prefix, x))
  rds_file <- out(".rds")
  if (file.exists(rds_file) && !overwrite)
    stop(rds_file, " exists: use overwrite = TRUE (--overwrite) to replace it",
         call. = FALSE)

  .ts_message("Collecting ", length(prj_dirs), " CirComPara2 project(s)")
  combined <- combine_ccp2_runs(prj_dirs, groups = groups, ...)

  data.table::setattr(combined, "ccp2tools_info",
                      list(version  = as.character(
                             utils::packageVersion("ccp2tools")),
                           date     = Sys.time(),
                           prj_dirs = prj_dirs,
                           groups   = groups,
                           args     = list(...)))
  written <- .save_rds(combined, rds_file)
  .ts_message("Saved ", rds_file)

  if (save_tables) {
    tabs <- list(`_circ_read_counts.csv.gz`    = combined$circ_read_count_mt,
                 `_lin_bks_read_counts.csv.gz` = combined$lin_read_count_mt,
                 `_read_stats.csv`             = combined$read_stats)
    for (suffix in names(tabs)) {
      if (is.data.frame(tabs[[suffix]])) {
        data.table::fwrite(tabs[[suffix]], out(suffix))
        written <- c(written, out(suffix))
      }
    }
  }

  if (save_se) {
    has_lin <- is.list(combined$lin_xpr) && !is.null(combined$gene_anno)
    has_circ <- is.data.frame(combined$circ_read_count_mt) &&
      is.data.frame(combined$lin_read_count_mt)
    assays <- c(if (has_circ) "circrna", if (has_lin) c("gene", "trx"))
    for (a in assays) {
      ## a failed conversion must not lose the (already saved) combined data
      se <- tryCatch(to_summarized_experiment(combined, assay = a),
                     error = function(e) {
                       warning("SummarizedExperiment for '", a,
                               "' not made: ", conditionMessage(e),
                               call. = FALSE)
                       NULL
                     })
      if (!is.null(se))
        written <- c(written, .save_rds(se, out(paste0("_", a, "_se.rds"))))
    }
  }

  .ts_message("Done in ", format(round(difftime(Sys.time(), t0), 1)),
              ". Files:\n", paste(written, collapse = "\n"))
  invisible(written)
}

#' Command-line interface to collect CirComPara2 runs
#'
#' Parses command-line arguments and runs [collect_ccp2_runs()], so that
#' CirComPara2 runs can be combined from a terminal or a SLURM batch script:
#'
#' ```
#' Rscript -e 'ccp2tools::collect_ccp2_runs_cli()' -i projects.txt -o combined -t 50
#' ```
#'
#' The same is available as a script installed with the package:
#' `system.file("scripts", "collect_ccp2_runs.R", package = "ccp2tools")`.
#' Run with `--help` for all options. Needs the optparse package.
#'
#' @param args Command-line arguments (default: those given to `Rscript`).
#' @returns The paths of the written files, invisibly.
#' @seealso [collect_ccp2_runs()]
#' @export
collect_ccp2_runs_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (!requireNamespace("optparse", quietly = TRUE))
    stop("the command-line interface needs the optparse package: ",
         "install.packages('optparse')", call. = FALSE)
  mo <- optparse::make_option
  opts <- list(
    mo(c("-i", "--projects"), type = "character",
       help = paste("Text file listing the CirComPara2 project directories,",
                    "one per line, or a comma-separated list of directories",
                    "[required]")),
    mo(c("-o", "--out_dir"), type = "character", default = ".",
       help = "Output directory [default %default]"),
    mo(c("-p", "--prefix"), type = "character", default = "ccp2_combined",
       help = "Prefix of the output files [default %default]"),
    mo(c("-g", "--groups"), type = "character", default = NULL,
       help = paste("CSV/TSV file with header and two columns: chunk",
                    "(sample name in the projects) and sample ID, to merge",
                    "samples sequenced in several chunks/lanes")),
    mo(c("-t", "--cpus"), type = "integer", default = 1L,
       help = paste("Parallel workers for the backsplice linear counts:",
                    "local processes, or SLURM jobs [default %default]")),
    mo(c("-S", "--scheduler"), type = "character", default = "auto",
       help = paste("auto, multicore, slurm or serial. auto: SLURM jobs if",
                    "sbatch and the batchtools R package are available,",
                    "not already inside a SLURM job and more than 100",
                    "samples are counted, local processes otherwise",
                    "[default %default]")),
    mo("--partition", type = "character", default = NULL,
       help = "SLURM partition of the counting jobs"),
    mo("--account", type = "character", default = NULL,
       help = "SLURM account of the counting jobs"),
    mo("--mem", type = "integer", default = 4096L,
       help = "Memory (MB) of each SLURM counting job [default %default]"),
    mo("--walltime", type = "integer", default = 1440L,
       help = "Time limit (minutes) of each SLURM counting job [default %default]"),
    mo("--sbatch_args", type = "character", default = NULL,
       help = paste("Extra sbatch options for the counting jobs,",
                    "semicolon-separated; write it with '=', e.g.",
                    "--sbatch_args='--nice=100;--exclude=node1'")),
    mo("--setup", type = "character", default = NULL,
       help = paste("Shell commands run in each SLURM job before R,",
                    "semicolon-separated (e.g. 'source activate myenv')")),
    mo(c("-s", "--strand_specific"), type = "integer", default = 0L,
       help = paste("Library strandedness: 0 unstranded, 1 forward,",
                    "2 reverse [default %default]")),
    mo(c("-u", "--count_unspliced"), action = "store_true", default = TRUE,
       help = paste("Also count unspliced linear fragments on the backsplice",
                    "ends (the default; kept for compatibility)")),
    mo("--spliced_only", action = "store_false", dest = "count_unspliced",
       help = "Count only fragments linearly spliced on the backsplice ends"),
    mo("--no_recycle", action = "store_true", default = FALSE,
       help = "Recount all backsplice linear counts, ignoring stored ones"),
    mo("--lin_count_method", type = "character", default = "junction",
       help = "junction or ccp2_legacy [default %default]"),
    mo("--no_lin_bks", action = "store_true", default = FALSE,
       help = "Do not merge/count the backsplice linear counts"),
    mo("--no_lin", action = "store_true", default = FALSE,
       help = "Do not merge the linear gene/transcript expression"),
    mo(c("-m", "--min_methods"), type = "integer", default = 2L,
       help = "Min. detection methods of reliable circRNAs [default %default]"),
    mo(c("-r", "--min_reads"), type = "integer", default = 2L,
       help = "Min. backsplice reads of reliable circRNAs [default %default]"),
    mo("--unstranded_ids", action = "store_true", default = FALSE,
       help = "Do not add the strand to circRNA IDs (is_stranded = FALSE)"),
    mo("--gtf", type = "character", default = "auto",
       help = paste("Gene annotation GTF; 'auto' reads it from the first",
                    "project's vars.py, 'none' skips it [default %default]")),
    mo("--no_se", action = "store_true", default = FALSE,
       help = "Do not save SummarizedExperiment objects"),
    mo("--no_tables", action = "store_true", default = FALSE,
       help = "Do not save CSV tables"),
    mo("--overwrite", action = "store_true", default = FALSE,
       help = "Overwrite existing output"),
    mo("--progress", action = "store_true", default = FALSE,
       help = "Show progress bars (default: only in interactive sessions)")
  )
  parser <- optparse::OptionParser(
    usage = "Rscript -e 'ccp2tools::collect_ccp2_runs_cli()' -i projects.txt [options]",
    description = paste("Combine CirComPara2 runs and save the results",
                        "(see ?ccp2tools::collect_ccp2_runs)."),
    option_list = opts)
  a <- optparse::parse_args(parser, args = args)
  if (is.null(a$projects)) {
    optparse::print_help(parser)
    stop("--projects is required", call. = FALSE)
  }

  split_arg <- function(x) if (is.null(x)) NULL else trimws(strsplit(x, ";")[[1]])
  prj <- if (utils::file_test("-f", a$projects)) a$projects else
    trimws(strsplit(a$projects, ",")[[1]])
  slurm_resources <- list(memory      = a$mem,
                          walltime    = a$walltime * 60L,
                          partition   = a$partition,
                          account     = a$account,
                          sbatch_args = split_arg(a$sbatch_args),
                          setup       = split_arg(a$setup))
  slurm_resources <- slurm_resources[!vapply(slurm_resources, is.null,
                                             logical(1))]

  collect_ccp2_runs(prj,
                    out_dir     = a$out_dir,
                    prefix      = a$prefix,
                    groups      = a$groups,
                    save_se     = !a$no_se,
                    save_tables = !a$no_tables,
                    overwrite   = a$overwrite,
                    merge_lin_bks = !a$no_lin_bks,
                    merge_lin   = !a$no_lin,
                    min_methods = a$min_methods,
                    min_reads   = a$min_reads,
                    is_stranded = !a$unstranded_ids,
                    recycle_existing_lincount = !a$no_recycle,
                    strand_specific = a$strand_specific,
                    lin_count_unspliced = a$count_unspliced,
                    lin_count_method = a$lin_count_method,
                    gtf_file    = if (identical(a$gtf, "none")) NULL else a$gtf,
                    cpus        = a$cpus,
                    scheduler   = a$scheduler,
                    slurm_resources = slurm_resources,
                    progress    = a$progress || interactive())
}
