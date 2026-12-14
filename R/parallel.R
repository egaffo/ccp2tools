## ============================================================================
## Parallel back ends: forked processes on this machine, or SLURM jobs
## (through BiocParallel::BatchtoolsParam(), needs the batchtools package).
## ============================================================================

#' Is SLURM usable to submit jobs from this R session?
#' @noRd
.slurm_available <- function() {
  nzchar(Sys.which("sbatch")) && nzchar(Sys.which("squeue")) &&
    requireNamespace("batchtools", quietly = TRUE)
}

#' With scheduler = "auto", SLURM jobs are used only for more samples than
#' this: below it, starting SLURM jobs costs more than it saves.
#' @noRd
.SLURM_MIN_SAMPLES <- 100L

#' Are we running inside a SLURM allocation (sbatch/srun job)?
#' @noRd
.in_slurm_job <- function() nzchar(Sys.getenv("SLURM_JOB_ID"))

#' CPUs allocated to this SLURM job, NA when unknown
#' @noRd
.slurm_job_cpus <- function() {
  n <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
  if (is.na(n))
    n <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_ON_NODE")))
  n
}

#' Choose the parallel back end
#'
#' Builds the [BiocParallel::BiocParallelParam] used by the linear
#' backsplice-read counting functions ([count_bks_linear_reads()],
#' [compute_lin_bks_counts()], [add_lin_bks_counts()], [combine_ccp2_runs()]).
#' The work is split into one task per BAM file x chromosome.
#'
#' With `scheduler = "auto"`:
#' * with `workers = 1`, tasks run serially in this R session;
#' * inside a SLURM job (`SLURM_JOB_ID` set, e.g. a script run with
#'   `sbatch`), tasks run as forked processes on the allocated CPUs
#'   (`SLURM_CPUS_PER_TASK` caps `workers`);
#' * otherwise, if `sbatch` is on the `PATH`, the batchtools package is
#'   installed and more than 100 samples (`n_samples`) are to be counted,
#'   tasks are submitted as SLURM jobs;
#' * otherwise, they run as forked processes on this machine.
#'
#' Use `scheduler = "slurm"` to submit SLURM jobs for fewer samples.
#'
#' With SLURM, `workers` is the number of SLURM jobs: the tasks are split into
#' `workers` chunks, each run serially in one single-CPU job. The R session
#' that submits the jobs waits for them and collects the results, so it needs
#' little memory and CPU and can run on a login node.
#'
#' The SLURM job files go in `registry_dir`, which must be on a file system
#' shared by the compute nodes (the default, a new directory in the working
#' directory, usually is); it is deleted when the jobs are done. The jobs run
#' the same `Rscript` and library paths ([.libPaths()]) as the calling
#' session, so the R libraries with ccp2tools and its dependencies must also
#' be on a shared file system (a personal library under a home directory
#' that the compute nodes do not mount fails with "there is no package
#' called ...").
#'
#' @param scheduler `"auto"` (default), `"multicore"` (forked processes),
#'   `"slurm"` or `"serial"`.
#' @param workers Number of forked processes, or of SLURM jobs.
#' @param n_samples Number of samples (BAM files) to count. With
#'   `scheduler = "auto"`, SLURM jobs are used only for more than 100; when
#'   `NULL` (unknown), tasks run on this machine. The counting functions set
#'   it.
#' @param slurm_resources Named list of SLURM job resources: `walltime`
#'   (seconds, default 86400), `memory` (MB per CPU, default 4096),
#'   `partition`, `account`, `qos` and `sbatch_args` (character vector of
#'   extra `#SBATCH` options, e.g. `"--nice=100"`). `modules` (character vector)
#'   are loaded with `module load` and `setup` (character vector of shell
#'   lines) is run before R starts, e.g. to activate a conda environment.
#' @param registry_dir Directory for the SLURM job files; must not exist.
#' @param progress Show a progress bar.
#' @returns A [BiocParallel::BiocParallelParam] object.
#' @export
#'
#' @examples
#' \dontrun{
#' ## 50 SLURM jobs in partition "long", 8 GB each
#' bp <- ccp2_bpparam("slurm", workers = 50,
#'                    slurm_resources = list(partition = "long",
#'                                           memory = 8000))
#' combined <- combine_ccp2_runs(prjs, BPPARAM = bp)
#' }
ccp2_bpparam <- function(scheduler = c("auto", "multicore", "slurm", "serial"),
                         workers = 1L,
                         n_samples = NULL,
                         slurm_resources = list(),
                         registry_dir = NULL,
                         progress = TRUE) {
  scheduler <- match.arg(scheduler)
  workers <- max(1L, as.integer(workers))

  if (scheduler == "auto") {
    many <- !is.null(n_samples) && n_samples > .SLURM_MIN_SAMPLES
    scheduler <- if (workers == 1L) {
      "serial"
    } else if (.in_slurm_job()) {
      "multicore"
    } else if (many && .slurm_available()) {
      "slurm"
    } else {
      "multicore"
    }
    if (scheduler == "multicore" && .in_slurm_job()) {
      alloc <- .slurm_job_cpus()
      if (!is.na(alloc) && workers > alloc) {
        message("Using the ", alloc, " CPUs allocated to SLURM job ",
                Sys.getenv("SLURM_JOB_ID"), " (", workers, " requested)")
        workers <- alloc
      }
    }
    if (scheduler == "multicore" && !.in_slurm_job() &&
        nzchar(Sys.which("sbatch"))) {
      if (!many)
        message("SLURM found, but not more than ", .SLURM_MIN_SAMPLES,
                " samples to count: running on this machine. ",
                "Use scheduler = \"slurm\" to submit SLURM jobs.")
      else if (!requireNamespace("batchtools", quietly = TRUE))
        message("SLURM found but the batchtools package is not installed: ",
                "running on this machine. Install batchtools to use SLURM.")
    }
  }

  if (scheduler == "multicore" &&
      (workers == 1L || .Platform$OS.type == "windows"))
    scheduler <- "serial"

  switch(scheduler,
         serial = BiocParallel::SerialParam(progressbar = progress),
         multicore = BiocParallel::MulticoreParam(workers = workers,
                                                  progressbar = progress),
         slurm = .slurm_bpparam(workers, slurm_resources, registry_dir,
                                progress))
}

#' @noRd
.slurm_bpparam <- function(workers, slurm_resources, registry_dir, progress) {
  if (!requireNamespace("batchtools", quietly = TRUE))
    stop("scheduler = 'slurm' needs the batchtools package: ",
         "install.packages('batchtools')", call. = FALSE)
  if (!nzchar(Sys.which("sbatch")))
    stop("scheduler = 'slurm' but sbatch is not on the PATH", call. = FALSE)

  res <- utils::modifyList(list(walltime = 86400L, memory = 4096L, ncpus = 1L),
                           as.list(slurm_resources))
  ## seen by the template, which is evaluated in this session
  res$rscript <- file.path(R.home("bin"), "Rscript")
  res$r_libs  <- paste(.libPaths(), collapse = ":")

  if (is.null(registry_dir))
    registry_dir <- tempfile("ccp2tools_slurm_", tmpdir = getwd())
  if (file.exists(registry_dir))
    stop("registry_dir already exists: ", registry_dir, call. = FALSE)
  registry_dir <- normalizePath(registry_dir, mustWork = FALSE)

  BiocParallel::BatchtoolsParam(
    workers      = workers,
    cluster      = "slurm",
    template     = system.file("batchtools", "slurm.tmpl",
                               package = "ccp2tools", mustWork = TRUE),
    registryargs = BiocParallel::batchtoolsRegistryargs(
      file.dir = registry_dir,
      work.dir = getwd(),
      packages = "ccp2tools"),
    resources    = res,
    progressbar  = progress,
    jobname      = "ccp2lin")
}

#' Describe a BiocParallelParam for messages
#' @noRd
.bp_label <- function(bp) {
  n <- BiocParallel::bpnworkers(bp)
  if (methods::is(bp, "BatchtoolsParam")) {
    paste(n, "SLURM job(s)")
  } else if (methods::is(bp, "SerialParam")) {
    "1 worker (serial)"
  } else {
    paste(n, "local worker(s)")
  }
}

#' Log of the first failed batchtools job, for error messages
#' @noRd
.slurm_failure_log <- function(reg) {
  tryCatch({
    bad <- batchtools::findNotDone(reg = reg)$job.id
    if (!length(bad))
      return("")
    st <- batchtools::getStatus(ids = bad, reg = reg)
    log <- batchtools::getLog(bad[1], reg = reg)
    paste0("\n", length(bad), " SLURM task(s) not done (", st$expired,
           " expired: killed, out of memory/time, or R failed to start; ",
           st$error, " with an R error). Last lines of the log of one:\n",
           paste(utils::tail(log, 15), collapse = "\n"))
  }, error = function(e) "")
}
