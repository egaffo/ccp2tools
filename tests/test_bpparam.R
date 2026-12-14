## scheduler = "auto": SLURM jobs only when SLURM is available and more than
## 100 samples (BAM files) are to be counted; forked processes otherwise.
## Run by R CMD check, or directly: Rscript tests/test_bpparam.R
## (with ccp2tools installed). Needs the batchtools package for the SLURM
## cases; skipped otherwise. sbatch/squeue are faked: no job is submitted.
suppressPackageStartupMessages(library(ccp2tools))

if (!requireNamespace("batchtools", quietly = TRUE)) {
  message("batchtools not installed: skipping the scheduler tests")
  quit(save = "no")
}
if (.Platform$OS.type == "windows") {
  message("forked processes not available on Windows: skipping")
  quit(save = "no")
}

work <- tempfile("ccp2_bpparam_test_")
dir.create(work)
old_wd <- setwd(work)

## fake SLURM commands on the PATH, outside any SLURM job
bin <- file.path(work, "bin")
dir.create(bin)
for (cmd in c("sbatch", "squeue")) {
  f <- file.path(bin, cmd)
  writeLines(c("#!/bin/sh", "echo 'fake SLURM: no job submitted' >&2",
               "exit 1"), f)
  Sys.chmod(f, "0755")
}
Sys.setenv(PATH = paste(bin, Sys.getenv("PATH"), sep = .Platform$path.sep))
Sys.unsetenv(c("SLURM_JOB_ID", "SLURM_CPUS_PER_TASK", "SLURM_CPUS_ON_NODE"))

fails <- 0L
check <- function(what, ok) {
  cat(if (isTRUE(ok)) "ok  " else "FAIL", what, "\n")
  if (!isTRUE(ok)) fails <<- fails + 1L
}
backend <- function(...) {
  bp <- suppressMessages(ccp2_bpparam(..., progress = FALSE))
  class(bp)[1]
}

check("auto, 101 samples, SLURM available: SLURM jobs",
      backend("auto", workers = 4, n_samples = 101) == "BatchtoolsParam")
check("auto, 100 samples, SLURM available: forked processes",
      backend("auto", workers = 4, n_samples = 100) == "MulticoreParam")
check("auto, sample number not given: forked processes",
      backend("auto", workers = 4) == "MulticoreParam")
check("auto, 1 worker, 500 samples: serial",
      backend("auto", workers = 1, n_samples = 500) == "SerialParam")
check("explicit slurm, 2 samples: SLURM jobs",
      backend("slurm", workers = 4, n_samples = 2) == "BatchtoolsParam")
Sys.setenv(SLURM_JOB_ID = "1", SLURM_CPUS_PER_TASK = "2")
check("auto inside a SLURM job, 500 samples: forked processes",
      backend("auto", workers = 4, n_samples = 500) == "MulticoreParam")
Sys.unsetenv(c("SLURM_JOB_ID", "SLURM_CPUS_PER_TASK"))

## the counting functions pass their number of BAM files: 2 BAM files with
## cpus = 2 run on this machine (before, auto submitted SLURM jobs, here to
## the fake sbatch, which fails)
sq <- paste(rep("A", 100), collapse = "")
ql <- paste(rep("I", 100), collapse = "")
sam <- c("@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:chr1\tLN:5000",
         paste("r1", 0L, "chr1", 451L, 60L, "50M500N50M", "*", 0L, 0L, sq, ql,
               sep = "\t"))
bams <- vapply(c("s1", "s2"), function(s) {
  f <- file.path(work, paste0(s, ".sam"))
  writeLines(sam, f)
  suppressWarnings(Rsamtools::asBam(f, file.path(work, s),
                                    overwrite = TRUE, indexDestination = TRUE))
}, character(1))
msgs <- character()
res <- tryCatch(
  withCallingHandlers(
    count_bks_linear_reads("chr1:1000-2000:+", bams, cpus = 2,
                           progress = FALSE),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }),
  error = function(e) e)
check("count_bks_linear_reads, 2 BAM files, cpus = 2: runs locally",
      !inherits(res, "error") && any(grepl("local worker", msgs)))
check("count_bks_linear_reads, 2 BAM files: counts the spliced read",
      !inherits(res, "error") && res$counts$s1 == 1L && res$counts$s2 == 1L)

setwd(old_wd)
unlink(work, recursive = TRUE)
if (fails) stop(fails, " scheduler test(s) failed")
