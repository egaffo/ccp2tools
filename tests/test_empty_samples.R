## combine_ccp2_runs(): samples without (reliable) circRNAs are kept, with 0
## backsplice reads and their own linear counts.
## Run by R CMD check, or directly: Rscript tests/test_empty_samples.R
## (with ccp2tools installed).
suppressPackageStartupMessages({
  library(ccp2tools)
  library(data.table)
})

fails <- 0L
check <- function(what, ok) {
  cat(if (isTRUE(ok)) "ok  " else "FAIL", what, "\n")
  if (!isTRUE(ok)) fails <<- fails + 1L
}

work <- tempfile("ccp2_empty_test_")
dir.create(work)
gtf <- file.path(work, "anno.gtf")
writeLines(paste("chr1", "t", "gene", 900, 2100, ".", "+", ".",
                 'gene_id "G1"; gene_name "G1";', sep = "\t"), gtf)

## One CirComPara2 run. circ: rows of bks.counts.union.csv; n_lin: reads
## spliced into the start of the circRNA chr1:1000-2000
sq <- strrep("A", 100); ql <- strrep("I", 100)
project <- function(s, circ = character(), n_lin = 0L, stranded = TRUE) {
  d <- file.path(work, s)
  cts <- file.path(d, "circular_expression", "circrna_analyze", "counts")
  rs <- file.path(d, "read_statistics", "read_stats_collect")
  bam <- file.path(d, "samples", s, "processings", "hisat2_out")
  for (x in c(cts, rs, bam)) dir.create(x, recursive = TRUE)
  writeLines(paste0("ANNOTATION = '", gtf, "'"), file.path(d, "vars.py"))
  hdr <- c("sample_id", "chr", "start", "end", if (stranded) "strand",
           "read.count", "n_methods", "circ_methods")
  writeLines(c(paste(hdr, collapse = "\t"), circ),
             file.path(cts, "bks.counts.union.csv"))
  writeLines('"sample_id","chr","start","end","read_id","strand","circ_method"',
             file.path(cts, "bks.counts.collected_reads.csv"))
  writeLines(c(paste(c("Sample", "Raw reads", if (length(circ)) "dcc"),
                     collapse = "\t"),
               paste(c(s, 100, if (length(circ)) 5), collapse = "\t")),
             file.path(rs, "processing_and_mapped_read_counts.csv"))
  sam <- file.path(work, paste0(s, ".sam"))
  writeLines(c("@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:chr1\tLN:5000",
               sprintf("r%d\t0\tchr1\t451\t60\t50M500N50M\t*\t0\t0\t%s\t%s",
                       seq_len(n_lin + 1L), sq, ql)[seq_len(n_lin)]), sam)
  Rsamtools::asBam(sam, file.path(bam, paste0(s, "_hisat2")),
                   overwrite = TRUE)
  d
}
combine <- function(files, ...)
  tryCatch(suppressWarnings(suppressMessages(
    combine_ccp2_runs(files, merge_lin = FALSE, progress = FALSE, ...))),
    error = function(e) {
      cat("  error:", conditionMessage(e), "\n")
      NULL
    })
## counts of one circRNA, by sample
cnt <- function(mt, samples)
  tryCatch(as.numeric(unlist(mt[1, samples, with = FALSE])),
           error = function(e) NULL)

full <- project("s1", "s1\tchr1\t1000\t2000\t+\t5\t2\tciri_out|dcc", 3L)
none <- project("s2", n_lin = 2L)
weak <- project("s3", "s3\tchr1\t3000\t4000\t+\t1\t1\tdcc")
smp <- c("s1", "s2", "s3")

for (o in list(1:3, 3:1)) {
  what <- paste0("order ", paste(o, collapse = ""), ":")
  r <- combine(c(full, none, weak)[o])
  check(paste(what, "all the samples, in order"),
        identical(names(r$circ_read_count_mt), c("circ_id", smp)))
  check(paste(what, "0 backsplice reads"),
        identical(cnt(r$circ_read_count_mt, smp), c(5, 0, 0)))
  check(paste(what, "linear reads counted in every sample"),
        identical(cnt(r$lin_read_count_mt, smp), c(3, 2, 0)))
  check(paste(what, "only the reliable circRNA"),
        identical(r$circ_read_count_mt$circ_id, "chr1:1000-2000:+"))
}
if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
  se <- tryCatch(to_summarized_experiment(r, "circrna"),
                 error = function(e) NULL)
  check("to_summarized_experiment()", identical(colnames(se), smp))
}

## CirComPara2's own linear counts: not counted (NA) without circRNAs
linexp <- function(s, rows = character())
  writeLines(c("sample_id,circ_id,lin.reads,lin_start,lin_end", rows),
             file.path(work, s, "circular_expression", "circrna_analyze",
                       "ccp_bks_linexp.csv"))
linexp("s1", "s1,chr1:1000-2000,7,4,3"); linexp("s2")
r <- combine(c(none, full), lin_count_method = "ccp2_legacy")
check("ccp2_legacy: samples", identical(names(r$lin_read_count_mt),
                                        c("circ_id", "s1", "s2")))
check("ccp2_legacy: counts",
      identical(cnt(r$lin_read_count_mt, c("s1", "s2")), c(7, NA)))

## sample splits (chunks): A = s1 + s2, B = s3
g <- data.frame(sample = c("A", "A", "B"), row.names = smp)
r <- combine(c(full, none, weak), groups = g)
check("groups: backsplice reads",
      identical(cnt(r$circ_read_count_mt, c("A", "B")), c(5, 0)))
check("groups: linear reads",
      identical(cnt(r$lin_read_count_mt, c("A", "B")), c(5, 0)))
check("groups: read statistics of a sample with an empty chunk",
      identical(as.numeric(r$read_stats[Sample == "A", dcc]), 5))

## no (reliable) circRNA in any sample: empty matrices with all the samples
for (x in list(list("one empty sample", none, "s2", NULL),
               list("empty samples, groups", none, "A",
                    data.frame(sample = "A", row.names = "s2")),
               list("unreliable only", c(none, weak), c("s2", "s3"), NULL))) {
  r <- combine(x[[2]], groups = x[[4]])
  for (m in c("circ_read_count_mt", "lin_read_count_mt"))
    check(paste0(x[[1]], ": ", m),
          identical(names(r[[m]]), c("circ_id", x[[3]])) && nrow(r[[m]]) == 0)
  check(paste0(x[[1]], ": host genes"),
        identical(nrow(r$circ_gene_anno), 0L) &&
          all(c("circ_id", "gene_id", "gene_name") %in%
                names(r$circ_gene_anno)))
}

## unstranded runs
u <- project("u1", "u1\tchr1\t1000\t2000\t5\t2\tciri_out|dcc",
             stranded = FALSE)
v <- project("u2", stranded = FALSE)
r <- combine(c(v, u), is_stranded = FALSE)
check("unstranded: backsplice reads",
      identical(cnt(r$circ_read_count_mt, c("u1", "u2")), c(5, 0)))
r <- combine(v, is_stranded = FALSE)
check("unstranded: one empty sample",
      identical(names(r$circ_read_count_mt), c("circ_id", "u2")))

unlink(work, recursive = TRUE)
if (fails) stop(fails, " check(s) failed")
