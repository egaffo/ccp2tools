## merge_ccp_counts(): a circRNA found on both strands gets one strand, the
## same in every sample, and its fragments are counted once.
## Run by R CMD check, or directly: Rscript tests/test_strand_ambiguity.R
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

work <- tempfile("ccp2_strand_test_")
dir.create(work)

## One CirComPara2 run from its backsplice reads: a data.frame with the
## columns chr, start, end, strand, read_id, circ_method
project <- function(dir, s, reads) {
  d <- file.path(work, dir, s)
  dir.create(d, recursive = TRUE)
  reads <- data.table(sample_id = s, reads)
  fwrite(reads[, .(sample_id, chr, start, end, read_id, strand, circ_method)],
         file.path(d, "bks.counts.collected_reads.csv"), quote = TRUE)
  fwrite(reads[, .(read.count = uniqueN(read_id),
                   n_methods = uniqueN(circ_method),
                   circ_methods = paste(sort(unique(circ_method)),
                                        collapse = "|")),
               by = .(sample_id, chr, start, end, strand)],
         file.path(d, "bks.counts.union.csv"), sep = "\t")
  d
}
## n fragments of a circRNA on one strand, each found by all the methods
bks <- function(start, strand, ids, methods, chr = "chr1")
  CJ(chr = chr, start = start, end = start + 500L, strand = strand,
     read_id = paste0("r", ids), circ_method = methods)
merged <- function(files, ...)
  suppressMessages(merge_ccp_counts(files, ...))
at <- function(x, s) x[start == s][order(sample_id)]

## ---- one ambiguous circRNA only (the fix needed at least two) -------------
## 1000: + 5 fragments (2 methods), - 2 of the same fragments (1 method)
a <- project("one", "s1", rbind(bks(1000L, "+", 1:5, c("ciri_out", "dcc")),
                                bks(1000L, "-", 4:5, "find_circ_out"),
                                bks(3000L, "-", 1:3, c("ciri_out", "dcc"))))
x <- merged(a)
check("one ambiguous: one row per circRNA", nrow(x) == 2L)
check("one ambiguous: strand with more reads",
      identical(at(x, 1000L)$strand, "+"))
check("one ambiguous: each fragment counted once",
      identical(as.integer(at(x, 1000L)$read.count), 5L))
check("one ambiguous: methods of both strands",
      identical(at(x, 1000L)$circ_methods, "ciri_out|dcc|find_circ_out") &&
        at(x, 1000L)$n_methods == 3L)
check("one ambiguous: other circRNAs unchanged",
      identical(at(x, 3000L)$strand, "-") && at(x, 3000L)$read.count == 3L)

## ---- strand decided on all the samples --------------------------------------
m2 <- c("ciri_out", "CIRCexplorer2_bwa")
f <- c(
  ## 1000: + in s1 (10), both in s2 (- prevails there), only - in s3
  ## 3000: - in s1, + with more fragments in s2
  ## 5000: - in every sample; 7000: same reads and methods on both strands
  project("many", "s1", rbind(bks(1000L, "+", 1:10, m2),
                              bks(3000L, "-", 1:2, m2),
                              bks(5000L, "-", 1:2, m2),
                              bks(7000L, "+", 1:2, "dcc"))),
  project("many", "s2", rbind(bks(1000L, "+", 1:2, m2),
                              bks(1000L, "-", 3:5, m2),
                              bks(3000L, "+", 1:6, m2),
                              bks(5000L, "-", 1:4, m2),
                              bks(7000L, "-", 1:2, "dcc"))),
  project("many", "s3", bks(1000L, "-", 1:2, "find_circ_out")))
for (o in list(1:3, 3:1)) {
  what <- paste0("samples ", paste(o, collapse = ""), ":")
  x <- merged(f[o])
  check(paste(what, "one strand per circRNA"),
        all(x[, uniqueN(strand), by = circ_id]$V1 == 1L))
  check(paste(what, "strand with more reads in all the samples"),
        all(at(x, 1000L)$strand == "+") && all(at(x, 3000L)$strand == "+") &&
          all(at(x, 5000L)$strand == "-"))
  check(paste(what, "unresolved tie: '.' in every sample"),
        identical(at(x, 7000L)$strand, c(".", ".")))
  check(paste(what, "counts and methods stay those of each sample"),
        identical(as.integer(at(x, 1000L)$read.count), c(10L, 5L, 2L)) &&
          identical(as.integer(at(x, 1000L)$n_methods), c(2L, 2L, 1L)))
}
check("integer coordinates", is.integer(x$start) && is.integer(x$end))

## ---- chunks of one sample, contig name with ":" and "-" ---------------------
hla <- "HLA-A*01:01"
f <- c(project("chunks", "c1", rbind(bks(1000L, "+", 1:4, m2, hla))),
       project("chunks", "c2", rbind(bks(1000L, "-", 11:12, m2, hla))))
x <- merged(f, groups = data.frame(s = c("A", "A"), row.names = c("c1", "c2")))
check("chunks: one row, reads of both", nrow(x) == 1L && x$read.count == 6L &&
        x$strand == "+" && x$sample_id == "A")
check("chunks: contig name kept", identical(x$chr, hla) && x$start == 1000L)

## ---- unstranded runs: nothing to decide -------------------------------------
d <- project("uns", "s1", bks(1000L, "+", 1:3, m2))
u <- fread(file.path(d, "bks.counts.union.csv"))[, strand := NULL]
fwrite(u, file.path(d, "bks.counts.union.csv"), sep = "\t")
x <- merged(d)
check("unstranded: unchanged", identical(x$strand, "*") && x$read.count == 3L)

## ---- unresolved strand in a SummarizedExperiment ----------------------------
if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
  ids <- c("chr1:1000-2000:.", "chr1:3000-4000:-")
  mt <- data.table(circ_id = ids, s1 = c(3, 4))
  se <- tryCatch(to_summarized_experiment(list(
    circ_read_count_mt = mt, lin_read_count_mt = mt,
    circ_gene_anno = data.table(circ_id = ids, gene_id = "G1",
                                gene_name = "G1"),
    read_stats = data.table(Sample = "s1", reads = 1)), "circrna"),
    error = function(e) NULL)
  check("to_summarized_experiment(): '.' as unknown strand",
        identical(rownames(se), ids) &&
          identical(as.character(GenomicRanges::strand(
            SummarizedExperiment::rowRanges(se))), c("*", "-")))
}

unlink(work, recursive = TRUE)
if (fails) stop(fails, " check(s) failed")
