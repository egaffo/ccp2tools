## Linear fragments on the backsplice ends: counts known by construction.
## Run by R CMD check, or directly: Rscript tests/test_bks_linear_counts.R
## (with ccp2tools installed, or from the package sources with devtools).
suppressPackageStartupMessages({
  library(ccp2tools)
  library(data.table)
})

## circRNAs (BED IDs: 0-based start, 1-based end)
##   C1 chr1:1000-2000:+  first base 1001, last base 2000
##   C2 chr1:1000-2000:-  same coordinates, other strand
##   C4 chr1:1000-3000:+  shares the start with C1
##   C3 on a contig whose name contains "-", "*" and ":"
hla <- "HLA-A*01:01:01:01"
C1 <- "chr1:1000-2000:+"; C2 <- "chr1:1000-2000:-"
C4 <- "chr1:1000-3000:+"; C3 <- paste0(hla, ":500-800:+")
circ_ids <- c(C1, C2, C4, C3)

## Reads (100 nt). Intron of 50M500N50M at POS 451: 501-1000 (ends on the
## base before C1); at POS 1951: 2001-2500 (starts on the base after C1).
sq <- paste(rep("A", 100), collapse = ""); ql <- paste(rep("I", 100), collapse = "")
rec <- function(qname, flag, chr, pos, cigar, rnext = "*", pnext = 0L)
  paste(qname, flag, chr, pos, 60L, cigar, rnext, pnext, 0L, sq, ql, sep = "\t")
sam <- c(
  "@HD\tVN:1.6\tSO:unsorted",
  "@SQ\tSN:chr1\tLN:5000",
  paste0("@SQ\tSN:", hla, "\tLN:3000"),
  ## a: forward SE read, linear splice into the circRNA start
  rec("a_start_fwd", 0L, "chr1", 451L, "50M500N50M"),
  ## b: forward SE read, linear splice out of the circRNA end
  rec("b_end_fwd", 0L, "chr1", 1951L, "50M500N50M"),
  ## c: unspliced read across the start boundary (counted only with
  ##    count_unspliced)
  rec("c_unspliced", 0L, "chr1", 951L, "100M"),
  ## d: soft-clipped backsplice read: never counted
  rec("d_softclip", 0L, "chr1", 1001L, "30S70M"),
  ## e: intron ending one base inside the circRNA (501-1001): never counted
  rec("e_offbyone", 0L, "chr1", 451L, "50M501N50M"),
  ## f: reverse-strand SE read with the start junction
  rec("f_start_rev", 16L, "chr1", 451L, "50M500N50M"),
  ## g: pair, mate 1 (forward) on the start junction, mate 2 (reverse) on
  ##    the end junction: one fragment, counted at both ends
  rec("g_pair", 99L, "chr1", 451L, "50M500N50M", "=", 1951L),
  rec("g_pair", 147L, "chr1", 1951L, "50M500N50M", "=", 451L),
  ## h: pair, both mates on the start junction: one fragment
  rec("h_pair", 99L, "chr1", 461L, "40M500N60M", "=", 471L),
  rec("h_pair", 147L, "chr1", 471L, "30M500N70M", "=", 461L),
  ## i: secondary alignment on the start junction: never counted
  rec("i_secondary", 256L, "chr1", 451L, "50M500N50M"),
  ## k: forward SE read on the start junction of C3 (intron 351-500)
  rec("k_hla", 0L, hla, 301L, "50M150N50M")
)
td <- tempfile("bkslin"); dir.create(td)
sam_file <- file.path(td, "smp.sam"); writeLines(sam, sam_file)
bam <- Rsamtools::asBam(sam_file, file.path(td, "smp"), overwrite = TRUE,
                        indexDestination = TRUE)
bam_files <- c(smp = bam)

check <- function(ss, unspliced, expected) {
  res <- count_bks_linear_reads(circ_ids, bam_files, strand_specific = ss,
                                count_unspliced = unspliced, cpus = 1L,
                                scheduler = "serial", progress = FALSE,
                                verbose = FALSE)$by_end
  got <- res[match(circ_ids, circ_id), .(lin_start, lin_end, lin_any)]
  exp <- as.data.table(do.call(rbind, expected[circ_ids]))
  setnames(exp, c("lin_start", "lin_end", "lin_any"))
  exp[, names(exp) := lapply(.SD, as.integer)]
  if (!isTRUE(all.equal(got, exp, check.attributes = FALSE))) {
    print(cbind(circ_id = circ_ids, got, exp = exp))
    stop("wrong counts with strand_specific = ", ss,
         ", count_unspliced = ", unspliced, call. = FALSE)
  }
  invisible(res)
}

## unstranded: a, f, g, h at the start; b, g at the end; both strands alike
check(0L, FALSE, list("chr1:1000-2000:+" = c(4, 2, 5),
                      "chr1:1000-2000:-" = c(4, 2, 5),
                      "chr1:1000-3000:+" = c(4, 0, 4),
                      "HLA-A*01:01:01:01:500-800:+" = c(1, 0, 1)))
## forward-stranded (FR, F): read 1 / SE reads on the transcript strand
check(1L, FALSE, list("chr1:1000-2000:+" = c(3, 2, 4),
                      "chr1:1000-2000:-" = c(1, 0, 1),
                      "chr1:1000-3000:+" = c(3, 0, 3),
                      "HLA-A*01:01:01:01:500-800:+" = c(1, 0, 1)))
## reverse-stranded (RF, R; dUTP): read 1 / SE reads antisense
check(2L, FALSE, list("chr1:1000-2000:+" = c(1, 0, 1),
                      "chr1:1000-2000:-" = c(3, 2, 4),
                      "chr1:1000-3000:+" = c(1, 0, 1),
                      "HLA-A*01:01:01:01:500-800:+" = c(0, 0, 0)))
## unspliced fragments across the boundary added on request
check(0L, TRUE, list("chr1:1000-2000:+" = c(5, 2, 6),
                     "chr1:1000-2000:-" = c(5, 2, 6),
                     "chr1:1000-3000:+" = c(5, 0, 5),
                     "HLA-A*01:01:01:01:500-800:+" = c(1, 0, 1)))

## strand-less IDs count both strands
res <- count_bks_linear_reads(c("chr1:1000-2000", paste0(hla, ":500-800")),
                              bam_files, strand_specific = 1L,
                              count_unspliced = FALSE,
                              scheduler = "serial", progress = FALSE,
                              verbose = FALSE)$counts
stopifnot(identical(as.integer(res$smp), c(5L, 1L)))

## stored format: header, all pairs, settings; read back unchanged
out <- file.path(td, "bks_lin_frag_counts.csv")
w <- write_lin_bks_counts(circ_ids, bam_files, out_file = out,
                          strand_specific = 2L, count_unspliced = FALSE,
                          scheduler = "serial", progress = FALSE)
r <- read_lin_bks_counts(out)
stopifnot(identical(names(r)[1:8],
                    c("sample_id", "circ_id", "lin_start", "lin_end",
                      "lin_any", "method", "strand_specific",
                      "count_unspliced")),
          nrow(r) == length(circ_ids),
          all(r$strand_specific == 2L),
          identical(r[match(circ_ids, circ_id), lin_any], c(1L, 4L, 1L, 0L)))

## compute_lin_bks_counts() on explicit BAM files gives the same numbers
cl <- compute_lin_bks_counts(bam, circ_ids, strand_specific = 2L,
                             count_unspliced = FALSE,
                             scheduler = "serial", progress = FALSE,
                             bam_pattern = "\\.bam$")
stopifnot(identical(as.numeric(cl[[2]]), c(1, 4, 1, 0)))

## unspliced fragments are counted by default (as CirComPara2 does by
## default): same numbers as check(0L, TRUE, ...) above
d <- count_bks_linear_reads(circ_ids, bam_files, scheduler = "serial",
                            progress = FALSE, verbose = FALSE)$by_end
stopifnot(identical(d[match(circ_ids, circ_id), lin_any], c(6L, 6L, 5L, 1L)),
          isTRUE(formals(combine_ccp2_runs)$lin_count_unspliced),
          isTRUE(formals(write_lin_bks_counts)$count_unspliced),
          isTRUE(formals(compute_lin_bks_counts)$count_unspliced),
          isTRUE(formals(add_lin_bks_counts)$count_unspliced))

## counts stored by a CirComPara2 run with its default settings are recycled
## by compute_lin_bks_counts() with its default settings: the project holds
## no BAM file, so anything not recycled would fail
prj <- file.path(td, "prj"); dir.create(prj)
write_lin_bks_counts(circ_ids, bam_files,
                     out_file = file.path(prj, "bks_lin_frag_counts.csv"),
                     strand_specific = 0L, count_unspliced = TRUE,
                     scheduler = "serial", progress = FALSE)
## (unstranded: C1 and C2, same coordinates on opposite strands, share
## their counts once, neither summed twice nor reported as duplicates)
warns <- character()
rc <- tryCatch(withCallingHandlers(
  compute_lin_bks_counts(prj, circ_ids, recycle = TRUE,
                         scheduler = "serial", progress = FALSE),
  warning = function(w) {
    warns <<- c(warns, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) e)
stopifnot(!inherits(rc, "error"),
          identical(as.numeric(rc$smp), c(6, 6, 5, 1)),
          !any(grepl("more than one file", warns)))
## and the same counted from the BAM file
fr <- compute_lin_bks_counts(bam, circ_ids, scheduler = "serial",
                             progress = FALSE, bam_pattern = "\\.bam$")
stopifnot(identical(as.numeric(fr[[2]]), c(6, 6, 5, 1)))

## unparsable IDs are rejected
stopifnot(inherits(try(count_bks_linear_reads("chr1_1000_2000", bam_files,
                                              scheduler = "serial",
                                              verbose = FALSE),
                       silent = TRUE), "try-error"))
## matching key of stored counts: strand only for stranded libraries;
## named by and in the order of the input, duplicates kept
k0 <- lin_bks_key(c(C2, C1, C3, C1), 0L)
k2 <- lin_bks_key(c(C2, C1, C3, C1), 2L)
stopifnot(identical(unname(k0), c("chr1:1000-2000", "chr1:1000-2000",
                                  paste0(hla, ":500-800"), "chr1:1000-2000")),
          identical(names(k0), c(C2, C1, C3, C1)),
          identical(unname(k2), c(C2, C1, C3, C1)),
          identical(ccp2tools:::.lin_key(circ_ids, 0L),
                    lin_bks_key(circ_ids, 0L)))

message("test_bks_linear_counts.R: all checks passed")
