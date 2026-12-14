#!/usr/bin/env Rscript
## ============================================================================
## bks_linear_read_count.R: count, for each circRNA, the fragments LINEARLY
## SPLICED at its backsplice ends (an intron ending just before the circRNA
## start, or starting just after its end), and write them in the stored
## format that ccp2tools::combine_ccp2_runs() recycles when projects are
## combined (see ccp2tools::write_lin_bks_counts()).
##
## Meant to run once per CirComPara2 project, on all circRNAs detected in it:
##   bks_linear_read_count.R -c unique_circ_ids.gtf.gz -b bam_files.txt \
##       -s 0 -t 4 -o bks_lin_frag_counts.csv
## ============================================================================

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(ccp2tools)
})

option_list <- list(
  make_option(c("-c", "--circrna_file"), type = "character",
              help = paste("circRNAs: CirComPara2 unique_circ_ids.gtf(.gz)",
                           "(GTF coordinates, converted to BED IDs),",
                           "bks.counts.union.csv (chr, start, end [, strand]",
                           "columns, BED coordinates), a table with a circ_id",
                           "column, or a one-column list of",
                           "chr:start-end[:strand] IDs (BED coordinates)")),
  make_option(c("-b", "--bam_files_list_file"), type = "character",
              help = paste("Text file with one BAM path per line (sorted and",
                           "indexed), optionally followed by a TAB and the",
                           "sample name. Default sample names: file names",
                           "without '_hisat2.bam' / '.bam'")),
  make_option(c("-s", "--strand_specific"), type = "integer", default = 0L,
              help = "0 unstranded, 1 forward, 2 reverse [default %default]"),
  make_option(c("-u", "--count_unspliced"), action = "store_true",
              default = TRUE,
              help = paste("Also count unspliced colinear fragments (the",
                           "default; kept for compatibility)")),
  make_option("--spliced_only", action = "store_false",
              dest = "count_unspliced",
              help = "Count only linearly spliced fragments"),
  make_option(c("-n", "--no_strand_in_ids"), action = "store_true",
              default = FALSE,
              help = "Do not add the strand column to the circRNA IDs"),
  make_option(c("-t", "--cpus"), type = "integer", default = 1L,
              help = "Parallel workers [default %default]"),
  make_option(c("-S", "--scheduler"), type = "character", default = "auto",
              help = paste("Where the tasks run: auto, multicore, slurm or",
                           "serial (see ccp2tools::ccp2_bpparam()). Use",
                           "multicore inside a pipeline to never submit",
                           "SLURM jobs [default %default]")),
  make_option(c("-o", "--out_file"), type = "character",
              default = "bks_lin_frag_counts.csv",
              help = "Output file (.gz to compress) [default %default]")
)
args <- parse_args(OptionParser(option_list = option_list))
if (is.null(args$circrna_file) || is.null(args$bam_files_list_file))
  stop("-c and -b are required", call. = FALSE)

## ---- circRNA IDs ------------------------------------------------------------
if (grepl("\\.gtf(\\.gz)?$", args$circrna_file)) {
  ## CirComPara2 unique_circ_ids.gtf.gz: GTF start is 1-based, IDs are BED
  gtf <- fread(args$circrna_file, header = FALSE, sep = "\t",
               select = c(1L, 4L, 5L, 7L),
               col.names = c("chr", "start", "end", "strand"))
  circ_ids <- paste0(gtf$chr, ":", gtf$start - 1L, "-", gtf$end)
  if (!args$no_strand_in_ids)
    circ_ids <- paste0(circ_ids, ":", gtf$strand)
} else if (ncol(fread(args$circrna_file, nrows = 1L, header = FALSE)) == 1L) {
  ## plain list of IDs
  circ_ids <- fread(args$circrna_file, header = FALSE)$V1
  circ_ids <- circ_ids[circ_ids != "circ_id"]
} else {
  tab <- fread(args$circrna_file)
  circ_ids <- if ("circ_id" %in% names(tab)) {
    tab$circ_id
  } else if (all(c("chr", "start", "end") %in% names(tab))) {
    id <- paste0(tab$chr, ":", tab$start, "-", tab$end)
    if ("strand" %in% names(tab) && !args$no_strand_in_ids)
      id <- paste0(id, ":", tab$strand)
    id
  } else {
    stop("no circ_id or chr/start/end columns in ", args$circrna_file,
         call. = FALSE)
  }
}
circ_ids <- unique(circ_ids)

## ---- BAM files -----------------------------------------------------------------
bam_lines <- readLines(args$bam_files_list_file)
bam_lines <- strsplit(bam_lines[nzchar(trimws(bam_lines))], "\t")
bam_files <- vapply(bam_lines, `[`, "", 1L)
smp <- vapply(bam_lines, function(x) if (length(x) > 1L) x[2] else NA_character_, "")
names(bam_files) <- ifelse(is.na(smp),
                           sub("([._]hisat2)?\\.bam$", "", basename(bam_files)),
                           smp)

write_lin_bks_counts(circ_ids, bam_files, out_file = args$out_file,
                     strand_specific = args$strand_specific,
                     count_unspliced = args$count_unspliced,
                     cpus = args$cpus, scheduler = args$scheduler,
                     progress = interactive())
message("Written ", args$out_file)
