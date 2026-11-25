#!/usr/bin/env Rscript
## ============================================================================
## bks_linear_read_count.R: command-line wrapper of
## ccp2tools::count_bks_linear_reads() (see R/bks_linear_counts.R).
##
## For each circRNA, counts the fragments LINEARLY SPLICED at its backsplice
## ends: an intron ending just before the circRNA start, or starting just
## after its end. Output: bks_lin_spld_read_count.csv (circ_id + samples,
## fragments at either end) and bks_lin_spld_read_count_by_end.csv.
## ============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ccp2tools)
})

## ---- command line -------------------------------------------------------------

main <- function() {
  suppressPackageStartupMessages(library(optparse))
  option_list <- list(
    make_option(c("-c", "--circrna_ids_file"), type = "character",
                help = paste("reliable_circRNAs.csv (any table with a circ_id",
                             "column) or a one-column list of circ_ids",
                             "(chr:start-end[:strand], BED coordinates)")),
    make_option(c("-b", "--bam_files_list_file"), type = "character",
                help = "Text file with one BAM path per line (sorted + indexed)"),
    make_option(c("-s", "--strand_specific"), type = "integer", default = 0L,
                help = "0 unstranded, 1 forward, 2 reverse [default %default]"),
    make_option(c("-u", "--count_unspliced"), action = "store_true",
                default = FALSE,
                help = "Also count unspliced colinear fragments [default %default]"),
    make_option(c("-t", "--cpus"), type = "integer", default = 1L,
                help = "BAMs processed in parallel [default %default]"),
    make_option(c("-o", "--out_dir"), type = "character", default = "./",
                help = "Output directory [default %default]")
  )
  args <- parse_args(OptionParser(
    usage = "%prog -c reliable_circRNAs.csv -b bam_files.txt -t 4 -o out",
    option_list = option_list))
  if (is.null(args$circrna_ids_file) || is.null(args$bam_files_list_file))
    stop("-c and -b are required", call. = FALSE)

  ## a table with a circ_id column, or a plain one-column list
  first <- fread(args$circrna_ids_file, nrows = 1L, header = FALSE)
  circ_ids <- if (ncol(first) > 1L) {
    fread(args$circrna_ids_file, select = "circ_id")$circ_id
  } else {
    x <- fread(args$circrna_ids_file, header = FALSE)$V1
    x[x != "circ_id"]
  }
  bam_files <- readLines(args$bam_files_list_file)
  bam_files <- bam_files[nzchar(trimws(bam_files))]

  res <- ccp2tools::count_bks_linear_reads(circ_ids, bam_files,
                                strand_specific = args$strand_specific,
                                count_unspliced = args$count_unspliced,
                                cpus = args$cpus)

  dir.create(args$out_dir, recursive = TRUE, showWarnings = FALSE)
  ## wide matrix with header (circ_id + samples): fragments at either end
  fwrite(res$counts, file.path(args$out_dir, "bks_lin_spld_read_count.csv"))
  ## per-end detail, to choose sum / mean / max downstream
  fwrite(res$by_end,
         file.path(args$out_dir, "bks_lin_spld_read_count_by_end.csv"))
  invisible(res)
}

## run main() only via Rscript, not when source()d
if (sys.nframe() == 0L) main()
