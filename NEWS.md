# ccp2tools (development version)

* New exported `lin_bks_key()`: the key that matches circRNA IDs to stored
  linear backsplice-end counts (coordinates, plus the strand for stranded
  libraries). It was the internal `.lin_key()`, which is kept as an alias.

# ccp2tools 0.3.2

* Removed `remove_batch_effect_betabin()`, `remove_batch_effect_binomial()`,
  `remove_batch_effect_quasibin()` and `fit_quasibinomial()`: they are kept
  for further development in the `feature/remove_batch_effect` branch. The
  packages car and boot, and the many packages car depends on, are no longer
  needed.
* Removed `DCLP_test()` and `test_betabin()`: they are kept for further
  development in the `feature/DCLP_test` branch. The package aod is no longer
  needed.

# ccp2tools 0.3.1

* `merge_ccp_counts()` and `combine_ccp2_runs()`: the strand of the circRNAs
  found on both strands is now chosen once, from the reads and methods of all
  the samples. It was chosen in each sample, so that a circRNA could have
  different strands in different samples, that is, two rows in the count
  matrix. It was also left unresolved when only one circRNA was ambiguous.
  Test: `tests/test_strand_ambiguity.R`.
* `to_summarized_experiment()` no longer stops on circRNAs with an unresolved
  strand (`.`).
* `combine_ccp2_runs()` keeps the samples without reliable circRNAs: they were
  silently missing from `circ_read_count_mt` and `lin_read_count_mt`. They now
  have 0 backsplice reads, and their own linear counts. When no sample has
  reliable circRNAs it returns empty matrices instead of an error. With
  `groups`, the read statistics of a sample are no longer `NA` when one of its
  splits has no circRNAs. Test: `tests/test_empty_samples.R`.
* Documented every function argument and dropped a broken link to
  `rtracklayer::import()`: `R CMD check` no longer gives WARNINGs.

# ccp2tools 0.3.0

## Changes in behaviour

* Linear backsplice counts (`compute_lin_bks_counts()`, and
  `combine_ccp2_runs()` with `recycle_existing_lincount = FALSE`) are now
  computed from junction coordinates with GenomicAlignments instead of
  featureCounts (`splitOnly`): a fragment is counted when it has an intron
  ending on the base before the circRNA start, or starting on the base after
  its end. Soft-clipped backsplice reads and reads inside the circRNA are no
  longer counted, and circRNAs that share a backsplice site all get its
  counts. Counts therefore differ from those of ccp2tools 0.2.x: recount
  rather than mix them. Stored counts record their method (`junction_v1`) and
  settings, and are recycled only when both match.
* Unspliced fragments crossing a backsplice end (pre-mRNA, intron retention,
  read-through) are counted by default (`count_unspliced = TRUE`,
  `combine_ccp2_runs(lin_count_unspliced = TRUE)`), as CirComPara2 does by
  default, so that the counts it stores are recycled. Use `FALSE` (or
  `--spliced_only` in the command-line scripts) for linearly spliced
  fragments only; ccp2tools 0.2.x counted only those.
* Rsubread is no longer a dependency.

## New features

* The linear backsplice read counting (`combine_ccp2_runs()`,
  `add_lin_bks_counts()`, `compute_lin_bks_counts()`,
  `count_bks_linear_reads()`, `write_lin_bks_counts()`) can run as SLURM
  jobs. New arguments `scheduler` (`"auto"`, `"multicore"`, `"slurm"`,
  `"serial"`), `slurm_resources` and `BPPARAM`. With the default `"auto"` and
  `cpus > 1`, tasks (one per BAM file x chromosome) are submitted as `cpus`
  SLURM jobs when `sbatch` and the batchtools package are available and more
  than 100 samples (BAM files) are to be counted, and run on the CPUs of the
  current job when R already runs inside a SLURM job; they run as forked
  processes otherwise (for 100 samples or fewer, `scheduler = "slurm"` still
  submits SLURM jobs). `cpus = 1` stays serial. When a SLURM job fails, the
  error shows the end of its log.
* `ccp2_bpparam()` builds the parallel back end (e.g. SLURM partition,
  memory, time limit, extra `sbatch` options, environment setup); with
  `"auto"`, its `n_samples` argument decides whether SLURM is used.
* `collect_ccp2_runs()` combines CirComPara2 runs and saves the combined
  object, `SummarizedExperiment`s and tables to files;
  `collect_ccp2_runs_cli()` runs it from a terminal or a batch script, with no
  interactive session:
  `Rscript -e 'ccp2tools::collect_ccp2_runs_cli()' -i projects.txt -o out -t 50`.
  Also installed as `scripts/collect_ccp2_runs.R`, with an example SLURM batch
  script `scripts/collect_ccp2_runs.sbatch`.
* batchtools (SLURM) and optparse (command line) are suggested packages.
* `R/Rscripts/bks_linear_read_count.R`: the BAM list may give the sample name
  after a TAB on each line (default: file name without `_hisat2.bam`/`.bam`);
  new `--scheduler` option (use `multicore` inside a pipeline, so that no
  SLURM job is submitted).

## Tests

* `tests/test_bks_linear_counts.R`: linear fragment counts on a BAM built by
  construction (spliced reads on each backsplice end, unspliced, soft-clipped,
  off-by-one, antisense, secondary, pairs with one or both mates on a
  junction, a contig name with `-`, `*` and `:`), for unstranded, forward and
  reverse libraries, with and without unspliced fragments.
* `tests/test_bpparam.R`: which back end `scheduler = "auto"` picks (SLURM
  only for more than 100 samples, never inside a SLURM job), with fake
  `sbatch`/`squeue` commands.

## Bug fixes

* Loading the package no longer prints 15 "replacing previous import"
  warnings: car, boot and aod are no longer imported as a whole (they were
  always called as `car::`, `boot::`, `aod::`), only `as.formula()`,
  `median()` and `setNames()` are imported from stats, and GenomicRanges is
  imported without `shift()` (data.table's is used, as before). One warning
  from SummarizedExperiment itself remains.

# ccp2tools 0.2.1

## Bug fixes
* `merge_lin_counts()` (used by `combine_ccp2_runs()`) no longer renames sample IDs
  (e.g. "992-001" -> "X992.001") when merging sample chunks with `groups`. The gene and
  transcript matrices now match `read_stats$Sample`, so `to_summarized_experiment()`
  works for `assay = "gene"` and `"trx"`.

# ccp2tools 0.2.0

## New features

* `to_summarized_experiment()` converts `combine_ccp2_runs()` results into a
  `RangedSummarizedExperiment` at circRNA, gene (`assay = "gene"`) or
  transcript (`assay = "trx"`) level.
  - circRNA level: assays `counts` (backspliced reads) and `linCounts`
    (linearly spliced reads on the backsplice ends); host genes in
    `rowData()` as `host_gene_id` and `host_gene_name`.
  - gene/transcript level: assays `counts`, `abundance` and `length` from
    tximport; `metadata()$countsFromAbundance` records how counts were derived.
* `attach_coldata()` adds extra sample annotation to `colData()`.
* New converters to differential-expression frameworks:
  - `se_to_dds()` for DESeq2 (same logic as `DESeqDataSetFromTximport()`);
  - `se_to_dgelist()` for edgeR (length offsets as in the tximport vignette);
  - `se_to_voom_input()` for limma-voom.
  `se_to_dgelist()` and `se_to_voom_input()` carry `rowData()` (e.g. circRNA
  host genes) into `$genes`, so it appears in `topTags()` / `topTable()`.
  DESeq2 and edgeR are suggested, not required.

## Bug fixes

* `to_summarized_experiment()` works with a single sample; circRNA and
  linear count matrices now have consistent row names.
* Missing linear counts are read as zero; circRNAs or samples absent from the
  linear-count table are reported with a warning.
* Fixed an error with unstranded data.
* Fixed an error when different runs used an uneven number of circRNA
  detection methods.
