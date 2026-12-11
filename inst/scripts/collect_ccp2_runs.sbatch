#!/bin/bash
## Example: run the whole collection as a SLURM job.
## The collecting job itself needs little CPU: with --scheduler slurm it
## submits the backsplice linear counting as separate SLURM jobs (--cpus of
## them) and waits for them. With --scheduler multicore, instead, ask here
## for as many CPUs as --cpus (#SBATCH --cpus-per-task) and the counting runs
## inside this job.
##
##   sbatch collect_ccp2_runs.sbatch
#SBATCH --job-name=ccp2_collect
#SBATCH --output=ccp2_collect_%j.log
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=3-00:00:00

Rscript -e 'ccp2tools::collect_ccp2_runs_cli()' \
    --projects projects.txt \
    --out_dir combined \
    --cpus 50 \
    --scheduler slurm \
    --mem 4096 --walltime 1440
