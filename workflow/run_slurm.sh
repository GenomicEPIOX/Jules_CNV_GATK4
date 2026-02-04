#!/bin/bash
# ------------------------------------------------------------------------------
# Script to run the Snakemake workflow on a Slurm cluster
# ------------------------------------------------------------------------------
# Usage: sbatch workflow/run_slurm.sh

#SBATCH --job-name=gatk_cnv_workflow
#SBATCH --output=logs/master_%j.log
#SBATCH --time=48:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1

# Load Snakemake module or activate environment
# module load snakemake
# source activate snakemake

# Ensure log directory exists
mkdir -p logs/slurm

# Run Snakemake
# --jobs 100: Limit to 100 concurrent jobs as requested
# --use-singularity: Enable Singularity
# --executor slurm: Use Slurm executor (requires snakemake-executor-plugin-slurm)
# Alternatively use --cluster "sbatch ..." for legacy versions

snakemake \
    --snakefile workflow/Snakefile \
    --use-singularity \
    --singularity-args "--bind /data:/data" \
    --jobs 100 \
    --executor slurm \
    --default-resources slurm_partition=standard slurm_account=default \
    --latency-wait 60 \
    --keep-going \
    --rerun-incomplete \
    --printshellcmds
