#!/bin/bash
#SBATCH --account=genome-center-grp
#SBATCH --partition=high
#SBATCH --job-name=vcf-analyses-controller
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/slurm/controller-%j.out
#SBATCH --error=logs/slurm/controller-%j.err
#
# Snakemake controller for vcf-analyses-snakemake. Copy into a project directory
# (next to config.yaml and profile/) and submit from there: sbatch run_hive.sbatch [targets/snakemake args...]
#   sbatch run_hive.sbatch qc        # QC module only
#   sbatch run_hive.sbatch -n qc     # dry run (or run snakemake -n directly)
# The Snakefile comes from the repo (see profile/config.yaml); the config is
# always config.yaml in this directory. Each rule runs as its own Slurm job.

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
mkdir -p logs/slurm

SNAKEMAKE_ENV=/quobyte/jrigrp/mrodrigues/opt/micromamba/envs/snakemake

# conda for the per-rule envs (module scripts are not nounset-safe)
set +u
source /etc/profile.d/modules.sh
module load conda
set -u

# snakemake (+ slurm executor plugin, polars) is called by absolute path and its
# env is kept OFF PATH: otherwise its python shadows the per-rule conda envs.
SNAKEMAKE="$SNAKEMAKE_ENV/bin/snakemake"

# keep the conda package cache out of the 20 GB home
export CONDA_PKGS_DIRS=/quobyte/jrigrp/mrodrigues/opt/conda-pkgs

echo "snakemake: $SNAKEMAKE ($("$SNAKEMAKE" --version))"
echo "conda:     $(command -v conda)"

# "$@" must come first: --configfile takes one or more files and would swallow
# any target placed after it.
exec "$SNAKEMAKE" \
    "$@" \
    --profile profile \
    --configfile config.yaml
