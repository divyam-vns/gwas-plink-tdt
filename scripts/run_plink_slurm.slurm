#!/bin/bash
#
# SLURM Job Array Submission Script
# Family-Based GWAS Pipeline — Chromosomes 21 & 22
#
# Author: Divya Mishra, Ph.D.
# GitHub: github.com/divyam-vns
#
# Usage:
#   sbatch run_plink_slurm.slurm
#
# Submits one SLURM job per chromosome (array index maps to chrom.txt)

#SBATCH --job-name=gwas_plink
#SBATCH --array=1-2                              # one job per chromosome in chrom.txt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=20000                              # 20 GB RAM
#SBATCH --time=01:00:00                          # 1 hour wall time
#SBATCH --output=stdout/gwas_plink_%A_%a.out
#SBATCH --error=stderr/gwas_plink_%A_%a.err
#SBATCH --mail-type=END,FAIL
# #SBATCH --mail-user=your.email@institution.edu  # Uncomment and update

set -euo pipefail

START=$(date +%s)
echo "Job started: $(date)"
echo "Host: $(hostname)"
echo "SLURM Array Task ID: ${SLURM_ARRAY_TASK_ID}"

# Load required modules (adjust for your HPC environment)
module load plink/1.90p

# Read chromosome number from chrom.txt (one chrom per line)
SAMPLE=$(sed "${SLURM_ARRAY_TASK_ID}q;d" chrom.txt)
echo "Processing chromosome: ${SAMPLE}"

# Run the main pipeline script
bash scripts/plink_gwas_pipeline.sh "${SAMPLE}"

END=$(date +%s)
ELAPSED=$(( END - START ))
echo ""
echo "Job completed: $(date)"
echo "Elapsed time: ${ELAPSED} seconds"
