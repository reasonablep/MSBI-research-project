#!/bin/bash
#SBATCH --job-name=ncrassa-nextflow
#SBATCH --partition=nodes
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=nextflow-%j.log

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?This script must be submitted from the project directory}"

export NF_PARTITION="nodes"

module load miniconda3
source /opt/Miniconda3/Miniconda3-py313_25.11.1-1/etc/profile.d/conda.sh
conda activate nspora

mkdir -p reports/execution

nextflow run main.nf \
	-profile slurm \
	--reads 'reads/fastq/*_{1,2}.fastq.gz' \
	--reference 'references/OR74A_NC12/GCF 000182925.2 NC12 Genomic.fna' \
	--outdir results \
    --interval_bed trp3.bed \
    --decompose_mnps true \
	-work-dir "$PWD/work" \
	-with-report "reports/execution/report-${SLURM_JOB_ID}.html" \
    -with-trace "reports/execution/trace-${SLURM_JOB_ID}.txt" \
    -resume
