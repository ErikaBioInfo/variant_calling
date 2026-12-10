#!/bin/bash
#SBATCH --job-name=variant_calling
#SBATCH --output=variant_calling_%j.log
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=48:00:00

# This job only runs the Nextflow head process. Each pipeline step is
# submitted as its own SLURM job by the `slurm` profile.
#
# Usage: sbatch run_nf.slurm samplesheet.csv reference.fasta [outdir]

set -euo pipefail

SAMPLESHEET=${1:?Usage: sbatch run_nf.slurm samplesheet.csv reference.fasta [outdir]}
REFERENCE=${2:?Usage: sbatch run_nf.slurm samplesheet.csv reference.fasta [outdir]}
OUTDIR=${3:-results}

# Edit for your cluster
# module load nextflow singularity
export NXF_SINGULARITY_CACHEDIR=${NXF_SINGULARITY_CACHEDIR:-$HOME/.singularity}
export SLURM_PARTITION=${SLURM_PARTITION:-}

nextflow run main.nf \
    -profile slurm,singularity \
    --input "$SAMPLESHEET" \
    --fasta "$REFERENCE" \
    --outdir "$OUTDIR" \
    -resume
