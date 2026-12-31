#!/bin/bash
#SBATCH -p glacier
#SBATCH --job-name=fst_scan
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --time=4:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=8

# The DORA between-group gene scan, with the null drawn from annotated
# variants only. Europe against East Asia in every temporal window both
# populations fill, each gene read against runs of genic variants of its own
# variant count.
#
# From this directory: `sbatch run_scan.sh`.
# The gene set is the one the pipeline itself uses, GENCODE v19 protein coding
# on the autosomes, so the scan and the focal panels of the gene figure speak
# of the same genes.

set -eo pipefail

if [[ -n ${SLURM_JOB_ID:-} && $(basename "${BASH_SOURCE[0]}") == slurm_script ]]; then
	PIPELINE_DIR=$SLURM_SUBMIT_DIR
else
	PIPELINE_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
fi

CONDA_MODULES=(spack-huji spack/all miniconda3)
CONDA_ENV=adna
GENOTYPE_PREFIX=$(cd "$PIPELINE_DIR/../.." && pwd)/poseidon_aadr/Poseidon_AADR_v62
SCAN_DIR=$(cd "$PIPELINE_DIR/.." && pwd)/dora_beta_main/dora_beta-main
COHORT=$PIPELINE_DIR/data/regions_nweur_eas.cohort.json
ANNOTATION=$PIPELINE_DIR/data/gencode19_protein_coding.bed
RESULTS_DIR=$PIPELINE_DIR/results

# Settings chosen with Ohad; nothing here is a default left unexamined.
CI=0.99
MIN_VARIANTS=5
NULL_DRAWS=10000
NULL_MATCH=block

source /etc/profile.d/huji-lmod.sh
module load "${CONDA_MODULES[@]}"
eval "$(conda shell.bash hook)"
conda activate "$CONDA_ENV"
cd "$SCAN_DIR"

echo "host $(hostname), started $(date)"
python3 scan/cli.py between-fst-genic-null \
	--plink "$GENOTYPE_PREFIX" \
	--cohort "$COHORT" \
	--annotation "$ANNOTATION" \
	--groups "Europe" "East Asia" \
	--autosomes-only \
	--min-variants "$MIN_VARIANTS" \
	--ci "$CI" \
	--null-draws "$NULL_DRAWS" \
	--null-match "$NULL_MATCH" \
	--threads 8 \
	--out "$RESULTS_DIR/scan_genic_null.tsv" \
	--detail "$RESULTS_DIR/scan_genic_null_detail.tsv"
echo "finished $(date)"
