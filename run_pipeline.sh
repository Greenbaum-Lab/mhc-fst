#!/bin/bash
#SBATCH -p glacier
#SBATCH --job-name=mhc_fst_pipeline
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --time=2:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=8

# FST of focal loci and MHC classes across time bins, from ancient genotypes.
#   compute  read the genotypes once and save each variant's components per bin (results/components.npz)
#   summary  results.csv and genes.csv from the saved components; prints the rows with window p < 0.05
#   plots    fst_focal.svg and fst_mhc.svg from results.csv
# From this directory: `sbatch run_pipeline.sh` runs all three; `bash run_pipeline.sh summary` runs one.
# Paths are set below, every other setting in config.json.

set -eo pipefail

STAGE=${1:-all}

if [[ -n ${SLURM_JOB_ID:-} && $(basename "${BASH_SOURCE[0]}") == slurm_script ]]; then
	PIPELINE_DIR=$SLURM_SUBMIT_DIR
else
	PIPELINE_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
fi

CONDA_MODULES=(spack-huji spack/all miniconda3)
CONDA_ENV=adna
GENOTYPE_PREFIX=$(cd "$PIPELINE_DIR/../.." && pwd)/poseidon_aadr/Poseidon_AADR_v62
COHORT=$PIPELINE_DIR/data/regions_nweur_eas.cohort.json
ANNOTATION=$PIPELINE_DIR/data/gencode.v19.annotation.gtf.gz
CONFIG=$PIPELINE_DIR/config.json
RESULTS_DIR=$PIPELINE_DIR/results

source /etc/profile.d/huji-lmod.sh
module load "${CONDA_MODULES[@]}"
eval "$(conda shell.bash hook)"
conda activate "$CONDA_ENV"
cd "$PIPELINE_DIR"

run_compute() {
	python -m pipeline.run_compute --config "$CONFIG" --bed-prefix "$GENOTYPE_PREFIX" \
		--cohort "$COHORT" --output-dir "$RESULTS_DIR"
}

run_summary() {
	python -m pipeline.run_summary --config "$CONFIG" --annotation "$ANNOTATION" --results-dir "$RESULTS_DIR"
}

run_plots() {
	PYTHONPATH=. python figures/plot_focal.py --config "$CONFIG" --results-dir "$RESULTS_DIR"
	PYTHONPATH=. python figures/plot_mhc.py --config "$CONFIG" --results-dir "$RESULTS_DIR"
}

echo "host $(hostname), started $(date), stage $STAGE"
case $STAGE in
	all) run_compute; run_summary; run_plots ;;
	compute) run_compute ;;
	summary) run_summary ;;
	plots) run_plots ;;
	*) echo "unknown stage '$STAGE' (use all, compute, summary or plots)" >&2; exit 1 ;;
esac
echo "finished $(date)"
