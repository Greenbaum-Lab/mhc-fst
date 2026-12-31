#!/bin/bash
#SBATCH --job-name=genic_null
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G

# Between-group FST with the null drawn from annotated variants only.
# Every path below can be overridden on the command line, for example:
#   sbatch --export=ALL,COHORT=$PWD/nweur_eas.cohort.json,ANNOTATION=$PWD/genes.bed run_genic_null.sbatch

set -euo pipefail

DORA=${DORA:-$HOME/dora_beta}
DATA=${DATA:-$HOME/cluster/adna_db/poseidon_aadr}
PLINK=${PLINK:-$DATA/Poseidon_AADR_v62}
COHORT=${COHORT:?set COHORT to the cohort JSON exported from DORA}
ANNOTATION=${ANNOTATION:?set ANNOTATION to the BED file of elements to scan}
GROUP_A=${GROUP_A:-Europe}
GROUP_B=${GROUP_B:-East Asia}
CI=${CI:-0.99}
MIN_SAMPLES=${MIN_SAMPLES:-10}
NULL_DRAWS=${NULL_DRAWS:-1000}
OUT_DIR=${OUT_DIR:-$PWD/genic_null_results}
TAG=${TAG:-nweur_eas_genic_99}

# module load python/3.11
# source "$HOME/venvs/dora/bin/activate"

mkdir -p "$OUT_DIR"
echo "host $(hostname), started $(date)"
python3 -c 'import numpy, pandas; print("numpy", numpy.__version__, "pandas", pandas.__version__)'

python3 "$DORA/scan/cli.py" between-fst-genic-null \
	--plink "$PLINK" \
	--cohort "$COHORT" \
	--annotation "$ANNOTATION" \
	--groups "$GROUP_A" "$GROUP_B" \
	--ci "$CI" \
	--min-samples "$MIN_SAMPLES" \
	--null-draws "$NULL_DRAWS" \
	--null-match block \
	--out "$OUT_DIR/$TAG.tsv" \
	--detail "$OUT_DIR/${TAG}_windows.tsv"

echo "finished $(date)"
