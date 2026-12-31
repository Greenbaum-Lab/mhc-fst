# mhc-fst

FST between ancient populations over time, at the MHC, at focal genes, and
genome wide. Europe against East Asia, AADR v62, seven 1,000 year windows
spanning 1,000-8,000 years before present, 1,736 individuals.

## Layout

```
pipeline/    reads the genotypes once into per variant Weir & Cockerham
             components, then builds every results table from them
dora_scan/   the gene scan, vendored from DORA
figures/     the figures, each reading only the results tables
data/        cohort, annotation
results/     tables the pipeline writes; the large ones are not tracked
config.json  every analysis parameter
```

## The two analyses

**Pipeline** (`run_pipeline.sh`). One pass over the genotypes writes
`results/components.npz`, holding a, b and c per variant per window. Every
later table comes from that file alone, so a change to the summary never
needs the genotypes again.

- `compute` writes the components
- `summary` writes `results.csv`, `bands.csv` and `genes.csv`
- `plots` writes the focal gene and MHC class figures

**Gene scan** (`run_scan.sh`). DORA's `between-fst-genic-null`, which
compares every gene against runs of genic variants matched to its own
variant count. Writes `results/scan_genic_null.tsv` and a per window detail
file carrying each gene's null percentile and interval.

The scan code lives in `dora_scan/`, vendored from `carrowkeel/dora_beta`
so this repository runs on its own. See `dora_scan/PROVENANCE.md`.

## Running

Both scripts are sbatch jobs for the HUJI cluster and both need the `adna`
conda environment, which carries `bed_reader`.

```
sbatch run_pipeline.sh        # all three stages
bash run_pipeline.sh summary  # one stage
sbatch run_scan.sh
```

Figures run anywhere with pandas and matplotlib, from the repository root:

```
PYTHONPATH=. python3 figures/plot_scan.py \
	--scan results/scan_genic_null.tsv \
	--detail results/scan_genic_null_detail.tsv \
	--min-variants 5 --min-windows 2 --results-dir results

PYTHONPATH=. python3 figures/plot_gene_trajectories.py \
	--detail results/scan_genic_null_detail.tsv --min-variants 5 \
	--results-dir results --high OCA2 EDAR --low CD74 CFB
```

## Inputs held outside the repository

- `../../poseidon_aadr/Poseidon_AADR_v62.{bed,bim,fam}`, the AADR genotypes
- `data/gencode.v19.annotation.gtf.gz`, the annotation the pipeline reads;
  `data/gencode19_protein_coding.bed` is the autosomal protein coding subset
  derived from it, and is tracked because the scan reads it directly

## Settings that shape the results

In `config.json`: the two polygon groups, the 1,000 year window width, the
minimum of 10 individuals per population per window, and the 1,000 genes a
focal locus is read against.

In `run_scan.sh`: a 99% null interval, a floor of 5 variants, 10,000 null
draws and `block` matching, which draws contiguous runs so the null carries
the linkage structure of a real gene.

The floor deserves a note. DORA applies `--min-variants` to the variants
falling inside a gene's coordinates, before checking which are usable in a
given window, so genes carrying fewer usable variants than the floor are
still tested. The figures apply the floor again to the usable count, which
is the number the FST was actually computed from.
