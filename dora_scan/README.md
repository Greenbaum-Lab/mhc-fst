# DORA genomic scans

A command-line companion to DORA that runs per-element genomic scans over a
PLINK dataset, using a cohort exported from the DORA interface to define the
populations. Requires Python 3 with numpy, pandas and bed-reader
(`pip install bed-reader`), which reads the PLINK genotypes.

## Inputs

- `--plink` — a PLINK prefix; `.bed` (variant-major), `.bim` and `.fam` must
  exist. Cohort individuals are matched against the fam IID column.
- `--cohort` — a cohort exported from DORA (cohorts table → Export): the
  workspace cohort object with its subsets (polygon/year or cluster/date) and
  polygon labels. Groups are the polygon labels (or clusters).
- `--annotation` — a BED-like file: chromosome, start, end and an optional
  name column per line; a header line and `chr` prefixes are tolerated.
- `--window-size` — an alternative to `--annotation`: instead of reading
  elements from a file, tile every chromosome with non-overlapping windows of
  this many kb (`--window-size 100` for 100kb windows). Exactly one of the two
  is required.

Windows are anchored at position 0, so a window covers the same interval
whatever dataset it was built from, and they are half-open — `[start, end)` —
so a variant on a boundary belongs to exactly one window. Windows holding no
variants are not generated. They appear in the output through the same `gene`
column as annotation elements, named after their coordinates
(`1:100000-200000`), so every scan and the plotting script work unchanged.

`--labelled-regions` goes with `--window-size` and adds named regions to the
windows: a BED-like file in the format of `--annotation`, with names free of
spaces. Each region is scanned as one more element against a null matched to
its own variant count, and unlike a window it includes both of its end
coordinates. Regions may overlap the windows and each other. The between-fst
outputs tell the elements apart through a `kind` column: `window`, `region`,
or `annotation` for elements read from `--annotation`. `mhc_classes.bed` holds
the three MHC classes in hg19 coordinates.

`--threads` sets how many threads bed_reader reads the genotypes with
(default 1). The rest of a scan runs on one core, so match it to the cores
the job was given.

`--min-variants` skips elements carrying fewer than that many variants in the
dataset (default 0, no filter). It applies to both element sources, and is the
place for the "don't trust a one-variant element" rule.

`--autosomes-only` keeps only chromosomes 1-22, dropping the sex chromosomes
and MT whether the dataset names them `X`/`Y`/`MT` or `23`/`24`/`26`. It
narrows the elements tested and the null pool at the same time, so no excluded
variant reaches either side of the test.

FST is DORA's estimator: the mean over variants of the per-variant
Weir & Cockerham theta, with the same validity mask as the platform. The
genome-wide null is the distribution of that estimator over random variant
draws (`--null-draws`, default 1000), and elements are flagged when their
estimate falls outside the null CI (`--ci`, default 0.95).

`--null-match` controls how the null is built. `block` (default) draws
contiguous runs of variants matched to each element's own variant count, so
the null carries both the size and the linkage structure of a real element;
it calibrates to the nominal rate (~4% of neutral elements outside at
`--ci 0.95`). `size` draws scattered subsets matched to the count (also
calibrated, but blind to linkage). `fixed` draws scattered subsets of
`--null-size` variants (default 100) regardless of the element's count;
because the estimator's spread grows as the variant count shrinks, elements
with fewer variants are then compared against a null that is too narrow —
on neutral synthetic data, 5-30-variant elements fall outside the fixed-100
null ~36% of the time. Keep `fixed` only for comparing elements against a
common genome-wide reference distribution, not for per-element testing.

## Scans

```
python3 scan/cli.py temporal-fst --plink data/aadr --cohort europe.cohort.json \
	--annotation genes.bed --out temporal_fst.tsv
```

For every cohort group, compares the most modern population against the
oldest (populations below `--min-samples` matched individuals are skipped)
and reports per-element FST alongside the genome-wide estimate and null CI.

```
python3 scan/cli.py between-fst --plink data/aadr --cohort regions.cohort.json \
	--annotation genes.bed --groups "Europe" "East Asia" --out between_fst.tsv --detail windows.tsv
```

For two cohort groups, computes the pairwise FST in every temporal window
where both have at least `--min-samples` matched individuals, and reports per
element the number of windows in which its estimate falls outside the
genome-wide null. `--detail` writes the per-window estimates, including the
element's rank in its matched null (`null_percentile`), that null's `null_mean`
and `null_sd`, and the resulting `z`. Because the null is matched to the
element's variant count, `z` is comparable across elements of different sizes;
under `--null-match fixed` every size shares one null, so it is not.

The main output also carries `sum_fst_difference`, the element's FST minus the
genome-wide FST added over the temporal windows it was tested in,
`mean_fst_difference`, that sum divided by `windows_tested`, and
`max_fst_difference`, the difference in the temporal window where the
element lies furthest outside its null range, in either direction. Distance
is measured in FST units past the nearer bound of the null CI: the FST minus
the upper bound, or the lower bound minus the FST. The value is signed,
negative when that window sits below the genome-wide FST. An element inside
its null range in every temporal window takes the window where it came
closest to a bound, so `windows_outside` tells whether the value is a real
excursion. All three stay in FST
units and are not scaled by the null, so an element with few variants swings
further than one with many: on the AADR demo the genes with the largest sums
carry one or two variants until `--min-variants` removes them. Sums are only
comparable between elements tested in the same number of temporal windows.
`between-fst-genic-null` reports the same three columns, measured against the
genome-wide FST as well.

Windows and labelled regions in one run:

```
python3 scan/cli.py between-fst --plink data/aadr --cohort regions.cohort.json \
	--window-size 1000 --labelled-regions scan/mhc_classes.bed --autosomes-only \
	--groups "Europe" "East Asia" --out windows_1mb.tsv --detail windows_1mb_detail.tsv
```

Either scan runs on fixed windows by swapping the annotation for a window
size:

```
python3 scan/cli.py temporal-fst --plink data/aadr --cohort europe.cohort.json \
	--window-size 100 --out temporal_100kb.tsv
```

A windowed scan is cheaper than an annotation one: windows are far more
uniform in variant count, so the matched null has only a few dozen distinct
sizes to build rather than several hundred. `between-fst-genic-null` accepts
`--window-size` too, but windows tile the whole genome, so its null pool
becomes every variant and the scan reduces to `between-fst` — the pool size it
prints on startup says so. `--null-match block` also fits a
windowed scan exactly — the null draws contiguous runs of the window's own
variant count, so the test asks whether this window is unusual among
same-sized windows genome-wide, and `null_percentile` reads directly as a
genome-wide rank.

```
python3 scan/cli.py fst-pca --plink data/aadr --cohort regions.cohort.json \
	--annotation genes.bed --min-variants 10 --autosomes-only \
	--out fst_pca.tsv --loadings fst_pca_loadings.tsv
```

Places every element in the space of the pairwise FST values the cohort
affords. Each group and temporal window with at least `--min-samples` matched
individuals is one population, and two kinds of comparison are made: the
groups against each other within the same temporal window, and each group
against itself across every pair of temporal windows. Different groups at
different times are left out, so two groups over eight temporal windows give
8 + 28 + 28 = 64 comparisons. `--groups` restricts the cohort groups used.

Each element gets one FST per comparison, the estimator of the other scans,
and a principal component analysis then treats the elements as data points and
the comparisons as dimensions. Elements lacking an FST in any comparison are
dropped, and each comparison is centred and scaled across the elements first,
so one with a high genome-wide FST does not dominate. The output carries the
element, its coordinates, its variant count in the dataset and its scores on
the first four components, `pc1` to `pc4`; the FST values are not written. A
component's sign is arbitrary and is fixed so that the comparison weighing
most on it weighs positively.

The FST values are raw, not scaled by a null, so elements with few variants
vary most and reach the extremes of the components; `--min-variants` is the
guard. The null options of the other scans have no effect here.

`--loadings` writes one row per comparison: its two populations, their sample
sizes, its genome-wide FST and its weight on each component, which is what
gives a component its meaning. A last row, `explained_variance` with kind
`summary`, holds the share of variance each component explains. The scan also
prints how many independent comparisons the set amounts to, one over the sum
of the squared variance shares of all components: comparisons share
populations, so the figure is well below their count.

## Plots

`demo_results/plots.py` renders diagnostics from either scan's output —
Manhattan plots of FST and of the two-sided null evidence, calibration
against the nominal level, percentile uniformity, the FST-against-size funnel,
recurrence across temporal windows, and the divergence trajectory. It detects
the scan type and whether the elements are genes or windows from the columns.

```
python3 demo_results/plots.py --results between_fst.tsv --detail windows.tsv
```

`demo_results/plot_sum_manhattan.py` draws the summed FST difference of a
between-fst output along the genome and marks its outliers: the elements
ranking in the top or the bottom `--outlier-fraction` (default 0.01) of the
background, which is every element tested in all temporal windows, labelled
regions left out. The outliers are ranks, not tests, and carry no
significance. Labelled regions are drawn in red and placed against the
background through their percentile. With `--detail` a second panel plots the
sum against the variant count. The outliers and the labelled regions are
written to a TSV beside the figure.

```
python3 demo_results/plot_sum_manhattan.py --results windows_1mb.tsv \
	--detail windows_1mb_detail.tsv --out windows_1mb_sum.png
```

## Adding a scan

Drop a module into `scan/scans/` defining `NAME`, `DESCRIPTION`,
`add_arguments(parser)` and `run(args)`; it appears as a subcommand. Shared
machinery (PLINK reading, cohort and annotation parsing, window tiling, the
FST core and the null) lives in `scan.py`. A scan consumes the elements to
test as an `(annotation, variant indices)` pair and never needs to know
whether they came from a file or from window tiling.
