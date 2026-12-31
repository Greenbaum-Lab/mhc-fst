'''
Between-group FST per temporal window with the null drawn from annotated
variants only.

Identical to between-fst except for the pool the null is built from. The
default null draws blocks from every variant in the dataset, but only variants
inside the annotation are ever tested; in the AADR demo the annotated variants
are 1.4-2.1% less differentiated than the genome average in every window,
which shifts each element's null percentile down by about 1.5 points and
inflates the low tail. Drawing the null from the same pool the elements come
from removes that shift by construction, so the test asks whether an element
is unusual among annotated sequence rather than against the whole genome.
'''

import numpy as np
import pandas as pd
import scan
from scans import between_fst

NAME = 'between-fst-genic-null'
DESCRIPTION = 'Pairwise FST between two cohort groups per temporal window, with the null drawn from the variants inside the annotation'

detail_columns = ['gene', 'window_bp', 'n_variants', 'fst', 'genome_fst', 'genic_fst', 'null_ci_low', 'null_ci_high', 'outside_null', 'null_percentile', 'n_a', 'n_b']
summary_columns = ['gene', 'chrom', 'start', 'end', 'group_a', 'group_b', 'windows_tested', 'windows_outside', 'fraction_outside', 'mean_fst',
	'sum_fst_difference', 'mean_fst_difference', 'max_fst_difference', 'kind']


def add_arguments(parser):
	between_fst.add_arguments(parser)


def annotated_index(gene_variants, n_variants):
	'''
	Sorted union of the variant rows covered by the annotation. Genome order is
	kept so that block draws over this pool still carry linkage structure.
	'''
	covered = np.zeros(n_variants, dtype=bool)
	for variant_index in gene_variants:
		covered[variant_index] = True
	return np.flatnonzero(covered)


def resolve_groups(subsets, requested):
	by_group = {}
	for subset in subsets:
		if subset['time'] is not None:
			by_group.setdefault(subset['group'], {})[subset['time']] = subset
	available = ', '.join(sorted(by_group))
	if requested:
		missing = [name for name in requested if name not in by_group]
		if missing:
			raise SystemExit(f'groups not found in cohort: {", ".join(missing)} (available: {available})')
		return by_group, requested[0], requested[1]
	if len(by_group) != 2:
		raise SystemExit(f'the cohort has {len(by_group)} groups; pass --groups to choose two (available: {available})')
	group_a, group_b = sorted(by_group)
	return by_group, group_a, group_b


def usable_windows(fam, by_group, group_a, group_b, min_samples):
	windows = []
	for time in sorted(set(by_group[group_a]) & set(by_group[group_b])):
		index_a = scan.sample_indices(fam, by_group[group_a][time]['samples'])
		index_b = scan.sample_indices(fam, by_group[group_b][time]['samples'])
		if len(index_a) >= min_samples and len(index_b) >= min_samples:
			windows.append((time, index_a, index_b))
	if not windows:
		raise SystemExit(f'no temporal window has at least {min_samples} matched individuals in both groups')
	return windows


def element_row(element, gene_row, fst, n_variants, ci_table, window):
	ci_low, ci_high = ci_table[n_variants]['ci'] if n_variants in ci_table else (float('nan'), float('nan'))
	if not np.isfinite(fst) or not np.isfinite(ci_low):
		return None
	return dict(element=element, gene=gene_row.gene, n_variants=n_variants, fst=fst,
		null_ci_low=ci_low, null_ci_high=ci_high,
		outside_null=int(fst < ci_low or fst > ci_high),
		null_percentile=scan.null_percentile(ci_table, n_variants, fst), **window)


def window_rows(theta, pool_index, annotated, annotation, gene_variants, window, args, rng):
	'''
	Per-element estimates for one temporal window, tested against a null drawn
	from the annotated variants rather than from every variant in the dataset.
	'''
	genome_fst, _ = scan.mean_theta(theta, pool_index)
	genic_fst, _ = scan.mean_theta(theta, annotated)
	gene_stats = [scan.mean_theta(theta, variant_index) for variant_index in gene_variants]
	sizes = [n_variants for _, n_variants in gene_stats if n_variants > 0]
	ci_table = scan.null_table(theta[annotated], sizes, args.null_draws, rng, args.null_match, args.null_size, args.ci)
	window = dict(window, genome_fst=genome_fst, genic_fst=genic_fst)
	rows = [element_row(element, gene_row, fst, n_variants, ci_table, window)
		for element, (gene_row, (fst, n_variants)) in enumerate(zip(annotation.itertuples(), gene_stats))]
	return [row for row in rows if row is not None]


def summarize(detail, annotation, group_a, group_b):
	'''One row per annotation element, matching the between-fst output schema.'''
	differences = detail.assign(fst_difference=detail['fst'] - detail['genome_fst'],
		null_exceedance=np.maximum(detail['fst'] - detail['null_ci_high'], detail['null_ci_low'] - detail['fst']))
	furthest = differences.loc[differences.groupby('element')['null_exceedance'].idxmax()]
	counts = differences.groupby('element').agg(windows_tested=('outside_null', 'size'), windows_outside=('outside_null', 'sum'),
		mean_fst=('fst', 'mean'), sum_fst_difference=('fst_difference', 'sum'), mean_fst_difference=('fst_difference', 'mean'))
	counts = counts.join(furthest.set_index('element')['fst_difference'].rename('max_fst_difference'))
	frame = annotation.assign(group_a=group_a, group_b=group_b).join(counts)
	tested = frame['windows_tested'].fillna(0).astype(np.int64)
	outside = frame['windows_outside'].fillna(0).astype(np.int64)
	return frame.assign(windows_tested=tested, windows_outside=outside,
		fraction_outside=outside / tested.replace(0, np.nan))[summary_columns]


def run(args):
	fam, bim, bed, subsets, annotation, gene_variants, pool_index = scan.load_inputs(args)
	rng = np.random.default_rng(args.seed)
	by_group, group_a, group_b = resolve_groups(subsets, args.groups)
	windows = usable_windows(fam, by_group, group_a, group_b, args.min_samples)
	annotated = annotated_index(gene_variants, len(bim))
	print(f'{group_a} vs {group_b}: {len(windows)} usable temporal windows')
	print(f'null pool: {len(annotated)} of {len(pool_index)} variants fall inside the annotation')
	detail = []
	for time, index_a, index_b in windows:
		print(f'window {time:g} BP: n={len(index_a)}/{len(index_b)}', flush=True)
		theta = scan.pair_theta(bed, index_a, index_b, len(bim))
		window = dict(window_bp=time, n_a=len(index_a), n_b=len(index_b))
		detail.extend(window_rows(theta, pool_index, annotated, annotation, gene_variants, window, args, rng))
	detail = pd.DataFrame(detail)
	scan.write_output(summarize(detail, annotation, group_a, group_b), args.out)
	if args.detail:
		scan.write_output(detail[detail_columns], args.detail)
