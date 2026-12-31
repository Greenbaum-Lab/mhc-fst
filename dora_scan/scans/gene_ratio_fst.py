'''
Gene-level FST between two cohort groups, estimated as the ratio of summed
variance components rather than the mean of per-variant theta.

Weir & Cockerham decompose each variant into a between-population component a
and a total a+b+c. DORA's estimator averages the per-variant ratio, which
weights a variant carrying almost no variance as heavily as an informative
one. This scan sums a and a+b+c over an element's variants and divides once,
the estimator Weir & Cockerham recommend for combining loci, so each variant
contributes in proportion to the variance it carries. Windows and regions pool
the variants of their genes the same way, so all three levels are one test at
three scales, each against a null of the same variant count.

--min-variants defaults to 3 here rather than 0: a one or two variant gene
carries no usable signal under any estimator.
'''

import numpy as np
import pandas as pd
import scan
from scans.between_fst_genic_null import resolve_groups, usable_windows
from scans.gene_fst import consecutive_windows, genomic_order, region_windows

NAME = 'gene-ratio-fst'
DESCRIPTION = 'Gene-level pairwise FST between two cohort groups, summing Weir & Cockerham components before dividing'

output_columns = ['level', 'gene', 'chrom', 'start', 'end', 'window_bp', 'n_units', 'fst', 'genome_fst',
	'null_ci_low', 'null_ci_high', 'null_mean', 'null_sd', 'outside_null', 'null_percentile', 'z', 'n_a', 'n_b']


def add_arguments(parser):
	scan.add_common_arguments(parser)
	parser.set_defaults(min_variants=3)
	parser.add_argument('--groups', nargs=2, help='The two cohort groups to compare (default: the only two groups in the cohort)')
	parser.add_argument('--genes-per-window', type=int, default=10, help='Genes per genome-wide window (default 10)')
	parser.add_argument('--regions', help='BED-like file whose every region becomes a window holding the genes inside it')


def wc_components(an1, an2, ac1, ac2, het1, het2):
	'''
	The Weir & Cockerham 1984 numerator a and total a+b+c per variant, kept
	apart so that an element can sum them before dividing. Same algebra and
	validity mask as scan.wc_theta, which divides them per variant instead.
	'''
	with np.errstate(divide='ignore', invalid='ignore'):
		valid = (an1 > 2.0) & (an2 > 2.0)
		p1, p2 = ac1 / an1, ac2 / an2
		n1, n2 = an1 / 2.0, an2 / 2.0
		n_total = n1 + n2
		n_bar = n_total / 2.0
		n_c = n_total - (n1 * n1 + n2 * n2) / n_total
		p_bar = (ac1 + ac2) / (an1 + an2)
		s2 = (n1 * (p1 - p_bar) ** 2 + n2 * (p2 - p_bar) ** 2) / n_bar
		h_bar = (het1 + het2) / n_total
		a = (n_bar / n_c) * (s2 - h_bar / (4.0 * n_bar))
		b = (n_bar / (n_bar - 1.0)) * (p_bar * (1.0 - p_bar) - 0.5 * s2 - (2.0 * n_bar - 1.0) * h_bar / (4.0 * n_bar))
		c = h_bar / 2.0
		return np.where(valid, a, np.nan), np.where(valid, a + b + c, np.nan)


def pair_components(bed, index1, index2, n_variants, chunk=200000):
	'''Per-variant a and a+b+c between two sample index arrays, across all variants.'''
	numerator, total = np.empty(n_variants), np.empty(n_variants)
	for start in range(0, n_variants, chunk):
		stop = min(start + chunk, n_variants)
		first = scan.population_stats(bed, index1, start, stop)
		second = scan.population_stats(bed, index2, start, stop)
		numerator[start:stop], total[start:stop] = wc_components(
			first['an'], second['an'], first['ac'], second['ac'], first['het'], second['het'])
	return numerator, total


def ratio_fst(numerator, total, variant_index=None):
	'''FST over a set of variants: their components summed, then divided once.'''
	a = numerator if variant_index is None else numerator[variant_index]
	abc = total if variant_index is None else total[variant_index]
	keep = np.isfinite(a) & np.isfinite(abc)
	denominator = abc[keep].sum()
	if denominator == 0.0:
		return float('nan'), int(keep.sum())
	return float(a[keep].sum() / denominator), int(keep.sum())


def ratio_null(numerator, total, size, draws, rng):
	'''The estimator over runs of `size` consecutive usable variants, drawn anywhere in the pool.'''
	keep = np.isfinite(numerator) & np.isfinite(total)
	a = np.concatenate([[0.0], np.cumsum(numerator[keep])])
	abc = np.concatenate([[0.0], np.cumsum(total[keep])])
	if a.size - 1 < size or size < 1:
		return np.array([])
	starts = rng.integers(0, a.size - size, draws)
	denominator = abc[starts + size] - abc[starts]
	values = (a[starts + size] - a[starts]) / np.where(denominator != 0.0, denominator, np.nan)
	return values[np.isfinite(values)]


def null_table(numerator, total, sizes, draws, rng, level):
	'''Nulls keyed by variant count, shaped like scan.null_table so its readers work unchanged.'''
	def entry(size):
		values = np.sort(ratio_null(numerator, total, size, draws, rng))
		return {
			'ci': scan.null_ci(values, level),
			'draws': values,
			'mean': float(values.mean()) if values.size else float('nan'),
			'sd': float(values.std(ddof=1)) if values.size > 1 else float('nan'),
		}
	return {size: entry(size) for size in sorted(set(sizes))}


def group_variants(gene_variants, members):
	'''The variants of each group of genes, pooled so a group is tested exactly like a large gene.'''
	return [np.concatenate([gene_variants[gene] for gene in index]) for index in members]


def level_rows(level, annotation, stats, table, meta):
	rows = []
	for row, (fst, n_units) in zip(annotation.itertuples(), stats):
		null = table.get(n_units)
		if not np.isfinite(fst) or null is None or not np.isfinite(null['ci'][0]):
			continue
		low, high = null['ci']
		rows.append(dict(level=level, gene=row.gene, chrom=row.chrom, start=row.start, end=row.end,
			n_units=n_units, fst=fst, null_ci_low=low, null_ci_high=high,
			null_mean=null['mean'], null_sd=null['sd'], outside_null=int(fst < low or fst > high),
			null_percentile=scan.null_percentile(table, n_units, fst),
			z=scan.null_z(table, n_units, fst), **meta))
	return rows


def build_levels(annotation, gene_variants, args):
	levels = [('gene', annotation, gene_variants)]
	frame, members = consecutive_windows(annotation, args.genes_per_window)
	levels.append(('window', frame, group_variants(gene_variants, members)))
	if args.regions:
		frame, members = region_windows(annotation, scan.load_annotation(args.regions))
		levels.append(('region', frame, group_variants(gene_variants, members)))
	return levels


def run(args):
	fam, bim, bed, subsets, annotation, gene_variants, pool_index = scan.load_inputs(args)
	order = genomic_order(annotation)
	annotation = annotation.iloc[order].reset_index(drop=True)
	gene_variants = [gene_variants[i] for i in order]
	levels = build_levels(annotation, gene_variants, args)
	rng = np.random.default_rng(args.seed)
	by_group, group_a, group_b = resolve_groups(subsets, args.groups)
	temporal = usable_windows(fam, by_group, group_a, group_b, args.min_samples)
	print(f'{group_a} vs {group_b}: {len(temporal)} usable temporal windows, '
		+ ', '.join(f'{len(frame)} {level}s' for level, frame, _ in levels))
	rows = []
	for time, index_a, index_b in temporal:
		print(f'window {time:g} BP: n={len(index_a)}/{len(index_b)}', flush=True)
		numerator, total = pair_components(bed, index_a, index_b, len(bim))
		pool_numerator, pool_total = numerator[pool_index], total[pool_index]
		genome_fst, _ = ratio_fst(pool_numerator, pool_total)
		meta = dict(window_bp=time, genome_fst=genome_fst, n_a=len(index_a), n_b=len(index_b))
		stats = {level: [ratio_fst(numerator, total, index) for index in variants] for level, _, variants in levels}
		sizes = [n_units for level in stats.values() for _, n_units in level if n_units > 0]
		table = null_table(pool_numerator, pool_total, sizes, args.null_draws, rng, args.ci)
		for level, frame, _ in levels:
			rows.extend(level_rows(level, frame, stats[level], table, meta))
	scan.write_output(pd.DataFrame(rows)[output_columns], args.out)
