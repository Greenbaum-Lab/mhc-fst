'''
Gene-level FST between two cohort groups, with windows built out of genes
rather than out of variants.

Three levels share one test, each measured over the units the level below
provides. A gene's FST is the mean of the per-variant theta it carries, against
a null of the same number of variants drawn from the genome. A window's FST is
the mean FST of a run of consecutive genes, against a null of the same number
of genes drawn from the gene pool. A region's FST is that same statistic over
every gene the region contains, so regions and windows are directly comparable.
'''

import numpy as np
import pandas as pd
import scan
from scans.between_fst_genic_null import resolve_groups, usable_windows

NAME = 'gene-fst'
DESCRIPTION = 'Gene-level pairwise FST between two cohort groups, with windows and regions tested against a gene-count matched null'

output_columns = ['level', 'gene', 'chrom', 'start', 'end', 'window_bp', 'n_units', 'fst', 'genome_fst',
	'null_ci_low', 'null_ci_high', 'null_mean', 'null_sd', 'outside_null', 'null_percentile', 'z', 'n_a', 'n_b']


def add_arguments(parser):
	scan.add_common_arguments(parser)
	parser.add_argument('--groups', nargs=2, help='The two cohort groups to compare (default: the only two groups in the cohort)')
	parser.add_argument('--genes-per-window', type=int, default=10, help='Genes per genome-wide window (default 10)')
	parser.add_argument('--regions', help='BED-like file whose every region becomes a window holding the genes inside it')


def genomic_order(annotation):
	'''Row positions in genomic order, so a run of consecutive rows is a run of neighbouring genes.'''
	rank = {chrom: i for i, chrom in enumerate(sorted(annotation['chrom'].unique(), key=scan.chrom_order))}
	return np.lexsort((annotation['start'].to_numpy(), annotation['chrom'].map(rank).to_numpy()))


def group_annotation(annotation, members, names):
	'''The (annotation, member indices) pair for groups of genes, with empty groups dropped.'''
	kept = [(name, index) for name, index in zip(names, members) if len(index)]
	rows = [{'gene': name, 'chrom': annotation['chrom'].iloc[index[0]],
		'start': int(annotation['start'].iloc[index].min()), 'end': int(annotation['end'].iloc[index].max())}
		for name, index in kept]
	return pd.DataFrame(rows), [index for _, index in kept]


def consecutive_windows(annotation, size):
	'''Non-overlapping runs of `size` genes in genomic order, never spanning two chromosomes.'''
	members = []
	for chrom in annotation['chrom'].unique():
		positions = np.flatnonzero((annotation['chrom'] == chrom).to_numpy())
		members.extend(positions[begin:begin + size] for begin in range(0, len(positions), size))
	names = [f"{annotation['chrom'].iloc[index[0]]}:{annotation['start'].iloc[index[0]]}-{annotation['end'].iloc[index[-1]]}"
		for index in members]
	return group_annotation(annotation, members, names)


def region_windows(annotation, regions):
	'''One window per region, holding every gene that falls entirely inside it.'''
	members, names = [], []
	for region in regions.itertuples():
		inside = (annotation['chrom'] == region.chrom) & (annotation['start'] >= region.start) & (annotation['end'] <= region.end)
		members.append(np.flatnonzero(inside.to_numpy()))
		names.append(region.gene)
	return group_annotation(annotation, members, names)


def level_stats(values, members):
	return [scan.mean_theta(values, index) for index in members]


def null_columns(table, n_units, value):
	low, high = table[n_units]['ci']
	return dict(null_ci_low=low, null_ci_high=high, null_mean=table[n_units]['mean'], null_sd=table[n_units]['sd'],
		outside_null=int(value < low or value > high),
		null_percentile=scan.null_percentile(table, n_units, value),
		z=scan.null_z(table, n_units, value))


def level_rows(level, annotation, stats, pool, args, rng, meta):
	'''
	One row per element of a level: its mean over the units it holds, against a
	null of the same number of units drawn from the pool those units live in.
	'''
	table = scan.null_table(pool, [n for _, n in stats if n > 0], args.null_draws, rng, args.null_match, args.null_size, args.ci)
	rows = []
	for row, (fst, n_units) in zip(annotation.itertuples(), stats):
		if not np.isfinite(fst) or n_units not in table or not np.isfinite(table[n_units]['ci'][0]):
			continue
		rows.append(dict(level=level, gene=row.gene, chrom=row.chrom, start=row.start, end=row.end,
			n_units=n_units, fst=fst, **null_columns(table, n_units, fst), **meta))
	return rows


def run(args):
	fam, bim, bed, subsets, annotation, gene_variants, pool_index = scan.load_inputs(args)
	order = genomic_order(annotation)
	annotation = annotation.iloc[order].reset_index(drop=True)
	gene_variants = [gene_variants[i] for i in order]
	groups = [('window',) + consecutive_windows(annotation, args.genes_per_window)]
	if args.regions:
		groups.append(('region',) + region_windows(annotation, scan.load_annotation(args.regions)))
	rng = np.random.default_rng(args.seed)
	by_group, group_a, group_b = resolve_groups(subsets, args.groups)
	temporal = usable_windows(fam, by_group, group_a, group_b, args.min_samples)
	print(f'{group_a} vs {group_b}: {len(temporal)} usable temporal windows, {len(annotation)} genes, '
		+ ', '.join(f'{len(frame)} {level}s' for level, frame, _ in groups))
	rows = []
	for time, index_a, index_b in temporal:
		print(f'window {time:g} BP: n={len(index_a)}/{len(index_b)}', flush=True)
		theta = scan.pair_theta(bed, index_a, index_b, len(bim))
		pool_theta = theta[pool_index]
		genome_fst, _ = scan.mean_theta(pool_theta)
		meta = dict(window_bp=time, genome_fst=genome_fst, n_a=len(index_a), n_b=len(index_b))
		gene_stats = level_stats(theta, gene_variants)
		gene_fst = np.array([fst for fst, _ in gene_stats])
		rows.extend(level_rows('gene', annotation, gene_stats, pool_theta, args, rng, meta))
		for level, frame, members in groups:
			rows.extend(level_rows(level, frame, level_stats(gene_fst, members), gene_fst, args, rng, meta))
	scan.write_output(pd.DataFrame(rows)[output_columns], args.out)
