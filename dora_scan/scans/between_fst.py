import numpy as np
import pandas as pd
import scan

NAME = 'between-fst'
DESCRIPTION = 'Pairwise FST between two cohort groups per temporal window, counting the windows where each annotation element falls outside the genome-wide null'


def add_arguments(parser):
	scan.add_common_arguments(parser)
	parser.add_argument('--groups', nargs=2, help='The two cohort groups to compare (default: the only two groups in the cohort)')
	parser.add_argument('--detail', help='Optional TSV path for per-window estimates')


def run(args):
	fam, bim, bed, subsets, annotation, gene_variants, pool_index = scan.load_inputs(args)
	rng = np.random.default_rng(args.seed)

	by_group = {}
	for subset in subsets:
		if subset['time'] is None:
			continue
		by_group.setdefault(subset['group'], {})[subset['time']] = subset
	if args.groups:
		group_a, group_b = args.groups
		missing = [name for name in args.groups if name not in by_group]
		if missing:
			raise SystemExit(f'groups not found in cohort: {", ".join(missing)} (available: {", ".join(sorted(by_group))})')
	elif len(by_group) == 2:
		group_a, group_b = sorted(by_group)
	else:
		raise SystemExit(f'the cohort has {len(by_group)} groups; pass --groups to choose two (available: {", ".join(sorted(by_group))})')

	windows = []
	for time in sorted(set(by_group[group_a]) & set(by_group[group_b])):
		index_a = scan.sample_indices(fam, by_group[group_a][time]['samples'])
		index_b = scan.sample_indices(fam, by_group[group_b][time]['samples'])
		if len(index_a) >= args.min_samples and len(index_b) >= args.min_samples:
			windows.append((time, index_a, index_b))
	if not windows:
		raise SystemExit(f'no temporal window has at least {args.min_samples} matched individuals in both groups')
	print(f'{group_a} vs {group_b}: {len(windows)} usable temporal windows')

	outside = np.zeros(len(annotation), dtype=np.int64)
	tested = np.zeros(len(annotation), dtype=np.int64)
	gene_fst_sums = np.zeros(len(annotation), dtype=np.float64)
	gene_difference_sums = np.zeros(len(annotation), dtype=np.float64)
	gene_null_exceedances = np.full(len(annotation), -np.inf, dtype=np.float64)
	gene_furthest_differences = np.full(len(annotation), np.nan, dtype=np.float64)
	detail_rows = []

	for time, index_a, index_b in windows:
		print(f'window {time:g} BP: n={len(index_a)}/{len(index_b)}')
		theta = scan.pair_theta(bed, index_a, index_b, len(bim))
		pool_theta = theta[pool_index]
		genome_fst, genome_variants = scan.mean_theta(pool_theta)
		gene_stats = [scan.mean_theta(theta, variant_index) for variant_index in gene_variants]
		sizes = [n_variants for _, n_variants in gene_stats if n_variants > 0]
		ci_table = scan.null_table(pool_theta, sizes, args.null_draws, rng, args.null_match, args.null_size, args.ci)

		for i, (gene_row, (fst, n_variants)) in enumerate(zip(annotation.itertuples(), gene_stats)):
			if not np.isfinite(fst):
				continue
			null = ci_table.get(n_variants)
			ci_low, ci_high = null['ci'] if null else (float('nan'), float('nan'))
			if not np.isfinite(ci_low):
				continue
			tested[i] += 1
			gene_fst_sums[i] += fst
			gene_difference_sums[i] += fst - genome_fst
			null_exceedance = max(fst - ci_high, ci_low - fst)
			if null_exceedance > gene_null_exceedances[i]:
				gene_null_exceedances[i] = null_exceedance
				gene_furthest_differences[i] = fst - genome_fst
			is_outside = int(fst < ci_low or fst > ci_high)
			outside[i] += is_outside
			if args.detail:
				detail_rows.append({
					'gene': gene_row.gene,
					'window_bp': time,
					'n_variants': n_variants,
					'fst': fst,
					'genome_fst': genome_fst,
					'null_ci_low': ci_low,
					'null_ci_high': ci_high,
					'null_mean': null['mean'],
					'null_sd': null['sd'],
					'outside_null': is_outside,
					'null_percentile': scan.null_percentile(ci_table, n_variants, fst),
					'z': scan.null_z(ci_table, n_variants, fst),
					'n_a': len(index_a),
					'n_b': len(index_b),
				})

	rows = []
	for i, gene_row in enumerate(annotation.itertuples()):
		rows.append({
			'gene': gene_row.gene,
			'chrom': gene_row.chrom,
			'start': gene_row.start,
			'end': gene_row.end,
			'group_a': group_a,
			'group_b': group_b,
			'windows_tested': int(tested[i]),
			'windows_outside': int(outside[i]),
			'fraction_outside': float(outside[i] / tested[i]) if tested[i] else float('nan'),
			'mean_fst': float(gene_fst_sums[i] / tested[i]) if tested[i] else float('nan'),
			'sum_fst_difference': float(gene_difference_sums[i]) if tested[i] else float('nan'),
			'mean_fst_difference': float(gene_difference_sums[i] / tested[i]) if tested[i] else float('nan'),
			'max_fst_difference': float(gene_furthest_differences[i]),
			'kind': gene_row.kind,
		})
	scan.write_output(pd.DataFrame(rows), args.out)
	if args.detail:
		scan.write_output(pd.DataFrame(detail_rows), args.detail)
