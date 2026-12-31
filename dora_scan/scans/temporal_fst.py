import numpy as np
import pandas as pd
import scan

NAME = 'temporal-fst'
DESCRIPTION = 'FST between the most modern and the oldest population of each cohort group, per annotation element, against a random-variant null'


def add_arguments(parser):
	scan.add_common_arguments(parser)
	parser.add_argument('--group', action='append', help='Restrict to these cohort groups (repeatable; default all)')


def run(args):
	fam, bim, bed, subsets, annotation, gene_variants, pool_index = scan.load_inputs(args)
	rng = np.random.default_rng(args.seed)
	rows = []

	groups = {}
	for subset in subsets:
		if subset['time'] is None:
			continue
		groups.setdefault(subset['group'], []).append(subset)
	if args.group:
		groups = {name: members for name, members in groups.items() if name in args.group}
		missing = set(args.group) - set(groups)
		if missing:
			raise SystemExit(f'groups not found in cohort: {", ".join(sorted(missing))}')
	if not groups:
		raise SystemExit('the cohort contains no groups with temporal positions')

	for group, members in sorted(groups.items()):
		usable = []
		for subset in members:
			index = scan.sample_indices(fam, subset['samples'])
			if len(index) >= args.min_samples:
				usable.append((subset['time'], index))
		if len(usable) < 2:
			print(f'{group}: fewer than two populations with at least {args.min_samples} matched individuals, skipped')
			continue
		usable.sort(key=lambda entry: entry[0])
		newest_time, newest_index = usable[0]
		oldest_time, oldest_index = usable[-1]

		print(f'{group}: {newest_time:g} BP (n={len(newest_index)}) vs {oldest_time:g} BP (n={len(oldest_index)})')
		theta = scan.pair_theta(bed, newest_index, oldest_index, len(bim))
		pool_theta = theta[pool_index]
		genome_fst, genome_variants = scan.mean_theta(pool_theta)
		gene_stats = [scan.mean_theta(theta, variant_index) for variant_index in gene_variants]
		sizes = [n_variants for _, n_variants in gene_stats if n_variants > 0]
		ci_table = scan.null_table(pool_theta, sizes, args.null_draws, rng, args.null_match, args.null_size, args.ci)

		for gene_row, (fst, n_variants) in zip(annotation.itertuples(), gene_stats):
			ci_low, ci_high = ci_table[n_variants]['ci'] if n_variants in ci_table else (float('nan'), float('nan'))
			rows.append({
				'group': group,
				'gene': gene_row.gene,
				'chrom': gene_row.chrom,
				'start': gene_row.start,
				'end': gene_row.end,
				'n_variants': n_variants,
				'fst': fst,
				'genome_fst': genome_fst,
				'genome_variants': genome_variants,
				'null_ci_low': ci_low,
				'null_ci_high': ci_high,
				'outside_null': int(np.isfinite(fst) and np.isfinite(ci_low) and (fst < ci_low or fst > ci_high)),
				'null_percentile': scan.null_percentile(ci_table, n_variants, fst),
				'newest_bp': newest_time,
				'oldest_bp': oldest_time,
				'n_newest': len(newest_index),
				'n_oldest': len(oldest_index),
			})

	if not rows:
		raise SystemExit('no group produced results')
	scan.write_output(pd.DataFrame(rows), args.out)
