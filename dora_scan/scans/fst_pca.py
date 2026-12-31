'''
Principal components of the elements over the pairwise FST values a cohort
affords, within and between its groups.

Every group and temporal window with enough matched individuals is one
population. Two kinds of comparison are made: the groups against each other
within the same temporal window, and each group against itself across every
pair of temporal windows. Different groups at different times are left out.
Each element gets one FST per comparison, DORA's estimator as in the other
scans, and the elements are then the data points of a principal component
analysis whose dimensions are the comparisons.

Elements lacking an FST in any comparison are dropped. Each comparison is
centred and scaled across the elements before the decomposition, so a
comparison with a high genome-wide FST does not dominate. The sign of a
component is arbitrary; it is fixed here so that the comparison weighing most
on the component weighs positively.
'''

import itertools
import numpy as np
import pandas as pd
import scan

NAME = 'fst-pca'
DESCRIPTION = 'Principal components of the elements over the pairwise FST of every within-group and between-group comparison'

components_wanted = 4


def add_arguments(parser):
	scan.add_common_arguments(parser)
	parser.add_argument('--groups', nargs='+', help='Cohort groups to include (default: every group in the cohort)')
	parser.add_argument('--loadings', help='Optional TSV path for the comparisons, their weight on each component and the variance each component explains')


def usable_populations(fam, subsets, requested, min_samples):
	'''
	One population per group and temporal window holding at least min_samples
	matched individuals, ordered by group and then from the most recent window.
	'''
	available = sorted({subset['group'] for subset in subsets if subset['time'] is not None})
	missing = [name for name in requested or [] if name not in available]
	if missing:
		raise SystemExit(f'groups not found in cohort: {", ".join(missing)} (available: {", ".join(available)})')
	populations = []
	for subset in subsets:
		if subset['time'] is None or (requested and subset['group'] not in requested):
			continue
		index = scan.sample_indices(fam, subset['samples'])
		if len(index) >= min_samples:
			populations.append({'group': subset['group'], 'time': subset['time'], 'index': index})
	return sorted(populations, key=lambda population: (population['group'], population['time']))


def population_counts(bed, sample_index, n_variants, chunk=200000):
	'''
	Allele count, allele number and heterozygote count of one population at
	every variant, read once so each of its comparisons reuses them.
	'''
	chunks = [scan.population_stats(bed, sample_index, start, min(start + chunk, n_variants)) for start in range(0, n_variants, chunk)]
	return {key: np.concatenate([part[key] for part in chunks]) for key in ('ac', 'an', 'het')}


def comparison_pairs(populations):
	'''
	Pairs of populations sharing either their group or their temporal window,
	never both and never neither.
	'''
	pairs = []
	for first, second in itertools.combinations(range(len(populations)), 2):
		same_group = populations[first]['group'] == populations[second]['group']
		same_time = populations[first]['time'] == populations[second]['time']
		if same_group != same_time:
			pairs.append((first, second))
	return pairs


def comparison_label(first, second):
	if first['group'] == second['group']:
		return f"{first['group']} {first['time']:g}-{second['time']:g} BP"
	return f"{first['group']} vs {second['group']} {first['time']:g} BP"


def principal_components(values):
	'''
	Scores, loadings and explained variance shares of the columns of values
	after centring and scaling each of them. Components are ordered by the
	variance they explain and signed so their largest loading is positive.
	'''
	standardized = (values - values.mean(axis=0)) / values.std(axis=0, ddof=1)
	left, singular, right = np.linalg.svd(standardized, full_matrices=False)
	signs = np.sign(right[np.arange(right.shape[0]), np.abs(right).argmax(axis=1)])
	explained = singular ** 2 / np.sum(singular ** 2)
	return left * singular * signs, (right * signs[:, None]).T, explained


def run(args):
	fam, bim, bed, subsets, annotation, gene_variants, pool_index = scan.load_inputs(args)
	populations = usable_populations(fam, subsets, args.groups, args.min_samples)
	pairs = comparison_pairs(populations)
	if len(pairs) < 2:
		raise SystemExit(f'{len(populations)} usable populations give {len(pairs)} comparisons; at least two are needed')
	print(f'{len(populations)} populations, {len(pairs)} comparisons')
	for population in populations:
		print(f"reading {population['group']} {population['time']:g} BP: n={len(population['index'])}", flush=True)
		population['counts'] = population_counts(bed, population['index'], len(bim))

	fst = np.full((len(annotation), len(pairs)), np.nan)
	comparisons = []
	for column, (first_position, second_position) in enumerate(pairs):
		first, second = populations[first_position], populations[second_position]
		theta = scan.wc_theta(first['counts']['an'], second['counts']['an'], first['counts']['ac'], second['counts']['ac'],
			first['counts']['het'], second['counts']['het'])
		fst[:, column] = [scan.mean_theta(theta, variant_index)[0] for variant_index in gene_variants]
		comparisons.append({
			'comparison': comparison_label(first, second),
			'kind': 'within' if first['group'] == second['group'] else 'between',
			'group_a': first['group'], 'time_a': first['time'], 'n_a': len(first['index']),
			'group_b': second['group'], 'time_b': second['time'], 'n_b': len(second['index']),
			'genome_fst': scan.mean_theta(theta[pool_index])[0],
		})

	complete = np.isfinite(fst).all(axis=1)
	varying = fst[complete].std(axis=0, ddof=1) > 0.0 if complete.sum() > 1 else np.zeros(len(pairs), dtype=bool)
	if complete.sum() < 3 or varying.sum() < 2:
		raise SystemExit(f'{int(complete.sum())} elements carry an FST in every comparison and {int(varying.sum())} comparisons vary among them; too few for a decomposition')
	print(f'{int(complete.sum())} of {len(annotation)} elements carry an FST in every comparison, {int((~varying).sum())} comparisons without variation dropped')
	scores, loadings, explained = principal_components(fst[complete][:, varying])
	kept = min(components_wanted, scores.shape[1])
	names = [f'pc{component + 1}' for component in range(kept)]
	effective_comparisons = 1.0 / np.sum(explained ** 2)
	print('variance explained: ' + ', '.join(f'{name} {share:.3f}' for name, share in zip(names, explained)))
	print(f'the {int(varying.sum())} comparisons amount to {effective_comparisons:.1f} independent ones')

	frame = annotation[complete].reset_index(drop=True)[['gene', 'chrom', 'start', 'end', 'kind']]
	frame['n_variants'] = [len(gene_variants[position]) for position in np.flatnonzero(complete)]
	for component, name in enumerate(names):
		frame[name] = scores[:, component]
	scan.write_output(frame, args.out)
	if args.loadings:
		table = pd.DataFrame([comparison for comparison, keep in zip(comparisons, varying) if keep])
		for component, name in enumerate(names):
			table[name] = loadings[:, component]
		summary = {'comparison': 'explained_variance', 'kind': 'summary', **dict(zip(names, explained))}
		table = pd.concat([table, pd.DataFrame([summary])], ignore_index=True)
		scan.write_output(table.astype({'n_a': 'Int64', 'n_b': 'Int64'}), args.loadings)
