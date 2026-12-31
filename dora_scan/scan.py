import argparse
import json
import os
import numpy as np
import pandas as pd
import bed_reader

autosomes = [str(chromosome) for chromosome in range(1, 23)]


def read_fam(prefix):
	fam = pd.read_csv(f'{prefix}.fam', sep=r'\s+', header=None,
		names=['fid', 'iid', 'father', 'mother', 'sex', 'phenotype'], dtype=str)
	return fam


def read_bim(prefix):
	bim = pd.read_csv(f'{prefix}.bim', sep=r'\s+', header=None,
		names=['chrom', 'rsid', 'cm', 'pos', 'a1', 'a2'],
		dtype={'chrom': str, 'rsid': str, 'pos': np.int64})
	bim['chrom'] = bim['chrom'].str.replace('^chr', '', regex=True)
	return bim


def open_bed(prefix, n_samples, n_variants, threads):
	'''
	The PLINK bed opened through bed_reader, counting the second allele as
	DORA's analyses do. The sample and variant counts come from the fam and bim
	already read, so bed_reader does not parse those files again.
	'''
	return bed_reader.open_bed(f'{prefix}.bed', iid_count=n_samples, sid_count=n_variants, count_A1=False, num_threads=threads)


def population_stats(bed, sample_index, variant_start, variant_stop):
	'''
	Allele count, allele number and heterozygote count per variant for one
	population, reading only that population's genotypes.
	'''
	genotypes = bed.read(index=np.s_[sample_index, variant_start:variant_stop], dtype='int8')
	missing = genotypes < 0
	return {
		'ac': np.where(missing, 0, genotypes).sum(axis=0, dtype=np.float64),
		'an': 2.0 * (~missing).sum(axis=0, dtype=np.float64),
		'het': (genotypes == 1).sum(axis=0, dtype=np.float64),
	}


def wc_theta(an1, an2, ac1, ac2, het1, het2):
	'''
	Weir & Cockerham 1984 per-variant theta, matching analyses/fst.py.
	'''
	with np.errstate(divide='ignore', invalid='ignore'):
		valid = (an1 > 2.0) & (an2 > 2.0)
		p1 = ac1 / an1
		p2 = ac2 / an2
		n1 = an1 / 2.0
		n2 = an2 / 2.0
		n_total = n1 + n2
		n_bar = n_total / 2.0
		n_c = n_total - (n1 * n1 + n2 * n2) / n_total
		p_bar = (ac1 + ac2) / (an1 + an2)
		s2 = (n1 * (p1 - p_bar) ** 2 + n2 * (p2 - p_bar) ** 2) / n_bar
		h_bar = (het1 + het2) / n_total
		a = (n_bar / n_c) * (s2 - h_bar / (4.0 * n_bar))
		b = (n_bar / (n_bar - 1.0)) * (p_bar * (1.0 - p_bar) - 0.5 * s2 - (2.0 * n_bar - 1.0) * h_bar / (4.0 * n_bar))
		c = h_bar / 2.0
		denom = a + b + c
		return np.where(valid & (denom != 0.0), a / denom, np.nan)


def pair_theta(bed, index1, index2, n_variants, chunk=200000):
	'''
	Per-variant theta between two sample index arrays across all variants.
	DORA's estimator is the mean of per-variant theta (equal locus weighting);
	this function returns the per-variant values so scans can average over any
	variant subset.
	'''
	theta = np.empty(n_variants, dtype=np.float64)
	for start in range(0, n_variants, chunk):
		stop = min(start + chunk, n_variants)
		s1 = population_stats(bed, index1, start, stop)
		s2 = population_stats(bed, index2, start, stop)
		theta[start:stop] = wc_theta(s1['an'], s2['an'], s1['ac'], s2['ac'], s1['het'], s2['het'])
	return theta


def mean_theta(theta, variant_index=None):
	values = theta if variant_index is None else theta[variant_index]
	finite = values[np.isfinite(values)]
	if finite.size == 0:
		return float('nan'), 0
	return float(np.mean(finite)), int(finite.size)


def null_distribution(theta, size, draws, rng, match='fixed'):
	'''
	Distribution of the estimator over random variant subsets, drawn from
	variants with a defined theta. 'fixed' and 'size' draw scattered subsets;
	'block' draws contiguous runs of valid variants, so the null carries the
	linkage structure of a real element of the same size.
	'''
	valid_theta = theta[np.isfinite(theta)]
	if valid_theta.size < size or size < 1:
		return np.array([])
	if match == 'block':
		prefix = np.concatenate([[0.0], np.cumsum(valid_theta)])
		starts = rng.integers(0, valid_theta.size - size + 1, draws)
		return (prefix[starts + size] - prefix[starts]) / size
	picks = rng.integers(0, valid_theta.size, size=(draws, size))
	return valid_theta[picks].mean(axis=1)


def null_table(theta, sizes, draws, rng, match, fixed_size, level):
	'''
	Nulls keyed by element variant count: each entry carries the CI at the
	requested level, the sorted draws for empirical percentiles and their mean
	and standard deviation for z scores. With match='fixed' every size maps to
	the fixed_size-variant null, per the original design; with 'size' or 'block'
	each distinct count gets its own matched null.
	'''
	def entry(size, mode):
		values = np.sort(null_distribution(theta, size, draws, rng, mode))
		return {
			'ci': null_ci(values, level),
			'draws': values,
			'mean': float(values.mean()) if values.size else float('nan'),
			'sd': float(values.std(ddof=1)) if values.size > 1 else float('nan'),
		}
	if match == 'fixed':
		shared = entry(fixed_size, 'fixed')
		return {size: shared for size in sizes}
	return {size: entry(size, match) for size in sorted(set(sizes))}


def null_percentile(table, size, value):
	entry = table.get(size)
	if entry is None or entry['draws'].size == 0 or not np.isfinite(value):
		return float('nan')
	return float(np.searchsorted(entry['draws'], value) / entry['draws'].size)


def null_z(table, size, value):
	'''
	Standardised distance from the null matched to the element's variant count,
	so elements carrying different numbers of variants are comparable.
	'''
	entry = table.get(size)
	if entry is None or not np.isfinite(value) or not entry['sd'] > 0.0:
		return float('nan')
	return float((value - entry['mean']) / entry['sd'])


def null_ci(null_values, level=0.95):
	if null_values.size == 0:
		return float('nan'), float('nan')
	tail = (1.0 - level) / 2.0
	low, high = np.quantile(null_values, [tail, 1.0 - tail])
	return float(low), float(high)


def load_cohort(path):
	'''
	A cohort exported from DORA: the workspace cohort object with 'subsets'
	(each carrying 'samples' and either polygon/year or cluster/date) and
	'polygons' with labels. A bare list of subsets is also accepted.
	'''
	with open(path) as handle:
		cohort = json.load(handle)
	if isinstance(cohort, list):
		cohort = {'subsets': cohort, 'polygons': {}}
	if 'subsets' not in cohort or not cohort['subsets']:
		raise SystemExit(f'{path} contains no subsets')
	polygons = cohort.get('polygons') or {}
	subsets = []
	for subset in cohort['subsets']:
		if subset.get('polygon') is not None:
			polygon = polygons.get(subset['polygon']) or {}
			group = polygon.get('label') or str(subset['polygon'])
		elif subset.get('cluster') is not None:
			group = f"cluster {subset['cluster']}"
		else:
			group = str(subset.get('subset_id', len(subsets)))
		time = subset.get('year', subset.get('date'))
		subsets.append({
			'group': group,
			'time': float(time) if isinstance(time, (int, float)) else None,
			'samples': list(subset.get('samples', [])),
		})
	return subsets


def load_annotation(path):
	'''
	BED-like annotation: tab or whitespace separated chrom, start, end and an
	optional name column; a header line is detected and skipped.
	'''
	rows = []
	with open(path) as handle:
		for line_number, line in enumerate(handle):
			line = line.strip()
			if not line or line.startswith('#') or line.startswith('track') or line.startswith('browser'):
				continue
			parts = line.replace(',', '\t').split()
			if len(parts) < 3:
				continue
			try:
				start, end = int(parts[1]), int(parts[2])
			except ValueError:
				if line_number == 0:
					continue
				raise SystemExit(f'{path}: cannot parse coordinates on line {line_number + 1}: {line}')
			chrom = parts[0][3:] if parts[0].startswith('chr') else parts[0]
			name = parts[3] if len(parts) > 3 else f'{chrom}:{start}-{end}'
			rows.append({'gene': name, 'chrom': chrom, 'start': start, 'end': end})
	if not rows:
		raise SystemExit(f'{path} contains no usable annotation rows')
	return pd.DataFrame(rows)


def chrom_order(chrom):
	'''
	Sort key placing autosomes numerically first, then X/Y/MT, then anything
	else alphabetically, so generated windows come out in genomic order.
	'''
	try:
		return (0, int(chrom), '')
	except ValueError:
		named = {'X': 23, 'Y': 24, 'MT': 25, 'M': 25}
		return (0, named[chrom], '') if chrom in named else (1, 0, chrom)


def genome_windows(bim, size_bp):
	'''
	Non-overlapping fixed windows tiling every chromosome in the bim, anchored
	at position 0 so a window covers the same interval whatever dataset it was
	built from. Windows are half-open, [start, end), so a variant sitting on a
	boundary belongs to exactly one of them. Returns the same (annotation,
	variant indices) pair as an annotation file, with empty windows never
	generated.
	'''
	rows, indices = [], []
	for chrom in sorted(bim['chrom'].unique(), key=chrom_order):
		frame = bim[bim['chrom'] == chrom]
		positions = frame['pos'].to_numpy()
		bim_rows = frame.index.to_numpy()
		order = np.argsort(positions, kind='stable')
		window_ids = positions[order] // size_bp
		bim_rows = bim_rows[order]
		unique_ids, first, counts = np.unique(window_ids, return_index=True, return_counts=True)
		for window_id, begin, count in zip(unique_ids, first, counts):
			start = int(window_id) * size_bp
			rows.append({'gene': f'{chrom}:{start}-{start + size_bp}', 'chrom': chrom, 'start': start, 'end': start + size_bp})
			indices.append(bim_rows[begin:begin + count])
	if not rows:
		raise SystemExit('the bim produced no windows')
	return pd.DataFrame(rows), indices


def annotation_variant_indices(annotation, bim):
	'''
	Maps every annotation row to the bim row indices whose position falls
	inside it, via a per-chromosome sorted position search.
	'''
	by_chrom = {}
	for chrom, frame in bim.groupby('chrom'):
		order = np.argsort(frame['pos'].to_numpy())
		by_chrom[chrom] = (frame['pos'].to_numpy()[order], frame.index.to_numpy()[order])
	indices = []
	for row in annotation.itertuples():
		if row.chrom not in by_chrom:
			indices.append(np.array([], dtype=np.int64))
			continue
		positions, bim_rows = by_chrom[row.chrom]
		left = np.searchsorted(positions, row.start, side='left')
		right = np.searchsorted(positions, row.end, side='right')
		indices.append(bim_rows[left:right])
	return indices


def sample_indices(fam, sample_ids):
	iid_index = {iid: i for i, iid in enumerate(fam['iid'])}
	found = [iid_index[sid] for sid in sample_ids if sid in iid_index]
	return np.array(sorted(set(found)), dtype=np.int64)


def load_inputs(args):
	'''
	The elements to scan come from either an annotation file or fixed windows
	tiling the genome; everything downstream consumes the same (annotation,
	variant indices) pair, so scans do not care which was used. Labelled
	regions join the windows as further elements, and the kind column tells
	the three apart: 'annotation', 'window' or 'region'. The pool is the
	bim rows a scan may draw its null from, which --autosomes-only narrows at
	the same time as it narrows the elements, so no excluded variant reaches
	either side of the test.
	'''
	fam = read_fam(args.plink)
	bim = read_bim(args.plink)
	bed = open_bed(args.plink, len(fam), len(bim), args.threads)
	subsets = load_cohort(args.cohort)
	if bool(args.annotation) == bool(args.window_size):
		raise SystemExit('pass exactly one of --annotation or --window-size')
	if args.labelled_regions and not args.window_size:
		raise SystemExit('--labelled-regions goes with --window-size')
	pool = bim[bim['chrom'].isin(autosomes)] if args.autosomes_only else bim
	if args.window_size:
		annotation, gene_variants = genome_windows(pool, args.window_size * 1000)
		annotation = annotation.assign(kind='window')
		source = f'{len(annotation)} non-empty {args.window_size}kb windows'
		if args.labelled_regions:
			regions = load_annotation(args.labelled_regions).assign(kind='region')
			gene_variants = gene_variants + annotation_variant_indices(regions, pool)
			annotation = pd.concat([annotation, regions], ignore_index=True)
			source += f', {len(regions)} labelled regions'
	else:
		annotation = load_annotation(args.annotation).assign(kind='annotation')
		gene_variants = annotation_variant_indices(annotation, pool)
		source = f'{len(annotation)} annotation elements'
	if args.autosomes_only:
		source += f', {len(pool)} autosomal variants in the pool'
	if args.min_variants > 0:
		keep = [i for i, index in enumerate(gene_variants) if len(index) >= args.min_variants]
		if not keep:
			raise SystemExit(f'no element carries at least {args.min_variants} variants')
		source += f', {len(annotation) - len(keep)} below --min-variants dropped'
		annotation = annotation.iloc[keep].reset_index(drop=True)
		gene_variants = [gene_variants[i] for i in keep]
	matched = sum(len(sample_indices(fam, s['samples'])) for s in subsets)
	total = sum(len(s['samples']) for s in subsets)
	print(f'{len(fam)} individuals, {len(bim)} variants, {len(subsets)} subsets '
		f'({matched}/{total} cohort individuals matched), {source}')
	return fam, bim, bed, subsets, annotation, gene_variants, pool.index.to_numpy()


def add_common_arguments(parser):
	parser.add_argument('--plink', required=True, help='PLINK file prefix (.bed/.bim/.fam)')
	parser.add_argument('--cohort', required=True, help='Cohort JSON exported from DORA')
	parser.add_argument('--annotation', help='BED-like annotation of elements to scan (alternative to --window-size)')
	parser.add_argument('--window-size', type=int, help='Scan non-overlapping fixed windows of this many kb instead of an annotation (e.g. 100 for 100kb windows)')
	parser.add_argument('--labelled-regions', help='BED-like file of named regions scanned alongside the fixed windows of --window-size')
	parser.add_argument('--out', required=True, help='Output TSV path')
	parser.add_argument('--threads', type=int, default=1, help='Threads bed_reader reads the genotypes with (default 1)')
	parser.add_argument('--min-samples', type=int, default=10, help='Minimum individuals per population (default 10)')
	parser.add_argument('--min-variants', type=int, default=0, help='Skip elements carrying fewer than this many variants (default 0, no filter)')
	parser.add_argument('--autosomes-only', action='store_true', help='Keep only chromosomes 1-22, dropping the sex chromosomes and MT from the elements tested and from the null pool alike')
	parser.add_argument('--null-size', type=int, default=100, help='Variants per null draw when --null-match fixed (default 100)')
	parser.add_argument('--null-match', choices=['fixed', 'size', 'block'], default='block',
		help='Null construction: contiguous blocks matched to each element\'s variant count (default), scattered draws matched to the count, or fixed-size scattered draws of --null-size variants')
	parser.add_argument('--null-draws', type=int, default=1000, help='Number of null draws (default 1000)')
	parser.add_argument('--ci', type=float, default=0.95, help='Null confidence level (default 0.95)')
	parser.add_argument('--seed', type=int, default=5040, help='Random seed for the null draws')


def write_output(frame, path):
	frame.to_csv(path, sep='\t', index=False, float_format='%.6g')
	print(f'wrote {len(frame)} rows to {path}')
