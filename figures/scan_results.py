'''
What both scan figures read: the per window detail of the gene scan, reduced
to the windows a gene was really measured in, and the per gene summary of how
often it left its null in either direction.
'''

import pandas as pd

HIGH_TAIL = 0.995
LOW_TAIL = 0.005


def load_detail(detail_path, min_variants):
	'''
	The per window rows of the scan, keeping only the windows in which a gene
	carried at least min_variants usable variants. The floor is applied here,
	to the variants that were actually measured, rather than to the variants
	that merely fall inside the gene.
	'''
	detail = pd.read_csv(detail_path, sep='\t')
	return detail[detail['n_variants'] >= min_variants].reset_index(drop=True)


def summarize(detail, summary_path):
	'''
	One row per gene: where it sits on the genome, its mean FST over the
	windows it was measured in, and how many of those windows put it above or
	below its null.
	'''
	counts = detail.assign(
		high=(detail['null_percentile'] >= HIGH_TAIL).astype(int),
		low=(detail['null_percentile'] <= LOW_TAIL).astype(int),
	).groupby('gene').agg(
		windows=('fst', 'size'),
		median_variants=('n_variants', 'median'),
		mean_fst=('fst', 'mean'),
		windows_high=('high', 'sum'),
		windows_low=('low', 'sum'),
	)
	coordinates = pd.read_csv(summary_path, sep='\t').drop_duplicates('gene').set_index('gene')
	return counts.join(coordinates[['chrom', 'start', 'end']], how='inner').reset_index()


def load_scan(summary_path, detail_path, min_variants):
	return summarize(load_detail(detail_path, min_variants), summary_path)
