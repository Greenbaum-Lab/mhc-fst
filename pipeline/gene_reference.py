'''
Every gene of the annotation measured on its own, and the genes nearest a
locus in variant count, the gene background drawn beside a focal locus.
'''

import numpy as np

from pipeline.fst_core import combine
from pipeline.significance import central_range, central_ranges


def gene_sums(values, gene_membership, gene_count):
	variant_pairs, gene_pairs = gene_membership
	return np.bincount(gene_pairs, weights=np.nan_to_num(values[variant_pairs]), minlength=gene_count)


def gene_fst(numerator, denominator, gene_membership, gene_count):
	'''
	FST and usable variant count of every gene, nan for a gene without a usable
	variant. A variant inside several overlapping genes counts in each of them.
	'''
	usable = np.isfinite(numerator).astype(np.float64)
	numerator_sums = gene_sums(numerator, gene_membership, gene_count)
	denominator_sums = gene_sums(denominator, gene_membership, gene_count)
	return combine(numerator_sums, denominator_sums), gene_sums(usable, gene_membership, gene_count).astype(int)


def nearest_genes(gene_values, gene_counts, variant_count, reference_count):
	'''
	Positions of the reference_count genes with a defined FST whose variant
	counts lie closest to variant_count, ties going to the earlier gene of the
	annotation.
	'''
	usable = np.flatnonzero(np.isfinite(gene_values))
	order = np.argsort(np.abs(gene_counts[usable] - variant_count), kind='stable')
	return usable[order[:reference_count]]


def gene_band(gene_values, gene_counts, variant_count, reference_count, level):
	'''
	The central range of the genes nearest a locus in variant count, and the
	variant counts those genes span.
	'''
	nearest = nearest_genes(gene_values, gene_counts, variant_count, reference_count)
	low, high = central_range(gene_values[nearest], level)
	return {
		'gene_low': low,
		'gene_high': high,
		'gene_reference_min_variants': int(gene_counts[nearest].min()),
		'gene_reference_max_variants': int(gene_counts[nearest].max()),
	}


def gene_band_rows(gene_values, gene_counts, variant_count, reference_count, levels):
	'''
	The nested central ranges of the genes nearest a locus in variant count,
	the ranges its gradient ribbon is drawn from.
	'''
	nearest = nearest_genes(gene_values, gene_counts, variant_count, reference_count)
	return central_ranges(gene_values[nearest], levels)
