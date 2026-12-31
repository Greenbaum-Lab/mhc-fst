'''
The results tables, formed from the saved components alone.

For each estimator and time bin, every locus gets its FST, its place among the
real genome windows of its own variant count, and, in a gene reference group,
the range of the annotation genes nearest it in variant count. The genome wide
FST and the mean over genes are carried on every row of their bin.
'''

import numpy as np
import pandas as pd

from pipeline.fst_core import ESTIMATORS, estimator_terms, combine
from pipeline.component_store import COMPONENT_NAMES
from pipeline.loci import GENE_REFERENCE_GROUPS
from pipeline.gene_regions import load_gene_spans, build_regions, locus_gene_names
from pipeline.annotation_genes import load_all_genes, chromosome_slices, gene_membership
from pipeline.variant_masks import region_masks, GENOME_WIDE_TARGET
from pipeline.reference_windows import genome_windows
from pipeline.gene_reference import gene_fst, gene_band, gene_band_rows
from pipeline.significance import central_range, central_ranges, rank_among, two_sided_p, benjamini_hochberg

RESULT_COLUMNS = [
	'group', 'target', 'phenotype', 'trend', 'time_bp', 'time_start', 'time_end',
	'n_samples_a', 'n_samples_b', 'estimator', 'fst', 'n_variants', 'genome_fst', 'gene_mean',
	'window_count', 'window_low', 'window_high', 'window_rank', 'window_p', 'window_p_adjusted',
	'gene_low', 'gene_high', 'gene_reference_min_variants', 'gene_reference_max_variants',
]
BAND_COLUMNS = [
	'group', 'target', 'time_start', 'time_end', 'estimator', 'reference', 'level', 'low', 'high',
]
WINDOW_REFERENCE = 'window'
GENE_REFERENCE = 'gene'


def summary_context(components, loci, config):
	'''
	What every bin is measured against: the regions of the loci and their
	variants, the chromosomes windows are cut from, and the annotation genes.
	'''
	regions = build_regions(loci, load_gene_spans(config['annotation_path'], locus_gene_names(loci)))
	genes = load_all_genes(config['annotation_path'], config['gene_biotypes'])
	chromosome, position = components['chromosome'], components['position']
	return {
		'regions': regions,
		'masks': region_masks(regions, chromosome, position),
		'chromosome_slices': chromosome_slices(chromosome, position),
		'genes': genes,
		'gene_membership': gene_membership(genes, chromosome, position),
		'band_level': config['band_level'],
		'gene_reference_count': config['gene_reference_count'],
		'band_levels': config['band_levels'],
	}


def masked_fst(numerator, denominator, mask):
	'''
	FST and usable variant count of the variants a mask selects.
	'''
	usable = mask & np.isfinite(numerator)
	return float(combine(numerator[usable].sum(), denominator[usable].sum())), int(usable.sum())


def bin_description(components, bin_position, estimator):
	return {
		'time_start': int(components['time_start'][bin_position]),
		'time_end': int(components['time_end'][bin_position]),
		'n_samples_a': int(components['samples_a'][bin_position]),
		'n_samples_b': int(components['samples_b'][bin_position]),
		'estimator': estimator,
	}


def measure_bin(components, context, bin_position, estimator):
	'''
	One estimator at one time bin: the per-variant terms, the genome wide FST
	and every gene's FST, which each locus of the bin is then read against.
	'''
	numerator, denominator = estimator_terms([components[name][bin_position] for name in COMPONENT_NAMES], estimator)
	gene_values, gene_counts = gene_fst(numerator, denominator, context['gene_membership'], len(context['genes']))
	genome_fst, _ = masked_fst(numerator, denominator, context['masks'][GENOME_WIDE_TARGET])
	return {
		'terms': (numerator, denominator),
		'description': bin_description(components, bin_position, estimator),
		'genome_fst': genome_fst,
		'gene_values': gene_values,
		'gene_counts': gene_counts,
		'gene_mean': float(np.nanmean(gene_values)),
	}


def window_columns(windows, fst, level):
	low, high = central_range(windows, level)
	rank = rank_among(windows, fst)
	return {
		'window_count': windows.size,
		'window_low': low,
		'window_high': high,
		'window_rank': rank,
		'window_p': two_sided_p(rank, windows.size),
	}


def gene_columns(region, measured_bin, variant_count, context):
	if region['group'] not in GENE_REFERENCE_GROUPS:
		return {}
	return gene_band(
		measured_bin['gene_values'], measured_bin['gene_counts'], variant_count,
		context['gene_reference_count'], context['band_level'])


def region_description(region):
	return {
		'group': region['group'],
		'target': region['locus'],
		'phenotype': region['phenotype'],
		'trend': region['trend'],
		'time_bp': region['time_bp'],
	}


def target_row(region, measured_bin, context, fst, variant_count, windows):
	'''
	One locus at one bin and estimator: its FST, its place among same-size
	genome windows, and its gene band where its group has one.
	'''
	return {
		**region_description(region),
		**measured_bin['description'],
		'fst': fst,
		'n_variants': variant_count,
		'genome_fst': measured_bin['genome_fst'],
		'gene_mean': measured_bin['gene_mean'],
		**window_columns(windows, fst, context['band_level']),
		**gene_columns(region, measured_bin, variant_count, context),
	}


def band_description(region, measured_bin, reference):
	description = measured_bin['description']
	return {
		'group': region['group'],
		'target': region['locus'],
		'time_start': description['time_start'],
		'time_end': description['time_end'],
		'estimator': description['estimator'],
		'reference': reference,
	}


def window_bands(region, measured_bin, windows, context):
	'''
	The nested ranges of the same-size genome windows of one locus at one bin
	and estimator.
	'''
	description = band_description(region, measured_bin, WINDOW_REFERENCE)
	return [{**description, **band} for band in central_ranges(windows, context['band_levels'])]


def gene_bands(region, measured_bin, variant_count, context):
	'''
	The nested ranges of the genes nearest one locus in variant count, none
	where the group has no gene reference.
	'''
	if region['group'] not in GENE_REFERENCE_GROUPS:
		return []
	description = band_description(region, measured_bin, GENE_REFERENCE)
	bands = gene_band_rows(
		measured_bin['gene_values'], measured_bin['gene_counts'], variant_count,
		context['gene_reference_count'], context['band_levels'])
	return [{**description, **band} for band in bands]


def target_tables(region, measured_bin, context):
	'''
	The results row and the nested reference ranges of one locus at one bin
	and estimator, all read from the same measurement of its region.
	'''
	numerator, denominator = measured_bin['terms']
	fst, variant_count = masked_fst(numerator, denominator, context['masks'][region['locus']])
	windows = genome_windows(numerator, denominator, context['chromosome_slices'], variant_count)
	row = target_row(region, measured_bin, context, fst, variant_count, windows)
	bands = window_bands(region, measured_bin, windows, context)
	return row, bands + gene_bands(region, measured_bin, variant_count, context)


def gene_frame(context, measured_bin):
	'''
	Every annotation gene at one bin and estimator, so any set of genes can be
	selected later without the components.
	'''
	names, chromosomes, starts, ends = zip(*context['genes'])
	return pd.DataFrame({
		'gene': names,
		'chromosome': chromosomes,
		'start': starts,
		'end': ends,
		**measured_bin['description'],
		'fst': measured_bin['gene_values'],
		'n_variants': measured_bin['gene_counts'],
	})


def summarize_bin(components, context, bin_position, estimator):
	measured_bin = measure_bin(components, context, bin_position, estimator)
	tables = [target_tables(region, measured_bin, context) for region in context['regions']]
	bands = [band for _, target_bands in tables for band in target_bands]
	return [row for row, _ in tables], bands, gene_frame(context, measured_bin)


def add_adjusted_p(results):
	'''
	Window p-values adjusted within each group and estimator, each a family.
	'''
	adjusted = results.groupby(['group', 'estimator'])['window_p'].transform(
		lambda p_values: benjamini_hochberg(p_values.to_numpy(dtype=float)))
	return results.assign(window_p_adjusted=adjusted)


def build_tables(components, loci, config):
	'''
	The results table, one row per locus, time bin and estimator, the band
	table, one row per locus, time bin, estimator, reference and level, and
	the per gene table, from the saved components alone.
	'''
	context = summary_context(components, loci, config)
	summaries = [
		summarize_bin(components, context, bin_position, estimator)
		for estimator in ESTIMATORS
		for bin_position in range(len(components['time_start']))
	]
	results = pd.DataFrame([row for rows, _, _ in summaries for row in rows], columns=RESULT_COLUMNS)
	bands = pd.DataFrame([band for _, rows, _ in summaries for band in rows], columns=BAND_COLUMNS)
	genes = pd.concat([frame for _, _, frame in summaries], ignore_index=True)
	return add_adjusted_p(results), bands, genes
