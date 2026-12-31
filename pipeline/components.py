'''
Weir & Cockerham components of every autosomal variant at every time bin,
computed in one pass over the genotypes, so every estimate after it is formed
from the saved components rather than from the genotypes again.
'''

import numpy as np

from pipeline.fst_core import weir_cockerham_components
from pipeline.component_store import COMPONENT_NAMES
from pipeline.time_populations import load_cohort, overlapping_time_bins, usable_time_bins
from pipeline.genotype_source import (
	open_genotypes,
	autosomal_variants,
	select_sample_indices,
	read_genotypes,
	allele_statistics,
)


def chunk_bounds(variant_count, chunk_size):
	return [(start, min(start + chunk_size, variant_count)) for start in range(0, variant_count, chunk_size)]


def union_sample_ids(time_bins):
	'''
	Every sample used by any bin, and the row each one occupies in a read
	block, so the genotypes are read once and shared by all bins.
	'''
	sample_ids = sorted({
		sample_id
		for time_bin in time_bins
		for sample_id in time_bin['samples_a'] + time_bin['samples_b']
	})
	return sample_ids, {sample_id: row for row, sample_id in enumerate(sample_ids)}


def sample_rows(row_by_sample_id, sample_ids):
	return np.array([row_by_sample_id[sample_id] for sample_id in sample_ids])


def bin_components(genotypes, rows_a, rows_b):
	count_a, number_a, heterozygous_a = allele_statistics(genotypes[rows_a])
	count_b, number_b, heterozygous_b = allele_statistics(genotypes[rows_b])
	return weir_cockerham_components(number_a, number_b, count_a, count_b, heterozygous_a, heterozygous_b)


def chunk_components(genotypes, bin_rows):
	'''
	Components of one chunk of variants at every bin, each as bins by variants.
	'''
	per_bin = [bin_components(genotypes, rows_a, rows_b) for rows_a, rows_b in bin_rows]
	return [np.stack(values) for values in zip(*per_bin)]


def stream_components(source, sample_indices, variant_index, bin_rows, chunk_size):
	'''
	Components of every variant at every bin, read chunk by chunk.
	'''
	chunks = [
		chunk_components(read_genotypes(source, sample_indices, variant_index[start:end]), bin_rows)
		for start, end in chunk_bounds(len(variant_index), chunk_size)
	]
	return [np.concatenate(parts, axis=1) for parts in zip(*chunks)]


def load_time_bins(config):
	cohort = load_cohort(config['cohort_path'])
	time_bins = overlapping_time_bins(cohort, config['polygon_a'], config['polygon_b'], config['time_bin_width'])
	return usable_time_bins(time_bins, config['min_samples'])


def time_bin_table(time_bins):
	return {
		'time_start': np.array([time_bin['time_start'] for time_bin in time_bins]),
		'time_end': np.array([time_bin['time_end'] for time_bin in time_bins]),
		'samples_a': np.array([len(time_bin['samples_a']) for time_bin in time_bins]),
		'samples_b': np.array([len(time_bin['samples_b']) for time_bin in time_bins]),
	}


def compute_components(config):
	'''
	The components of every autosomal variant at every usable time bin,
	together with the variant positions and the bins they were measured in.
	'''
	time_bins = load_time_bins(config)
	source = open_genotypes(config['bed_prefix'], config['threads'])
	variant_index, chromosome, position = autosomal_variants(source)
	sample_ids, row_by_sample_id = union_sample_ids(time_bins)
	bin_rows = [
		(sample_rows(row_by_sample_id, time_bin['samples_a']), sample_rows(row_by_sample_id, time_bin['samples_b']))
		for time_bin in time_bins
	]
	components = stream_components(
		source, select_sample_indices(source, sample_ids), variant_index, bin_rows, config['chunk_size'])
	return {
		'chromosome': chromosome,
		'position': position,
		**time_bin_table(time_bins),
		**dict(zip(COMPONENT_NAMES, components)),
	}
