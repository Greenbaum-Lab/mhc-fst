'''
Real contiguous windows of the genome holding a given number of variants, the
reference a locus is compared against.

Each chromosome is cut, from its first variant, into consecutive
non-overlapping runs of a fixed number of usable variants, and the variants
left over at its end form no window. Nothing is excluded, so a locus's own
variants also sit in some window.
'''

import numpy as np

from pipeline.fst_core import combine


def chromosome_windows(numerator, denominator, ordered_indices, variant_count):
	'''
	FST of each window of variant_count usable variants along one chromosome.
	'''
	usable = ordered_indices[np.isfinite(numerator[ordered_indices])]
	window_count = usable.size // variant_count
	kept = usable[:window_count * variant_count]
	numerator_sums = numerator[kept].reshape(window_count, variant_count).sum(axis=1)
	denominator_sums = denominator[kept].reshape(window_count, variant_count).sum(axis=1)
	return combine(numerator_sums, denominator_sums)


def genome_windows(numerator, denominator, chromosome_slices, variant_count):
	'''
	FST of every window of variant_count usable variants in the genome,
	leaving out the rare window whose FST is undefined.
	'''
	if variant_count < 1:
		return np.array([])
	values = np.concatenate([
		chromosome_windows(numerator, denominator, ordered_indices, variant_count)
		for ordered_indices, _ in chromosome_slices.values()
	])
	return values[np.isfinite(values)]
