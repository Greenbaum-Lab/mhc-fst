'''
Weir & Cockerham 1984 FST components and the two multi-locus estimators.

The component computation is the body of delphi/analyses/fst.py::_compute_fst,
changed only to return a, b and c per variant instead of the ratio a / (a+b+c).
Each estimator is written as a per-variant numerator and denominator whose sums
over any set of variants give that set's FST, so a region, a window and a gene
are all measured the same way.
'''

import numpy as np


def weir_cockerham_components(an1, an2, ac1, ac2, het1, het2):
	'''
	Per-variant a, b and c of the Weir & Cockerham 1984 FST decomposition.
	Variants with two or fewer called alleles in either population, or with a
	zero denominator, are nan in all three components.
	'''
	with np.errstate(invalid='ignore', divide='ignore'):
		valid = (an1 > 2.0) & (an2 > 2.0)
		p1      = ac1 / an1
		p2      = ac2 / an2
		n1      = an1 / 2.0
		n2      = an2 / 2.0
		n_total = n1 + n2
		n_bar   = n_total / 2.0
		n_c     = n_total - (n1 * n1 + n2 * n2) / n_total
		ac_total = ac1 + ac2
		an_total = an1 + an2
		p_bar    = ac_total / an_total
		s2       = (n1 * (p1 - p_bar) ** 2 + n2 * (p2 - p_bar) ** 2) / n_bar
		h_bar    = (het1 + het2) / n_total
		a = (n_bar / n_c) * (s2 - h_bar / (4.0 * n_bar))
		b = (n_bar / (n_bar - 1.0)) * (
			p_bar * (1.0 - p_bar) - 0.5 * s2 - (2.0 * n_bar - 1.0) * h_bar / (4.0 * n_bar)
		)
		c = h_bar / 2.0
		keep = valid & ((a + b + c) != 0.0)
	return np.where(keep, a, np.nan), np.where(keep, b, np.nan), np.where(keep, c, np.nan)


def ratio_of_averages_terms(component_a, component_b, component_c):
	return component_a, component_a + component_b + component_c


def average_of_ratios_terms(component_a, component_b, component_c):
	denominator = component_a + component_b + component_c
	return component_a / denominator, np.where(np.isnan(denominator), np.nan, 1.0)


ESTIMATOR_TERMS = {
	'average_of_ratios': average_of_ratios_terms,
	'ratio_of_averages': ratio_of_averages_terms,
}
ESTIMATORS = list(ESTIMATOR_TERMS)


def estimator_terms(components, estimator):
	'''
	Per-variant numerator and denominator of an estimator: a and a + b + c for
	the ratio of averages, the variant's own unclipped FST and one for the
	average of ratios. Variants the components reject are nan in both.
	'''
	return ESTIMATOR_TERMS[estimator](*components)


def combine(numerator_sum, denominator_sum):
	'''
	FST of a set of variants from the sums of its terms, nan where the
	denominator sums to zero. Negative values are kept.
	'''
	with np.errstate(invalid='ignore', divide='ignore'):
		return np.where(denominator_sum != 0.0, numerator_sum / denominator_sum, np.nan)
