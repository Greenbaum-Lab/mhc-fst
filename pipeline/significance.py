'''
Where a value falls in a reference distribution, and how unusual that is.

The test is an empirical two-sided rank test. A value's rank among the
reference values, lowest first, gives a tail probability at each end with the
+1 correction of Davison & Hinkley (1997), and twice the smaller tail is the
p-value. Benjamini & Hochberg (1995) adjusts the p-values of one family of
tests.
'''

import numpy as np


def central_range(values, level):
	'''
	The bounds holding the central `level` of the values, nan without values.
	'''
	if values.size == 0:
		return np.nan, np.nan
	tail = (1.0 - level) / 2.0
	low, high = np.quantile(values, [tail, 1.0 - tail])
	return float(low), float(high)


def level_range(values, level):
	low, high = central_range(values, level)
	return {'level': level, 'low': low, 'high': high}


def central_ranges(values, levels):
	'''
	The nested bounds holding each of the levels, the ranges a gradient ribbon
	is drawn from.
	'''
	return [level_range(values, level) for level in levels]


def rank_among(values, value):
	return int(np.count_nonzero(values < value)) + 1


def two_sided_p(rank, reference_count):
	'''
	Empirical two-sided p-value of a value of the given rank among
	reference_count values: twice the smaller tail, capped at one.
	'''
	if reference_count == 0:
		return np.nan
	lower_tail = rank / (reference_count + 1)
	upper_tail = (reference_count - rank + 2) / (reference_count + 1)
	return min(1.0, 2.0 * min(lower_tail, upper_tail))


def benjamini_hochberg(p_values):
	'''
	Benjamini-Hochberg adjusted p-values of one family of tests, nan where the
	p-value is nan.
	'''
	tested = np.flatnonzero(~np.isnan(p_values))
	order = tested[np.argsort(p_values[tested], kind='stable')]
	scaled = p_values[order] * order.size / np.arange(1, order.size + 1)
	adjusted = np.full(p_values.size, np.nan)
	adjusted[order] = np.minimum(1.0, np.minimum.accumulate(scaled[::-1])[::-1])
	return adjusted
