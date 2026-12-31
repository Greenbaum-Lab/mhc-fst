'''
Time bins of two polygon groups of a cohort exported from DORA.

A cohort holds one subset per polygon per time point, each carrying the sample
ids inside the polygon ring dated to that point. A subset names its polygon by
id, so the label a polygon is asked for by is resolved through the polygon
table. A subset is dated by a single year, which the bin width turns into a
bin centred on it. Two polygons are compared only over the time points both of
them define, and only in bins where both hold enough individuals.
'''

import json


def load_cohort(cohort_path):
	with open(cohort_path) as cohort_file:
		return json.load(cohort_file)


def polygon_labels(cohort):
	'''
	The label of every polygon ring, keyed by the id its subsets name it by,
	falling back to the id itself where a ring carries no label.
	'''
	return {
		polygon_id: polygon.get('label') or polygon_id
		for polygon_id, polygon in (cohort.get('polygons') or {}).items()
	}


def polygon_time_points(cohort, polygon_name):
	'''
	Sample ids of one polygon group, keyed by the year its subset is dated to.
	'''
	labels = polygon_labels(cohort)
	time_points = {
		subset['year']: subset['samples']
		for subset in cohort['subsets']
		if labels.get(subset.get('polygon')) == polygon_name
	}
	if not time_points:
		raise KeyError(
			f'No polygon labelled {polygon_name} in the cohort, '
			f'which holds {sorted(set(labels.values()))}')
	return time_points


def overlapping_time_bins(cohort, polygon_a, polygon_b, time_bin_width):
	'''
	The time points both polygons define, ordered from recent to ancient, each
	as a bin of the given width centred on the point and carrying the sample
	ids of the two populations compared in that bin.
	'''
	points_a = polygon_time_points(cohort, polygon_a)
	points_b = polygon_time_points(cohort, polygon_b)
	half_width = time_bin_width // 2
	return [
		{
			'time_start': year - half_width,
			'time_end': year + half_width,
			'samples_a': points_a[year],
			'samples_b': points_b[year],
		}
		for year in sorted(set(points_a) & set(points_b))
	]


def usable_time_bins(time_bins, min_samples):
	'''
	The bins in which both populations hold at least min_samples individuals.
	Raises if none does, so a run never continues without a bin to measure.
	'''
	usable = [
		time_bin for time_bin in time_bins
		if min(len(time_bin['samples_a']), len(time_bin['samples_b'])) >= min_samples
	]
	if not usable:
		raise ValueError(f'No time bin holds {min_samples} individuals in both populations')
	return usable
