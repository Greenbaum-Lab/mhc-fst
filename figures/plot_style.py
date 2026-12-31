'''
What both figures share: the estimator they draw, label sizes, the colour and
shading of a reference distribution, and how they read the results tables.
'''

ESTIMATOR = 'average_of_ratios'
#ESTIMATOR = 'ratio_of_averages'
TICK_LABEL_SIZE = 15
AXIS_LABEL_SIZE = 16
TITLE_SIZE = 16
TIME_LABEL = 'Thousand years before present'
FST_LABEL = '$F_{ST}$'
GENOME_COLOR = 'black'
REFERENCE_COLOR = 'grey'
GRADIENT_ALPHA = 0.11
LEGEND_ALPHA = 0.35


def bin_midpoints(rows):
	return (rows['time_start'] + rows['time_end']) / 2000.0


def group_rows(results, group):
	'''
	The rows of one group, at the estimator the figures draw.
	'''
	return results[(results['group'] == group) & (results['estimator'] == ESTIMATOR)]


def locus_rows(rows, label):
	return rows[rows['target'] == label].sort_values('time_start')


def reference_bands(bands, reference):
	return bands[bands['reference'] == reference]


def draw_gradient(axis, years, target_bands):
	'''
	The nested central ranges of a reference distribution as one ribbon, the
	widest range drawn first so the overlapping fills darken towards the
	middle of the distribution.
	'''
	for level in sorted(target_bands['level'].unique(), reverse=True):
		level_rows = target_bands[target_bands['level'] == level].sort_values('time_start')
		axis.fill_between(
			years, level_rows['low'].to_numpy(), level_rows['high'].to_numpy(),
			color=REFERENCE_COLOR, alpha=GRADIENT_ALPHA, linewidth=0)


def gradient_label(levels, description):
	return f'{min(levels):.0%} to {max(levels):.0%} of {description}'
