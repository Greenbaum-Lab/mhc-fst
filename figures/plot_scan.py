'''
The gene scan figure: every gene along the genome, placed by where its FST
sits inside its own matched null, averaged over the time windows. Genes that
fall outside that null in at least `--min-windows` windows are drawn in the
colour of their direction, above the line for local adaptation and below it
for cultural connectivity, and the genes named on the command line are
labelled.

	python plot_scan.py --scan results/scan_genic_null.tsv \
		--detail results/scan_genic_null_detail.tsv --results-dir results
'''

import argparse
import pathlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from adjustText import adjust_text

from plot_style import TICK_LABEL_SIZE, AXIS_LABEL_SIZE
from scan_results import load_scan

# hg19, the build of the AADR genotypes and of GENCODE release 19.
CHROMOSOME_LENGTHS = [
	249250621, 243199373, 198022430, 191154276, 180915260, 171115067,
	159138663, 146364022, 141213431, 135534747, 135006516, 133851895,
	115169878, 107349540, 102531392, 90354753, 81195210, 78077248,
	59128983, 63025520, 48129895, 51304566,
]
BACKGROUND_COLOR = 'silver'
HIGH_COLOR = '#c0392b'
LOW_COLOR = '#2c7fb8'
FIGURE_SIZE = (14, 6.5)
SIGNAL_LABEL = '$F_{ST}$ (mean over time windows)'
LABEL_SIZE = 11


def chromosome_offsets():
	return np.concatenate([[0], np.cumsum(CHROMOSOME_LENGTHS)])


def genome_positions(scan, offsets):
	return (scan['start'] + scan['end']).to_numpy() / 2.0 + offsets[scan['chrom'].to_numpy() - 1]


def draw_labels(axis, positions, scores, names, chosen):
	anchor = axis.scatter(positions[chosen], scores[chosen], c=BACKGROUND_COLOR, alpha=0.0)
	labels = [
		axis.annotate(names[position], xy=(positions[position], scores[position]),
			ha='center', va='center', fontsize=LABEL_SIZE)
		for position in np.flatnonzero(chosen)
	]
	adjust_text(labels, objects=anchor, ensure_inside_axes=True, min_arrow_len=10,
		only_move={'points': 'y', 'text': 'xy'},
		arrowprops=dict(arrowstyle='-', color='gray', lw=0.9))


def draw_axis(axis, offsets, min_windows):
	midpoints = offsets[:-1] + np.diff(offsets) / 2.0
	axis.set_xticks(offsets)
	axis.set_xticklabels([])
	axis.set_xticks(midpoints, minor=True)
	axis.set_xticklabels(range(1, len(CHROMOSOME_LENGTHS) + 1), minor=True)
	axis.tick_params(axis='x', which='major', length=5)
	axis.tick_params(axis='x', which='minor', length=0, labelsize=TICK_LABEL_SIZE - 3)
	axis.tick_params(axis='y', labelsize=TICK_LABEL_SIZE)
	axis.set_xlim(0, offsets[-1])
	axis.set_xlabel('Chromosome', fontsize=AXIS_LABEL_SIZE)
	axis.set_ylabel(SIGNAL_LABEL, fontsize=AXIS_LABEL_SIZE)
	axis.spines['top'].set_visible(False)
	axis.spines['right'].set_visible(False)
	handles = [
		Line2D([], [], marker='o', linestyle='', color=HIGH_COLOR,
			label=f'above its reference in $\\geq${min_windows} windows (local adaptation)'),
		Line2D([], [], marker='o', linestyle='', color=LOW_COLOR,
			label=f'below its reference in $\\geq${min_windows} windows (cultural connectivity)'),
	]
	axis.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, -0.12),
		ncol=2, frameon=False, fontsize=LABEL_SIZE)


def build_figure(scan, min_windows, label_genes, genome_fst):
	offsets = chromosome_offsets()
	positions = genome_positions(scan, offsets)
	scores = scan['mean_fst'].to_numpy()
	names = scan['gene'].to_numpy()
	high = scan['windows_high'].to_numpy() >= min_windows
	low = scan['windows_low'].to_numpy() >= min_windows
	flagged = high | low
	figure = plt.figure(figsize=FIGURE_SIZE)
	axis = figure.add_subplot(111)
	axis.axhline(genome_fst, color='black', linewidth=0.9, linestyle='--', zorder=0)
	axis.scatter(positions[~flagged], scores[~flagged], c=BACKGROUND_COLOR, alpha=0.18, s=12, rasterized=True)
	axis.scatter(positions[high], scores[high], color=HIGH_COLOR, s=26)
	axis.scatter(positions[low], scores[low], color=LOW_COLOR, s=26)
	draw_labels(axis, positions, scores, names, np.isin(names, label_genes) & flagged)
	draw_axis(axis, offsets, min_windows)
	figure.tight_layout()
	return figure, high.sum(), low.sum()


def main():
	parser = argparse.ArgumentParser(description='The gene scan figure')
	parser.add_argument('--scan', required=True)
	parser.add_argument('--detail', required=True)
	parser.add_argument('--min-variants', type=int, required=True)
	parser.add_argument('--results-dir', required=True)
	parser.add_argument('--min-windows', type=int, required=True,
		help='windows a gene must fall outside its null in before it is drawn as an outlier')
	parser.add_argument('--label', nargs='*', default=[], help='genes to label')
	parser.add_argument('--output-name', default='fst_scan')
	args = parser.parse_args()
	scan = load_scan(args.scan, args.detail, args.min_variants)
	scan = scan[scan['chrom'].between(1, len(CHROMOSOME_LENGTHS))].reset_index(drop=True)
	results_dir = pathlib.Path(args.results_dir)
	genome_fst = pd.read_csv(results_dir / 'results.csv').query("estimator == 'average_of_ratios'").groupby('time_start')['genome_fst'].first().mean()
	figure, high, low = build_figure(scan, args.min_windows, args.label, genome_fst)
	print(f'{len(scan)} genes drawn; {high} high and {low} low outliers at >={args.min_windows} windows')
	output_path = results_dir / f'{args.output_name}.png'
	figure.savefig(output_path, dpi=300)
	print('wrote', output_path)


if __name__ == '__main__':
	main()
