'''
The trajectory figure: one panel per gene, its FST across the time windows
drawn against the mean over all annotated genes and the central range of the
null matched to its own variant count. One column for the genes expected to
sit above that null and one for those expected to sit below it.

	python plot_gene_trajectories.py --detail results/scan_genic_null_detail.tsv \
		--min-variants 5 --results-dir results --high OCA2 EDAR --low CFB JAK2
'''

import argparse
import pathlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

from plot_style import TICK_LABEL_SIZE, AXIS_LABEL_SIZE, TITLE_SIZE, TIME_LABEL, FST_LABEL, REFERENCE_COLOR, LEGEND_ALPHA
from plot_focal import PERIODS, PERIOD_COLORS, PERIOD_ALPHA, shade_periods
from scan_results import load_detail

HIGH_COLOR = '#c0392b'
LOW_COLOR = '#2c7fb8'
NULL_COLOR = 'grey'
NULL_ALPHA = 0.25
PANEL_WIDTH = 5.0
PANEL_HEIGHT = 2.3
LEGEND_SIZE = 13
LEGEND_HEIGHT = 1.2


def gene_rows(detail, gene):
	'''
	The windows of one gene. A name the annotation carries at more than one
	locus leaves several rows per window, and the locus holding the most
	variants in that window is the one drawn.
	'''
	rows = detail[detail['gene'] == gene]
	if rows.empty:
		raise SystemExit(f'{gene}: no window survived the variant floor')
	richest = rows.sort_values('n_variants').groupby('window_bp').tail(1)
	return richest.sort_values('window_bp')


def draw_panel(axis, rows, gene, color, flagged):
	years = rows['window_bp'].to_numpy() / 1000.0
	shade_periods(axis)
	axis.fill_between(years, rows['null_ci_low'].to_numpy(), rows['null_ci_high'].to_numpy(),
		color=NULL_COLOR, alpha=NULL_ALPHA, linewidth=0)
	axis.plot(years, rows['genic_fst'].to_numpy(), color=REFERENCE_COLOR, linestyle='--', linewidth=1.4)
	axis.plot(years, rows['fst'].to_numpy(), color=color, linewidth=1.8, marker='o', markersize=4)
	axis.set_title(f'{gene} ({flagged}/{len(rows)} windows)', fontsize=TITLE_SIZE)
	axis.set_ylabel(FST_LABEL, fontsize=AXIS_LABEL_SIZE)
	axis.tick_params(labelsize=TICK_LABEL_SIZE)
	axis.set_xlim(years.max(), years.min())
	axis.spines['top'].set_visible(False)
	axis.spines['right'].set_visible(False)


def flagged_windows(rows, direction):
	if direction == 'high':
		return int((rows['null_percentile'] >= 0.995).sum())
	return int((rows['null_percentile'] <= 0.005).sum())


def fill_column(column_axes, detail, genes, color, direction):
	for axis, gene in zip(column_axes, genes):
		rows = gene_rows(detail, gene)
		draw_panel(axis, rows, gene, color, flagged_windows(rows, direction))
	for axis in column_axes[len(genes):]:
		axis.axis('off')
	column_axes[len(genes) - 1].set_xlabel(TIME_LABEL, fontsize=AXIS_LABEL_SIZE)


def add_legend(figure):
	handles = [
		Patch(facecolor=PERIOD_COLORS[position % len(PERIOD_COLORS)], alpha=PERIOD_ALPHA, label=period['period'])
		for position, period in enumerate(PERIODS)
	]
	handles.append(Line2D([], [], color=HIGH_COLOR, marker='o', label='gene, local adaptation'))
	handles.append(Line2D([], [], color=LOW_COLOR, marker='o', label='gene, cultural connectivity'))
	handles.append(Line2D([], [], color=REFERENCE_COLOR, linestyle='--', label='mean over all genes'))
	handles.append(Patch(facecolor=NULL_COLOR, alpha=LEGEND_ALPHA, label='99% null matched on variant count'))
	figure.legend(handles=handles, loc='lower center', ncol=3, frameon=False, fontsize=LEGEND_SIZE)


def build_figure(detail, high_genes, low_genes):
	row_count = max(len(high_genes), len(low_genes))
	figure, axes = plt.subplots(row_count, 2, squeeze=False,
		figsize=(PANEL_WIDTH * 2, PANEL_HEIGHT * row_count + LEGEND_HEIGHT))
	fill_column(axes[:, 0], detail, high_genes, HIGH_COLOR, 'high')
	fill_column(axes[:, 1], detail, low_genes, LOW_COLOR, 'low')
	add_legend(figure)
	figure.tight_layout(rect=[0, LEGEND_HEIGHT / figure.get_figheight(), 1, 0.98])
	for column, title in enumerate(['Local adaptation', 'Cultural connectivity']):
		box = axes[0, column].get_position()
		figure.text(box.x0 + box.width / 2.0, 0.995, title, ha='center', va='top',
			fontsize=TITLE_SIZE + 2, fontweight='bold')
	return figure


def main():
	parser = argparse.ArgumentParser(description='Per gene FST trajectories against the scan null')
	parser.add_argument('--detail', required=True)
	parser.add_argument('--min-variants', type=int, required=True)
	parser.add_argument('--results-dir', required=True)
	parser.add_argument('--high', nargs='+', required=True)
	parser.add_argument('--low', nargs='+', required=True)
	parser.add_argument('--output-name', default='fst_scan_genes')
	args = parser.parse_args()
	detail = load_detail(args.detail, args.min_variants)
	figure = build_figure(detail, args.high, args.low)
	output_path = pathlib.Path(args.results_dir) / f'{args.output_name}.png'
	figure.savefig(output_path, dpi=300)
	print('wrote', output_path)


if __name__ == '__main__':
	main()
