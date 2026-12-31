'''
The focal loci figure: one panel per locus, in a column for the trend expected
of it. Each locus is drawn against the mean over genes and the distribution of the
genes nearest it in variant count, whose nested central ranges form one grey
gradient ribbon.

	python plot_focal.py --config config.json --results-dir results
'''

import argparse
import pathlib
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

from pipeline.configuration import load_config
from pipeline.loci import FOCAL_LOCI
from plot_style import (
	TICK_LABEL_SIZE, AXIS_LABEL_SIZE, TITLE_SIZE, TIME_LABEL, FST_LABEL,
	REFERENCE_COLOR, LEGEND_ALPHA,
	bin_midpoints, group_rows, locus_rows, reference_bands, draw_gradient, gradient_label,
)

PERIODS = [
	{'period': 'Neolithic', 'start_bp': 8500, 'end_bp': 4500},
	{'period': 'Bronze Age', 'start_bp': 4500, 'end_bp': 3150},
	{'period': 'Iron Age', 'start_bp': 3150, 'end_bp': 500},
]
TREND_ORDER = ['high', 'low']
FOCAL_COLOR = '#c0392b'
PERIOD_COLORS = ['#4c72b0', '#dd8452', '#55a868', '#c44e52', '#8172b3']
PERIOD_ALPHA = 0.13
AXIS_MARGIN = 0.05
PANEL_WIDTH = 5.0
PANEL_HEIGHT = 2.2
LEGEND_SIZE = 16
LEGEND_SPACE = 0.07
LIMIT_COLUMNS = ['fst', 'gene_mean']
BAND_LIMIT_COLUMNS = ['low', 'high']


def shade_periods(axis):
	'''
	Each period as a band across the panel, so a locus is read against the
	archaeological sequence rather than against bare years.
	'''
	for position, period in enumerate(PERIODS):
		axis.axvspan(
			period['end_bp'] / 1000.0, period['start_bp'] / 1000.0,
			color=PERIOD_COLORS[position % len(PERIOD_COLORS)], alpha=PERIOD_ALPHA, linewidth=0)


def draw_panel(axis, locus, rows, locus_bands):
	years = bin_midpoints(rows).to_numpy()
	shade_periods(axis)
	draw_gradient(axis, years, locus_bands)
	axis.plot(years, rows['gene_mean'].to_numpy(), color=REFERENCE_COLOR, linestyle='--', linewidth=1.4)
	axis.plot(years, rows['fst'].to_numpy(), color=FOCAL_COLOR, linewidth=1.4)
	axis.set_title(locus['label'] + '\n' + locus['phenotype'], fontsize=TITLE_SIZE, linespacing=1.3)
	axis.set_ylabel(FST_LABEL, fontsize=AXIS_LABEL_SIZE)
	axis.tick_params(labelsize=TICK_LABEL_SIZE)
	axis.spines['top'].set_visible(False)
	axis.spines['right'].set_visible(False)


def column_limits(column_rows, column_bands):
	'''
	One pair of limits for a whole column, so the loci expected to do the same
	thing are read on the same scale.
	'''
	values = pd.concat(column_rows)[LIMIT_COLUMNS]
	bounds = pd.concat(column_bands)[BAND_LIMIT_COLUMNS]
	low = min(values.min().min(), bounds.min().min())
	high = max(values.max().max(), bounds.max().max())
	margin = (high - low) * AXIS_MARGIN
	return low - margin, high + margin


def fill_column(column_axes, loci, rows, bands):
	column_rows = [locus_rows(rows, locus['label']) for locus in loci]
	column_bands = [locus_rows(bands, locus['label']) for locus in loci]
	limits = column_limits(column_rows, column_bands)
	years = bin_midpoints(rows)
	for axis, locus, panel_rows, panel_bands in zip(column_axes, loci, column_rows, column_bands):
		draw_panel(axis, locus, panel_rows, panel_bands)
		axis.set_xlim(years.max(), years.min())
		axis.set_ylim(limits)
	for axis in column_axes[len(loci):]:
		axis.axis('off')
	column_axes[len(loci) - 1].set_xlabel(TIME_LABEL, fontsize=AXIS_LABEL_SIZE)


def add_headers(figure, axes, columns):
	for column, (trend, loci) in enumerate(columns.items()):
		box = axes[0, column].get_position()
		figure.text(box.x0 + box.width / 2.0, 0.99, f'expected {trend} ({len(loci)})',
			ha='center', va='top', fontsize=TITLE_SIZE, fontweight='bold')


def add_legend(figure, levels, gene_reference_count):
	handles = [
		Patch(facecolor=PERIOD_COLORS[position % len(PERIOD_COLORS)], alpha=PERIOD_ALPHA, label=period['period'])
		for position, period in enumerate(PERIODS)
	]
	handles.append(Line2D([], [], color=FOCAL_COLOR, label='locus'))
	handles.append(Line2D([], [], color=REFERENCE_COLOR, linestyle='--', label='mean over all genes'))
	handles.append(Patch(facecolor=REFERENCE_COLOR, alpha=LEGEND_ALPHA,
		label=gradient_label(levels, f'the {gene_reference_count} genes nearest in size')))
	figure.legend(handles=handles, loc='lower center', ncol=3, frameon=False, fontsize=LEGEND_SIZE)


def loci_by_trend():
	return {trend: [locus for locus in FOCAL_LOCI if locus['trend'] == trend] for trend in TREND_ORDER}


def build_figure(rows, bands, config):
	'''
	One column per expected trend, one panel per locus, all on one grid so
	every panel is the same size.
	'''
	columns = loci_by_trend()
	row_count = max(len(loci) for loci in columns.values())
	figure, axes = plt.subplots(
		row_count, len(columns), squeeze=False,
		figsize=(PANEL_WIDTH * len(columns), PANEL_HEIGHT * row_count))
	for column, loci in enumerate(columns.values()):
		fill_column(axes[:, column], loci, rows, bands)
	add_legend(figure, config['band_levels'], config['gene_reference_count'])
	figure.tight_layout(rect=[0, LEGEND_SPACE, 1, 0.97])
	add_headers(figure, axes, columns)
	return figure


def main():
	parser = argparse.ArgumentParser(description='The focal loci figure')
	parser.add_argument('--config', required=True)
	parser.add_argument('--results-dir', required=True)
	args = parser.parse_args()
	results_dir = pathlib.Path(args.results_dir)
	rows = group_rows(pd.read_csv(results_dir / 'results.csv'), 'focal')
	bands = reference_bands(group_rows(pd.read_csv(results_dir / 'bands.csv'), 'focal'), 'gene')
	figure = build_figure(rows, bands, load_config(args.config, {}))
	figure.savefig(results_dir / 'fst_focal.svg', dpi=300)


if __name__ == '__main__':
	main()
