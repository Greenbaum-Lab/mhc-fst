'''
The MHC figure: one panel per class, stacked over a shared time axis and a
shared FST scale from zero, each class drawn against the genome wide FST and
the distribution of same-size genome windows, whose nested central ranges
form one grey gradient ribbon.

	python plot_mhc.py --config config.json --results-dir results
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
from pipeline.loci import MHC_LOCI
from plot_style import (
	TICK_LABEL_SIZE, AXIS_LABEL_SIZE, TIME_LABEL, FST_LABEL, GENOME_COLOR,
	REFERENCE_COLOR, LEGEND_ALPHA,
	bin_midpoints, group_rows, locus_rows, reference_bands, draw_gradient, gradient_label,
)

CLASS_COLORS = {'class1': 'C0', 'class2': 'C2', 'class3': 'C1'}
FIGURE_WIDTH = 10
PANEL_HEIGHT = 3.0
LEGEND_SIZE = 13


def panel_legend(axis, label, band_label):
	'''
	One legend per panel, the ribbon standing for its whole gradient.
	'''
	handles = [
		Line2D([], [], marker='o', color=CLASS_COLORS[label], label=label),
		Line2D([], [], color=GENOME_COLOR, linestyle='--', label='genome wide'),
		Patch(facecolor=REFERENCE_COLOR, alpha=LEGEND_ALPHA, label=band_label),
	]
	axis.legend(handles=handles, frameon=False, fontsize=LEGEND_SIZE, loc='upper right')


def draw_panel(axis, rows, locus_bands, label, band_label):
	years = bin_midpoints(rows).to_numpy()
	draw_gradient(axis, years, locus_bands)
	axis.plot(years, rows['genome_fst'].to_numpy(), color=GENOME_COLOR, linestyle='--')
	axis.plot(years, rows['fst'].to_numpy(), marker='o', color=CLASS_COLORS[label])
	axis.tick_params(labelsize=TICK_LABEL_SIZE)
	panel_legend(axis, label, band_label)


def build_figure(rows, bands, levels):
	figure, axes = plt.subplots(
		len(MHC_LOCI), 1, figsize=(FIGURE_WIDTH, PANEL_HEIGHT * len(MHC_LOCI)), sharex=True, sharey=True)
	band_label = 'Genome-wide'
	for axis, locus in zip(axes, MHC_LOCI):
		draw_panel(
			axis, locus_rows(rows, locus['label']), locus_rows(bands, locus['label']),
			locus['label'], band_label)
	axes[0].set_ylim(bottom=0)
	axes[0].invert_xaxis()
	axes[-1].set_xlabel(TIME_LABEL, fontsize=AXIS_LABEL_SIZE)
	figure.supylabel(FST_LABEL, fontsize=AXIS_LABEL_SIZE)
	figure.tight_layout()
	return figure


def main():
	parser = argparse.ArgumentParser(description='The MHC classes figure')
	parser.add_argument('--config', required=True)
	parser.add_argument('--results-dir', required=True)
	args = parser.parse_args()
	results_dir = pathlib.Path(args.results_dir)
	rows = group_rows(pd.read_csv(results_dir / 'results.csv'), 'mhc')
	bands = reference_bands(group_rows(pd.read_csv(results_dir / 'bands.csv'), 'mhc'), 'window')
	figure = build_figure(rows, bands, load_config(args.config, {})['band_levels'])
	figure.savefig(results_dir / 'fst_mhc.svg', dpi=300)


if __name__ == '__main__':
	main()
