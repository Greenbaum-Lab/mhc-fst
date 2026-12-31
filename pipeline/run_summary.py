import argparse
import pathlib

from pipeline.configuration import load_config
from pipeline.component_store import load_components
from pipeline.loci import LOCI
from pipeline.summary import build_tables

REPORT_COLUMNS = [
	'group', 'estimator', 'target', 'time_start', 'time_end', 'fst', 'n_variants',
	'window_low', 'window_high', 'window_rank', 'window_count', 'window_p', 'window_p_adjusted',
]


def report_significant(results, band_level):
	'''
	Print the rows whose window p-value is below the level the bands use.
	'''
	significant = results[results['window_p'] < 1.0 - band_level]
	print(f'window p < {1.0 - band_level:g} (two-sided empirical rank test; adjusted: Benjamini-Hochberg per group and estimator)')
	print(significant[REPORT_COLUMNS].to_string(index=False))


def main():
	parser = argparse.ArgumentParser(description='Results tables from the saved components')
	parser.add_argument('--config', required=True)
	parser.add_argument('--annotation', required=True)
	parser.add_argument('--results-dir', required=True)
	args = parser.parse_args()
	config = load_config(args.config, {'annotation_path': args.annotation})
	results_dir = pathlib.Path(args.results_dir)
	results, bands, genes = build_tables(load_components(results_dir / 'components.npz'), LOCI, config)
	results.to_csv(results_dir / 'results.csv', index=False)
	bands.to_csv(results_dir / 'bands.csv', index=False)
	genes.to_csv(results_dir / 'genes.csv', index=False)
	report_significant(results, config['band_level'])


if __name__ == '__main__':
	main()
