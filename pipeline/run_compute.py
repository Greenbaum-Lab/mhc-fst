import argparse
import pathlib

from pipeline.configuration import load_config
from pipeline.components import compute_components
from pipeline.component_store import save_components


def main():
	parser = argparse.ArgumentParser(description='Weir & Cockerham components of every autosomal variant per time bin')
	parser.add_argument('--config', required=True)
	parser.add_argument('--bed-prefix', required=True)
	parser.add_argument('--cohort', required=True)
	parser.add_argument('--output-dir', required=True)
	args = parser.parse_args()
	config = load_config(args.config, {'bed_prefix': args.bed_prefix, 'cohort_path': args.cohort})
	components = compute_components(config)
	output_dir = pathlib.Path(args.output_dir)
	output_dir.mkdir(parents=True, exist_ok=True)
	save_components(output_dir / 'components.npz', components)
	bin_count, variant_count = len(components['time_start']), len(components['position'])
	print(f'{bin_count} time bins, {variant_count} autosomal variants')


if __name__ == '__main__':
	main()
