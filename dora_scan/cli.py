#!/usr/bin/env python3
import argparse
import importlib.util
import os
import sys

package_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, package_dir)


def discover_scans():
	scans = {}
	scans_dir = os.path.join(package_dir, 'scans')
	for filename in sorted(os.listdir(scans_dir)):
		if not filename.endswith('.py') or filename.startswith('_'):
			continue
		spec = importlib.util.spec_from_file_location(f'scans.{filename[:-3]}', os.path.join(scans_dir, filename))
		module = importlib.util.module_from_spec(spec)
		spec.loader.exec_module(module)
		scans[module.NAME] = module
	return scans


def main():
	scans = discover_scans()
	parser = argparse.ArgumentParser(prog='dora-scan', description='Genomic scans over DORA cohorts')
	subparsers = parser.add_subparsers(dest='scan', required=True)
	for name, module in scans.items():
		scan_parser = subparsers.add_parser(name, help=module.DESCRIPTION, description=module.DESCRIPTION)
		module.add_arguments(scan_parser)
	args = parser.parse_args()
	scans[args.scan].run(args)


if __name__ == '__main__':
	main()
