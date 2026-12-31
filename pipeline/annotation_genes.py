'''
Every gene of the annotation and the variants each one holds, so the genes
themselves can make a background for a focal locus.
'''

import gzip
import numpy as np

from pipeline.gene_regions import parse_attributes


def load_all_genes(annotation_path, gene_biotypes):
	'''
	Name, chromosome, start and end of every gene feature of the annotation
	whose biotype was asked for. The biotype is the annotation's own gene_type,
	so pseudogenes and non-coding genes are left out by naming only the
	biotypes wanted.
	'''
	wanted = set(gene_biotypes)
	genes = []
	opener = gzip.open if annotation_path.endswith('.gz') else open
	with opener(annotation_path, 'rt') as annotation_file:
		for line in annotation_file:
			if line.startswith('#'):
				continue
			fields = line.rstrip('\n').split('\t')
			if len(fields) < 9 or fields[2] != 'gene':
				continue
			attributes = parse_attributes(fields[8])
			if attributes.get('gene_type') not in wanted:
				continue
			genes.append((
				attributes.get('gene_name'),
				fields[0].replace('chr', ''),
				int(fields[3]),
				int(fields[4])))
	if not genes:
		raise ValueError(f'No genes of biotype {sorted(wanted)} in {annotation_path}')
	return genes


def chromosome_slices(chromosome, position):
	'''
	The variants of each chromosome, ordered by position, so a gene resolves
	to a run of them by binary search and a chromosome can be cut into windows.
	'''
	slices = {}
	for value in np.unique(chromosome):
		indices = np.where(chromosome == value)[0]
		ordered = indices[np.argsort(position[indices], kind='stable')]
		slices[value] = (ordered, position[ordered])
	return slices


def gene_membership(genes, chromosome, position):
	'''
	Which variants each gene holds, as pairs of variant and gene ordered by
	variant. A variant inside several overlapping genes appears once for each
	of them.
	'''
	slices = chromosome_slices(chromosome, position)
	variant_pairs, gene_pairs = [], []
	for gene_position, (_, gene_chromosome, start, end) in enumerate(genes):
		if gene_chromosome not in slices:
			continue
		ordered, ordered_positions = slices[gene_chromosome]
		low = np.searchsorted(ordered_positions, start, 'left')
		high = np.searchsorted(ordered_positions, end, 'right')
		if high > low:
			variant_pairs.append(ordered[low:high])
			gene_pairs.append(np.full(high - low, gene_position, dtype=np.int32))
	return order_pairs(np.concatenate(variant_pairs), np.concatenate(gene_pairs))


def order_pairs(variant_pairs, gene_pairs):
	order = np.argsort(variant_pairs, kind='stable')
	return variant_pairs[order], gene_pairs[order]
