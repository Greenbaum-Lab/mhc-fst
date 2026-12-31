'''
Which variants enter which estimate.

Every variant is used: there is no call rate threshold, and the only variants
dropped are those the Weir & Cockerham code itself rejects for holding two or
fewer called alleles.
'''

import numpy as np

GENOME_WIDE_TARGET = 'genome_wide'


def region_masks(regions, chromosome, position):
	'''
	Variants inside each region, both ends included, plus the genome wide
	target holding every autosomal variant.
	'''
	masks = {
		region['locus']: (chromosome == region['chromosome'])
		& (position >= region['start'])
		& (position <= region['end'])
		for region in regions
	}
	masks[GENOME_WIDE_TARGET] = np.ones(len(position), dtype=bool)
	return masks
