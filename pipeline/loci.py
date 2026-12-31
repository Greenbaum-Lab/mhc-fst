'''
The loci a run measures and the figures draw.

This list is the one place the loci are chosen. A locus carries a label, its
group (each group is one figure and one family of tests), what it is studied
for, and the trend expected of it against the genome wide background, one of
high, low or neutral, or None. A focal locus is named by gene symbols and spans
from the first start to the last end of them; an MHC class is given by
chromosome and hg19 coordinates, both ends included.

`time_bp` is the year the expectation changes, or None where there is none.
Neither the trend nor that year enters the computation, only the figure.

Symbols are resolved against the GENCODE release the run is given. Release 19
carries the gene names of 2013, so a symbol renamed since then is asked for by
its name of that time.

The loci of the groups in GENE_REFERENCE_GROUPS are also compared against the
annotation genes nearest them in variant count.
'''

FOCAL_LOCI = [
	{'label': 'SLC24A5', 'group': 'focal', 'genes': ['SLC24A5'], 'phenotype': 'pigmentation', 'trend': 'high', 'time_bp': 8500},
	{'label': 'SLC45A2', 'group': 'focal', 'genes': ['SLC45A2'], 'phenotype': 'pigmentation', 'trend': 'high', 'time_bp': 4500},
	{'label': 'HERC2/OCA2', 'group': 'focal', 'genes': ['OCA2', 'HERC2'], 'phenotype': 'pigmentation', 'trend': 'high', 'time_bp': 8500},
	{'label': 'EDAR', 'group': 'focal', 'genes': ['EDAR'], 'phenotype': 'ectodermal morphology', 'trend': 'high', 'time_bp': None},
	{'label': 'FADS1_FADS2', 'group': 'focal', 'genes': ['FADS1', 'FADS2'], 'phenotype': 'lipid metabolism', 'trend': 'low', 'time_bp': 8500},
	{'label': 'TLR6_TLR1_TLR10', 'group': 'focal', 'genes': ['TLR6', 'TLR1', 'TLR10'], 'phenotype': 'innate immunity', 'trend': 'low', 'time_bp': 8500},
	{'label': 'MARK3', 'group': 'focal', 'genes': ['MARK3'], 'phenotype': 'infectious disease immunity', 'trend': 'low', 'time_bp': 4500},
	{'label': 'IL23R', 'group': 'focal', 'genes': ['IL23R'], 'phenotype': 'immune signalling', 'trend': 'low', 'time_bp': 4500},
	{'label': 'IL1RL1', 'group': 'focal', 'genes': ['IL1RL1'], 'phenotype': 'immune signalling', 'trend': 'low', 'time_bp': 3150},
]

MHC_LOCI = [
	{'label': 'class1', 'group': 'mhc', 'chromosome': '6', 'start': 29600000, 'end': 31500000, 'phenotype': 'MHC class I', 'trend': None, 'time_bp': None},
	{'label': 'class2', 'group': 'mhc', 'chromosome': '6', 'start': 32400000, 'end': 33100000, 'phenotype': 'MHC class II', 'trend': None, 'time_bp': None},
	{'label': 'class3', 'group': 'mhc', 'chromosome': '6', 'start': 31500000, 'end': 32400000, 'phenotype': 'MHC class III', 'trend': None, 'time_bp': None},
]

LOCI = FOCAL_LOCI + MHC_LOCI

GENE_REFERENCE_GROUPS = ['focal']
