'''
The saved components of a run: one file holding the Weir & Cockerham a, b and
c of every autosomal variant at every time bin (bins by variants), the
chromosome and position of each variant, and each bin's extent and sample
sizes.
'''

import numpy as np

COMPONENT_NAMES = ['component_a', 'component_b', 'component_c']


def save_components(output_path, components):
	np.savez(output_path, **components)


def load_components(input_path):
	with np.load(input_path) as saved:
		return {name: saved[name] for name in saved.files}
