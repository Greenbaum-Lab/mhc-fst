'''
The settings of a run: the parameters of the config file together with the
paths the caller passes.
'''

import json


def load_config(config_path, paths):
	with open(config_path) as config_file:
		return {**json.load(config_file), **paths}
