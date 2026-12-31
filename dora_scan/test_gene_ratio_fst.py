import numpy as np
import scan
from scans import gene_ratio_fst


def random_counts(rng, n):
	an1 = rng.integers(2, 60, n) * 2.0
	an2 = rng.integers(2, 60, n) * 2.0
	ac1 = rng.integers(0, an1 + 1).astype(float)
	ac2 = rng.integers(0, an2 + 1).astype(float)
	het1 = np.minimum(ac1, an1 / 2.0)
	het2 = np.minimum(ac2, an2 / 2.0)
	return an1, an2, ac1, ac2, het1, het2


def test_components_divide_to_the_core_theta():
	counts = random_counts(np.random.default_rng(7), 2000)
	theta = scan.wc_theta(*counts)
	numerator, total = gene_ratio_fst.wc_components(*counts)
	keep = np.isfinite(theta) & np.isfinite(total) & (total != 0.0)
	assert keep.sum() > 1000
	assert np.allclose(numerator[keep] / total[keep], theta[keep])


def test_single_variant_element_equals_its_theta():
	counts = random_counts(np.random.default_rng(11), 50)
	theta = scan.wc_theta(*counts)
	numerator, total = gene_ratio_fst.wc_components(*counts)
	for variant in range(50):
		if np.isfinite(theta[variant]) and total[variant] != 0.0:
			fst, n_units = gene_ratio_fst.ratio_fst(numerator, total, np.array([variant]))
			assert n_units == 1
			assert abs(fst - theta[variant]) < 1e-12


def test_element_is_the_ratio_of_sums_not_the_mean_of_ratios():
	counts = random_counts(np.random.default_rng(3), 40)
	numerator, total = gene_ratio_fst.wc_components(*counts)
	index = np.arange(40)
	fst, n_units = gene_ratio_fst.ratio_fst(numerator, total, index)
	keep = np.isfinite(numerator) & np.isfinite(total)
	assert n_units == keep.sum()
	assert abs(fst - numerator[keep].sum() / total[keep].sum()) < 1e-12


if __name__ == '__main__':
	test_components_divide_to_the_core_theta()
	test_single_variant_element_equals_its_theta()
	test_element_is_the_ratio_of_sums_not_the_mean_of_ratios()
	print('ok')
