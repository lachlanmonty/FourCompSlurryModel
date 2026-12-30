import unittest

import numpy as np

from src.distribution import passing_size, split_psd


class DistributionTests(unittest.TestCase):
    def test_percentiles(self):
        sizes, passing = [10, 100, 200, 800], [20, 50, 50, 90]
        self.assertEqual(passing_size(sizes, passing, 20), 10)
        self.assertEqual(passing_size(sizes, passing, 50), 100)
        self.assertAlmostEqual(passing_size(sizes, passing, 80), 200 * 4**.75)
        self.assertIsNone(passing_size(sizes, passing, 95))

    def test_reference_split(self):
        x, median, *_ = split_psd([7335, 680, 200, 40], [75, 62.5, 50, 25], 489)
        np.testing.assert_allclose(x, [.25]*4)
        self.assertAlmostEqual(median, 680)

    def test_log_median_and_cut(self):
        x, median, *_ = split_psd([200, 20000], [0, 100], 2000/15)
        np.testing.assert_allclose(x, [0, 0, .5, .5])
        self.assertAlmostEqual(median, np.sqrt(200*2000))

    def test_fines(self):
        x, median, *_ = split_psd([1, 30], [0, 100], 100)
        self.assertIsNone(median)
        np.testing.assert_equal(x, [1, 0, 0, 0])

    def test_invalid(self):
        for passing in ([20, 15], [0, 90], [0, 101], [0, np.nan]):
            with self.assertRaises(ValueError):
                split_psd([10, 100], passing, 489)
