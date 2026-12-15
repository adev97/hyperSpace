"""Small boundary cases that need no access to the recording."""
import unittest

import numpy as np

from hyperspace.photodiode import cleanup, match_clock
from hyperspace.plots import smooth
from hyperspace.psth import count_unit, mean_sem


class AnalysisTests(unittest.TestCase):
    def test_cleanup(self):
        raw = np.repeat([False, True, False, True, False, True, False],
                        [1, 400, 300, 400, 301, 1, 1])
        clean, gaps, bursts = cleanup(raw)
        np.testing.assert_array_equal(gaps, [[401, 700, 300]])
        np.testing.assert_array_equal(bursts, [[1402, 1402, 1]])
        np.testing.assert_array_equal(clean, np.repeat([False, True, False], [1, 1100, 303]))

    def test_clock_must_be_unique(self):
        display = np.array([1., 5., 7.])
        expected = np.array([True, False, True])
        states = np.array([False, True, False, True, False, True])
        times = np.array([0., 11., 15., 17., 21., 23.])
        with self.assertRaises(ValueError):
            match_clock(times, states, display, expected)
        self.assertEqual(match_clock(times[:4], states[:4], display, expected)[0], 1)

    def test_boundaries_and_silent_trial(self):
        spikes = np.array([4., 5., 6., 6.9, 8.])
        counts, base, motion = count_unit(spikes, np.array([5., 10.]), np.array([6.9, 12.]))
        np.testing.assert_array_equal(counts.sum(axis=1), [4, 0])
        np.testing.assert_array_equal(base, [1, 0])
        np.testing.assert_array_equal(motion, [2, 0])
        mean, sem = mean_sem(motion[None, :])
        np.testing.assert_allclose([mean, sem], [[1], [1]])

    def test_smoothing_preserves_constant_edges(self):
        np.testing.assert_allclose(smooth(np.ones(200)), 1)
