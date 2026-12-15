import unittest
import numpy as np
import pandas as pd

from hyperspace.behavior import during_motion
from hyperspace.coordinates import world_to_egocentric
from hyperspace.session import ROOT, session


class ParadigmTests(unittest.TestCase):
    def test_results_are_separate(self):
        fixed = session()
        free = session(ROOT / "config/freely_moving/m002_20260925.json")
        self.assertNotEqual(free.output, fixed.output)
        self.assertFalse(hasattr(free, "mouse_facing_deg"))

    def test_relative_degrees(self):
        np.testing.assert_array_equal(world_to_egocentric([0, 350, 90], [359, 10, 270]),
                                      [1, -20, -180])

    def test_moving_head(self):
        trials = pd.DataFrame(dict(TrialID=[1], MotionOnsetADC_s=[1.], MotionOffsetADC_s=[2.],
                                   Heading_deg=[90]))
        track = pd.DataFrame(dict(ADCElapsed_s=[0., 1., 1.25, 1.5, 2.],
                                  HeadDirection_deg=[90, 180, np.nan, 45, 0]))
        samples = during_motion(trials, track)
        self.assertEqual(samples.Heading_deg.tolist(), [90, 90])
        self.assertEqual(samples.Egocentric_deg.tolist(), [-90, 45])
