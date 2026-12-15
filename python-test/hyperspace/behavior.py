"""Consume calibrated head directions already aligned to session-local ADC time."""
import numpy as np
import pandas as pd

from .coordinates import world_to_egocentric
from .session import require


def load_tracking(c):
    table = pd.read_csv(c.output / "tracking_adc.csv")
    times = table["ADCElapsed_s"].to_numpy()
    require(len(times) > 1 and np.isfinite(times).all() and (np.diff(times) > 0).all(),
            "Expected increasing session-local seconds")
    require("HeadDirection_deg" in table, "Need head direction in display world coordinates")
    return table


def during_motion(trials, tracking):
    """Keep each valid tracking sample within [onset, offset), without gap filling."""
    starts = trials.MotionOnsetADC_s.to_numpy()
    stops = trials.MotionOffsetADC_s.to_numpy()
    require(len(starts) and (starts < stops).all() and (stops[:-1] <= starts[1:]).all(),
            "Invalid or overlapping intervals")
    time = tracking.ADCElapsed_s.to_numpy()
    index = np.searchsorted(starts, time, side="right") - 1
    keep = (index >= 0) & (time < stops[index]) & np.isfinite(tracking.HeadDirection_deg.to_numpy())
    rows = trials.iloc[index[keep]]
    subset = tracking.loc[keep].copy()
    subset["TrialID"] = rows.TrialID.to_numpy()
    subset["Heading_deg"] = rows.Heading_deg.to_numpy()
    subset["Egocentric_deg"] = world_to_egocentric(subset.Heading_deg, subset.HeadDirection_deg)
    return subset
