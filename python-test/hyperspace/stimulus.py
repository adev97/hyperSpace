"""World-fixed stimulus protocol and trial log checks."""
import numpy as np
import pandas as pd
from scipy.io import loadmat

from .session import require


def display_log(c):
    """SciPy exposes numeric trial fields, while displayLog.phases is opaque."""
    stim = loadmat(c.stimulus, simplify_cells=True, variable_names=["meta", "trials"])
    meta = stim["meta"]
    log = meta["displayLog"]
    terminal = log["terminal"]
    require(meta["savedAfterStatus"] == log["status"] == "completed" and not log["aborted"]
            and log["nPhasesStarted"] == terminal["AfterPhaseID"] == 2*c.trials + 1,
            "Incomplete display log")
    trials = pd.DataFrame(stim["trials"]).drop(columns="Condition", errors="ignore")
    require(len(trials) == c.trials and trials.MotionCompleted.eq(1).all()
            and trials.TrialID.is_unique, "Invalid trials")
    phase_ids = trials[["StationaryPhaseID", "MovementPhaseID"]].to_numpy().ravel()
    require(np.array_equal(phase_ids, np.arange(2, 2*c.trials + 2)), "Phase order changed")
    starts = trials[["BaselineOnsetPTB_s", "MovementOnsetPTB_s"]].to_numpy().ravel()
    starts = np.r_[starts, terminal["OnsetPTB_s"]]
    require(np.all(np.diff(starts) > 0) and np.array_equal(trials.MovementOffsetPTB_s, starts[2::2]),
            "Motion offsets disagree with next starts")
    # Reviewed protocol for m002: stationary HIGH, motion LOW, terminal HIGH.
    require(terminal["PhotodiodeValue"] == 1, "Unexpected terminal polarity")
    return trials, starts
