"""Compare Python checkpoints with a flat MATLAB reference for m002."""
import numpy as np
import pandas as pd
from scipy.io import loadmat

from hyperspace.session import session, read_results, read_trials


def compare():
    c = session()
    ref = loadmat(c.output.parents[1] / "matlab_reference.mat", squeeze_me=True)
    events = pd.read_csv(c.output / "events.csv", float_precision="round_trip")
    timing = read_results(c, "timing")
    psth = read_results(c, "psth")
    values = dict(clean=timing["clean"], gaps=timing["gaps"], bursts=timing["bursts"],
                  events=events[["SampleZeroBased", "DisplayPTB_s", "ADCElapsed_s", "FitResidual_ms"]],
                  high=events.MeasuredHigh,
                  trials=read_trials(c)[["TrialID", "Heading_deg", "Speed_cm_s", "StationaryOnsetADC_s",
                                         "MotionOnsetADC_s", "MotionOffsetADC_s"]], **psth)
    for name, target in ref.items():
        if name.startswith("_"):
            continue
        actual = np.asarray(values[name]).squeeze()
        if name in {"ids", "plot_ids", "counts", "clean", "gaps", "bursts", "high", "trials"}:
            np.testing.assert_array_equal(actual, target, err_msg=name)
            print(name, "exact match", actual.shape)
        else:
            if name == "events":
                np.testing.assert_array_equal(actual[:, :3], target[:, :3])
            np.testing.assert_allclose(actual, target, atol=1e-8 if name == "events" else 1e-10, rtol=0,
                                       err_msg=name)
            print(name, "max absolute error", np.max(abs(actual-target)))


if __name__ == "__main__":
    compare()
