"""ADC3 cleanup on the full mask, followed by a separate recorded-clock fit."""
import numpy as np
import pandas as pd
from .stimulus import display_log

from .session import adc_stream, require, vector


def boundaries(mask):
    return np.r_[0, np.flatnonzero(mask[1:] != mask[:-1]) + 1, len(mask)]


def cleanup(raw_high, max_gap=300, max_burst=300):
    """Return cleaned states and two zero-based, inclusive edit tables."""
    clean = raw_high.copy()
    edits = []
    for state, limit in [(False, max_gap), (True, max_burst)]:
        b = boundaries(clean)
        start, stop = b[1:-2], b[2:-1]  # skip leading and trailing runs
        select = (clean[start] == state) & (stop - start <= limit)
        lo, hi = start[select], stop[select]
        for a, z in zip(lo, hi):
            clean[a:z] = not state
        edits.append(np.column_stack([lo, hi - 1, hi - lo]))
    return clean, *edits


def scan(adc, threshold):
    """Read interleaved little-endian data in blocks aligned to 50 ms bins."""
    stride = round(adc.fs * .05)
    high = np.empty(adc.n, dtype=bool)
    start, stop = int(23 * adc.fs), int(np.ceil(31 * adc.fs))
    require(stop <= adc.n, "ADC recording too short for the review windows")
    detail = np.empty(stop - start, dtype=np.int16)
    envelope = []
    with (adc.path / "continuous.dat").open("rb") as file:
        for i in range(0, adc.n, stride * 1000):
            n = min(adc.n - i, stride * 1000)
            data = np.fromfile(file, "<i2", count=n * adc.channels).reshape(n, adc.channels)
            counts = data[:, 3].copy()
            high[i:i+n] = counts > threshold
            k = np.arange(0, n, stride)
            envelope.append(np.column_stack([(k + i) / adc.fs, np.minimum.reduceat(counts, k),
                                             np.maximum.reduceat(counts, k)]))
            a, z = max(i, start), min(i + n, stop)
            if a < z:
                detail[a-start:z-start] = counts[a-i:z-i]
    return high, np.vstack(envelope), detail


def match_clock(timestamps, high, display, expected):
    """Accept exactly one contiguous, polarity-preserving sequence."""
    design = np.column_stack([np.ones(len(display)), display - display[0]])
    matches = []
    for i in range(1, len(timestamps) - len(display) + 1):
        rows = slice(i, i + len(display))
        if not np.array_equal(high[rows], expected):
            continue
        measured = timestamps[rows]
        coef = np.linalg.lstsq(design, measured, rcond=None)[0]
        residual = measured - design @ coef
        intervals = np.diff(measured) - coef[1] * np.diff(display)
        if (abs(coef[1] - 1) < .001 and np.max(abs(residual)) < .002
                and np.max(abs(intervals)) < .003):
            matches.append((i, coef, residual, intervals))
    require(len(matches) == 1, f"Found {len(matches)} valid clock matches, expected exactly one")
    return matches[0]


def review(c):
    adc = adc_stream(c)
    trials, display = display_log(c)
    raw, envelope, detail = scan(adc, c.threshold)
    clean, gaps, bursts = cleanup(raw, c.max_gap_samples, c.max_burst_samples)
    b = boundaries(clean)
    starts = b[:-1]
    high = clean[starts]
    landmarks = np.r_[starts, adc.n - 1]
    clock = vector(adc.path / "timestamps.npy")
    counter = vector(adc.path / "sample_numbers.npy")
    require(len(clock) == len(counter) == adc.n, "ADC vector length mismatch")
    ts = clock[landmarks] - clock[0]
    require(np.all(np.isfinite(ts)) and np.all(np.diff(ts) > 0)
            and np.array_equal(counter[landmarks] - counter[0], landmarks), "Bad ADC landmarks")

    expected = np.arange(len(display)) % 2 == 0
    # Save diagnostics for the configured run even if the strict fit fails.
    # These rows are candidates only and cannot serve as matched trials.
    first = c.first_trial_run - 1
    candidate = ts[:-1][first:first+len(display)]
    if len(candidate) == len(display):
        c.output.mkdir(parents=True, exist_ok=True)
        diagnostic = pd.DataFrame(dict(
            CleanRun=np.arange(first+1, first+1+len(display)),
            SampleZeroBased=starts[first:first+len(display)],
            ExpectedHigh=expected, ObservedHigh=high[first:first+len(display)],
            DisplayPTB_s=display, ADCElapsed_s=candidate,
            IntervalDifference_ms=np.r_[np.nan, 1000*(np.diff(candidate)-np.diff(display))]))
        diagnostic.to_csv(c.output / "candidate_edges.csv", index=False)
    i, coef, residual, intervals = match_clock(ts[:-1], high, display, expected)
    require(i + 1 == c.first_trial_run, "Clock match disagrees with reviewed first run")
    idx = i + np.arange(len(display))
    observed = ts[idx]
    trials["StationaryOnsetADC_s"] = observed[:-1:2]
    trials["MotionOnsetADC_s"] = observed[1::2]
    trials["MotionOffsetADC_s"] = observed[2::2]
    if c.paradigm == "headfixed":
        trials["MouseFacing_deg"] = c.mouse_facing_deg
    events = pd.DataFrame(dict(SampleZeroBased=starts[idx], DisplayPTB_s=display,
                               ADCElapsed_s=observed, FitResidual_ms=residual*1000,
                               MeasuredHigh=high[idx], CleanRun=idx+1,
                               Mode=["stationary", "move"] * c.trials + ["terminal"],
                               TrialID=np.r_[np.repeat(trials.TrialID, 2), np.nan]))
    runs = pd.DataFrame(dict(Run=np.arange(1, len(high)+1), High=high,
                             NominalStart_s=starts/adc.fs, NominalDuration_s=np.diff(b)/adc.fs,
                             ADCElapsed_s=ts[:-1], IsTrial=np.isin(starts, starts[idx[:-1]])))
    summary = runs[runs.IsTrial].groupby("High", sort=False).NominalDuration_s.agg(
        ["count", "mean", "std", "min", "max"])
    summary["expected_s"] = [4, 2]
    summary["difference_ms"] = 1000 * (summary["mean"] - summary.expected_s)
    out = c.output
    out.mkdir(parents=True, exist_ok=True)
    for name, table in [("matched_trials", trials), ("events", events), ("runs", runs),
                        ("durations", summary.reset_index())]:
        table.to_csv(out / f"{name}.csv", index=False)
    transitions = np.array([np.count_nonzero(raw[1:] != raw[:-1]), len(high)-1+2*len(bursts),
                            len(high)-1])
    np.savez_compressed(out / "timing.npz", config=c.signature, clean=clean, gaps=gaps, bursts=bursts,
                        fs=adc.fs, envelope=envelope, detail=detail, transitions=transitions,
                        adc_start=clock[0], duration=ts[-1]+1/adc.fs, observed=observed,
                        fit=coef, drift_ppm=(coef[1]-1)*1e6, residual_ms=residual*1000,
                        interval_ms=intervals*1000, starts=ts[:-1], high=high)
    print(f"Transitions {transitions.tolist()}, {len(trials)} trials, "
          f"drift {(coef[1]-1)*1e6:.3f} ppm, max residual {max(abs(residual))*1000:.6f} ms")
    return trials
