"""Count session-local spikes and summarize all repeats, including empty trials."""
import numpy as np
import pandas as pd

from .session import read_results, read_trials, require
from .spikes import checked_spikes
from .statistics import mean_sem

BIN = 0.020
EDGES = np.arange(-50, 151) / 50
HEADINGS = np.arange(0, 360, 45)
SPEEDS = np.array([90, 180])


def count_unit(spikes, onsets, offsets):
    """Use left insertion points so each block includes its start and excludes its end."""
    indices = np.searchsorted(spikes, onsets[:, None] + EDGES)
    counts = np.diff(indices, axis=1)
    first = np.searchsorted(spikes, onsets)
    baseline = first - np.searchsorted(spikes, onsets - 1)
    motion = np.searchsorted(spikes, offsets) - first
    require(np.array_equal(counts[:, :50].sum(axis=1), baseline), "Baseline counts disagree")
    return counts, baseline, motion


def summarize(trials, ids, counts, baseline, motion_counts):
    durations = (trials.MotionOffsetADC_s - trials.MotionOnsetADC_s).to_numpy()
    motion = motion_counts / durations
    pooled = motion_counts.sum(axis=1) / durations.sum()
    order = np.lexsort((ids, -pooled))
    shape = (len(ids), len(HEADINGS), len(SPEEDS))
    mean, sem, corrected, corrected_sem = [np.empty((*shape, len(EDGES)-1)) for _ in range(4)]
    change, change_sem = np.empty(shape), np.empty(shape)
    offsets = np.empty(shape[1:])
    for h, heading in enumerate(HEADINGS):
        for v, speed in enumerate(SPEEDS):
            rows = ((trials.Heading_deg == heading) & (trials.Speed_cm_s == speed)).to_numpy()
            require(rows.sum() == 30, f"Expected 30 trials at {heading} deg, {speed} cm/s")
            rates = counts[:, rows, :] / BIN
            base = baseline[:, rows]
            mean[:, h, v], sem[:, h, v] = mean_sem(rates)
            corrected[:, h, v], corrected_sem[:, h, v] = mean_sem(rates - base[:, :, None])
            change[:, h, v], change_sem[:, h, v] = mean_sem(motion[:, rows] - base)
            offsets[h, v] = durations[rows].mean()
    require(np.max(abs(corrected[..., :50].mean(axis=-1))) < 1e-10, "Baseline centering failed")
    return dict(ids=ids, counts=counts, edges=EDGES, headings=HEADINGS, speeds=SPEEDS,
                mean_hz=mean, sem_hz=sem, baseline=baseline, motion=motion, pooled=pooled[order],
                order=order, plot_ids=ids[order], offsets=offsets, durations=durations,
                corrected=corrected, corrected_sem=corrected_sem, change=change, change_sem=change_sem)


def compute(c):
    timing = read_results(c, "timing")
    trials = read_trials(c)
    onsets = trials.MotionOnsetADC_s.to_numpy()
    offsets = trials.MotionOffsetADC_s.to_numpy()
    require(len(trials) == c.trials == 480 and trials.MotionCompleted.eq(1).all()
            and (c.paradigm == "freely_moving" or trials.MouseFacing_deg.eq(c.mouse_facing_deg).all())
            and np.array_equal(timing["observed"][1::2], onsets)
            and np.array_equal(timing["observed"][2::2], offsets), "Invalid matched trials")
    require(np.all(onsets - 1 >= trials.StationaryOnsetADC_s)
            and np.all(onsets - 1 >= 0) and np.all(onsets + 3 < timing["duration"])
            and np.all(np.diff(np.column_stack([onsets, offsets]).ravel()) > 0),
            "Incomplete windows or overlapping motion blocks")
    times, clusters, checks = checked_spikes(c, timing)
    labels = pd.read_csv(c.neural / "cluster_KSLabel.tsv", sep="\t")
    ids = labels.loc[labels.KSLabel == "good", "cluster_id"].to_numpy()
    require(len(np.unique(ids)) == len(ids) == c.good_units, "Unexpected good unit selection")
    shape = (len(ids), len(trials))
    counts = np.empty((*shape, len(EDGES)-1), dtype=np.uint32)
    baseline = np.empty(shape)
    motion_counts = np.empty(shape, dtype=np.int64)
    sizes = np.empty(len(ids), dtype=int)
    for i, cluster in enumerate(ids):
        spikes = np.sort(times[clusters == cluster])
        sizes[i] = len(spikes)
        counts[i], baseline[i], motion_counts[i] = count_unit(spikes, onsets, offsets)
    data = summarize(trials, ids, counts, baseline, motion_counts)
    np.savez_compressed(c.output / "psth.npz", config=c.signature, session_spikes=sizes,
                        **data, **checks)
    print(f"{checks['ttl_count']} TTL landmarks, {checks['rows_checked']} source rows, "
          f"{len(ids)} good units, {counts.shape} count array")
    return data
