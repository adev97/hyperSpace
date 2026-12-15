"""Validate session-local spikes before using them with measured motion onsets."""
import numpy as np

from .session import adc_stream, require, vector


def checked_spikes(c, timing):
    with np.load(c.sorted_dir / "session_info.npz") as info:
        for field, value in dict(session_name=c.session_name, session_id=c.session_id,
                                 session_number=c.session_number,
                                 time_reference="session_local_adc_seconds").items():
            require(info[field].item() == value, f"Unexpected {field}")
        duration = info["duration_s"].item()
        start = info["adc_global_start_s"].item()
    adc = adc_stream(c)
    clock = vector(adc.path / "timestamps.npy")
    require(clock[0] == timing["adc_start"] and len(clock) == adc.n
            and abs(clock[-1]-clock[0]+1/adc.fs-duration) < 1e-7
            and abs(duration-timing["duration"]) < 1e-7, "Recording mismatch")
    ttl = vector(adc.ttl / "timestamps.npy")
    targets = np.load(c.pipeline / "OneBox-ADC" / "sync_map.npy")[:, 1]
    selected = targets[(targets >= start) & (targets < start + duration)]
    require(len(selected) == len(ttl) > 0, "ADC landmark count mismatch")
    ttl_error = np.max(abs((selected - start) - (ttl - clock[0])))
    require(ttl_error < 1e-7, "Different spike and photodiode clocks")

    times = vector(c.neural / "adc_spike_times.npy")
    clusters = vector(c.neural / "spike_clusters.npy")
    require(len(times) == len(clusters) > 0 and np.all((times >= 0) & (times < duration)),
            "Bad session spike vectors")
    check = np.unique(np.floor(np.linspace(0, len(times)-1, 512) + .5).astype(int))
    rows = vector(c.neural / "original_spike_indices.npy")[check]
    source = c.pipeline / c.probe
    require(np.all(rows >= 0), "Negative original spike index")
    original = vector(source / "adc_spike_times.npy")[rows]
    labels = vector(source / "kilosort" / "spike_clusters.npy")[rows]
    error = np.max(abs((original - start) - times[check]))
    require(error < 1e-9 and np.array_equal(labels, clusters[check]), "Spike source mismatch")
    checks = dict(ttl_count=len(ttl), ttl_error_s=ttl_error, rows_checked=len(check), spike_error_s=error)
    return times, clusters, checks
