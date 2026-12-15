"""Paths for one recording. All generated files stay in python-test/results."""
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DEFAULT = ROOT / "config" / "headfixed" / "m002_20260925.json"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def session(path=DEFAULT):
    settings = json.loads(Path(path).read_text(encoding="utf-8"))
    c = SimpleNamespace(**settings)
    require(c.name.isidentifier(), "Use a simple session name like m002_20260925")
    c.signature = json.dumps(settings, sort_keys=True)
    # The original head-fixed checkpoint predates the paradigm field.
    c.paradigm = settings.get("paradigm", "headfixed")
    require(c.paradigm in ("headfixed", "freely_moving"), "Unknown paradigm")
    if c.paradigm == "freely_moving":
        require(settings.get("mouse_facing_deg") is None, "Free sessions need measured headings")
    c.output = ROOT / "results" / c.paradigm / c.name
    day = Path(c.day)
    c.recording = day / c.recording
    c.stimulus = day / c.stimulus
    c.pipeline = day / c.pipeline
    c.sorted_dir = c.pipeline / "sessions" / f"session_{c.session_number:02d}"
    c.neural = c.sorted_dir / "neural" / c.probe
    return c


def adc_stream(c):
    streams = json.loads((c.recording / "structure.oebin").read_text())["continuous"]
    matches = [(stream, i) for stream in streams
               for i, ch in enumerate(stream["channels"]) if ch["channel_name"] == "ADC3"]
    require(len(matches) == 1 and matches[0][1] == 3, "Expected ADC3 at channel index 3")
    stream, _ = matches[0]
    folder = stream["folder_name"]
    path = c.recording / "continuous" / folder
    channels = stream["num_channels"]
    n, extra = divmod((path / "continuous.dat").stat().st_size, 2 * channels)
    require(n > 0 and not extra, "Truncated ADC recording")
    return SimpleNamespace(path=path, ttl=c.recording / "events" / folder / "TTL",
                           channels=channels, fs=stream["sample_rate"], n=n)


def vector(path):
    data = np.load(path, mmap_mode="r")
    require(data.squeeze().ndim == 1, f"Expected a vector in {path}")
    return data.reshape(-1)


def read_results(c, stage):
    """Load a single checkpoint, even when R: raw data are offline."""
    with np.load(c.output / f"{stage}.npz") as archive:
        require(archive["config"].item() == c.signature, f"Settings changed. Rerun {stage}.")
        return dict(archive)


def read_trials(c):
    return pd.read_csv(c.output / "matched_trials.csv", float_precision="round_trip")
