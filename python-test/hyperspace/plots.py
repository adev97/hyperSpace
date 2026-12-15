"""Figure functions return live Matplotlib figures for Jupyter or batch export."""
import json

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

COLORS = [(0.05, .15, .45), (.15, .45, .85), (.35, .10, .55), (.85, .15, .20),
          (.50, .05, .10), (.98, .55, .55), (.75, .55, .92), (.55, .80, .98)]
CHANGE = LinearSegmentedColormap.from_list("change", [(.1, .3, .75), "white", (.75, .12, .08)], 257)


def title(data):
    settings = json.loads(data["config"].item())
    if settings.get("paradigm") == "freely_moving":
        return f"{settings['name']}  ·  freely moving  ·  world headings"
    return f"{settings['name']}  ·  mouse facing {settings['mouse_facing_deg']}°"


def review_figure(d):
    fs, clean = d["fs"], d["clean"]
    threshold = json.loads(d["config"].item())["threshold"]
    fig, axes = plt.subplots(3, 2, figsize=(12, 8), layout="constrained")
    t, low, high = d["envelope"].T
    axes[0, 0].plot(t, np.column_stack((low, high)), color="#265e98", lw=.6)
    edges = np.r_[0, np.flatnonzero(clean[1:] != clean[:-1]) + 1, len(clean)-1]
    axes[0, 1].step(edges/fs, clean[edges].astype(int), where="post", color="#182938", lw=.6)
    sample = int(23*fs) + np.arange(len(d["detail"]))
    for row, (lo, hi) in zip(axes[1:], [(23, 31), (25, 25.1)]):
        keep = (sample/fs >= lo) & (sample/fs <= hi)
        x, y = sample[keep]/fs, d["detail"][keep]
        row[0].plot(x, y, color="#265e98", lw=.7)
        row[1].step(x, (y > threshold).astype(int), where="post", color=".65", label="Threshold")
        row[1].step(x, clean[sample[keep]].astype(int), where="post", color="#c94722", label="Clean")
        row[1].legend(loc="lower right", fontsize=8)
    for left, right in axes:
        left.axhline(threshold, ls="--", color="#c94722")
        left.set_ylabel("ADC3 counts")
        right.set(yticks=[0, 1], ylim=(-.15, 1.15), ylabel="Digital state")
    axes[0, 0].set_title("Raw ADC3  ·  50 ms min/max")
    axes[0, 1].set_title("After cleanup")
    fig.supxlabel("Nominal ADC time (s)")
    fig.suptitle(title(d))
    return fig


def clock_figure(d):
    fig, axes = plt.subplots(3, 1, figsize=(11, 7), layout="constrained")
    observed = d["observed"]
    axes[0].step(d["starts"]-observed[0], d["high"].astype(int), where="post")
    for x in (observed - observed[0] - d["residual_ms"]/1000)[:6]:
        axes[0].axvline(x, ls="--", color="#c94722", lw=1)
    axes[0].set(xlim=(-1, 17), yticks=[0, 1], ylabel="ADC3 state",
                xlabel="Seconds from first stationary onset (dashed lines show fitted starts)")
    for idx, name in [(slice(0, -1, 2), "Stationary"), (slice(1, None, 2), "Motion"), (-1, "Terminal")]:
        axes[1].plot((observed[idx]-observed[0])/60, d["residual_ms"][idx], ".", label=name)
    axes[1].legend(ncol=3, fontsize=8)
    axes[1].set(xlabel="Minutes from first stationary onset", ylabel="Fit residual (ms)")
    axes[2].plot(np.arange(1, len(observed)), d["interval_ms"], ".")
    axes[2].set(xlabel="Phase interval", ylabel="Interval error (ms)")
    for ax in axes[1:]:
        ax.axhline(0, color=".2", lw=.7, ls=":")
    fig.suptitle(f"{title(d)}  ·  clock drift {d['drift_ppm']:.3f} ppm")
    return fig


def compass():
    fig, ax = plt.subplots(figsize=(5, 5), subplot_kw={"projection": "polar"})
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set(yticks=[], xticks=np.arange(8)*np.pi/4, ylim=(0, 1))
    for i, color in enumerate(COLORS):
        ax.plot([i*np.pi/4]*2, [0, .96], color=color, lw=3, marker="o", markevery=[1])
        ax.get_xticklabels()[i].set_color(color)
    return fig


def smooth(rate, sigma_ms=40):
    """Renormalize the truncated Gaussian at boundaries of the 20 ms series."""
    if sigma_ms <= 0:
        raise ValueError("Sigma must be positive")
    sigma = sigma_ms / 20
    radius = int(np.ceil(4*sigma))
    x = np.arange(-radius, radius+1)
    kernel = np.exp(-.5*(x/sigma)**2)
    filtered = np.convolve(rate, kernel) / np.convolve(np.ones_like(rate), kernel)
    return filtered[radius:radius+len(rate)]


def markers(ax, offset, color="black"):
    ax.axvline(0, color=color, lw=1)
    ax.axvline(offset, color=color, lw=1, ls="--")
    ax.set(xticks=np.arange(-1, 4), xlim=(-1, 3))


def unit(d, cluster, overlay=True, sigma_ms=None):
    """Choose a cluster ID, independent of its position in the heatmaps."""
    if sigma_ms is not None and not overlay:
        raise ValueError("Smoothing applies only to overlays")
    u = d["ids"].tolist().index(cluster)
    mean, sem = d["mean_hz"][u], d["sem_hz"][u]
    top = max(1, (mean + sem).max()*1.08)
    x = (d["edges"][1:] + d["edges"][:-1])/2
    rows = 1 if overlay else 8
    fig, axes = plt.subplots(rows, 2, squeeze=False, sharex=True, sharey=True,
                             figsize=(12, 4.4 if overlay else 14), layout="constrained")
    for v, speed in enumerate(d["speeds"]):
        for h, heading in enumerate(d["headings"]):
            ax = axes[0 if overlay else h, v]
            y, err = mean[h, v], sem[h, v]
            if overlay:
                if sigma_ms is not None:
                    y = smooth(y, sigma_ms)
                ax.plot(x, y, color=COLORS[h], label=f"{heading}°", lw=1.2)
            else:
                ax.fill_between(x, np.maximum(0, y-err), y+err, color="#265e98", alpha=.18)
                ax.plot(x, y, color="#265e98", lw=1)
                markers(ax, d["offsets"][h, v])
                ax.set_title(f"{heading}°  ·  {speed} cm/s", fontsize=10)
        if overlay:
            markers(ax, d["offsets"][:, v].mean())
            ax.set_title(f"{speed} cm/s")
    if overlay:
        axes[0, 1].legend(loc="upper left", bbox_to_anchor=(1, 1), title="Heading", frameon=False)
    for ax in axes.flat:
        ax.set_ylim(0, top)
        ax.grid(alpha=.2)
    method = f"Gaussian σ = {sigma_ms} ms" if sigma_ms else "unsmoothed"
    statistic = "Mean" if overlay else "Mean ± SEM"
    fig.suptitle(f"{title(d)}  ·  cluster {cluster}  ·  {statistic}, 30 trials per condition\n"
                 f"20 ms bins, {method}  ·  dashed line marks mean measured offset", fontsize=12)
    fig.supxlabel("Time from motion onset (s)")
    fig.supylabel("Firing rate (Hz)")
    return fig


def population(d, speed, view="corrected"):
    """Same row order and shared color limits at both speeds for each view."""
    v = d["speeds"].tolist().index(speed)
    matrix = view == "change"
    fig, axes = plt.subplots(1 if matrix else 4, 1 if matrix else 2, squeeze=False,
                             figsize=(7 if matrix else 12, 10), layout="constrained")
    if view in ("corrected", "change"):
        data = d[view]
        limit = np.max(abs(data)) or 1
        cmap, lo, hi, label = CHANGE, -limit, limit, "Change from baseline (Hz)"
    elif view == "normalized":
        peak = d["mean_hz"].max(axis=(1, 2, 3), keepdims=True)
        data = d["mean_hz"] / np.where(peak == 0, 1, peak)
        cmap, lo, hi, label = "viridis", 0, 1, "Fraction of unit peak"
    elif view == "raw":
        data = d["mean_hz"]
        cmap, lo, hi, label = "viridis", 0, max(1, data.max()), "Firing rate (Hz)"
    else:
        raise ValueError(view)
    n = len(d["ids"])
    ticks = np.unique(np.r_[0:n:10 if matrix else 20, n-1])
    for h, ax in enumerate(axes.flat):
        if matrix:
            panel = data[d["order"], :, v]
            extent = (-.5, 7.5, n-.5, -.5)
            ax.set_xticks(range(8), d["headings"])
        else:
            panel = data[d["order"], h, v, :]
            extent = (-1, 3, n-.5, -.5)
            ax.set_title(f"{d['headings'][h]}°", fontsize=11)
            markers(ax, d["offsets"][h, v], "black" if view == "corrected" else "white")
        image = ax.imshow(panel, origin="upper", extent=extent, aspect="auto", interpolation="nearest",
                          cmap=cmap, vmin=lo, vmax=hi)
        ax.set_yticks(ticks, d["plot_ids"][ticks], fontsize=8)
    fig.colorbar(image, ax=axes, label=label, shrink=.8)
    fig.supxlabel("Heading (degrees)" if matrix else "Time from motion onset (s)")
    fig.supylabel("Cluster ID, sorted by measured motion rate")
    subtitle = "Measured motion minus baseline" if matrix else label
    fig.suptitle(f"{title(d)}  ·  {speed} cm/s\n{subtitle}", fontsize=12)
    return fig
