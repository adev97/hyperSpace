"""Run from python-test. Use --all-units to export all 393 individual figures."""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from hyperspace import plots
from hyperspace.photodiode import review
from hyperspace.psth import compute
from hyperspace.session import DEFAULT, read_results, session


def save(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=140)
    plt.close(fig)


def export(c, cluster=None, all_units=False):
    out = c.output / "figures"
    timing = read_results(c, "timing")
    save(plots.review_figure(timing), out / "photodiode_review.png")
    save(plots.clock_figure(timing), out / "stimulus_start_comparison.png")
    d = read_results(c, "psth")
    save(plots.compass(), out / "heading_colors.png")
    for speed in d["speeds"]:
        for view in ["raw", "normalized", "corrected", "change"]:
            save(plots.population(d, speed, view), out / "heatmaps" / f"{view}_{speed}_cm_s.png")
    selected = d["ids"] if all_units else [d["plot_ids"][0] if cluster is None else cluster]
    for uid in selected:
        folder = out / "units" / f"{uid:04d}"
        save(plots.unit(d, uid, overlay=False), folder / "psth.png")
        save(plots.unit(d, uid), folder / "overlay.png")
        save(plots.unit(d, uid, sigma_ms=40), folder / "gaussian.png")
    print(f"Saved timing, population and {len(selected)} unit set(s) in {out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["timing", "psth", "figures", "all"])
    parser.add_argument("--config", default=DEFAULT)
    units = parser.add_mutually_exclusive_group()
    units.add_argument("--cluster", type=int, help="One good cluster ID (default highest motion rate)")
    units.add_argument("--all-units", action="store_true")
    args = parser.parse_args()
    c = session(args.config)
    if args.stage in ("timing", "all"):
        review(c)
    if args.stage in ("psth", "all"):
        compute(c)
    if args.stage in ("figures", "all"):
        export(c, args.cluster, args.all_units)
