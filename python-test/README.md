# HyperSpace in Python

The two m002 recordings on 2026-09-25 use the same world-fixed stimulus design. The configuration selects the recording. All reusable calculations are functions in `hyperspace/`.

| Experiment | Sorted session | Start here |
| --- | --- | --- |
| Head-fixed | 05 | [Inspect cluster 493](notebooks/headfixed/03_unit_psths.ipynb) using the saved results |
| Freely moving | 02 | [Inspect candidate timing](notebooks/shared/02_trial_validation.ipynb) with `paradigm = "freely_moving"` |

**Session 02 has no validated match yet.** At the configured first run, 38 of 960 candidate intervals differed by over 3 ms before drift correction. The full fit failed the existing acceptance criteria. The diagnostic CSV is for investigation only. No freely moving PSTHs or tracked headings have been inferred.

## Notebook order

1. In [01_photodiode](notebooks/shared/01_photodiode.ipynb) and [02_trial_validation](notebooks/shared/02_trial_validation.ipynb), select the same paradigm in each first code cell. The default is `headfixed`. Set `rebuild = True` in 01 to reread the recording. If the fit fails, open 02 to inspect the candidate intervals. A passing fit requires a unique consecutive polarity match, less than 2 ms absolute event error and less than 3 ms interval error after clock correction.
2. In `notebooks/headfixed/`, run 03 for unit PSTHs, 04 for the population, and 05 for heading tuning. In `notebooks/freely_moving/`, 03 reviews tracking, 04 and 05 use validated world-coordinate trials, and 06 and 07 add head direction and animal speed. Tracking is optional for world-coordinate PSTHs.
3. [Compare populations](notebooks/comparisons/headfixed_vs_freely_moving.ipynb) by stimulus speed and world heading once both sessions have passed timing checks. No correspondence between individual units is assumed.

## Files and reference frames

- `config/{headfixed,freely_moving}/m002_20260925.json` selects session paths, IDs and checks. The original head-fixed configuration defaults to headfixed for compatibility with saved checkpoints. Set `"paradigm": "freely_moving"` explicitly for mobile sessions and omit `mouse_facing_deg`.
- `results/<paradigm>/<session name>/` holds timing.npz, runs.csv, durations.csv, events.csv, matched_trials.csv, psth.npz and figures. The optional diagnostic candidate_edges.csv uses the configured first run. All results are ignored by Git. Use a distinct name for each new recording within a paradigm. Reserve `results/comparisons/` for cross-session exports.
- `session.py` resolves paths and loads results. `stimulus.py` reads the display log. `photodiode.py` cleans ADC3 and matches trials. `spikes.py` validates spike clocks and source rows. `psth.py`, `statistics.py`, `tuning.py` and `plots.py` compute and display responses.
- `Heading_deg` always means the logged world heading. Only the head-fixed recording uses a constant 180° mouse heading. `coordinates.py` wraps world heading minus calibrated head direction to [−180°, 180°). Both angles must share a zero and sign convention.
- `behavior.py` expects a separately synchronized `tracking_adc.csv` in the freely moving session output folder. Supply increasing session-local `ADCElapsed_s`, calibrated `HeadDirection_deg` (missing for invalid samples), and optionally `AnimalSpeed_cm_s`. The raw Motive clock and arena orientation have not been calibrated here. Notebook 06 computes `Egocentric_deg` for each valid motion sample without filling gaps or overwriting `Heading_deg`.

## Running locally

Use an existing Jupyter kernel with NumPy, SciPy, pandas and Matplotlib, or run these commands in PowerShell from `hyperSpace\python-test`. Keeping the environment on the local machine avoids loading thousands of package files over the shared drive.

```powershell
$envDir = Join-Path $env:LOCALAPPDATA 'venvs\hyperspace'
py -3 -m venv $envDir
$py = Join-Path $envDir 'Scripts\python.exe'
& $py -m pip install -r requirements.txt
& $py -m jupyterlab
```

Each notebook runs in a fresh kernel. The notebooks read saved files when available. To rerun the raw analysis, set `rebuild = True` in 01 and then the unit PSTH notebook, or run the batch commands below. Restart kernels after editing imported modules. Recompute unit PSTHs whenever timing or spike inputs change. The configuration is checked on load, but changes to source files at the same paths are not detected automatically.

### Batch runs

The local `py -3` interpreter worked for these commands. If using the environment above, replace `py -3` with `& $py`.

```powershell
py -3 run.py timing
py -3 run.py psth
py -3 run.py figures --cluster 493
# Review free-session timing only. This stops on a failed match.
py -3 run.py timing --config config/freely_moving/m002_20260925.json
```

- `py -3 run.py figures --all-units` redraws from saved data, including 393 unit PNGs. The default draws the highest-ranked unit, the timing figures, heading compass and all eight population views.
- `py -3 run.py all --all-units` recomputes and exports the complete session. Repeating a stage replaces its Python outputs.
- `py -3 -m unittest discover -s tests -v` checks cleanup boundaries, ambiguous alignment, half-open counts, silent trials and smoothing edges.
- `py -3 compare_matlab.py` checks the current session against the local, Git-ignored reference. This optional check requires the reference on R:. It is unavailable in a fresh clone without that file.

### Reading the arrays

- `counts[unit, trial, bin]` uses the original KSLabel good-unit order, matched trial order and 200 unsmoothed 20 ms bins from −1 to +3 seconds. The baseline is the first 50 bins. Zero-spike trials contribute to the mean and SEM.
- `mean_hz`, `sem_hz`, `corrected` and `corrected_sem` use **unit × heading × speed × bin**. `change` and `change_sem` omit the time dimension. Change is the measured motion rate minus that trial’s baseline, averaged over repeats.
- `ids` identifies source rows. `order` contains zero-based row indices sorted by pooled measured motion rate. `plot_ids` and `pooled` are already in display order. Normalization uses one peak per unit across all conditions. The 40 ms Gaussian affects only the displayed overlay.

## Validation and scope

For **m002, session 05, ProbeA**, all 93,020,560 cleaned states, edit intervals, 961 event sample indices and recorded times, 480 trial timing rows, 131 unit IDs and 12,576,000 spike counts matched the MATLAB reference exactly. Means, SEMs, baseline changes, exact motion rates and heatmap ordering matched as well. The fitted event residuals differed by at most 1.37 × 10⁻⁹ ms. The existing MATLAB PSTH file lacked the baseline arrays, so the reference includes the original MATLAB ranking and baseline calculations run in memory on the saved counts and source spikes.

**Before using another protocol**, check the display log. SciPy exposes the MATLAB phase table as an opaque object. This port uses numeric trial fields and the terminal event, verifies consecutive phase IDs and offsets, and assumes stationary HIGH then motion LOW. Those polarities matched all 961 MATLAB events here. It cannot independently check every phase-table flag. The opaque text field `Condition` is omitted from the CSV. Trial IDs, block IDs, headings and speeds remain available.
