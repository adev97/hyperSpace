# HyperSpace analysis

Run **`review_photodiode`** in MATLAB to read and review the m002 2026-09-25
ADC3 signal. It reads the original recording directly; no cached data or prior
steps are needed. Session paths and settings are at the top of the script.

The mouse faces **180 degrees**. Keep original stimulus headings in degrees.
Stimulus starts have been matched to photodiode transitions; PSTHs have not been run.

## Files

- `review_photodiode.m`: session settings, raw reading, cleanup, and plots.
- `fill_short_gaps_rf.m`: RF-equivalent internal-gap cleanup helper.
- `results/m002_20260925/photodiode/photodiode_review.png`: raw/cleaned comparison.
- `results/m002_20260925/photodiode/photodiode_review.mat`: cleaned sample mask,
  edit tables, counts, source path, settings, and raw data used in the plot.

## Cleanup

Reproduces the initial cleanup in RF mapping's
`AD_prepare_session4_photodiode.ipynb` and `Utils/ttl_utils.py:fill_short_gaps`:

1. HIGH means strictly greater than 2000 raw ADC counts.
2. Fill LOW gaps of 1 through 300 samples surrounded by HIGH samples.
3. Remove HIGH bursts of 1 through 300 samples surrounded by LOW samples.

At 30300.5 Hz, 300 samples equals 9.900827 ms. Leading/trailing runs and longer
runs remain unchanged. Cleanup spans the whole recording, so read-chunk
boundaries cannot affect it. Raw analog samples are untouched. The MAT file
contains both edit tables, with zero-based inclusive sample indices.

Expected result: 273366 raw transitions, 970 after filling 136198 LOW gaps,
and 968 after removing one 8-sample HIGH burst.

The raw/cleaned preview uses nominal sample-count time. The stimulus-start comparison uses recorded ADC timestamps minus the first timestamp. No transitions are trimmed or inferred.

## Trial duration statistics

The script reports mean and sample standard deviation (N-1) for the reviewed
480 HIGH/LOW trial pairs (runs 4:963; 23.570205 to 2903.249451 nominal ADC s).
Setup and terminal/cleanup periods are excluded by run position. No durations
are dropped based on proximity to 4 s or 2 s. Full run durations and the summary
are saved as `periodRuns` and `periodSummary` in `photodiode_review.mat`.


## Stimulus-start comparison

The last section of `review_photodiode.m` compares all 960 logged stationary/
motion starts plus the terminal edge with consecutive cleaned transitions.
It searches all complete sequences, checks HIGH/LOW polarity, and requires a
unique fit within 2 ms per event and 3 ms per interval after clock offset/drift
correction. It never inserts/deletes edges or forces ideal 4/2-second timing.

Saved ADC timestamps are read at all cleaned run boundaries and the final
sample. Timestamp order and sample-counter continuity are checked at these
landmarks; this is not a scan of every ADC timestamp. Initial black has no
optical onset and is excluded from the match. The constant clock offset cannot
independently identify constant display-to-photodiode latency.

Results are appended to `photodiode_review.mat` as `stimulusEvents`,
`clockComparison`, and `matchedTrials`; a single new figure,
`stimulus_start_comparison.png`, shows the alignment and residuals.
`matchedTrials` retains original stimulus headings, speeds, and IDs, and adds
measured stationary starts, motion starts, and motion offsets on the recorded
ADC timestamp clock. Mouse forward remains 180 degrees.

For this recording: first stationary = 23.568182193 ADC s; first motion =
27.567246019 ADC s; last motion offset = 2903.000263628 ADC s. A unique full
sequence matches, with -5.013 ppm clock drift, maximum residual 0.717080 ms,
RMS residual 0.118323 ms, and maximum interval residual 0.818946 ms.
Earlier sample-count-based durations/start times remain explicitly labeled
nominal; recorded timestamp time is the reference for the onset table.


## Motion-onset PSTHs

Run `make_motion_psths` after the timing review. It uses the 131 units with
KSLabel == good in session_05/neural/ProbeA/cluster_KSLabel.tsv, as selected
for consistency with RF mapping. It does not use the separate curated group list.

Both spike times and measured ADC3 motion onsets are in session-local ADC
seconds. Alignment is spike time minus that trial's measured motion onset;
no additional concatenation offset or display-clock fit is applied. The script
checks session identity/duration, every ADC TTL target landmark in this
recording, and 512 spread-out original spike rows before counting.

Settings: -1 to +3 s, 20 ms bins, no smoothing. Each heading/speed includes
all 30 trials, including zero-spike trials. Counts are divided by bin width
to obtain Hz, then averaged. Shading is SEM across trials. The two speeds
appear in separate columns with eight original-degree heading rows. Each unit
uses one common y scale. Mouse forward remains 180 degrees. Solid vertical
lines mark onset; dashed lines mark the mean measured motion offset per group.

Outputs under results/m002_20260925/motion_psths/:
- motion_psths.mat: unit IDs, per-trial counts, mean rates, SEM, bin edges,
  trial metadata, clock checks, and settings.
- units/unit_XXXX.png: one figure per selected unit.

The scalar NPZ metadata reader uses InputStream.read(), compatible with the
Java 8 runtime shipped with older MATLAB versions.

## Population heatmaps

The final plotting section of `make_motion_psths.m` uses saved mean rates,
without recounting PSTH bins. Spike times are read only to rank units by exact motion-block firing. For an isolated rerun, set `outDir` to the
motion_psths results folder and run only the Population heatmaps section.

Four PNGs are saved under motion_psths/heatmaps/: separate 90 and 180 cm/s
figures, each in Hz and unit-normalized form. Every figure has eight heading
panels, with all 131 units sorted high-to-low by pooled motion firing rate and time on x.
Raw Hz uses one shared color scale across all headings and both speeds.
Normalization divides each unit by its maximum over all headings, speeds,
and time bins (one denominator per unit). It does not subtract baseline or
normalize each panel separately. All-zero units remain zero. The 20 ms bins
are unchanged and unsmoothed. Normalization and row order are appended to the
existing motion_psths.mat as populationHeatmapSettings.


Heatmap sorting uses each unit's total spikes within the 480 measured motion
blocks divided by their total measured exposure. Blocks are half-open
[MotionOnsetADC_s, MotionOffsetADC_s); baseline and post-motion spikes do not
contribute. One high-to-low order is shared across all headings, both speeds,
and both Hz/normalized views. Raw Hz determines ranking, with cluster ID
breaking ties. The sorted rates, IDs, and exposure are saved in
populationHeatmapSettings inside motion_psths.mat.
