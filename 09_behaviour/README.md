# 09 - Behaviour

Locomotor behaviour of 24-month-old fish, one fish per 5-minute video recorded
at 240 frames per second and tracked with idtracker.ai.

| Script | What it does |
|---|---|
| `00_idtracker_parameters.py` | Reads the idtracker.ai trajectory files (`.npy`) and writes the frame rate, frame count, body length, source video folder and untracked fraction of every recording to `data/behaviour/tracking_parameters.csv` |
| `01_behaviour.Rmd` | Cleans the trajectories, computes locomotor metrics and compares treatments |
| `as_run/` | The original analysis (see below) |

## Recordings

Fish were filmed on two days. On the first day (video folder
`longitudinal_block_1`) GLC and GLF fish were filmed alternately in fish ID
order, giving 11 GLC and 8 GLF recordings with balanced time of day. On the
second day (`longi_block_1_WT_Tank_2`) ten GLC fish from a second tank were
filmed, and tracking failed on up to 45% of frames. The analysis uses the
first day only (`include` in `data/behaviour/recording_log.csv`).

Recording times are those noted at filming, assigned in fish ID order within
each day.

## Processing

Per recording, the first 60 s are discarded; frames implying a speed above
1,000 mm/s are treated as tracking errors and removed; positions are
summarised as medians within 0.1 s bins, and bins with fewer than half their
frames tracked are missing. Speed, acceleration and turning are computed from
the binned track. Calibration is 3 pixels per mm (arena diameter 235 mm).

Metrics are total distance, mean speed while moving, peak speed and peak
acceleration (99th percentiles), mean acceleration, time moving (speed above
5 mm/s), path straightness, thigmotaxis (time within 20 mm of the wall) and
median angular velocity while moving. Each is compared between treatments by
linear regression with Benjamini-Hochberg correction across metrics, with
sensitivity analyses adjusting for recording time and excluding recordings
missing more than 10% of bins.

Treatment is the label recorded for each video. Video fish cannot be linked
to genotyped fin clips.

Inputs: `data/behaviour/tracking/*.csv` (x-y positions exported from
idtracker.ai), `data/behaviour/recording_log.csv`,
`data/behaviour/tracking_parameters.csv`.
Outputs: `results/tables/behaviour_metrics.csv`, `behaviour_tests.csv`,
`behaviour_tests_sensitivity.csv`; panel `panel_behaviour`.

## as_run

The original analysis, kept for reference.

- `idtrackerai_trajectories_DND1.ipynb` loads the idtracker.ai trajectories
  with trajectorytools and plots them (outputs removed).
- `DnD_1_Behaviour_idtrackerai_script.Rmd` and `analysing_AI.R` compute and
  compare the metrics.

Known issues, corrected in `01_behaviour.Rmd`:

1. Speeds and accelerations assumed 30 frames per second. The videos were
   recorded at 240 frames per second, so speeds were 8-fold and
   accelerations 64-fold too low.
2. Recording day and time were assigned to files in alphabetical order
   (GA_1_2, ..., WT_10_19, WT_11_20, WT_11_21, ...), which does not match
   the order of filming. Second-day fish were therefore mixed with first-day
   fish.
3. Speed and acceleration were taken frame to frame from raw positions, so
   maxima reflected tracking errors and jitter rather than swimming.
