# Vibration Trend Classification and Onset Estimation

Entry for the make.fun bounty
[Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
($20, winner-take-all).

<!-- At repo creation, add the competition's 3 live make.fun badges here. -->

## What it does

`main.py` (Python 3.13, stdlib only) reads one JSON line
`{"timestamps": [...], "values": [...]}` per `.in` file from
`MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line
`{"label": ..., "onset_time": ...}` per `.out` file to
`MAKEFUN_OUTPUT_DIR` (default `/output`). Labels: `sustained_rise`,
`step_stable`, `spike_recovery`, `no_change`, `insufficient_data`.

## Approach (all in log10 space, medians throughout)

1. **Floor/active split** — the biggest gap in the sorted log values;
   accepted when the low cluster is time-interleaved with the rest or
   >=5x below it (a step's lower level is neither). A smaller gap
   (0.15–0.45 dex) is accepted only when interleaved.
2. **Rules A/B** — <15 active readings or an active span <14 days is
   `insufficient_data`.
3. **Departure scan** — baseline = 40th percentile of the first active
   readings (transient outliers above the window median dropped first);
   noise = max(median successive log-difference, MAD), which catches a
   slow baseline wander / weekly cycle. A departure is the first reading
   above baseline + max(0.05 dex, 3x noise) (capped at 0.15 dex) that is
   sustained: the level stays up 7–14 days later, or it is a contiguous
   multi-day burst (a short spike). The check is time-capped so a later
   unrelated change cannot make a restart transient look sustained.
   Onset = midpoint between the last at-baseline reading and the first
   departed one.
4. **Confirmation** — a departure with <6 pre-onset readings or <10 days
   before it is skipped for a later one; one with <7 readings or <14 days
   after it is `insufficient_data` (rule C), unless the tail decays back
   to baseline (a transient). A tail-only departure of 2–5 elevated
   readings at the very end is also `insufficient_data` (rule C).
5. **Shape** — post-onset level returning to baseline after a large peak
   is `spike_recovery`; a fast climb to a flat plateau is `step_stable`;
   a level that keeps climbing is `sustained_rise`.

Deterministic: no randomness, no clock, no I/O besides the case files.
Runs all 8 dev cases in ~0.04 s total (cap is 1.2 s per case).

## Verification

- Kit grader (`grade-local --driver process`): **100/100, 8/8 dev
  cases pass**, L1 regrade reproduced byte for byte.
- 59 generated synthetic cases (steps, rises, spikes, no-change with
  transients/cycles/floor periods, rules A/B/C): 46/59 pass. Known
  limits: a slow linear rise's onset is detected late by
  (threshold/slope) days, and a step smaller than ~3x the local noise is
  near the detection limit.

## Run

```sh
MAKEFUN_INPUT_DIR=/path/to/in MAKEFUN_OUTPUT_DIR=/path/to/out python3 main.py
```
