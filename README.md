[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Masque999/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Masque999/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

Entry for the make.fun bounty
`u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08`.

`main.py` (Python 3.13, standard library only) reads one UTF-8 JSON line
per case from `MAKEFUN_INPUT_DIR` (default `/input`) —
`{"timestamps": [...], "values": [...]}` — and writes one UTF-8 JSON line
per case to `MAKEFUN_OUTPUT_DIR` (default `/output`) —
`{"label": ..., "onset_time": ...}`.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`. For a change, `onset_time` is the estimated time the
baseline first departs; otherwise it is `null`.

## Method

1. **Active vs inactive.** A 1-D 2-means split of the log-amplitudes
   separates inactive "floor" readings (the lowest tight cluster, near
   zero) from active readings. Isolated low readings flanked by active
   readings count as active glitches.
2. **Insufficient data.** Fewer than 15 active readings, or an active
   span under 14 days, is `insufficient_data` (rules A/B).
3. **Change point.** Active log-values are binned in time (with a median
   filter and restart-transient suppression) and every split is scored
   with prefix sums (constant before, constant-or-linear after). A split
   only counts as a confirmed change when at least 6 readings spanning
   10 days precede it and at least 7 readings spanning 14 days follow
   it; a real departure that cannot be confirmed (a 2–5 reading tail, a
   7–14 day post span, a thin pre segment) is `insufficient_data`, never
   a guessed label (rule C and the ambiguous zone).
4. **Shape.** A peak that recovers at least halfway toward the baseline
   is a spike; an end level clearly above the baseline that is still
   rising at the end is a sustained rise; an end level clearly above the
   baseline that has levelled off is a step; otherwise there is no change.
5. **Onset.** Refined by walking back from the split through time bins
   until the binned level drops to the baseline, so gradual rises are
   dated at their departure, not at their steepest point.

Deterministic: no randomness, no clock, no network. Only the output
directory is written, and each output is read back and verified.

## Local check

The 8 public examples in the kit pass the kit checker (`8/8`):

```sh
MAKEFUN_INPUT_DIR=<kit>/examples/input MAKEFUN_OUTPUT_DIR=/tmp/out \
  python3 main.py
```
