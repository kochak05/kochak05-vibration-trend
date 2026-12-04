[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/kochak05/kochak05-vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/kochak05/kochak05-vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend

`main.py` reads an irregularly sampled vibration series and classifies its
underlying trend, estimating the start of any lasting or temporary change.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data` (rules A/B/C in the bounty brief). It first removes
the low inactive floor readings, ignores isolated sensor glitches, then
finds the changepoint with a flat/flat search, a flat/flat/flat spike
search, and a flat-then-linear rise search, with the onset taken from a
threshold crossing (step/spike) or the median of three onset estimates
(rise).

## Run

```sh
MAKEFUN_INPUT_DIR=examples/input MAKEFUN_OUTPUT_DIR=out python3 main.py
```

Python 3.13, standard library only. Deterministic, O(n).
