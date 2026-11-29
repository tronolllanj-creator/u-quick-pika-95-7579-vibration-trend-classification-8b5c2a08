# Vibration Trend Classification & Change Onset Estimation

[![make.fun badge](https://img.shields.io/badge/make.fun-u--quick--pika--95--7579--vibration--trend--classification--8b5c2a08-blue)](https://make.fun/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

This entry classifies irregularly sampled vibration time-series data into five distinct trend categories and precisely estimates the onset timestamp of any detected state change.

## Five Classification Labels

1. **sustained_rise**: The baseline keeps rising through the end of the series.
2. **step_stable**: The baseline moves to a persistent higher plateau and stays there.
3. **spike_recovery**: A genuine multi-reading, multi-day elevation peaks and then recovers toward the earlier baseline.
4. **no_change**: The baseline stays essentially unchanged, including negligible drift.
5. **insufficient_data**: Too few active readings, too short an active span, or a clear departure only at the very end (rules A, B and C).

## Algorithm Highlights

* **Floor separation**: Partitions the signal baseline from high-frequency noise and background hum using robust percentile-based thresholds.
* **Glitch removal**: Filters out isolated spurious dropouts and erroneous single-point sensor artifacts.
* **Insufficient-data rules A/B**: Enforces strict minimum point-count and time-span criteria to short-circuit analysis on sparse series.
* **Spike detection with recovery**: Identifies transient excursions exceeding dynamic amplitude envelopes and verifies subsequent return to baseline.
* **Step/rise split with backward-walk onset**: Separates abrupt level shifts from gradual trends, tracing back from the detection point to pinpoint the exact onset.
* **Tail rule C**: Applies specialized heuristic handling for terminal observations to prevent false change classifications near the end of the series.

## Local Execution

The script is written in **Python 3.13** using **standard library only, deterministic**. It is fully **deterministic** and requires **no network access**.

Set the input and output directory environment variables and run your script:

```bash
export MAKEFUN_INPUT_DIR="./input"
export MAKEFUN_OUTPUT_DIR="./output"
python main.py
```

- `MAKEFUN_INPUT_DIR`: Directory containing the input CSV/JSON vibration series.
- `MAKEFUN_OUTPUT_DIR`: Directory where classification results and onset estimates will be written.

## Repository

[tronolllanj-creator/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://github.com/tronolllanj-creator/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
