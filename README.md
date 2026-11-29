# Vibro Trend — Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/velour-willow471/vibro-trend-u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/velour-willow471/vibro-trend-u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

A classifier for vibration sensor time series, built for the make.fun
competition
[`u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08`](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).
Given a series of timestamps (elapsed days) and vibration readings, it
decides whether the trend changed and, if so, how and when:

- `sustained_rise` — the baseline keeps rising through the end
- `step_stable` — a persistent step up to a higher plateau
- `spike_recovery` — a multi-day elevation that then recovers
- `no_change` — essentially unchanged
- `insufficient_data` — too few active readings, too short a span, or a
  change that cannot be confirmed (rules A/B/C of the brief)

## Files

- `main.py` — the whole entry: reads one JSON line
  `{"timestamps": [...], "values": [...]}` from
  `$MAKEFUN_INPUT_DIR/<id>.in` and writes one JSON line
  `{"label": ..., "onset_time": ...}` to `$MAKEFUN_OUTPUT_DIR/<id>.out`.
  Python 3 standard library only, no third-party code.

## Method

1. **Floor split.** In log space the series is usually bimodal: inactive
   periods log a low floor far below the operating level. The split is the
   largest gap between consecutive sorted log-values, accepted as a floor
   only when the gap is wide, the operating cluster is substantial, and
   the low side looks like a floor (tiny next to the operating level, or
   interleaved in time with operating readings so it cannot be a
   pre-step baseline). This keeps a genuine ≥3.3× step from being
   mistaken for a floor.
2. **Glitch removal.** A 3-point median filter on the log values kills
   isolated one-reading glitches; glitches still count as active
   readings for the brief's rule A.
3. **Insufficient-data rules.** Rule A (fewer than 15 active readings),
   rule B (active span under 14 days), and confirmability of a change
   (≥6 readings spanning ≥10 days before onset, ≥7 readings spanning
   ≥14 days after) are applied exactly as the brief states. A clear
   departure with only 2–5 elevated readings at the very end (rule C)
   is also insufficient.
4. **Departure detection.** The baseline is the median level of the
   first 10 days; the threshold is `max(0.10, 2.5 × noise)` in log
   units, where noise is the larger of the successive-difference noise
   and a trimmed MAD, so it absorbs both fast jitter and slow baseline
   wander but not a brief restart transient. A departure needs either a
   run of ≥6 elevated readings spanning ≥2 days, or a level that stays
   up in the nearest window afterwards. A brief blip that returns to
   baseline is rejected.
5. **Shape.** After onset, the label comes from the median-filtered
   levels: recovered toward baseline → `spike_recovery`; still rising
   well past the settled post-onset level → `sustained_rise`; otherwise
   a persistent plateau → `step_stable`. Onset is the midpoint between
   the last pre-departure and first departed active readings; for a
   sustained rise it is refined to where the climb actually steepens,
   so a slow pre-rise drift is not mistaken for the onset.

## Run

```sh
mkdir -p in out
# put <id>.in in ./in, then:
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3 main.py
```

## Verification

- Passes **8/8** of the competition's public dev examples with the
  kit's own checker (`examples/reference/checker/main.ts`):
  `sustained_rise`, `no_change`, `insufficient_data`, `step_stable`
  (×2), `spike_recovery`, and two more `no_change` cases, all with
  onsets inside the checker's ±4-day bracket.
- Deterministic: repeated runs write byte-identical outputs.
- Fast: ~0.05 s per dev case; a synthetic 30,000-reading series
  (step and sustained rise) runs in ~0.2 s, well under the 1.2 s
  per-case cap.
