"""Vibration trend classification and onset estimation.

Reads one JSON line {"timestamps": [...], "values": [...]} from a .in file
in MAKEFUN_INPUT_DIR and writes one JSON line {"label": ..., "onset_time": ...}
to the matching .out file in MAKEFUN_OUTPUT_DIR.

Method (standard library only):
  1. Split off inactive "floor" readings: in log space the series is usually
     bimodal (a low floor cluster far below the operating level). The split is
     the largest gap between consecutive sorted log-values, accepted as a floor
     only when the gap is wide and the low side is a real floor (tiny compared
     with the operating level, or interleaved in time with operating readings).
  2. Work on the active readings in log space, with a 3-point median filter
     to kill isolated glitches.
  3. Apply the brief's insufficient-data rules A/B/C exactly (active count,
     active span, confirmability of a change).
  4. Find the first sustained upward departure from the early baseline:
     a run of elevated readings, or a level that stays up afterwards.
     A brief blip that returns to baseline (restart transient) is rejected.
  5. Shape after onset decides the label: still rising at the end ->
     sustained_rise; recovered toward baseline -> spike_recovery; else a
     persistent higher plateau -> step_stable. Onset is the midpoint between
     the last pre-departure and first departed active readings; for a
     sustained rise it is refined to where the climb actually steepens,
     so a slow pre-rise drift is not mistaken for the onset.
"""

import json
import math
import os
import sys

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")

# --- small statistics helpers (no third-party code) -----------------------

def median(xs):
    ys = sorted(xs)
    n = len(ys)
    if n == 0:
        return 0.0
    mid = n // 2
    if n % 2:
        return ys[mid]
    return 0.5 * (ys[mid - 1] + ys[mid])


# --- floor / active split --------------------------------------------------

def split_floor(times, values):
    """Return the indices of the ACTIVE readings.

    values are positive. In log space find the largest gap between
    consecutive sorted values; the readings below it are the floor
    cluster when the gap is wide, the operating cluster is substantial,
    and the low side looks like a floor (far below operating, or
    interleaved in time with operating readings so it cannot be a
    pre-step baseline).
    """
    n = len(values)
    logs = [math.log(v) for v in values]
    order = sorted(range(n), key=lambda i: logs[i])
    best_gap = 0.0
    best_k = -1
    for k in range(n - 1):
        gap = logs[order[k + 1]] - logs[order[k]]
        if gap > best_gap:
            best_gap = gap
            best_k = k
    if best_k < 0 or math.exp(best_gap) < 1.5:
        return list(range(n))
    low_idx = order[:best_k + 1]
    high_idx = order[best_k + 1:]
    if len(low_idx) < 2:
        return list(range(n))
    if len(high_idx) < 0.20 * n:
        return list(range(n))
    low_max = max(values[i] for i in low_idx)
    high_min = min(values[i] for i in high_idx)
    ratio = low_max / high_min
    t_low = [times[i] for i in low_idx]
    t_high = [times[i] for i in high_idx]
    interleaved = (min(t_high) < max(t_low)) and (max(t_high) > min(t_low))
    if ratio < 0.30 or interleaved:
        return sorted(high_idx)
    return list(range(n))


def median_filter3(xs):
    """3-point running median; kills isolated one-reading glitches."""
    n = len(xs)
    out = []
    for i in range(n):
        lo = xs[i - 1] if i > 0 else xs[i]
        hi = xs[i + 1] if i < n - 1 else xs[i]
        out.append(median([lo, xs[i], hi]))
    return out


# --- classification ---------------------------------------------------------

def classify(times, values):
    n = len(times)
    if n == 0:
        return "insufficient_data", None
    active = split_floor(times, values)
    ta = [times[i] for i in active]
    va = [values[i] for i in active]
    la = [math.log(v) for v in va]
    fa = median_filter3(la)
    m = len(ta)

    # Rule A: fewer than 15 active readings.
    if m < 15:
        return "insufficient_data", None
    # Rule B: active readings span less than 14 days.
    if ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None

    # Early baseline: first 10 days, at least 6 readings.
    pre_idx = [i for i in range(m) if ta[i] < ta[0] + 10.0]
    if len(pre_idx) < 6:
        pre_idx = list(range(min(6, m)))
    pre_fa = [fa[i] for i in pre_idx]
    base = median(pre_fa)
    # Noise must absorb both fast jitter and slow baseline wander, but not
    # a brief transient: the larger of the successive-difference noise and
    # a trimmed MAD (top quarter of deviations dropped).
    diffs = [abs(fa[i + 1] - fa[i]) for i in pre_idx[:-1]]
    noise_diff = median(diffs) / 0.954 if diffs else 0.0
    devs = sorted(abs(x - base) for x in pre_fa)
    trimmed = devs[: max(1, (3 * len(devs)) // 4)]
    noise_mad = median(trimmed) / 0.6745 if trimmed else 0.0
    noise = max(noise_diff, noise_mad)
    if noise <= 0.0:
        noise = 0.02
    thresh = max(0.10, 2.5 * noise)

    def level_after(i, days_lo, days_hi):
        """Median filtered level in (ta[i]+days_lo, ta[i]+days_hi]; None if empty."""
        seg = [fa[j] for j in range(i + 1, m)
               if days_lo < ta[j] - ta[i] <= days_hi]
        return (median(seg), len(seg)) if seg else (None, 0)

    def next_median(i, count):
        seg = fa[i + 1:i + 1 + count]
        return (median(seg), len(seg)) if seg else (None, 0)

    # Scan for the first sustained upward departure.
    onset_i = -1
    for i in range(m):
        if fa[i] <= base + thresh:
            continue
        # need a real baseline before the change
        if i < 6 or ta[i] - ta[0] < 10.0:
            continue
        # (a) a run of elevated readings: >=6 above the full threshold,
        #     spanning >=2 days
        above = 0
        below = 0
        j = i
        while j < m and below <= 1:
            if fa[j] > base + thresh:
                above += 1
            else:
                below += 1
            j += 1
        run_ok = above >= 6 and (ta[j - 1] - ta[i]) >= 2.0
        # (b) the level stays up afterwards (needs real readings to judge).
        # Check the nearest window first: a window reaching past a LATER
        # real change would validate a noise candidate sitting just before it.
        stay, stay_n = level_after(i, 0.0, 3.0)
        if stay is None or stay_n < 3:
            stay, stay_n = level_after(i, 1.0, 7.0)
        if stay is None or stay_n < 3:
            stay, stay_n = level_after(i, 5.0, 25.0)
        if stay is None or stay_n < 3:
            stay, stay_n = next_median(i, 15)
        stay_ok = (stay is not None and stay_n >= 3
                   and stay > base + thresh)
        if not (run_ok or stay_ok):
            continue
        onset_t = 0.5 * (ta[i - 1] + ta[i]) if i > 0 else ta[0]
        pre_n = sum(1 for t in ta if t < onset_t)
        pre_span = (max([t for t in ta if t < onset_t], default=ta[0]) - ta[0]
                    if pre_n else 0.0)
        post = [t for t in ta if t >= onset_t]
        post_span = (ta[-1] - post[0]) if post else 0.0
        if pre_n < 6 or pre_span < 10.0 or len(post) < 7 or post_span < 14.0:
            return "insufficient_data", None
        onset_i = i
        break

    if onset_i < 0:
        # Rule C: a clear upward departure only at the very end, with just
        # 2-5 elevated readings, is not enough to judge.
        tail = 0
        j = m - 1
        while j >= 0 and fa[j] > base + thresh:
            tail += 1
            j -= 1
        if 2 <= tail <= 5:
            seg = fa[m - tail:]
            if median(seg) > base + max(0.15, 1.5 * thresh):
                return "insufficient_data", None
        return "no_change", None

    onset_t = 0.5 * (ta[onset_i - 1] + ta[onset_i]) if onset_i > 0 else ta[0]

    # Shape after onset, from the median-filtered levels (not the smoothed
    # series: a brief spike is diluted by a 7-day rolling median).
    post_fa = [fa[i] for i in range(m) if ta[i] >= onset_t]
    top = sorted(post_fa, reverse=True)[:5]
    peak = median(top) if top else base
    late = [fa[i] for i in range(m) if ta[i] >= ta[-1] - 10.0]
    if len(late) < 3:
        late = fa[-5:]
    end_level = median(late) if late else peak

    def settled(lo, hi):
        seg = [fa[i] for i in range(m) if onset_t + lo <= ta[i] <= onset_t + hi]
        return seg

    early = settled(10.0, 21.0)
    if len(early) < 3:
        early = settled(7.0, 14.0)
    if len(early) < 3:
        early = settled(0.0, 7.0)
    early_post = median(early) if early else peak

    if end_level - base < 0.5 * (peak - base):
        return "spike_recovery", onset_t
    if end_level - early_post > 0.35:
        # refine the onset: where the climb actually steepens, so a slow
        # pre-rise drift is not mistaken for the onset. Smoothed with a
        # 7-day running mean of the (already median-filtered) levels, via
        # prefix sums so it stays O(n) even at n=30000.
        prefix = [0.0]
        for x in fa:
            prefix.append(prefix[-1] + x)
        smooth = []
        lo_ptr = 0
        hi_ptr = 0
        for i in range(m):
            while hi_ptr < m and ta[hi_ptr] <= ta[i] + 7.0:
                hi_ptr += 1
            while lo_ptr < m and ta[lo_ptr] < ta[i] - 7.0:
                lo_ptr += 1
            cnt = hi_ptr - lo_ptr
            smooth.append((prefix[hi_ptr] - prefix[lo_ptr]) / cnt
                          if cnt else fa[i])
        slopes = []
        j0 = 0
        j1 = 0
        for i in range(m):
            while j0 < i and ta[j0] < ta[i] - 7.0:
                j0 += 1
            if j1 < i:
                j1 = i
            while j1 < m - 1 and ta[j1 + 1] <= ta[i] + 7.0:
                j1 += 1
            span = ta[j1] - ta[j0]
            slopes.append((smooth[j1] - smooth[j0]) / span if span > 0 else 0.0)
        post_slopes = [slopes[i] for i in range(m) if ta[i] >= onset_t]
        max_sl = max(post_slopes) if post_slopes else 0.0
        if max_sl > 0.0:
            bar = 0.5 * max_sl
            run = 0
            for i in range(m):
                if ta[i] < onset_t - 10.0 or ta[i] > onset_t + 30.0:
                    run = 0
                    continue
                if slopes[i] > bar:
                    run += 1
                    if run >= 3:
                        onset_t = ta[i - 2]
                        break
                else:
                    run = 0
        return "sustained_rise", onset_t
    return "step_stable", onset_t


# --- entry point ------------------------------------------------------------

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    ins = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    if not ins:
        sys.stderr.write("no .in file in %s\n" % in_dir)
        return 1
    in_path = os.path.join(in_dir, sorted(ins)[0])
    stem = os.path.basename(in_path)[:-3]
    with open(in_path, "r", encoding="utf-8") as fh:
        data = json.loads(fh.read())
    times = [float(x) for x in data["timestamps"]]
    values = [float(x) for x in data["values"]]
    label, onset = classify(times, values)
    if onset is not None:
        onset = min(max(onset, times[0]), times[-1])
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, stem + ".out")
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(json.dumps({"label": label, "onset_time": onset}) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
