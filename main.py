"""Vibration trend classification and onset estimation.

Reads one UTF-8 JSON line per case from MAKEFUN_INPUT_DIR (default /input):
{"timestamps": [...], "values": [...]} and writes one UTF-8 JSON line per case
to MAKEFUN_OUTPUT_DIR (default /output): {"label": ..., "onset_time": ...}.

Method (standard library only, deterministic, no clock, no network):
  1. Separate inactive "floor" readings from active readings with a
     bottom-up log-gap split (the floor is the lowest tight cluster, far
     below the active level). Isolated low readings flanked by active
     readings count as active glitches.
  2. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, mean insufficient_data.
  3. Bin the active log-values in time and scan every split for the best
     change point (constant before, constant-or-linear after) using prefix
     sums. A split only counts as a confirmed change when at least 6
     readings spanning 10 days precede it and at least 7 readings spanning
     14 days follow it; a real departure that cannot be confirmed (a
     2-5 reading tail, a 7-14 day post span, a thin pre segment) is
     insufficient_data, never a guessed label.
  4. Shape from the confirmed split: a peak that recovers at least halfway
     toward the baseline is a spike; an end level clearly above the
     baseline that is still rising at the end is a sustained rise; an end
     level clearly above the baseline that has levelled off is a step.
     Otherwise there is no change.
  5. Onset is refined by walking back from the split through time bins
     until the binned level drops to the baseline, so gradual rises are
     dated at their departure, not at their steepest point.
"""

import bisect
import json
import math
import os
import sys

LABELS_CHANGE = ("sustained_rise", "step_stable", "spike_recovery")

# A change must lift the level by at least this much (log10) to count.
JUMP_LOG = 0.07
# A spike peak must clear the baseline by at least this much (log10).
# It sits above the largest recurring-operating-level ratio, so a switch
# between operating levels is never mistaken for a spike.
PEAK_LOG = 0.20
# Fraction of the peak-to-baseline gap that must be recovered for a spike.
RECOVER_FRAC = 0.5
# The binned level must exceed baseline + this (log10) to count as departed.
DEPART_LOG = 0.05
# A post segment still counts as rising when its last 30% climbs this much.
LATE_RISE_LOG = 0.04


def _median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def _quantile(xs, q):
    s = sorted(xs)
    if not s:
        return 0.0
    pos = q * (len(s) - 1)
    lo = int(pos)
    hi = min(len(s) - 1, lo + 1)
    return s[lo] + (s[hi] - s[lo]) * (pos - lo)


def _tail_check(ta, ya):
    """Rule C: a clear upward departure only at the very end, with 2-5
    elevated active readings, is insufficient data. A lone elevated
    reading is a glitch; six or more is a candidate real change for the
    main scan to judge. The elevation must clear the highest level the
    series reached before (so a switch to a recurring upper operating
    level does not count)."""
    n = len(ta)
    if n < 8:
        return False
    last_t = ta[-1]
    pre = [y for t, y in zip(ta, ya) if t <= last_t - 7.0]
    if len(pre) < 6:
        pre = ya[:-5]
    if len(pre) < 6:
        return False
    thr = _quantile(pre, 0.95) + 0.05
    j = n - 1
    m = 0
    skips = 0
    while j >= 0 and m < 6:
        if ya[j] > thr:
            m += 1
            j -= 1
        elif skips < 1:
            skips += 1
            j -= 1
        else:
            break
    return 2 <= m <= 5


def _is_tail_only(ta, ya, pi, pre_med):
    """True when a confirmed-looking split is really just a tail: only
    two to five readings in the post segment are clearly elevated, and
    they all sit in its last third, while the early and middle thirds
    sit at the baseline. A genuine rise, step or spike elevates earlier
    readings too or has more elevated readings."""
    post_t = ta[pi:]
    post_y = ya[pi:]
    if len(post_t) < 7:
        return False
    span = post_t[-1] - post_t[0]
    if span <= 0:
        return False
    t0 = post_t[0]
    elev = [t for t, y in zip(post_t, post_y) if y > pre_med + 0.15]
    if not (2 <= len(elev) <= 5):
        return False
    if any(t < t0 + (2.0 / 3.0) * span for t in elev):
        return False

    def seg_med(lo_f, hi_f):
        vals = [y for t, y in zip(post_t, post_y)
                if t0 + lo_f * span <= t < t0 + hi_f * span]
        return _median(vals) if vals else None

    early = seg_med(0.0, 1.0 / 3.0)
    mid = seg_med(1.0 / 3.0, 2.0 / 3.0)
    if early is None or mid is None:
        return False
    return early - pre_med < 0.03 and mid - pre_med < 0.03


def _spike_check(ta, ya):
    """Find a genuine multi-reading, multi-day elevation that recovers,
    independent of the change-point scan (whose best split can land
    after a brief spike and then see the spike as part of its baseline).
    Returns (onset, True) for a confirmed spike, (None, True) when a
    spike-like elevation exists but cannot be confirmed, else
    (None, False)."""
    if len(ta) < 15 or ta[-1] - ta[0] < 14.0:
        return None, False
    ys = sorted(ya)
    base = _median(ys[:max(1, len(ys) // 2)])
    # Clusters of readings clearly above the baseline, consecutive when
    # successive readings are less than three days apart.
    clusters = []
    cur = []
    for t, y in zip(ta, ya):
        if y > base + 0.15:
            if cur and t - cur[-1][0] >= 3.0:
                clusters.append(cur)
                cur = []
            cur.append((t, y))
        else:
            if cur:
                clusters.append(cur)
                cur = []
    if cur:
        clusters.append(cur)
    for cluster in clusters:
        if len(cluster) < 3:
            continue
        if cluster[-1][0] - cluster[0][0] < 2.0:
            continue
        if max(y for _, y in cluster) - base < PEAK_LOG:
            continue
        t_start = cluster[0][0]
        after = [y for t, y in zip(ta, ya) if t > cluster[-1][0]]
        if len(after) < 7 or ta[-1] - cluster[-1][0] < 10.0:
            continue
        if _median(after) - base > 0.10:
            continue
        # Confirmation needs enough readings on both sides.
        pre = [t for t in ta if t < t_start]
        if len(pre) < 6 or (pre[-1] - pre[0] if pre else 0.0) < 10.0:
            return None, True
        post = [t for t in ta if t >= t_start]
        if len(post) < 7 or (post[-1] - post[0] if post else 0.0) < 14.0:
            return None, True
        # Walk back to where the elevation first begins.
        onset = t_start
        for t, y in reversed([(t, y) for t, y in zip(ta, ya)
                              if t_start - 3.0 <= t < t_start]):
            if y > base + 0.05:
                onset = t
            else:
                break
        return onset, True
    return None, False


def _classify(t, v):
    n = len(t)
    if n < 4:
        return "insufficient_data", None
    y = []
    for x in v:
        if x is None or not (x == x) or x in (float("inf"), float("-inf")):
            y.append(-9.0)
        elif x > 0:
            y.append(math.log10(x))
        else:
            y.append(-9.0)

    # ---- 1. floor / active split -------------------------------------
    # A 1-D 2-means split of the log-values: the inactive floor is the
    # lowest tight cluster, far below the active level. A plain largest-gap
    # split fails when isolated glitch readings bridge the two clusters.
    floor_cut = None
    lo = min(y)
    hi = max(y)
    if hi - lo > 1e-12:
        c0, c1 = lo, hi
        for _ in range(100):
            mid = 0.5 * (c0 + c1)
            s0 = [v for v in y if v <= mid]
            s1 = [v for v in y if v > mid]
            if not s0 or not s1:
                break
            n0 = sum(s0) / len(s0)
            n1 = sum(s1) / len(s1)
            done = abs(n0 - c0) < 1e-12 and abs(n1 - c1) < 1e-12
            c0, c1 = n0, n1
            if done:
                break
        else:
            mid = 0.5 * (c0 + c1)
        mid = 0.5 * (c0 + c1)
        low_vals = [v for v in y if v <= mid]
        if low_vals and c1 - c0 >= math.log10(1.8):
            # The lowest cluster is the inactive floor only when its
            # values are near zero in absolute terms; a low genuine
            # baseline followed by a big step must not be mistaken for it.
            if (10.0 ** max(low_vals)) <= 0.25:
                floor_cut = mid
    active = [i for i in range(n) if floor_cut is None or y[i] > floor_cut]
    if floor_cut is not None:
        act = set(active)
        # Isolated low readings flanked by active readings are glitches
        # during an active period: they still count as active.
        for i in range(n):
            if i not in act and 0 < i < n - 1:
                if (i - 1) in act and (i + 1) in act:
                    act.add(i)
        active = sorted(act)
    ta = [t[i] for i in active]
    ya = [y[i] for i in active]
    na = len(ta)

    # ---- 2. rules A / B ----------------------------------------------
    if na < 15:
        return "insufficient_data", None
    if ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None

    # ---- 3. time bins of the active log-values -----------------------
    span = ta[-1] - ta[0]
    width = max(0.5, min(2.0, span / 60.0))
    bins = {}
    for tt, yy in zip(ta, ya):
        b = int((tt - ta[0]) // width)
        bins.setdefault(b, []).append((tt, yy))
    bidx = sorted(bins)
    nb = len(bidx)
    if nb < 4:
        return "no_change", None
    btime = []
    bmed = []
    bw = []
    for b in bidx:
        pts = bins[b]
        btime.append(_median([p[0] for p in pts]))
        bmed.append(_median([p[1] for p in pts]))
        bw.append(float(len(pts)))
    # A 3-bin median filter kills single-bin restart transients and
    # glitches while preserving steps, ramps, rises and multi-day spikes.
    _raw = list(bmed)
    for j in range(nb):
        lo = max(0, j - 1)
        hi = min(nb - 1, j + 1)
        bmed[j] = _median(_raw[lo:hi + 1])
    # Restart transients: a brief (1-2 bin) elevation right after the
    # series start or after a long inactive gap, decaying back to the
    # settled level. Replace such bins with the settled level so the
    # change scan is not dragged by them. A persistent step after a gap
    # is untouched (the bins that follow it stay high), and a longer
    # elevation is untouched too.
    _first_t = []
    for b in bidx:
        _first_t.append(bins[b][0][0])
    _restarts = [0]
    for j in range(1, nb):
        if _first_t[j] - _first_t[j - 1] >= 3.0:
            _restarts.append(j)
    for r in _restarts:
        if r + 4 >= nb:
            continue
        _follow = bmed[r + 4:r + 7]
        if len(_follow) < 2:
            continue
        settled = _median(_follow)
        j = r
        while j <= r + 3 and j < nb and bmed[j] <= settled + 0.08:
            j += 1
        if j > r + 3 or j >= nb:
            continue
        k2 = j
        while k2 < nb and bmed[k2] > settled + 0.08:
            k2 += 1
        if k2 - j <= 2 and (k2 >= nb or bmed[k2] <= settled + 0.08):
            for x in range(j, k2):
                bmed[x] = settled

    # Prefix sums (weighted) for constant / linear segment fits.
    pw = [0.0]
    pwt = [0.0]
    pwy = [0.0]
    pwtt = [0.0]
    pwty = [0.0]
    pwyy = [0.0]
    for j in range(nb):
        w = bw[j]
        tt = btime[j]
        yy = bmed[j]
        pw.append(pw[-1] + w)
        pwt.append(pwt[-1] + w * tt)
        pwy.append(pwy[-1] + w * yy)
        pwtt.append(pwtt[-1] + w * tt * tt)
        pwty.append(pwty[-1] + w * tt * yy)
        pwyy.append(pwyy[-1] + w * yy * yy)

    def seg_sums(a, b):
        # bins [a, b)
        return (pw[b] - pw[a], pwt[b] - pwt[a], pwy[b] - pwy[a],
                pwtt[b] - pwtt[a], pwty[b] - pwty[a], pwyy[b] - pwyy[a])

    def const_sse(s):
        sw, _swt, swy, _swtt, _swty, swyy = s
        if sw <= 0:
            return 0.0
        v = swyy - swy * swy / sw
        return v if v > 0.0 else 0.0

    def lin_sse(s):
        sw, swt, swy, swtt, swty, swyy = s
        if sw <= 0:
            return 0.0
        den = sw * swtt - swt * swt
        if den <= 1e-12:
            return const_sse(s)
        slope = (sw * swty - swt * swy) / den
        icept = (swy - slope * swt) / sw
        v = swyy - icept * swy - slope * swty
        return v if v > 0.0 else 0.0

    total = seg_sums(0, nb)
    sse0 = const_sse(total)

    def split_ok(k):
        # Split after bin k: post starts at bin k + 1. Confirm the change
        # with raw active readings around the split time.
        if k + 1 >= nb:
            return False
        s = btime[k + 1]
        pi = bisect.bisect_left(ta, s)
        if pi < 6 or na - pi < 7:
            return False
        if ta[pi - 1] - ta[0] < 10.0:
            return False
        if ta[-1] - ta[pi] < 14.0:
            return False
        return True

    best_conf = None  # (sse1, k)
    best_all = None
    for k in range(nb - 1):
        pre = seg_sums(0, k + 1)
        post = seg_sums(k + 1, nb)
        if pre[0] <= 0 or post[0] <= 0:
            continue
        sse1 = const_sse(pre) + min(const_sse(post), lin_sse(post))
        if best_all is None or sse1 < best_all[0]:
            best_all = (sse1, k)
        if split_ok(k):
            if best_conf is None or sse1 < best_conf[0]:
                best_conf = (sse1, k)

    def level_stats(k):
        # Pre median, end median, smoothed peak, from the split after bin k.
        s = btime[k + 1]
        pi = bisect.bisect_left(ta, s)
        pre_med = _median(ya[:pi]) if pi else ya[0]
        post_t = ta[pi:]
        post_y = ya[pi:]
        post_span = post_t[-1] - post_t[0] if len(post_t) > 1 else 0.0
        cut = post_t[0] + 0.8 * post_span
        end_vals = [yy for tt, yy in zip(post_t, post_y) if tt >= cut]
        if len(end_vals) < 3:
            end_vals = post_y[-3:]
        end_med = _median(end_vals)
        # Peak over post bins (the binned medians are already median
        # filtered, so a single glitch bin does not set the peak).
        peak = None
        for j in range(k + 1, nb):
            if peak is None or bmed[j] > peak:
                peak = bmed[j]
        if peak is None:
            peak = end_med
        return pre_med, end_med, peak, pi

    # A departure must be visible in levels and must explain variance.
    # A brief spike explains little variance, so the peak path takes a
    # lower bar but demands several supporting readings above the baseline.
    def is_departure(k, sse1):
        if sse0 <= 0:
            return False
        pre_med, end_med, peak, pi = level_stats(k)
        if end_med - pre_med >= JUMP_LOG:
            if (sse0 - sse1) / sse0 >= 0.15:
                return True
        if peak - pre_med >= PEAK_LOG:
            support = sum(1 for y in ya[pi:] if y > pre_med + 0.15)
            if support >= 3 and (sse0 - sse1) / sse0 >= 0.05:
                return True
        return False

    # ---- 4. confirmed change first ------------------------------------
    tail = _tail_check(ta, ya)
    if best_conf is not None and is_departure(best_conf[1], best_conf[0]):
        k = best_conf[1]
        pre_med, end_med, peak, pi = level_stats(k)
        if _is_tail_only(ta, ya, pi, pre_med):
            return "insufficient_data", None
        label = _shape(ta, ya, pi, pre_med, end_med, peak)
        onset = _onset(btime, bmed, k, pre_med, end_med - pre_med, ta,
                       ramp_aware=(label == "step_stable"))
        return label, onset

    # A brief spike can hide from the scan (its best split lands after
    # the spike); check for one directly before giving up.
    spike_onset, spike_seen = _spike_check(ta, ya)
    if spike_onset is not None:
        return "spike_recovery", spike_onset
    if spike_seen:
        return "insufficient_data", None

    # A real departure that no split can confirm is insufficient, not a guess.
    if best_all is not None and is_departure(best_all[1], best_all[0]):
        return "insufficient_data", None

    # A tail-only departure the scan did not flag is rule C, not no-change.
    if tail:
        return "insufficient_data", None

    return "no_change", None


def _shape(ta, ya, pi, pre_med, end_med, peak):
    post_t = ta[pi:]
    post_y = ya[pi:]
    peak_jump = peak - pre_med
    end_jump = end_med - pre_med
    if peak_jump >= PEAK_LOG and peak_jump > 0:
        rec = (peak - end_med) / peak_jump
        if rec >= RECOVER_FRAC:
            return "spike_recovery"
    if end_jump >= JUMP_LOG:
        # Still rising at the end, or levelled off on a plateau?
        post_span = post_t[-1] - post_t[0] if len(post_t) > 1 else 0.0
        if post_span > 0 and len(post_y) >= 4:
            cut = post_t[0] + 0.7 * post_span
            late = [(tt, yy) for tt, yy in zip(post_t, post_y) if tt >= cut]
            if len(late) >= 3:
                # Theil-Sen slope on a deterministic subsample: robust to
                # a few leaked floor readings in the late window.
                pts = late
                if len(pts) > 40:
                    step = len(pts) / 40.0
                    pts = [pts[int(i * step)] for i in range(40)]
                slopes = []
                for a in range(len(pts)):
                    for b in range(a + 1, len(pts)):
                        dt = pts[b][0] - pts[a][0]
                        if dt > 1e-9:
                            slopes.append((pts[b][1] - pts[a][1]) / dt)
                if slopes:
                    slope = _median(slopes)
                    late_span = pts[-1][0] - pts[0][0]
                    if slope * late_span >= LATE_RISE_LOG:
                        return "sustained_rise"
            # Median of the last 30% against the middle 30%.
            mid = [yy for tt, yy in zip(post_t, post_y)
                   if post_t[0] + 0.3 * post_span <= tt < post_t[0] + 0.6 * post_span]
            last = [yy for tt, yy in zip(post_t, post_y)
                    if tt >= post_t[0] + 0.7 * post_span]
            if mid and last and _median(last) - _median(mid) >= 0.05:
                return "sustained_rise"
        return "step_stable"
    if peak_jump >= PEAK_LOG:
        return "spike_recovery"
    return "no_change"


def _onset(btime, bmed, k, pre_med, end_jump, ta, ramp_aware=False):
    # Walk back from the split through binned levels until the level
    # drops to the baseline; the departure starts in the first bin above it.
    # The threshold sits above the baseline's upper range (the 90th
    # percentile of the pre-split bin medians, so a bimodal baseline's
    # upper operating level does not trip it) but only just above the
    # baseline for a small step, so gradual rises are dated at their
    # departure rather than at their steepest point. For a step, the bins
    # just before the split may already be on the ramp, so they are left
    # out of the baseline estimate.
    if ramp_aware:
        pre_bins = [m for tt, m in zip(btime, bmed)
                    if tt <= btime[k + 1] - 10.0]
        if len(pre_bins) < 3:
            pre_bins = bmed[:k + 1]
    else:
        pre_bins = bmed[:k + 1]
    theta = max(_quantile(pre_bins, 0.90) + 0.06 if pre_bins else pre_med,
                pre_med + min(DEPART_LOG, 0.4 * max(0.0, end_jump)))
    nb = len(btime)
    # First bin at/after the split that is above the departure threshold,
    # within 20 days of the split; otherwise the split itself is the onset.
    f = None
    for j in range(k + 1, nb):
        if btime[j] > btime[k + 1] + 20.0:
            break
        if bmed[j] > theta:
            f = j
            break
    if f is None:
        onset = btime[k + 1]
    else:
        j = f
        # Walk back at most 20 days before the split.
        limit = btime[k + 1] - 20.0
        while j > 0 and bmed[j - 1] > theta and btime[j - 1] >= limit:
            j -= 1
        onset = btime[j]
    lo = ta[0]
    hi = ta[-1]
    if onset < lo:
        onset = lo
    if onset > hi:
        onset = hi
    return round(float(onset), 4)


def solve_case(data):
    try:
        t = [float(x) for x in data["timestamps"]]
        v = [float(x) for x in data["values"]]
    except (KeyError, TypeError, ValueError):
        return {"label": "insufficient_data", "onset_time": None}
    m = min(len(t), len(v))
    t = t[:m]
    v = v[:m]
    label, onset = _classify(t, v)
    if label in LABELS_CHANGE:
        if onset is None:
            onset = t[len(t) // 2]
        onset = max(t[0], min(t[-1], float(onset)))
        return {"label": label, "onset_time": round(onset, 4)}
    return {"label": label, "onset_time": None}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    try:
        names = sorted(fn for fn in os.listdir(in_dir) if fn.endswith(".in"))
    except OSError:
        names = []
    for fn in names:
        with open(os.path.join(in_dir, fn), "r", encoding="utf-8") as fh:
            data = json.load(fh)
        out = solve_case(data)
        stem = fn[:-3]
        path = os.path.join(out_dir, stem + ".out")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")
        # Read-back verification.
        with open(path, "r", encoding="utf-8") as fh:
            back = json.load(fh)
        if back != out:
            raise RuntimeError("read-back mismatch for " + stem)


if __name__ == "__main__":
    main()
