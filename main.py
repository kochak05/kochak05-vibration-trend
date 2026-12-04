#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads each .in file in MAKEFUN_INPUT_DIR, writes a matching .out file
to MAKEFUN_OUTPUT_DIR.  Standard library only, deterministic, O(n).

Method (log10 amplitudes, floor readings removed first):
  * active readings: the largest log-gap in the lower 85% of sorted
    values separates the low inactive floor cluster (when it exists);
  * rules A/B: <15 active readings, or active span <14 days, is
    insufficient_data; glitches (isolated readings far from both
    neighbours) are kept for those counts/spans but ignored for levels;
  * a flat/flat changepoint search finds a step/rise; a flat/flat/flat
    search finds a spike that recovers most of the way back;
  * step vs rise: the post-change segment keeps rising (rise) or is
    flat (step); rise onset is the median of three independent
    estimates (threshold crossing, continuous log-linear, continuous
    value-linear) which bracket the true onset from opposite sides;
  * a clear upward departure only at the very end, with 2-5 elevated
    readings and <7 days from the midpoint to the last reading
    (rule C), is insufficient_data -- unless it decays back (a restart
    transient) or merely returns to an earlier high level.
"""
import json, math, os, statistics
from itertools import accumulate

def med(a):
    return statistics.median(a)

def active_readings(t, v):
    n = len(t)
    lv = sorted(math.log10(x) for x in v)
    best = None
    for i in range(2, min(n - 1, int(n * 0.85)) if n > 3 else 1):
        r = lv[i] - lv[i - 1]
        if best is None or r > best[0]:
            best = (r, lv[i - 1], lv[i])
    if best and best[0] > math.log10(1.35):
        thr = 10 ** ((best[1] + best[2]) / 2)
        keep = [x > thr for x in v]
    else:
        keep = [True] * n
    ta = [t[i] for i in range(n) if keep[i]]
    ya = [math.log10(v[i]) for i in range(n) if keep[i]]
    return ta, ya

def clean_series(ta, ya):
    """Remove isolated glitches; return (times, smoothed log, active idx)."""
    ct, cy, idx = [], [], []
    na = len(ta)
    for i in range(na):
        b = [ya[j] for j in (i - 2, i - 1) if 0 <= j < na]
        a = [ya[j] for j in (i + 1, i + 2) if 0 <= j < na]
        if b and a and abs(ya[i] - med(b + a)) > 0.35 and abs(med(b) - med(a)) < 0.15:
            continue
        ct.append(ta[i]); cy.append(ya[i]); idx.append(i)
    sm = [med(cy[max(0, i - 2):i + 3]) for i in range(len(cy))]
    return ct, sm, idx

def prefix(a):
    return list(accumulate(a, initial=0.0))

def classify(t, v):
    ta, ya = active_readings(t, v)
    na = len(ta)
    if na < 15 or ta[-1] - ta[0] < 14:
        return "insufficient_data", None
    ct, sm, idx = clean_series(ta, ya)
    m = len(sm)
    if m < 15:
        return "insufficient_data", None
    py = prefix(sm); py2 = prefix([y * y for y in sm])
    pt = prefix(ct); pt2 = prefix([x * x for x in ct]); pty = prefix([ct[i] * sm[i] for i in range(m)])

    def mean(a, b):
        return (py[b] - py[a]) / (b - a)
    def sse(a, b):
        s = py[b] - py[a]; s2 = py2[b] - py2[a]; c = b - a
        return s2 - s * s / c if c > 0 else 0.0
    def slope(a, b):
        c = b - a; st = pt[b] - pt[a]; sty = pty[b] - pty[a]
        st2 = pt2[b] - pt2[a]; sy = py[b] - py[a]
        mt = st / c; my = sy / c; sxx = st2 - c * mt * mt; sxy = sty - c * mt * my
        return sxy / sxx if sxx > 1e-12 else 0.0

    tot = sse(0, m)

    def threshold_onset(pre, delta=0.04):
        thr = pre + delta
        for i in range(1, m):
            if sm[i] > thr:
                nxt = sm[i:i + 8]
                if len(nxt) >= 5 and med(nxt) > pre + delta and sum(1 for y in nxt if y > pre + delta / 2) >= max(4, len(nxt) - 2):
                    return (ct[i - 1] + ct[i]) / 2
        return None

    # --- spike: flat / elevated / recovered, relaxed recovery ---
    def spike_search(bt, by):
        mm = len(by)
        qy = prefix(by); qy2 = prefix([y * y for y in by])
        def m2(a, b):
            return (qy[b] - qy[a]) / (b - a)
        def s2(a, b):
            s = qy[b] - qy[a]; s2v = qy2[b] - qy2[a]; c = b - a
            return s2v - s * s / c if c > 0 else 0.0
        tt = s2(0, mm); best = None
        for k1 in range(6, mm - 12):
            if bt[k1 - 1] - bt[0] < 10:
                continue
            for k2 in range(k1 + 4, mm - 5):
                if bt[k2 - 1] - bt[k1] < 2:
                    continue
                m1, m2v, m3 = m2(0, k1), m2(k1, k2), m2(k2, mm)
                if m2v - m1 > 0.10 and abs(m3 - m1) < 0.5 * (m2v - m1) and abs(m3 - m1) < 0.15:
                    g = tt - (s2(0, k1) + s2(k1, k2) + s2(k2, mm))
                    if best is None or g > best[0]:
                        best = (g, k1, k2, m1, m2v)
        return best

    spike = None
    if m <= 800:
        spike = spike_search(ct, sm)
    else:
        # downsample to <=400 bins for the O(n^2) spike search, then refine
        # the onset on the full series by threshold crossing below.
        bs = (m + 399) // 400
        bt = [med(ct[i:i + bs]) for i in range(0, m, bs)]
        by = [med(sm[i:i + bs]) for i in range(0, m, bs)]
        r = spike_search(bt, by)
        if r:
            spike = (r[0], r[1] * bs, min(m - 5, r[2] * bs), r[3], r[4])
    if spike:
        pre = spike[3]
        # Validate the recovery: no sustained window after recovery may
        # reach most of the way back to the spike level. Recurring
        # operating levels fail this -- they go high again after recovery.
        k1, k2 = spike[1], spike[2]
        rec_ok = True
        thr_rec = pre + 0.7 * (spike[4] - pre)
        for i in range(k2, max(k2, m - 6)):
            w = sm[i:i + 7]
            if len(w) >= 5 and ct[i + len(w) - 1] - ct[i] >= 2 and med(w) > thr_rec:
                rec_ok = False
                break
        if not rec_ok:
            spike = None
    if spike:
        delta = min(0.15, max(0.06, 0.4 * (spike[4] - pre)))
        on = threshold_onset(pre, delta)
        if on is None:
            k1 = spike[1]
            on = (ct[k1 - 1] + ct[k1]) / 2
        return "spike_recovery", on

    # --- flat / flat changepoint ---
    best = None
    for k in range(6, m - 6):
        if ct[k - 1] - ct[0] < 10 or ct[-1] - ct[k] < 14 or m - k < 7:
            continue
        d = mean(k, m) - mean(0, k)
        if d <= 0:
            continue
        g = tot - sse(0, k) - sse(k, m)
        if best is None or g > best[0]:
            best = (g, k, d)
    if best is None:
        return tail_or_nochange(ct, sm, idx, ta)

    g, k, d = best
    pre, post = mean(0, k), mean(k, m)
    # A real step/rise elevates most of the post segment; a tail-only
    # departure does not -- its post segment is mostly baseline.
    frac = sum(1 for y in sm[k:] if y > pre + 0.04) / (m - k)
    if frac < 0.4:
        return tail_or_nochange(ct, sm, idx, ta)
    diffs = [abs(sm[i + 1] - sm[i]) for i in range(m - 1)]
    sigma = max(med(diffs) / 0.6745 / 1.414, 0.008) if diffs else 0.05
    if d < max(0.055, 3 * sigma):
        return tail_or_nochange(ct, sm, idx, ta)

    # --- rise vs step, from the post-change segment ---
    nk = m - k
    t1 = mean(k, k + nk // 3); t3 = mean(k + 2 * nk // 3, m)
    is_rise = (t3 - t1 > 0.08 and slope(k, m) > 0.0012)
    if is_rise:
        onsets = []
        th = threshold_onset(pre)
        if th is not None:
            onsets.append(th)
        for yv in (sm, [10 ** y for y in sm]):
            oc = cont_onset(ct, yv)
            if oc is not None:
                onsets.append(oc)
        on = med(onsets) if onsets else (ct[k - 1] + ct[k]) / 2
        return "sustained_rise", on
    on = threshold_onset(pre)
    if on is None:
        on = (ct[k - 1] + ct[k]) / 2
    return "step_stable", on

def cont_onset(ct, y):
    """Onset of a continuous flat-then-linear model, O(n) via prefix sums."""
    m = len(y)
    py = prefix(y); py2 = prefix([a * a for a in y])
    pt = prefix(ct); pt2 = prefix([x * x for x in ct]); pty = prefix([ct[i] * y[i] for i in range(m)])
    best = None
    for k in range(6, m - 6):
        if ct[k - 1] - ct[0] < 10 or ct[-1] - ct[k] < 14 or m - k < 7:
            continue
        base = py[k] / k
        np_ = m - k; tk = ct[k]
        st = pt[m] - pt[k]; st2 = pt2[m] - pt2[k]; sy = py[m] - py[k]
        sy2 = py2[m] - py2[k]; sty = pty[m] - pty[k]
        sdt = st - np_ * tk
        sdt2 = st2 - 2 * tk * st + np_ * tk * tk
        sdy = sy - np_ * base
        sdtdy = sty - tk * sy - base * st + base * np_ * tk
        if sdt2 <= 1e-12:
            continue
        s = sdtdy / sdt2
        if s <= 0:
            continue
        sse_pre = py2[k] - k * base * base
        sse_post = (sy2 - 2 * base * sy + np_ * base * base) - 2 * s * sdtdy + s * s * sdt2
        tot = sse_pre + sse_post
        if best is None or tot < best[0]:
            best = (tot, k)
    if best is None:
        return None
    k = best[1]
    return (ct[k - 1] + ct[k]) / 2

def tail_or_nochange(ct, sm, idx, ta):
    """Rule C: a clear upward departure only at the very end."""
    m = len(sm)
    for L in (2, 3, 4, 5):
        if m < L + 10:
            continue
        tail = med(sm[-L:]); pre = med(sm[-L - 10:-L])
        if tail - pre <= 0.10:
            continue
        if med(sm[-2:]) - pre < 0.05:
            continue  # decays back: a restart transient, not a departure
        early = med(sm[:10])
        if abs(tail - early) < 0.06 and early - pre > 0.10:
            continue  # merely returns to an earlier high regime
        ai = idx[-L]
        if ai == 0:
            continue
        dt = ta[-1] - (ta[ai - 1] + ta[ai]) / 2
        if dt < 7:
            return "insufficient_data", None
    return "no_change", None

def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out, exist_ok=True)
    for name in sorted(os.listdir(inp)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(inp, name), encoding="utf-8") as f:
            data = json.loads(f.read())
        label, onset = classify(data["timestamps"], data["values"])
        stem = name[:-3]
        with open(os.path.join(out, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")

if __name__ == "__main__":
    main()
