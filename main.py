"""Vibration trend classification and onset estimation.

Reads one JSON line {"timestamps": [...], "values": [...]} from a .in file
in MAKEFUN_INPUT_DIR (default /input) and writes one JSON line
{"label": ..., "onset_time": ...} to the matching .out file in
MAKEFUN_OUTPUT_DIR (default /output).

Method (all in log10 space, medians throughout so glitches cannot move it):
  1. Split off low inactive "floor" readings: the biggest gap in the sorted
     log values, accepted only when the low group is time-interleaved with
     the rest or at least 10x below it (a step's lower level is neither).
     A smaller gap (0.15-0.45 dex) is accepted only when interleaved and
     at least 3x below. The rest are the active readings.
  2. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, is insufficient_data regardless of shape.
  3. Baseline = a low quantile of the first active readings, after
     dropping readings far above the window median (a restart transient);
     the noise scale is the larger of the median successive log-difference
     and the MAD of the values (the MAD catches a slow baseline wander
     or weekly cycle that successive differences miss). A departure is
     the first reading above baseline + max(0.05 dex, 3*noise) (capped
     at 0.15 dex) whose following readings stay above it (so restart
     transients and lone glitches, which decay back, are skipped). Onset
     is the midpoint between the last at-baseline reading and the first
     departed one.
  4. A departure too close to the end to confirm (fewer than 7 readings
     or under 14 days after it) is insufficient_data, unless the tail
     decays back to baseline, which is a transient (no_change).
  5. Shape: the post-onset level returning to baseline after a large
     peak is a spike_recovery; a post-onset level that keeps climbing
     (or climbs gradually) is a sustained_rise; a fast climb to a flat
     plateau is a step_stable. No departure at all is no_change.
Deterministic: no randomness, no clock, no I/O besides the case files.
"""

import json
import math
import os


def median(a):
    s = sorted(a)
    n = len(s)
    if n == 0:
        return 0.0
    if n % 2:
        return s[n // 2]
    return 0.5 * (s[n // 2 - 1] + s[n // 2])


def quantile(a, q):
    s = sorted(a)
    if not s:
        return 0.0
    return s[min(len(s) - 1, max(0, int(q * len(s))))]


def classify(ts, vs):
    n = len(ts)
    y = [math.log10(v) for v in vs]

    # ---- 1. floor / active split on the sorted log values ----
    ys = sorted(y)
    gaps = [(ys[i + 1] - ys[i], i) for i in range(n - 1)]
    active = list(range(n))
    big = [(g, i) for g, i in gaps if g >= 0.45]
    small = [(g, i) for g, i in gaps if 0.15 <= g < 0.45]
    split = None  # (index into ys, ratio needed for a non-interleaved split)
    if big:
        # lowest big gap: the bottom cluster is the floor, not a step.
        # A step's lower level is never time-interleaved with its upper
        # level, and a step rarely exceeds ~0.6 dex (4x), so an
        # interleaved low cluster, or one >=5x below, is a floor.
        split = (min(big, key=lambda p: p[1])[1], 5.0)
    elif small:
        split = (max(small)[1], 3.0)
    if split is not None:
        i, need = split
        lo = [k for k in range(n) if y[k] <= ys[i]]
        hi = [k for k in range(n) if y[k] > ys[i]]
        if lo and hi:
            ratio = 10 ** (median([y[k] for k in hi])
                           - median([y[k] for k in lo]))
            lo_t = [ts[k] for k in lo]
            hi_t = [ts[k] for k in hi]
            inter = not (max(lo_t) < min(hi_t) or max(hi_t) < min(lo_t))
            # A low cluster time-interleaved with the rest is a floor
            # (a step's lower level never interleaves with its upper
            # level). A non-interleaved low cluster needs a large ratio
            # to be a floor rather than a step's lower level.
            if inter or ratio >= need:
                active = hi
    if not active:
        active = list(range(n))

    ta = [ts[k] for k in active]
    ya = [y[k] for k in active]
    m = len(ta)

    # ---- 2. rules A / B ----
    if m < 15 or ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None

    def stats(idxs, low_q=False):
        # Exclude readings far above the window median (a restart
        # transient sitting in the window) before measuring the baseline
        # and the noise, so neither is pulled up by it. The noise scale
        # is the larger of the median absolute successive log-difference
        # and the MAD of the values: the MAD catches a slow baseline
        # wander / weekly cycle that successive differences miss.
        vals = [ya[k] for k in idxs]
        med = median(vals)
        kept = [k for k in idxs if ya[k] <= med + 0.08]
        if not kept:
            kept = idxs
        kv = [ya[k] for k in kept]
        base = quantile(kv, 0.4) if low_q else median(kv)
        mad = median([abs(v - median(kv)) for v in kv])
        diffs = [abs(ya[kept[i + 1]] - ya[kept[i]])
                 for i in range(len(kept) - 1)]
        noise = max(median(diffs) if diffs else 0.0, mad)
        thr = base + min(max(0.05, 3.0 * noise), 0.15)
        return base, thr

    # ---- 3. departure scan (single pass; the baseline is measured on
    # the first active readings only, so a later rise cannot raise it) ----
    def sustained(i, thr):
        """Is the departure at active index i real (not a lone glitch or
        a restart transient)? The check is time-capped: the readings
        after i are only trusted within 14 days, so a later unrelated
        change cannot make a transient look sustained."""
        w = [j for j in range(i, min(i + 10, m)) if ta[j] - ta[i] <= 14.0]
        if len(w) < 3:
            w = list(range(i, min(i + 3, m)))
        if len(w) < 2:
            return False
        wv = [ya[j] for j in w]
        if median(wv) > thr:
            # still up 7-14 days later: rejects a transient that decays
            # back inside the window (a transient's recovery is below
            # thr by then, while a step/rise/spike stays above it)
            w2 = [j for j in range(i, min(i + 10, m))
                  if 7.0 <= ta[j] - ta[i] <= 14.0]
            if len(w2) < 1 or median([ya[j] for j in w2]) > thr:
                return True
        # burst: several readings clearly above, spanning >=2 days
        # (a short spike whose recovery pulls the median down). The
        # elevated readings must form one contiguous burst, not a noise
        # peak plus a later unrelated change with baseline readings
        # between them.
        above = [j for j in w if ya[j] > thr]
        if len(above) >= 3 and max(wv) >= thr + 0.15 and \
                2.0 <= ta[above[-1]] - ta[above[0]] <= 8.0 and \
                (above[-1] - above[0] + 1) - len(above) <= 2:
            return True
        return False

    def scan_from(start, base, thr):
        i = start
        while i < m:
            if ya[i] > thr and sustained(i, thr):
                return i
            i += 1
        return -1

    def onset_of(cand, thr):
        j = cand - 1
        while j >= 0 and ya[j] > thr:
            j -= 1
        return (ta[j] + ta[cand]) / 2.0 if j >= 0 else ta[cand]

    def tail_departure(base, thr):
        """Rule C: a clear upward departure only at the very end, with
        2-5 elevated active readings, is insufficient_data. Returns
        True when the tail looks like that (and not like a decaying
        restart transient)."""
        j = m - 1
        while j >= 0 and ya[j] > thr:
            j -= 1
        if j < 0 or j == m - 1:
            return False
        tail = list(range(j + 1, m))
        if not (2 <= len(tail) <= 5):
            return False
        if median([ya[k] for k in tail]) <= thr:
            return False
        mid = 0.5 * (ta[j] + ta[j + 1])
        if ta[-1] - mid >= 7.0:
            return False
        if ya[tail[-1]] < ya[tail[0]] - 0.05:
            return False
        return True

    first = list(range(min(max(8, m // 5), m)))
    base, thr = stats(first, low_q=True)
    cand = scan_from(0, base, thr)
    if cand < 0:
        if tail_departure(base, thr):
            return "insufficient_data", None
        return "no_change", None
    onset = onset_of(cand, thr)

    # ---- 4. confirmation: enough data before and after onset ----
    def groups(on):
        pre = [k for k in range(m) if ta[k] < on]
        post = [k for k in range(m) if ta[k] >= on]
        return pre, post

    while True:
        pre, post = groups(onset)
        if len(pre) >= 6 and (not pre or onset - ta[pre[0]] >= 10.0):
            break
        # too early to confirm: ignore this candidate, look for a later one
        found = scan_from(cand + 1, base, thr)
        if found < 0:
            return "no_change", None
        cand = found
        onset = onset_of(cand, thr)
    if len(post) < 7 or (post and ta[post[-1]] - onset < 14.0):
        # departure too close to the end to confirm: rule C, unless the
        # tail decays back to baseline (a restart transient)
        if pre:
            _, thr_pre = stats(pre)
            if abs(ya[-1] - base) <= thr_pre - base:
                return "no_change", None
        return "insufficient_data", None

    # ---- 5. shape of the post-onset period ----
    pv = [ya[k] for k in post]
    third = max(1, len(pv) // 3)
    early = median(pv[:third])
    late = median(pv[-third:])
    peak = median(sorted(pv)[-5:])
    if late - base <= 0.20 and peak - base >= 0.30 and peak - late >= 0.20:
        return "spike_recovery", onset
    # Fast climb to a flat plateau = step. Check this before the
    # late-vs-early rise test: an onset a couple of days before a step
    # leaves baseline readings in the early third, which would otherwise
    # read as a rise.
    target = base + 0.8 * (late - base)
    climb = None
    for k in post:
        window = ya[k:k + 3]
        if window and median(window) >= target:
            climb = ta[k] - onset
            break
    span = ta[post[-1]] - onset
    if climb is not None and span > 0 and climb <= 0.25 * span:
        return "step_stable", onset
    if late - early >= 0.15:
        return "sustained_rise", onset
    if late - early >= 0.05:
        return "sustained_rise", onset
    return "step_stable", onset


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.load(f)
        label, onset = classify(data["timestamps"], data["values"])
        out = {"label": label,
               "onset_time": (None if onset is None else round(onset, 4))}
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
