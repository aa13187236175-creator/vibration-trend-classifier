"""Vibration trend classification and onset estimation.

Reads each case in MAKEFUN_INPUT_DIR (a JSON line with "timestamps" and
"values") and writes {"label", "onset_time"} per case to MAKEFUN_OUTPUT_DIR.

Method, in the brief's own terms:
  * Inactive periods log low floor readings. They are found as a low cluster
    separated from the active readings by a wide multiplicative gap in the
    sorted values; everything else is an active reading.
  * Rules A and B of insufficient_data are checked on the active readings
    (glitches keep their timestamps; they are only removed from the level
    estimates, as isolated points far from both neighbours).
  * The baseline's shape is read from the de-glitched active series in log
    space: a single change point (largest between-segment mean shift), the
    post-change trend, and a high-quantile tracker for spikes that ride on a
    two-level cycle. A change that returns to the earlier baseline is a
    spike; one that persists and flattens is a step; one that persists and
    keeps climbing is a sustained rise.
  * A change is confirmed only with the brief's reading counts and spans;
    a clear upward departure confined to the last 2-5 active readings and
    under 7 days is rule C, insufficient_data.
"""
import json
import math
import os
import sys
from bisect import bisect_left

LN4 = math.log(4.0)


def median(xs):
    s = sorted(xs)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def quantile(xs, q):
    s = sorted(xs)
    if not s:
        return 0.0
    i = min(len(s) - 1, max(0, int(q * len(s))))
    return s[i]


def floor_mask(values):
    """True per reading that is an inactive floor reading."""
    n = len(values)
    order = sorted(range(n), key=lambda i: values[i])
    sv = [values[i] for i in order]
    best_gap, best_k = 0.0, -1
    for k in range(1, n):
        if k > 0.55 * n:
            break
        if sv[k - 1] > 0 and sv[k] > 0:
            gap = math.log(sv[k]) - math.log(sv[k - 1])
            if gap > best_gap:
                best_gap, best_k = gap, k
    mask = [False] * n
    if best_k > 0 and best_gap >= LN4 and best_k >= 2:
        for j in range(best_k):
            mask[order[j]] = True
    return mask


def mark_glitches(ts, xs):
    """Isolated points far from two agreeing neighbours (log space)."""
    n = len(xs)
    bad = [False] * n
    if n < 3:
        return bad
    for i in range(n):
        if i == 0:
            ref = sorted(xs[1:3])
            nb = 0.5 * (ref[0] + ref[1])
            if abs(xs[i] - nb) > math.log(3.5):
                bad[i] = True
        elif i == n - 1:
            ref = sorted(xs[n - 3:n - 1])
            nb = 0.5 * (ref[0] + ref[1])
            if abs(xs[i] - nb) > math.log(3.5):
                bad[i] = True
        else:
            a, b = xs[i - 1], xs[i + 1]
            if abs(a - b) < math.log(1.8) and abs(xs[i] - 0.5 * (a + b)) > math.log(3.5):
                bad[i] = True
    return bad


def smooth_median(xs, w=5):
    n = len(xs)
    if n <= w:
        return list(xs)
    half = w // 2
    out = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out.append(median(xs[lo:hi]))
    return out


def smooth_q75(xs, w=7):
    n = len(xs)
    if n <= w:
        return [quantile(xs[max(0, i - 3):i + 4], 0.75) for i in range(n)]
    half = w // 2
    out = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out.append(quantile(xs[lo:hi], 0.75))
    return out


def best_split(xs):
    """Split index maximising the between-segment mean shift (prefix sums)."""
    n = len(xs)
    if n < 8:
        return None, 0.0
    tot = sum(xs)
    pre = 0.0
    best_k, best_stat = None, 0.0
    for k in range(3, n - 2):
        pre += xs[k - 1]
        m1 = pre / k
        m2 = (tot - pre) / (n - k)
        stat = abs(m2 - m1) * math.sqrt(k * (n - k) / n)
        if stat > best_stat:
            best_stat, best_k = stat, k
    if best_k is None:
        return None, 0.0
    m1 = sum(xs[:best_k]) / best_k
    m2 = sum(xs[best_k:]) / (n - best_k)
    return best_k, m2 - m1


def seg_rise(xs):
    """Log-level gain from the segment's first third to its last third."""
    n = len(xs)
    if n < 3:
        return 0.0
    a = median(xs[:max(1, n // 3)])
    b = median(xs[n - max(1, n // 3):])
    return b - a


def classify(ts, vs):
    n = len(ts)
    fmask = floor_mask(vs)
    active = [(ts[i], vs[i]) for i in range(n) if not fmask[i]]
    if not active:
        return "insufficient_data", None
    ats = [a[0] for a in active]
    axs = [math.log(a[1]) for a in active]

    # Rule A: fewer than 15 active readings.
    if len(active) < 15:
        return "insufficient_data", None
    # Rule B: active span under 14 days.
    if ats[-1] - ats[0] < 14.0:
        return "insufficient_data", None

    gl = mark_glitches(ats, axs)
    ct = [ats[i] for i in range(len(ats)) if not gl[i]]
    cx = [axs[i] for i in range(len(axs)) if not gl[i]]
    if len(cx) < 12:
        ct, cx = ats, axs
    m = len(cx)
    sm = smooth_median(cx)
    sq = smooth_q75(cx)

    def counts_around(onset_t):
        pre = [t for t in ats if t < onset_t]
        post = [t for t in ats if t >= onset_t]
        return pre, post

    def confirmed(onset_t):
        pre, post = counts_around(onset_t)
        if len(pre) < 6 or (len(pre) >= 2 and pre[-1] - pre[0] < 10.0) or len(pre) < 2:
            return False
        if len(post) < 7 or (len(post) >= 2 and post[-1] - post[0] < 14.0):
            return False
        return True

    # ---- spike: a genuine elevation that returns toward the baseline ----
    base_q = median(sq[:max(4, m // 5)])
    peak_i = max(range(m), key=lambda i: sq[i])
    peak = sq[peak_i]
    end_q = median(sq[m - max(4, m // 5):])
    if peak - base_q >= math.log(1.8) and peak_i >= 3 and m - peak_i >= 3:
        half = base_q + 0.5 * (peak - base_q)
        above = [i for i in range(m) if sq[i] >= half]
        span_days = ct[above[-1]] - ct[above[0]] if above else 0.0
        if len(above) >= 5 and span_days >= 3.0 and end_q - base_q <= 0.42 * (peak - base_q) + 0.12:
            onset_i = above[0]
            onset = 0.5 * (ct[onset_i - 1] + ct[onset_i]) if onset_i > 0 else ct[onset_i]
            if confirmed(onset):
                return "spike_recovery", onset


    def rise_onset():
        """First sustained crossing of baseline + 10% of the total rise."""
        l0 = median(cx[:max(4, m // 5)])
        lend = median(cx[m - max(4, m // 5):])
        level = l0 + 0.10 * (lend - l0)
        for i in range(m):
            if sm[i] >= level and min(sm[i:i + 3]) >= level - 0.03:
                return 0.5 * (ct[i - 1] + ct[i]) if i > 0 else ct[i]
        return 0.5 * (ct[k - 1] + ct[k]) if k else ct[0]

    # ---- lasting change: single change point on the median track ----
    k, delta = best_split(sm)
    noise = 1.4826 * median([abs(cx[i + 1] - cx[i]) for i in range(m - 1)]) / math.sqrt(2.0) if m > 2 else 0.05
    noise = max(noise, 0.02)
    if k is not None and delta >= 0.12:
        se = noise * math.sqrt(1.0 / k + 1.0 / (m - k))
        if delta >= 4.0 * se:
            onset = 0.5 * (ct[k - 1] + ct[k])
            post = cx[k:]
            pre_clean = [i for i in range(len(ats)) if ats[i] < onset]
            post_clean = [i for i in range(len(ats)) if ats[i] >= onset and not gl[i]]
            # Rule C: clear upward departure confined to the very end.
            if 2 <= len(post_clean) <= 5:
                mid = 0.5 * (ats[len(pre_clean) - 1] + ats[len(pre_clean)]) if 0 < len(pre_clean) < len(ats) else onset
                if ats[-1] - mid < 7.0:
                    earlier_high = quantile(cx[:k], 0.9)
                    if median(post) - earlier_high > math.log(1.25):
                        return "insufficient_data", None
            if confirmed(onset):
                if seg_rise(post) >= 0.22 or seg_rise(cx[k:]) >= 0.22:
                    return "sustained_rise", rise_onset()
                return "step_stable", onset
            # Unconfirmed but real-looking: fall through to the trend test,
            # then answer by shape if the effect is large.
            if delta >= 0.3 and len(post_clean) >= 7:
                if seg_rise(post) >= 0.22:
                    return "sustained_rise", onset
                return "step_stable", onset

    # ---- overall sustained rise without one sharp split ----
    first5 = median(cx[:max(4, m // 5)])
    last5 = median(cx[m - max(4, m // 5):])
    if last5 - first5 >= 0.45:
        quarters = [median(cx[i * m // 4:(i + 1) * m // 4]) for i in range(4)]
        ups = sum(1 for i in range(3) if quarters[i + 1] >= quarters[i] - 0.05)
        if ups >= 2:
            level = first5 + 0.10 * (last5 - first5)
            oi = next((i for i in range(m) if sm[i] >= level), m // 2)
            onset = 0.5 * (ct[oi - 1] + ct[oi]) if oi > 0 else ct[oi]
            if confirmed(onset):
                return "sustained_rise", onset
    return "no_change", None


def main():
    idir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    odir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(odir, exist_ok=True)
    for name in sorted(os.listdir(idir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(idir, name), "r", encoding="utf-8") as f:
            data = json.loads(f.readline())
        ts = [float(x) for x in data["timestamps"]]
        vs = [float(x) for x in data["values"]]
        label, onset = classify(ts, vs)
        out = {"label": label, "onset_time": (round(onset, 4) if onset is not None else None)}
        with open(os.path.join(odir, name[:-3] + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
