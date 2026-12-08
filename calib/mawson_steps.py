"""Mawson's instrument steps, found with open data only. Mawson follows Oulu month to month within about 0.3 %, but its
level jumps when the instrument changes. ACE/CRIS (galactic heavy ions in space, no such drifts) is the reference: the
monthly residual of ln(Mawson) against a straight line in ACE's ln(flux) is split into segments (binary segmentation,
a split kept when the jump is at least 0.8 % and both sides hold 6 months or more), and each segment's offset is
removed. Months far off their neighbours (bad months) are dropped. Returns monthly ln(Mawson), corrected.
"""
import numpy as np
import pandas as pd

MIN_JUMP = 0.008
MIN_LEN = 6


def _split(r, lo, hi, out):
    seg = r.iloc[lo:hi]
    n = len(seg)
    if n < 2 * MIN_LEN:
        return
    best = None
    v = seg.values
    for k in range(MIN_LEN, n - MIN_LEN + 1):
        a, b = v[:k], v[k:]
        d = abs(np.median(a) - np.median(b))
        s = np.sqrt(np.var(a) / len(a) + np.var(b) / len(b)) + 1e-6
        t = d / s
        if best is None or t > best[0]:
            best = (t, k, d)
    t, k, d = best
    if d >= MIN_JUMP and t > 6:
        out.append(lo + k)
        _split(r, lo, lo + k, out)
        _split(r, lo + k, hi, out)


def correct(ln_maw, ace, ref_years=(2011, 2019)):
    x = pd.concat([ln_maw.rename('m'), ace.rename('a')], axis=1).dropna()
    # bad months: more than 1.5 % off the median of the 5 months around them (after removing the ACE trend)
    b = np.polyfit(x.a, x.m, 1)
    r = x.m - np.polyval(b, x.a)
    loc = r.rolling(5, center=True, min_periods=3).median()
    keep = (r - loc).abs() < 0.015
    x, r = x[keep], r[keep]
    cuts = []
    _split(r, 0, len(r), cuts)
    cuts = sorted(cuts)
    seg = np.zeros(len(r), int)
    for c in cuts:
        seg[c:] += 1
    seg = pd.Series(seg, r.index)
    # refit the ACE line with a separate offset per segment, then put every segment on the reference era's level
    X = np.column_stack([x.a.values] + [(seg.values == s).astype(float) for s in range(seg.max() + 1)])
    coef, *_ = np.linalg.lstsq(X, x.m.values, rcond=None)
    off = coef[1:]
    refseg = seg[(seg.index.year >= ref_years[0]) & (seg.index.year <= ref_years[1])].mode().iloc[0]
    corr = x.m - (off[seg.values] - off[refseg])
    breaks = [str(r.index[c]) for c in cuts]
    jumps = [round(float((off[s + 1] - off[s]) * 100), 2) for s in range(len(off) - 1)]
    return corr.rename('maw_c'), breaks, jumps, int((~keep).sum())
