"""Compare the program's FORBUSH.DAT hourly ratio with ratios built from station data (Oulu; Bartol Thule, McMurdo,
South Pole, Newark; combinations). Ratio = hourly pressure-corrected count rate / that calendar month's mean of the same
station (hours under half the month's median are gaps). Report: calib/spaceweather-feed-validation.md (4 Dec 2026).

Inputs (downloaded once, not kept in the repo):
  OULU_DIR/oulu_YYYY.csv  Oulu online query, hourly, CSV, 1964-2026 (https://cosmicrays.oulu.fi/webform/onlinequery.cgi)
  BRI_DIR/briYYYY.txt     Bartol yearly files 1957-2012 from NOAA NCEI
                          (https://www.ngdc.noaa.gov/stp/space-weather/interplanetary-data/cosmic-rays/bartol-neutron-monitor/)
"""
import glob, json, os, sys, collections
import numpy as np
DATA = os.environ.get('OPENCARI_DATA', './CARI_7A_DVD')
OULU_DIR = os.environ.get('OULU_DIR', '/tmp/oulu'); BRI_DIR = os.environ.get('BRI_DIR', '/tmp/bri')
FAA = {}
for l in open(f'{DATA}/FORBUSH/FORBUSH.DAT'):
    p = l.split()
    if len(p) < 8: continue
    y, mo, d, h = int(p[0]), int(p[1]), int(p[2]), int(p[3])
    cnt, r = float(p[6]), float(p[7])
    FAA[(y, mo, d, h)] = r if cnt < 99999 else None
# Oulu
OU = {}
for f in sorted(glob.glob(f'{OULU_DIR}/oulu_*.csv')):
    for l in open(f):
        if not l[:2].isdigit(): continue
        ts, fd, unc, cor, pr = l.strip().split(',')[:5]
        if cor and float(cor) > 0:
            OU[(int(ts[:4]), int(ts[5:7]), int(ts[8:10]), int(ts[11:13]))] = float(cor)
# Bartol: McMurdo, Newark, South Pole, Thule corrected
BRI = {'MCMU': {}, 'NEWK': {}, 'SOPO': {}, 'THUL': {}}
for f in sorted(glob.glob(f'{BRI_DIR}/bri????.txt')):
    data = False
    for l in open(f, errors='replace'):
        if l.startswith('*****'):
            data = not data; continue
        if not data: continue
        p = l.split()
        if len(p) < 17: continue
        try:
            k = (int(p[0]), int(p[1]), int(p[2]), int(p[3]))
            for name, i in (('MCMU', 5), ('NEWK', 8), ('SOPO', 11), ('THUL', 14)):
                v = float(p[i])
                if v > 0: BRI[name][k] = v
        except ValueError:
            pass

def ratios(series):
    """hour -> count / monthly mean (months with < 200 hours dropped; hours under half the month's median are gaps)."""
    bym = collections.defaultdict(list)
    for k, v in series.items(): bym[k[:2]].append(v)
    med = {m: np.median(v) for m, v in bym.items()}
    series = {k: v for k, v in series.items() if v > 0.5 * med[k[:2]]}
    bym = collections.defaultdict(list)
    for k, v in series.items(): bym[k[:2]].append(v)
    mean = {m: np.mean(v) for m, v in bym.items() if len(v) >= 200}
    return {k: v / mean[k[:2]] for k, v in series.items() if k[:2] in mean}

def stats(r, name, keys=None, events=None):
    ks = [k for k in (keys or r) if k in FAA and FAA[k] is not None and k in r]
    d = np.array([r[k] - FAA[k] for k in ks])
    out = f'{name:34s} n={len(ks):7d} median {100*np.median(d):+.3f} %  p50|d| {100*np.median(abs(d)):.3f} %  p95|d| {100*np.percentile(abs(d),95):.2f} %  p99 {100*np.percentile(abs(d),99):.2f} %  max {100*abs(d).max():.2f} %'
    print(out)
    return d

R = {'Oulu': ratios(OU)}
for n in BRI: R[n] = ratios(BRI[n])
print('coverage hours: FAA', len(FAA), 'Oulu', len(R['Oulu']), {n: len(R[n]) for n in BRI})
print('\n== whole overlap, hourly ==')
for n, r in R.items(): stats(r, n)
# combinations: mean of available polar sea-level stations' ratios; and amplitude-scaled versions
def combine(names, w=None):
    keys = set.union(*[set(R[n]) for n in names])
    out = {}
    for k in keys:
        vals = [R[n][k] for n in names if k in R[n]]
        if vals: out[k] = float(np.mean(vals))
    return out
R['Thule+McMurdo'] = combine(['THUL', 'MCMU'])
R['Thule+McMurdo+SouthPole'] = combine(['THUL', 'MCMU', 'SOPO'])
R['Oulu+Thule+McMurdo'] = combine(['Oulu', 'THUL', 'MCMU'])
for n in ['Thule+McMurdo', 'Thule+McMurdo+SouthPole', 'Oulu+Thule+McMurdo']: stats(R[n], n)
print('\n== by era (Oulu, Thule+McMurdo) ==')
for a, b in [(1957, 1963), (1964, 1979), (1980, 1999), (2000, 2012), (2013, 2026)]:
    for n in ['Oulu', 'THUL', 'Thule+McMurdo']:
        ks = [k for k in R[n] if a <= k[0] <= b]
        if ks: stats(R[n], f'{n} {a}-{b}', ks)
print('\n== big events (hours of the listed days) ==')
EV = {'29 Oct-1 Nov 2003': [(2003, 10, d) for d in (29, 30, 31)] + [(2003, 11, 1)], '20-22 Jan 2005': [(2005, 1, d) for d in (20, 21, 22)],
      '10-13 May 2024': [(2024, 5, d) for d in (10, 11, 12, 13)], '13 Dec 2006 GLE70': [(2006, 12, 13), (2006, 12, 14), (2006, 12, 15)],
      '24 Mar 2024 storm': [(2024, 3, 24), (2024, 3, 25)], '10-12 Oct 2024': [(2024, 10, 10), (2024, 10, 11), (2024, 10, 12)],
      '1 Jun 2025': [(2025, 6, 1), (2025, 6, 2)], '12-14 Jul 1982': [(1982, 7, 13), (1982, 7, 14), (1982, 7, 15)], '13-15 Mar 1989': [(1989, 3, 13), (1989, 3, 14), (1989, 3, 15)]}
for ev, days in EV.items():
    for n in ['Oulu', 'Thule+McMurdo']:
        ks = [(y, m, d, h) for (y, m, d) in days for h in range(24) if (y, m, d, h) in R[n]]
        if ks:
            d = stats(R[n], f'{ev} / {n}', ks)
            fa = min(FAA[k] for k in ks if FAA[k] is not None); print(f'    FAA minimum ratio {fa:.3f}; station minimum {min(R[n][k] for k in ks):.3f}')
# amplitude scaling test for Thule+McMurdo: ratio' = 1 + a (ratio - 1)
print('\n== amplitude scale a for station combos (least squares on hours where FAA < 0.97) ==')
for n in ['Oulu', 'THUL', 'MCMU', 'SOPO', 'Thule+McMurdo']:
    ks = [k for k in R[n] if k in FAA and FAA[k] is not None and FAA[k] < 0.97]
    x = np.array([R[n][k] - 1 for k in ks]); y = np.array([FAA[k] - 1 for k in ks])
    a = float((x * y).sum() / (x * x).sum()); print(f'{n:28s} a = {a:.3f} on {len(ks)} deep hours')
json.dump({n: {f'{k[0]:04d}{k[1]:02d}{k[2]:02d}{k[3]:02d}': v for k, v in r.items()} for n, r in R.items() if n in ('Oulu', 'Thule+McMurdo', 'THUL', 'MCMU')}, open(os.environ.get('RATIOS_OUT', '/tmp/station_ratios.json'), 'w'))
