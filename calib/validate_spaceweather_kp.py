"""Compare the program's KP_INDEX.TXT (integer Kp per 3-hour slot) with the GFZ definitive Kp (Kp_ap_since_1932.txt,
https://kp.gfz.de/app/files/, CC BY 4.0), 1958-01 to the end of the program's file. The program's digit is round(Kp):
2.333 (2+) -> 2, 2.667 (3-) -> 3. Report in calib/spaceweather-feed-validation.md."""
import os, sys, collections, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
from opencari.spaceweather import KpIndex, kp_digit
DATA = os.environ.get('OPENCARI_DATA', './CARI_7A_DVD')
GFZ = os.environ.get('GFZ_FILE', '/tmp/gfz/Kp_ap_since_1932.txt')
kp = KpIndex(DATA)
g = {}
for l in open(GFZ):
    if l.startswith('#'):
        continue
    p = l.split(); ymd = int(p[0]) * 10000 + int(p[1]) * 100 + int(p[2]); h = int(float(p[3]))
    g.setdefault(ymd, [None] * 8)[h // 3] = (float(p[7]), int(p[9]))
for era, (a, b) in {'1958-2017': (19580101, 20171231), '2018 to the file end': (20180101, 99999999)}.items():
    n = diff = cross = big = prelim = 0; byyear = collections.Counter()
    for ymd in kp.kp:
        if not (a <= ymd <= b) or ymd not in g:
            continue
        for s in range(8):
            f = kp.kp[ymd][s]; gk, gd = g[ymd][s] if g[ymd][s] else (None, None)
            if f < 0 or gk is None or gk < 0:
                continue
            n += 1; gi = kp_digit(gk); prelim += (gd == 0)
            if gi != f:
                diff += 1; big += abs(gi - f) > 1; byyear[ymd // 10000] += 1
            if (gi >= 5) != (f >= 5):
                cross += 1
    print(f'{era}: {n} slots, {diff} differ ({100 * diff / n:.2f} %; by 2 or more: {big}), storm threshold (Kp >= 5) disagreements {cross}, '
          f'GFZ preliminary slots {prelim}; by year: {dict(sorted(byyear.items()))}')
