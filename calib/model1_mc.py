"""GCR model 1 (ISO 15390) against the FAA program on the paper's 12,000 Monte Carlo points.

The points are data/mc_cases.json of the paper (s20_mc_cases.py: seed 2026, latitude uniform on the sphere,
altitude in three strata 0-60,000 ft, months 1958-2026, E of ICRP 103 / E of ICRP 60 / H*(10)), run here
with GCR model 1 instead of model 4, monthly averages, EXT_FINAL on. The program runs in batches of 500
(two at a time), kept in a state file so the job can resume; then the engine is evaluated at every point.
Writes calib/model1_mc.csv (lat, lon, alt_ft, year, month, q, program, engine, d = engine/program - 1).
Usage: python3 calib/model1_mc.py
"""
import concurrent.futures as cf
import json
import os
import pathlib
import shutil
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(ROOT))
import refbin  # noqa: E402

CASES = json.load(open(ROOT / 'docs' / 'paper' / 'journal' / 'data' / 'mc_cases.json'))
CASES = CASES if isinstance(CASES, list) else CASES['cases']
DOSE = {'E103': 2, 'E60': 3, 'H10': 4}
WORK = pathlib.Path(os.environ.get('M1MC_WORK', './work/model1_mc')); WORK.mkdir(parents=True, exist_ok=True)
BATCH = 500


def batch(i):
    f = WORK / f'b{i:03d}.json'
    if f.exists():
        return i, 'cached'
    cs = CASES[i * BATCH:(i + 1) * BATCH]
    lines = [refbin.loc_line(c['lat'], c['lon'], c['alt'], date=f"{c['year']}/{c['month']:02d}/00", dose=DOSE[c['q']], gcr=1) for c in cs]
    t = time.time()
    r, _, wd = refbin.run_loc(lines, ini=dict(GCR_MODEL='1'), timeout=3600); shutil.rmtree(wd)
    assert len(r) == len(cs), (i, len(r), len(cs))
    json.dump([x['dose'] for x in r], open(f, 'w'))
    return i, f'{time.time() - t:.0f}s'


n = (len(CASES) + BATCH - 1) // BATCH
with cf.ProcessPoolExecutor(2) as ex:
    for i, msg in ex.map(batch, range(n)):
        print('batch', i, msg, flush=True)

import opencari  # noqa: E402
import csv  # noqa: E402
eng = opencari.Engine(os.environ.get('OPENCARI_DATA', './CARI_7A_DVD'), gcr_model=1)
prog = sum((json.load(open(WORK / f'b{i:03d}.json')) for i in range(n)), [])
out = ROOT / 'calib' / 'model1_mc.csv'
with open(out, 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['id', 'lat', 'lon', 'alt_ft', 'year', 'month', 'q', 'program', 'engine', 'd'])
    for k, (c, p) in enumerate(zip(CASES, prog)):
        e = eng.dose_rate(c['lat'], c['lon'], alt_ft=c['alt'], year=c['year'], month=c['month'], quantity=c['q']).value
        w.writerow([c['id'], c['lat'], c['lon'], c['alt'], c['year'], c['month'], c['q'], p, e, e / p - 1 if p else ''])
        if k % 1000 == 0:
            print('engine', k, flush=True)
print('wrote', out)
