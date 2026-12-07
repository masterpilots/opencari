"""Compare the engine's ISO 15390 model (opencari/iso15390.py) with the FAA program's model-1 spectra.

Input: spectra the program writes to GCR_MODELS/ISO_GCR.OUT when run with GCR model 1 (one LOC line, any
place, the date wanted), copied to M1_DIR as ISO_YYYYMMDD.OUT. The file's first line is the decimal time the
program used; then columns Z, E total kinetic energy (GeV), F per (m2 s sr GeV). Prints, per file and overall,
the median and extremes of F_engine/F_program - 1 for H, He and Fe at 0.1-100 GV.

How the rules in iso15390.py were found (7 Dec 2026): with M and the R0 month left free, the program's spectra
fit to 0.01 % in even cycles, which gave the program's M for each month; M follows Eq. 1 with the 12-month
trailing mean of W and each cycle's extremes taken as the lowest and highest monthly value of
GCR_MODELS/MONTHLY.TXT between the minima listed in GCR_MODELS/ISSTMNX.DAT; the lag then fits with the same
trailing mean at t - 16 months over Wmax - Wmin, and the R0 month is the month containing t - dt (99.4 % of
energies). The program starts cycle 24 in about January 2008, not at ISSTMNX's 2008.9 (bracketed
with spectra for October 2007 and January 2008). 

Settled later the same day from the program's executable (its symbols are kept): the cycle table is fixed inside
it (arrays for cycle starts, reversal times, Wmin and Wmax, cycles 1-25), with cycle 24 starting 2008.04 and
cycle 25 at 2019.96 with reversal 2023.3, Wmin 0 and Wmax 78.0; Eq. 1 divides by Wmax - Wmin and Eq. 6 by
Wmax alone (lag 1.333333 yr), and neither ratio is limited to 1, so M changes sign while the 12-month mean
is above Wmax (mid-2024 on). The engine reads the table from the executable at run time. With that the 133
monthly spectra (1958-2026) agree to median 0.009 %, p95 0.046 %, max 0.13 %.
Usage: M1_DIR=... python3 calib/model1_fit.py
"""
import os
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from opencari import iso15390 as iso  # noqa: E402

PKG = pathlib.Path(os.environ.get('OPENCARI_PKG', './CARI_7A_DVD'))
M1 = pathlib.Path(os.environ['M1_DIR'])

ss = iso.SunspotSeries(PKG / 'SUNSPOTS' / 'SN_m_tot_V20.csv', PKG / 'GCR_MODELS')
allr = []
for p in sorted(M1.glob('ISO_*.OUT')):
    lines = p.read_text().splitlines()
    t = float(lines[0])
    a = np.array([[float(x) for x in ln.split()] for ln in lines[2:] if ln.strip()])
    rel = []
    for Z in (1, 2, 26):
        s = a[a[:, 0] == Z]
        Aw, At = iso.PROGRAM_A[Z - 1], iso.TABLE1[Z][0]
        m = iso.M_P if Z == 1 else iso.M_N
        En = s[:, 1] / Aw
        R = (At / Z) * np.sqrt(En * (En + 2 * m))
        sel = (R > 0.1) & (R < 100)
        rel.append(iso.program_flux(ss, t, Z, s[sel, 1]) / s[sel, 2] - 1)
    r = np.concatenate(rel); allr.append(r)
    print(p.stem, f'{t:.3f}', f'median {np.median(r) * 100:+.3f} %  min {r.min() * 100:+.2f} %  max {r.max() * 100:+.2f} %')
r = np.abs(np.concatenate(allr))
print(f'all: median |d| {np.median(r) * 100:.3f} %, p95 {np.percentile(r, 95) * 100:.3f} %, max {r.max() * 100:.2f} %')
