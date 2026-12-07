"""ISO 15390:2004 galactic cosmic-ray model (CARI-7A "GCR model 1": the ISO spectrum with sunspot-driven modulation).

Written from the equations of the standard (ISO 15390:2004, Sections 3 and 4, Eqs. 1-9, Tables 1-2) and the
description in Copeland (2021a, DOT/FAA/AM-21/4). Solar activity comes from the SILSO monthly sunspot file shipped with the program
(SUNSPOTS/SN_m_tot_V20.csv); the cycle table from the program's Linux executable when the package has it
(otherwise rebuilt from GCR_MODELS/ISSTMNX.DAT and MONTHLY.TXT), read at run time.

Choices the standard leaves to the implementer are module-level settings, fixed to the values that reproduce the
FAA program (see calib/model1_fit.py).
"""
import math
import pathlib

import numpy as np

# Table 1 (Z <= 28): A, C, gamma, alpha. Electrons are not used for dose.
TABLE1 = {
    1: (1.0, 1.85e4, 2.74, 2.85), 2: (4.0, 3.69e3, 2.77, 3.12), 3: (6.9, 19.5, 2.82, 3.41), 4: (9.0, 17.7, 3.05, 4.30),
    5: (10.8, 49.2, 2.96, 3.93), 6: (12.0, 103.0, 2.76, 3.18), 7: (14.0, 36.7, 2.89, 3.77), 8: (16.0, 87.4, 2.70, 3.11),
    9: (19.0, 3.19, 2.82, 4.05), 10: (20.2, 16.4, 2.76, 3.11), 11: (23.0, 4.43, 2.84, 3.14), 12: (24.3, 19.3, 2.70, 3.65),
    13: (27.0, 4.17, 2.77, 3.46), 14: (28.1, 13.4, 2.66, 3.00), 15: (31.0, 1.15, 2.89, 4.04), 16: (32.1, 3.06, 2.71, 3.30),
    17: (35.4, 1.30, 3.00, 4.40), 18: (39.9, 2.33, 2.93, 4.33), 19: (39.1, 1.87, 3.05, 4.49), 20: (40.1, 2.17, 2.77, 2.93),
    21: (44.9, 0.74, 2.97, 3.78), 22: (47.9, 2.63, 2.99, 3.79), 23: (50.9, 1.23, 2.94, 3.50), 24: (52.0, 2.12, 2.89, 3.28),
    25: (54.9, 1.14, 2.74, 3.29), 26: (55.8, 9.32, 2.63, 3.01), 27: (58.9, 0.10, 2.63, 4.25), 28: (58.7, 0.49, 2.63, 3.52),
}
M_P, M_N = 0.938, 0.939                      # GeV (protons), GeV/nucleon (nuclei)
REVERSALS = {19: 1958.21, 20: 1968.87, 21: 1979.96, 22: 1989.46, 23: 2000.71, 24: 2011.3}   # t_n (yr)

# Implementation settings (determined from the program's output; see calib/model1_fit.py and calib/findings.md)
SSN_TO_WOLF = 0.6          # SILSO version 2 to the Wolf (version 1) scale, as the program's README says
# The standard lists t_n to cycle 24. The program's own table goes on to cycle 25 with 2023.3 (read from its
# executable when the package has it, see _program_tables; this value is the fallback).
EXTRA_REVERSALS = {25: 2023.3}
# Cycle 25 in the program is not taken from MONTHLY.TXT or ISSWMNX.DAT: its Wmax is a fixed 78.0 and its Wmin 0
# (fallback values for when the executable is not at hand). The 12-month mean has been above 78 since mid-2024,
# so Eq. 1's (W - Wmin)/(Wmax - Wmin) exceeds 1 and M changes sign; the program does not limit it (nor Eq. 6).
# Wmin of cycles 20 to 24 differ slightly from the MONTHLY.TXT minima; values recovered from the program's spectra
# (sharp minima of the fit, calib/model1_fit.py) and used only when the executable's table is not at hand.
CYCLE_OVERRIDES = {20: dict(wmin=1.9), 22: dict(wmin=0.9), 23: dict(wmin=0.0), 24: dict(wmin=0.0),
                   25: dict(wmin=0.0, wmax=78.0)}
PROGRAM_EXE = 'opencari_4.2.0(intel_linux)'   # in the package root; holds the program's cycle tables
TAU_LAG = 1.333333         # yr; the program's 16 months for Eq. 6
LAG_ROUND = 'floor'       # lagged month of Eq. 2: the month containing t - dt (equal twelfths of the year)
# The program starts cycle 24 between October 2007 and January 2008, not at the 2008.9 its ISSTMNX.DAT lists
# (its other cycle starts agree with the file); determined from its spectra, calib/model1_fit.py.
CYCLE_START_OVERRIDES = {24: 2008.04}


class SunspotSeries:
    """Monthly Wolf numbers W (0.6 x the SILSO V2 monthly sunspot number) and the cycle table.

    What the program does, as determined from its ISO_GCR.OUT spectra (calib/model1_fit.py):
    - Eq. 2 (R0) uses the Wolf number of the lagged month itself;
    - Eqs. 1 and 6 use the mean of the 12 months ending with the month of t (Eq. 6: of t - 16 months);
    - the cycle table (start, reversal time, Wmin, Wmax for cycles 1-25) is fixed inside the program, not read
      from its GCR_MODELS files. When the package's Linux executable is next to gcr_dir it is read from there
      at run time (_program_tables). Otherwise it is rebuilt: starts from GCR_MODELS/ISSTMNX.DAT, Wmin and
      Wmax as the lowest and highest monthly values of GCR_MODELS/MONTHLY.TXT within the cycle (the older
      version-1 Wolf numbers up to about 2013, then 0.6 x V2), which is how the program's table was
      evidently made up to cycle 24, and the settings above for cycle 25;
    - Eq. 1 divides by Wmax - Wmin, Eq. 6 by Wmax alone; neither is limited to 1 when W exceeds Wmax.
    Without those two files (gcr_dir None) the cycles fall back to the minima and maxima of the 12-month
    mean of W, which is close in shape but not what the program does."""

    def __init__(self, csv_path, gcr_dir=None):
        t, w = [], []
        for ln in pathlib.Path(csv_path).read_text().splitlines():
            p = ln.split(';')
            if len(p) < 4:
                continue
            ssn = float(p[3])
            if ssn < 0:
                continue
            t.append(int(p[0]) + (int(p[1]) - 1) / 12.0)
            w.append(ssn * SSN_TO_WOLF)
        self.t0 = t[0]
        self.w = np.array(w)
        c = np.cumsum(np.insert(self.w, 0, 0.0))
        self.wa = np.array([(c[i + 1] - c[max(0, i - 11)]) / min(12, i + 1) for i in range(len(self.w))])
        self.cyc = {}
        gd = pathlib.Path(gcr_dir) if gcr_dir else None
        tabs = _program_tables(gd.parent / PROGRAM_EXE) if gd else None
        if tabs:
            ts = tabs['start']
            for k in range(len(ts)):
                self.cyc[k + 1] = dict(start=ts[k], end=ts[k + 1] if k + 1 < len(ts) else 1e9, rev=tabs['rev'][k],
                                       wmin=tabs['wmin'][k], wmax=tabs['wmax'][k])
        elif gd and (gd / 'ISSTMNX.DAT').exists() and (gd / 'MONTHLY.TXT').exists():
            self._cycles_program(gd)
        else:
            self._cycles_own()

    def _index(self, t):
        return min(max(int(math.floor((t - self.t0) * 12.0 + 1e-9)), 0), len(self.w) - 1)

    def at(self, t):
        """12-month mean of W ending with the month containing t."""
        return float(self.wa[self._index(t)])

    def monthly(self, t):
        """W of the month containing t."""
        return float(self.w[self._index(t)])

    def _cycles_program(self, gd):
        starts = [float(l.split()[0]) for l in (gd / 'ISSTMNX.DAT').read_text().splitlines() if l.split()]
        vals, tt = [], []
        for ln in (gd / 'MONTHLY.TXT').read_text().splitlines():
            p = ln.split()
            if len(p) == 13 and p[0].isdigit() and len(p[0]) == 4:
                for m, v in enumerate(p[1:]):
                    if float(v) >= 0:
                        vals.append(float(v)); tt.append(int(p[0]) + m / 12.0)
        vals, tt = np.array(vals), np.array(tt)
        starts = [CYCLE_START_OVERRIDES.get(k + 1, x) for k, x in enumerate(starts)]
        for k, ts in enumerate(starts):
            n = k + 1
            te = starts[k + 1] if k + 1 < len(starts) else 1e9
            m = (tt >= ts) & (tt < te)
            if not m.any():
                continue
            self.cyc[n] = dict(start=ts, end=te, wmin=float(vals[m].min()), wmax=float(vals[m].max()))
            self.cyc[n].update(CYCLE_OVERRIDES.get(n, {}))

    def _cycles_own(self):
        wa, t = self.wa, self.t0 + np.arange(len(self.wa)) / 12.0
        mins = []
        for y0, y1 in ((1952, 1956), (1963, 1966), (1974, 1978), (1984, 1988), (1994, 1998), (2006, 2010), (2017, 2021)):
            m = (t >= y0) & (t < y1)
            j = np.argmin(np.where(m, wa, np.inf)); mins.append((t[j], wa[j]))
        for k, n in enumerate(range(19, 26)):
            ts, wmin = mins[k]
            te = mins[k + 1][0] if k + 1 < len(mins) else 1e9
            m = (t >= ts) & (t < te)
            self.cyc[n] = dict(start=ts, end=te, wmax=float(wa[m].max()), wmin=float(wmin))

    def cycle(self, t):
        for n, c in self.cyc.items():
            if c['start'] <= t < c['end']:
                return n
        return max(self.cyc) if t >= self.cyc[max(self.cyc)]['start'] else min(self.cyc)


def _program_tables(exe):
    """The program's cycle table, read from its Linux executable (an ELF file with its symbols): cycle starts,
    polarity-reversal times, Wmin and Wmax, one value per cycle from cycle 1. None if the file is not there or
    does not have the four arrays."""
    import struct
    try:
        d = pathlib.Path(exe).read_bytes()
    except OSError:
        return None
    if d[:5] != b'\x7fELF\x02' or d[5] != 1:
        return None
    shoff, = struct.unpack_from('<Q', d, 0x28)
    shentsize, shnum = struct.unpack_from('<HH', d, 0x3A)
    sec = [struct.unpack_from('<IIQQQQIIQQ', d, shoff + i * shentsize) for i in range(shnum)]
    want = {'start': b'scn_$TS', 'rev': b'sfd_$TF', 'wmin': b'wavemin_$TESTWMIN', 'wmax': b'wavemax_$TESTWMAX'}
    out = {}
    for s in sec:
        if s[1] != 2:                                   # the symbol table
            continue
        stroff = sec[s[6]][4]
        for o in range(s[4], s[4] + s[5], 24):
            name, _, _, shndx, value, _ = struct.unpack_from('<IBBHQQ', d, o)
            nm = d[stroff + name:d.index(b'\0', stroff + name)]
            for key, pre in want.items():
                if nm.startswith(pre + b'.') and 0 < shndx < shnum:
                    off = value - sec[shndx][3] + sec[shndx][4]
                    out[key] = list(struct.unpack_from('<25d', d, off))
    if len(out) != 4:
        return None
    n = next((k for k, x in enumerate(out['start']) if x <= 0), 25)
    return {k: v[:n] for k, v in out.items()} if n else None


def _M(ss, t, n):
    """Eq. 1. The solar-activity term is not limited to 1: above Wmax, M changes sign (as the program does)."""
    c = ss.cyc[n]
    f = max((ss.at(t) - c['wmin']) / max(c['wmax'] - c['wmin'], 1e-9), 0.0)
    tr = c.get('rev') or {**REVERSALS, **EXTRA_REVERSALS}.get(n, 0.5 * (c['start'] + min(c['end'], c['start'] + 11)))
    s = 1.0 if t - tr >= 0 else -1.0
    return (-1) ** (n - 1) * s * (1 - f ** 2.7)


def _dt_years(ss, t, n, R):
    """Eqs. 3-6: lag in years. As the program does it: Eq. 6 divides by Wmax alone and is not limited to 1."""
    c = ss.cyc[n]
    x = max((ss.at(t - TAU_LAG) - c['wmin']) / max(c['wmax'], 1e-9), 0.0)    # over Wmax, not Wmax - Wmin
    tau = (-1) ** n * x ** 0.2
    Tp, Tm = 15.0, 7.5 * R ** -0.45
    return (0.5 * (Tp + Tm) + 0.5 * (Tp - Tm) * tau) / 12.0


def rigidity_spectrum(ss, t, Z, R, A=None):
    """Eq. 7: flux (s m2 sr GV)^-1 at rigidity R (GV, array) for nucleus Z at time t (years)."""
    A0, C, gam, alp = TABLE1[Z]
    A = A or A0
    m = M_P if Z == 1 else M_N
    R = np.asarray(R, float)
    beta = R / np.sqrt(R ** 2 + (A * m / Z) ** 2)
    n = ss.cycle(t)
    out = np.empty_like(R)
    Mt = _M(ss, t, n)
    for k, r in enumerate(R):
        tl = t - _dt_years(ss, t, n, r)
        R0 = 0.37 + 3e-4 * ss.monthly(tl) ** 1.45
        x = beta[k] * r / R0
        delta = 5.5 + 1.13 * (Z / abs(Z)) * Mt * x * math.exp(-x)
        out[k] = C * beta[k] ** alp / r ** gam * (r / (r + R0)) ** delta
    return out


# The program uses whole mass numbers (as its other spectrum files), not Table 1's elemental masses.
PROGRAM_A = [1, 4, 7, 9, 11, 12, 14, 16, 19, 20, 23, 24, 27, 28, 31, 32, 35, 40, 39, 40, 45, 48, 51, 52, 55, 56, 59, 59]


def energy_spectrum(ss, t, Z, E_GeVn, A=None):
    """Eq. 11: flux per (s m2 sr MeV/nucleon) at kinetic energy E (GeV/nucleon, array)."""
    A = A or TABLE1[Z][0]
    m = M_P if Z == 1 else M_N
    E = np.asarray(E_GeVn, float)
    R = (A / Z) * np.sqrt(E * (E + 2 * m))
    beta = np.sqrt(E * (E + 2 * m)) / (E + m)
    return rigidity_spectrum(ss, t, Z, R, A) * (A / Z) * 1e-3 / beta


def program_flux(ss, t, Z, E_total_GeV):
    """Flux as the FAA program tabulates it: per (m2 s sr GeV) of total kinetic energy, at total kinetic
    energies E (GeV). The program splits the energy per nucleon with whole mass numbers and converts to
    per-GeV with them too, but uses Table 1's elemental masses for the rigidity (fits its output best)."""
    Aw = float(PROGRAM_A[Z - 1])
    At = TABLE1[Z][0]
    m = M_P if Z == 1 else M_N
    En = np.asarray(E_total_GeV, float) / Aw
    pc = np.sqrt(En * (En + 2 * m))
    R = (At / Z) * pc
    beta = pc / (En + m)
    return rigidity_spectrum(ss, t, Z, R, At) * (At / Z) * 1e-3 / beta * 1000.0 / Aw
