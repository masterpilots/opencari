"""Shower-table loader (CARI-7A SHOWERS/*.dat) with an .npz cache.

The FAA package ships 26 ion files (H..Fe) plus a neutron file. Each file holds, for
primary energy index k (1..19), tally-depth index a (1..19) and secondary particle index
s (1..38), eight quantities as (value, absolute error) pairs:

    Fluence, E103, E60, H*10, WBD, DSi5, DSi3, N64

Facts established from the FAA reports (AM-21/5 Table 3, thesis Table 6.1) and from
calibration runs of the FAA binary (see calib/findings.md):

* the primary-energy grid is TOTAL kinetic energy, 1, 2, 5 x 10^k MeV from 1 MeV to 1 TeV
  (finding F-ENERGY-AXIS);
* depth index 1 is sea level (1035.1 g/cm2) and 19 is the top of the model atmosphere
  (0 g/cm2); the depths are the tally surfaces of the model atmosphere (F-DEPTH-AXIS);
* secondary index 38 is the total over secondaries 1..37; 1..37 follow the CARI particle
  list (neutrons, photons, e-, e+, mu-, mu+, protons, pi+, pi-, d, t, 3He, alpha, Li..Fe).
"""
from __future__ import annotations

import hashlib
import os
import pathlib

import numpy as np

# Total kinetic energy of the primary at each table node, MeV (AM-21/5 "1, 2, 5... grid").
E_NODES_MEV = np.array([1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 1e4, 2e4, 5e4,
                        1e5, 2e5, 5e5, 1e6], dtype=float)

# Tally-surface depths, g/cm2, index 1..19 (outer surfaces of shells 1, 3, 6, 9, 12, 15,
# 18, 21, 24, 27, 30, 33, 39, 51, 63, 75, 87, 100 of AM-21/5 Table 3, plus sea level).
TALLY_DEPTHS = np.array([1035.1, 918.35, 716.85, 483.06, 315.33, 198.77, 124.22, 77.662,
                         48.593, 30.568, 19.358, 12.338, 7.9173, 3.3999, 0.73092, 0.15083,
                         0.024616, 0.0029411, 0.0], dtype=float)

# Nominal altitudes of the tally surfaces, km (the shells are 1 km thick).
TALLY_ALT_KM = np.array([0, 1, 3, 6, 9, 12, 15, 18, 21, 24, 27, 30, 33, 39, 51, 63, 75, 87, 100],
                        dtype=float)

QUANTITIES = ['FLUX', 'E103', 'E60', 'H10', 'WBD', 'DSI5', 'DSI3', 'N64']

# CARI output-kind numbers (DEFAULT.INP / LOC "D" code) -> quantity column.
KIND_BY_CODE = {1: 'FLUX', 2: 'E103', 3: 'E60', 4: 'H10', 5: 'WBD', 6: 'DSI5', 7: 'DSI3', 8: 'N64'}

# CARI secondary-particle list ("P" code 1..37; 0 = total).
PARTICLES = ['NEUTRONS', 'PHOTONS', 'ELECTRONS', 'POSITRONS', 'NEG MUONS', 'POS MUONS', 'PROTONS',
             'POS PIONS', 'NEG PIONS', 'DEUTERONS', 'TRITONS', 'HELIONS', 'ALPHAS', 'LITHIUM',
             'BERYLLIUM', 'BORON', 'CARBON', 'NITROGEN', 'OXYGEN', 'FLUORINE', 'NEON', 'SODIUM',
             'MAGNESIUM', 'ALUMINUM', 'SILICON', 'PHOSPHORUS', 'SULPHUR', 'CHLORINE', 'ARGON',
             'POTASSIUM', 'CALCIUM', 'SCANDIUM', 'TITANIUM', 'VANADIUM', 'CHROMIUM', 'MANGANESE', 'IRON']

ION_FILES = {1: 'H_shower.dat', 2: 'Heshower.dat', 3: 'Lishower.dat', 4: 'Beshower.dat',
             5: 'B_shower.dat', 6: 'C_shower.dat', 7: 'N_shower.dat', 8: 'O_shower.dat',
             9: 'F_shower.dat', 10: 'Neshower.dat', 11: 'Nashower.dat', 12: 'Mgshower.dat',
             13: 'Alshower.dat', 14: 'Sishower.dat', 15: 'P_shower.dat', 16: 'S_shower.dat',
             17: 'Clshower.dat', 18: 'Arshower.dat', 19: 'K_shower.dat', 20: 'Cashower.dat',
             21: 'Scshower.dat', 22: 'Tishower.dat', 23: 'V_shower.dat', 24: 'Crshower.dat',
             25: 'Mnshower.dat', 26: 'Feshower.dat'}
NEUTRON_FILE = 'nushower.dat'


def sha256_of(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def parse_shower_file(path: pathlib.Path) -> np.ndarray:
    """Return array [19 energies, 19 depths, 38 secondaries, 8 quantities, 2 (value, err)]."""
    arr = np.zeros((19, 19, 38, 8, 2), dtype=np.float64)
    with open(path, 'r', encoding='latin-1') as f:
        for line in f:
            p = line.split()
            if len(p) != 20:
                continue
            try:
                k, a, s = int(p[1]), int(p[2]), int(p[3])
            except ValueError:
                continue
            vals = np.array([float(x) for x in p[4:]], dtype=np.float64).reshape(8, 2)
            arr[k - 1, a - 1, s - 1] = vals
    return arr


class ShowerTables:
    """All ion tables as one tensor T[Z-1, energy, depth, secondary, quantity, (value, err)]."""

    def __init__(self, data_dir: str | os.PathLike, cache_dir: str | os.PathLike | None = None):
        self.data_dir = pathlib.Path(data_dir)
        self.cache_dir = pathlib.Path(cache_dir) if cache_dir else self.data_dir / '.opencari-cache'
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.T = self._load()

    def _load(self) -> np.ndarray:
        showers = self.data_dir / 'SHOWERS'
        files = [showers / ION_FILES[z] for z in range(1, 27)]
        key = hashlib.sha256(''.join(sha256_of(f) for f in files).encode()).hexdigest()[:16]
        cache = self.cache_dir / f'showers-{key}.npz'
        if cache.exists():
            return np.load(cache)['T']
        T = np.zeros((26, 19, 19, 38, 8, 2), dtype=np.float64)
        for z, f in zip(range(1, 27), files):
            T[z - 1] = parse_shower_file(f)
        np.savez_compressed(cache, T=T)
        return T

    def values(self, quantity: str, particle: int = 0) -> np.ndarray:
        """Table values [26 ions, 19 energies, 19 depths] for a quantity and particle (0 = total)."""
        q = QUANTITIES.index(quantity)
        s = 37 if particle == 0 else particle - 1
        return self.T[:, :, :, s, q, 0]

    def errors(self, quantity: str, particle: int = 0) -> np.ndarray:
        q = QUANTITIES.index(quantity)
        s = 37 if particle == 0 else particle - 1
        return self.T[:, :, :, s, q, 1]
