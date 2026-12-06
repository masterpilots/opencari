"""Altitude <-> atmospheric depth and the horizon (sky) weight.

Two atmospheres live side by side in CARI-7A (AM-21/5):
* the shipped table ATMOSPHERE/FT-GM.DAT (kft -> g/cm2, 1976 US Standard Atmosphere, sea
  level 1033.24 g/cm2) converts user altitudes in feet or km to depth and depth back to an
  altitude for the horizon calculation;
* the MCNPX model atmosphere (sea level 1035.1 g/cm2) defines the tally depths of the
  shower tables (tables.TALLY_DEPTHS). Dose data are interpolated in depth, never altitude.

Sky weight W = fraction of the full sphere above the true horizon at altitude h:
W = (1 + sin(dip)) / 2 with cos(dip) = R / (R + h), R = 6371 km (thesis 6.4, Eq. 41; the
value matches the binary's printed Skyweight to 1e-5, finding F-SKY).
"""
from __future__ import annotations

import pathlib

import numpy as np

EARTH_RADIUS_KM = 6371.0
FT_PER_KM = 1000.0 / 0.3048


class Atmosphere:
    def __init__(self, data_dir):
        path = pathlib.Path(data_dir) / 'ATMOSPHERE' / 'FT-GM.DAT'
        rows = []
        for line in path.read_text(encoding='latin-1').splitlines():
            p = [x.strip() for x in line.split(',')]
            if len(p) < 2:
                continue
            try:
                rows.append((float(p[0]), float(p[1])))
            except ValueError:
                continue
        a = np.array(rows)
        self.kft = a[:, 0]
        self.depth = a[:, 1]          # decreasing with altitude
        self.sea_level_depth = float(np.interp(0.0, self.kft, self.depth))

    def depth_from_feet(self, feet) -> np.ndarray:
        """Linear interpolation in the shipped kft table."""
        return np.interp(np.asarray(feet, dtype=float) / 1000.0, self.kft, self.depth)

    def depth_from_km(self, km) -> np.ndarray:
        return self.depth_from_feet(np.asarray(km, dtype=float) * FT_PER_KM)

    def km_from_depth(self, depth) -> np.ndarray:
        """Altitude (km) for a depth, by inverting the table (depth decreases with altitude)."""
        d = np.asarray(depth, dtype=float)
        kft = np.interp(-d, -self.depth, self.kft)
        return kft * 0.3048

    @staticmethod
    def sky_weight(alt_km) -> np.ndarray:
        """Fraction of the sphere above the horizon; altitudes below sea level count as sea level."""
        h = np.maximum(np.asarray(alt_km, dtype=float), 0.0)
        dip = np.arccos(EARTH_RADIUS_KM / (EARTH_RADIUS_KM + h))
        return 0.5 * (1.0 + np.sin(dip))
