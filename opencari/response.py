"""Shower-table convolution: primary spectrum x atmospheric response -> dose rate or flux.

Method (thesis 6.4, Eqs 40-41; AM-21/5): for an output quantity Q (E103, E60, H*(10), WBD,
Si doses, NM-64 counts or secondary fluence) the tables give, per primary ion Z, primary
total energy E_k and tally depth X_a, the response D_Q(Z, E_k, X_a) per unit primary
fluence. The dose rate at depth X with primary flux F_Z(E) and cutoff rigidity R_c is

    Q(X) = K_Q * 2*pi*W(h) * 3600 s/h * 1e-4 m2/cm2 * sum_Z sum_i D_Q(Z, E_i, X) M_Z(E_i) F_Z(E_i) dE_i

with W the sky weight (atmosphere.sky_weight), M the pass-band mask of the geomagnetic
cutoff (1 above, 0 below, pro-rated in the bin that straddles the cutoff energy), dE the
central-difference bin widths on CARI's 100-point grid, and K_Q a quantity-dependent
normalization of the shipped tables (findings F-UNITS: 0.81968 for the dose quantities,
1.2000e15 for fluence, 2.5760e-11 for NM-64 counts, as established against the FAA binary).

Interpolation of D between the table nodes:
* in primary energy (identified against the FAA binary, findings F-INTERP-E): natural cubic
  spline of D versus E on linear axes through all 19 nodes, zeros included (the Numerical
  Recipes spline the thesis cites); where the spline leaves the range of the two bracketing
  nodes it falls back to linear interpolation between them; held at the 1 TeV value above
  1 TeV (the program's EXT_FINAL=YES extension is a separate, tabulated term);
* in depth (our own choice; the FAA rule is only partly identified, F-INTERP-X): natural cubic
  spline of ln D versus ln X through the nonzero nodes, evaluated once on a fine log-spaced
  depth grid; per point, linear interpolation of ln D on that grid. Depths above the 87-km
  node (0.0029411 g/cm2) hold the 87-km value.
"""
from __future__ import annotations

import numpy as np
from scipy.interpolate import CubicSpline

from . import tables as T
from . import spectrum as S

# Table normalization constants (F-UNITS). Dose quantities share one constant.
K_QUANTITY = {'FLUX': 1.2000e15, 'E103': 0.81968, 'E60': 0.81968, 'H10': 0.81968, 'WBD': 0.81968,
              'DSI5': 0.81968, 'DSI3': 0.81968, 'N64': 2.5760e-11}
UNIT_FACTOR = 2.0 * np.pi * 3600.0 * 1e-4       # sr (x W) * s/h * m2/cm2

UNITS = {'FLUX': 'particles/sq.cm/sec', 'E103': 'microSv/hr', 'E60': 'microSv/hr', 'H10': 'microSv/hr',
         'WBD': 'microGy/hr', 'DSI5': 'microGy/hr', 'DSI3': 'microGy/hr', 'N64': 'counts/hr'}
# The flux kind is per second; the dose kinds per hour. Both use UNIT_FACTOR (the 3600 is
# folded into K for FLUX by construction of the calibration).

QUANTITY_LABEL = {'FLUX': 'SECONDARY FLUX', 'E103': 'ICRP Pub. 103 EFFECTIVE DOSE',
                  'E60': 'ICRP Pub. 60 EFFECTIVE DOSE', 'H10': 'ICRU AMBIENT DOSE EQ. H(*10)',
                  'WBD': 'AVE WHOLE-BODY ABSORBED DOSE', 'DSI5': 'ABSORBED DOSE IN 0.5mm Si',
                  'DSI3': 'ABSORBED DOSE IN 0.3mm Si', 'N64': 'NM-64 TUBE (BF3)'}

LOG_E_NODES = np.log(T.E_NODES_MEV)
E_GRID_MEV = S.E_TOTAL_GEV * 1000.0            # [28, 100] total MeV
N_ION = 26                                      # H..Fe have tables; Co and Ni (Z=27,28) do not


def _loglog_spline(x_log: np.ndarray, y: np.ndarray, xq_log: np.ndarray, hold_top: bool) -> np.ndarray:
    """Natural cubic spline of ln y vs x_log over the nodes with y > 0; 0 below the first such
    node; above the last node, hold (hold_top) or 0. Used for the depth direction."""
    nz = y > 0
    n = int(nz.sum())
    out = np.zeros_like(xq_log, dtype=float)
    if n == 0:
        return out
    xs, ys = x_log[nz], np.log(y[nz])
    inside = (xq_log >= xs[0]) & (xq_log <= xs[-1])
    if n == 1:
        out[inside] = y[nz][0]
    elif n < 4:
        out[inside] = np.exp(np.interp(xq_log[inside], xs, ys))
    else:
        sp = CubicSpline(xs, ys, bc_type='natural')
        out[inside] = np.exp(sp(xq_log[inside]))
    if hold_top:
        out[xq_log > xs[-1]] = y[nz][-1]
    return out


def energy_spline(e_nodes: np.ndarray, y: np.ndarray, eq: np.ndarray) -> np.ndarray:
    """The FAA energy rule (F-INTERP-E): natural cubic spline of y vs E on linear axes through all
    nodes (zeros included); linear between the bracketing nodes where the spline leaves their
    range; held at the last node above it; 0 below the first node."""
    out = np.zeros_like(eq, dtype=float)
    if not np.any(y > 0):
        return out
    sp = CubicSpline(e_nodes, y, bc_type='natural')
    inside = (eq >= e_nodes[0]) & (eq <= e_nodes[-1])
    v = sp(eq[inside])
    k = np.clip(np.searchsorted(e_nodes, eq[inside], side='right') - 1, 0, len(e_nodes) - 2)
    y0, y1 = y[k], y[k + 1]
    lin = y0 + (y1 - y0) * (eq[inside] - e_nodes[k]) / (e_nodes[k + 1] - e_nodes[k])
    bad = (v < np.minimum(y0, y1)) | (v > np.maximum(y0, y1))
    v = np.where(bad, lin, v)
    out[inside] = v
    out[eq > e_nodes[-1]] = y[-1]
    return out


class Response:
    """Interpolated response for one (quantity, particle), ready for fast per-point evaluation.

    Energy: the FAA rule (energy_spline). Depth: the FAA rule as identified (F-INTERP-X): a
    natural cubic spline of D versus X on linear axes through the 18 tally depths from 1035.1
    down to 0.0029411 g/cm2 (the 0 g/cm2 row is not a node); on each half-interval where that
    spline leaves the range of the two bracketing nodes, linear interpolation between them
    instead. Above the 87-km node the value is held.
    """

    def __init__(self, tabs: T.ShowerTables, quantity: str, particle: int = 0, n_check: int = 24):
        self.quantity = quantity
        self.particle = particle
        self.K = K_QUANTITY[quantity]
        V = tabs.values(quantity, particle)          # [26, 19 E, 19 depth]
        e_nodes = np.asarray(T.E_NODES_MEV, dtype=float)
        # 1) energy interpolation at each depth node -> CE [26, 100, 19]
        CE = np.zeros((N_ION, S.NE, 19))
        for zi in range(N_ION):
            eq = E_GRID_MEV[zi]
            for a in range(19):
                CE[zi, :, a] = energy_spline(e_nodes, V[zi, :, a], eq)
        # 2) depth spline per (ion, grid energy) over the 18 nodes, ascending X
        self.Xn = np.asarray(T.TALLY_DEPTHS[:18], dtype=float)[::-1]        # [18] ascending
        Y = CE[:, :, :18][:, :, ::-1]                                       # [26, 100, 18]
        flat = Y.reshape(-1, 18)
        sp = CubicSpline(self.Xn, flat.T, bc_type='natural', axis=0)       # one spline per column
        self.c = np.transpose(sp.c, (2, 0, 1))                             # [N, 4, 17] coefficients
        self.y = flat                                                        # [N, 18]
        # fallback flags per half-interval: spline leaves the bracket range on that half
        self.bad = np.zeros((flat.shape[0], 17, 2), dtype=bool)
        for j in range(17):
            x0, x1 = self.Xn[j], self.Xn[j + 1]
            lo = np.minimum(flat[:, j], flat[:, j + 1]); hi = np.maximum(flat[:, j], flat[:, j + 1])
            for h, (a, b) in enumerate(((x0, 0.5 * (x0 + x1)), (0.5 * (x0 + x1), x1))):
                xs = np.linspace(a, b, n_check)
                v = sp(xs).T                                                 # [N, n_check]
                self.bad[:, j, h] = np.any((v < lo[:, None] - 1e-300) | (v > hi[:, None] + 1e-300), axis=1)
        self.shape = (N_ION, S.NE)

    GROUND_NODE = 918.35          # below this tally depth the program attenuates exponentially (F-GROUND)
    GROUND_LAMBDA = 190.44        # g/cm2, the same for every ion, energy, quantity and secondary

    def at_depth(self, depth: float) -> np.ndarray:
        """Response [26, 100] at depth X (g/cm2)."""
        x = float(depth)
        if x <= self.Xn[0]:
            return self.y[:, 0].reshape(self.shape).copy()
        if x > self.GROUND_NODE:
            # the program's rule below the 918.35 g/cm2 node: the node's response times
            # exp(-(X - 918.35) / 190.44), identified 4 Dec 2026 (F-GROUND); the 1035.1 node is unused
            return self.at_depth(self.GROUND_NODE) * np.exp(-(x - self.GROUND_NODE) / self.GROUND_LAMBDA)
        if x >= self.Xn[-1]:
            return self.y[:, -1].reshape(self.shape).copy()
        j = int(np.searchsorted(self.Xn, x, side='right') - 1)
        x0, x1 = self.Xn[j], self.Xn[j + 1]
        dx = x - x0
        c = self.c[:, :, j]                                                  # [N, 4]
        v = ((c[:, 0] * dx + c[:, 1]) * dx + c[:, 2]) * dx + c[:, 3]
        h = 0 if x < 0.5 * (x0 + x1) else 1
        bad = self.bad[:, j, h]
        if bad.any():
            y0, y1 = self.y[:, j], self.y[:, j + 1]
            lin = y0 + (y1 - y0) * (dx / (x1 - x0))
            v = np.where(bad, lin, v)
        v = np.maximum(v, 0.0)
        return v.reshape(self.shape)


def cutoff_mask(rapp_gv: float) -> np.ndarray:
    """Pass-band mask [28, 100]: fraction of each energy bin (arithmetic-midpoint edges) above the
    cutoff kinetic energy for rigidity rapp (finding F-MASK)."""
    if rapp_gv <= 0:
        return np.ones((S.NZ, S.NE))
    Z = np.arange(1, S.NZ + 1, dtype=float)
    A = S.MASS_NUMBER
    M = A * S.NUCLEON_MASS_GEV
    Ec = np.sqrt((rapp_gv * Z) ** 2 + M ** 2) - M                 # [28] total GeV at the cutoff
    lo, hi = S.E_EDGES_GEV[:, :-1], S.E_EDGES_GEV[:, 1:]
    frac = (hi - Ec[:, None]) / (hi - lo)
    return np.clip(frac, 0.0, 1.0)


def contributions(resp: Response, depth: float, sky_w: float, flux: np.ndarray, rapp_gv: float) -> np.ndarray:
    """Per (ion, spectral energy) contribution to the dose rate, [26, 100], in the quantity's unit."""
    D = resp.at_depth(depth)
    M = cutoff_mask(rapp_gv)[:N_ION]
    return resp.K * UNIT_FACTOR * sky_w * D * M * flux[:N_ION] * S.DE_GEV[:N_ION]


def integrate(resp: Response, depth: float, sky_w: float, flux: np.ndarray, rapp_gv: float) -> float:
    """Dose rate (or flux) for one point. flux: [28, 100] nuclei/(m2 s sr GeV)."""
    D = resp.at_depth(depth)                                    # [26, 100]
    M = cutoff_mask(rapp_gv)[:N_ION]
    s = np.sum(D * M * flux[:N_ION] * S.DE_GEV[:N_ION])
    return resp.K * UNIT_FACTOR * sky_w * s


def integrate_by_ion(resp: Response, depth: float, sky_w: float, flux: np.ndarray, rapp_gv: float) -> np.ndarray:
    D = resp.at_depth(depth)
    M = cutoff_mask(rapp_gv)[:N_ION]
    return resp.K * UNIT_FACTOR * sky_w * np.sum(D * M * flux[:N_ION] * S.DE_GEV[:N_ION], axis=1)
