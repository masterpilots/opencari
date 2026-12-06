"""Badhwar-O'Neill 2014 galactic cosmic ray model (CARI-7A GCR model 3), reimplemented from
NASA/TP-2015-218569 (O'Neill, Golge, Slaba 2015): the steady-state, spherically symmetric
Fokker-Planck (Parker) equation

    (1/r^2) d/dr (r^2 V U) - (1/(3 r^2)) d(r^2 V)/dr * d(alpha T U)/dT = (1/r^2) d/dr (r^2 kappa dU/dr)

solved numerically for U(r, T), the differential flux in particles/(m^2 sr s MeV/n), with the
local interstellar spectrum U0(T) = j0 beta^delta (T + T0)^(-gamma) as the boundary at
Rb = 100 AU, alpha(T) = (T + 2 T0)/(T + T0), V = 400 km/s, and the diffusion coefficient
kappa(r, T) = (kappa0 / V) beta P [1 + (r / r0)^2] / phi,  kappa0 = 1.6e21 cm^2/s, r0 = 4 AU,
P the rigidity in MV, phi the modulation potential in MV. T is the kinetic energy per nucleon
(MeV/n), T0 = 938.272 MeV (the model uses one nucleon rest energy for every ion).

The LIS parameters (Table 2 of the TP; the same values ship in the public CARI-7A package as
GCR_MODELS/BO14_W64/IN/lis_bon14.dat) are read from that file. The modulation potential
phi(t) is read from `data/derived/bon14_phi_monthly.csv`, the monthly series the NASA executable
writes (OUT/running_month_phi.dat) from the SIDC sunspot numbers with its time-delay function;
that function is not published in the TP, so phi is a derived table here (see docs/METHODS.md).

Numerics: energy is marched from a high T (no modulation) downward on a log grid; at each energy
the radial equation is solved implicitly on a uniform grid in r (Crank-Nicolson in T, central
differences in r, inner boundary dU/dr = 0 at r = 0, outer boundary U = U0 at Rb). The flux at
1 AU is interpolated from the grid. Validation against the NASA executable: docs/VALIDATION.md.
"""
from __future__ import annotations

import pathlib

import numpy as np

T0_MEV = 938.272
V_SW_KM_S = 400.0
KAPPA0_CM2_S = 1.6e21
R0_AU = 4.0
RB_AU = 100.0
AU_CM = 1.495978707e13
MASS_NUMBER_BON = np.array([1, 4, 7, 9, 11, 12, 14, 16, 19, 20, 23, 24, 27, 28, 31, 32, 35, 40, 39, 40,
                            45, 48, 51, 52, 55, 56, 59, 59], dtype=float)


def read_lis(path) -> np.ndarray:
    """lis_bon14.dat: Z, gamma, delta, j0 -> array [28, 3] (gamma, delta, j0)."""
    out = np.zeros((28, 3))
    for l in pathlib.Path(path).read_text().splitlines():
        p = l.split()
        if len(p) >= 4 and p[0].isdigit():
            z = int(p[0])
            if 1 <= z <= 28:
                out[z - 1] = [float(p[1]), float(p[2]), float(p[3])]
    return out


LIS_SCALE_GEV = 35.938          # energy scale of the LIS power law as the NASA executable applies it (fit, see docs)


def lis_flux(T, gamma, delta, j0):
    """U0(T) particles/(m^2 sr s MeV/n); T kinetic energy per nucleon in MeV/n. The TP writes
    j0 beta^delta (T + T0)^-gamma; the executable's high-energy fluxes (where modulation vanishes)
    equal j0 beta^delta ((T + T0) / 35.938 GeV)^-gamma for all 28 ions to 0.06 %, so that is the
    form used here (the parameter table is in those units)."""
    beta = np.sqrt(T * (T + 2 * T0_MEV)) / (T + T0_MEV)
    return j0 * beta ** delta * ((T + T0_MEV) / (1000.0 * LIS_SCALE_GEV)) ** (-gamma)


class Bon14:
    def __init__(self, lis_params: np.ndarray, n_r: int = 200, n_t: int = 400, t_min: float = 1.0, t_max: float = 2.0e6,
                 K: float = KAPPA0_CM2_S, p_exp: float = 1.0, r0_au: float = R0_AU):
        self.lis = lis_params
        self.K = K                                           # diffusion scale (cm^2/s per MV of P/phi), see docs
        self.p_exp = p_exp
        self.r0 = r0_au
        self.n_r = n_r
        self.r = np.linspace(0.0, RB_AU, n_r)              # AU
        self.dr = self.r[1] - self.r[0]
        self.T = np.logspace(np.log10(t_min), np.log10(t_max), n_t)   # MeV/n, ascending

    def modulate(self, z: int, phi_mv: float) -> np.ndarray:
        """Flux at 1 AU on self.T for ion Z (1..28) and potential phi (MV)."""
        A = MASS_NUMBER_BON[z - 1]
        gamma, delta, j0 = self.lis[z - 1]
        T = self.T
        U0 = lis_flux(T, gamma, delta, j0)
        beta = np.sqrt(T * (T + 2 * T0_MEV)) / (T + T0_MEV)
        P_mv = (A / z) * np.sqrt(T * (T + 2 * T0_MEV))               # rigidity MV
        alpha = (T + 2 * T0_MEV) / (T + T0_MEV)
        r = self.r
        V = V_SW_KM_S * 1e5                                       # cm/s
        rcm = r * AU_CM
        dr = self.dr * AU_CM
        # kappa in cm^2/s on (r, T): kappa0 * beta * P * (1 + (r/r0)^2) / phi  (kappa0/V * V ... see TP eq 3:
        # kappa = (kappa0 / V) beta P [1+(r/r0)^2] / phi has units of kappa0/phi * ... we follow the stated form
        # with kappa0 in cm^2/s and phi in MV, P in MV, so kappa0/V*V = kappa0: kappa = kappa0 beta P (1+(r/r0)^2)/phi)
        geo = 1.0 + (r / self.r0) ** 2
        n = len(r)
        U = np.zeros((len(T), n))
        U[-1] = U0[-1]                                            # no modulation at the top energy
        # march downward in energy: the equation is first order in T through the adiabatic term
        # (1/(3 r^2)) d(r^2 V)/dr = (2V)/(3r)  for constant V
        from scipy.linalg import solve_banded
        coefT = 2.0 * V / (3.0 * np.maximum(rcm, dr))        # 2V/(3r)
        j = np.arange(1, n - 1)
        rp = 0.5 * (rcm[j] + rcm[j + 1]); rm = 0.5 * (rcm[j] + rcm[j - 1])
        # convection, central differences: (1/r^2) d(r^2 V U)/dr = V (r_{j+1}^2 U_{j+1} - r_{j-1}^2 U_{j-1}) / (2 r_j^2 dr)
        Cp = rcm[j + 1] ** 2 * V / (2 * rcm[j] ** 2 * dr)
        Cm = rcm[j - 1] ** 2 * V / (2 * rcm[j] ** 2 * dr)
        for i in range(len(T) - 2, -1, -1):
            dT = T[i + 1] - T[i]
            kap = self.K * beta[i] * (P_mv[i] / 1000.0) ** self.p_exp * 1000.0 * geo / phi_mv   # cm^2/s at this T (P in GV scaled)
            kp = 0.5 * (kap[j] + kap[j + 1]); km = 0.5 * (kap[j] + kap[j - 1])
            Dp = rp ** 2 * kp / (rcm[j] ** 2 * dr ** 2)
            Dm = rm ** 2 * km / (rcm[j] ** 2 * dr ** 2)
            s_ = coefT[j] * alpha[i] * T[i] / dT
            a = np.zeros(n); b = np.zeros(n); c = np.zeros(n); d = np.zeros(n)
            a[j] = -Cm - Dm
            b[j] = Dp + Dm + s_
            c[j] = Cp - Dp
            d[j] = coefT[j] * alpha[i + 1] * T[i + 1] * U[i + 1, j] / dT
            b[0] = 1.0; c[0] = -1.0; d[0] = 0.0                                  # dU/dr = 0 at r = 0
            a[-1] = 0.0; b[-1] = 1.0; d[-1] = U0[i]                              # U = U0 at Rb
            ab = np.zeros((3, n)); ab[0, 1:] = c[:-1]; ab[1] = b; ab[2, :-1] = a[1:]
            U[i] = solve_banded((1, 1), ab, d)
        return U

    def flux_1au(self, z: int, phi_mv: float) -> np.ndarray:
        U = self.modulate(z, phi_mv)
        j = int(np.searchsorted(self.r, 1.0))
        f = (self.r[j] - 1.0) / (self.r[j] - self.r[j - 1])
        return f * U[:, j - 1] + (1 - f) * U[:, j]


def _tridiag(a, b, c, d):
    n = len(d)
    cp = np.zeros(n); dp = np.zeros(n)
    cp[0] = c[0] / b[0]; dp[0] = d[0] / b[0]
    for i in range(1, n):
        m = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / m if i < n - 1 else 0.0
        dp[i] = (d[i] - a[i] * dp[i - 1]) / m
    x = np.zeros(n)
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x
