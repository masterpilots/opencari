# Calibration findings against the FAA CARI-7A 4.2.0 binary

Each entry: what was asked, how it was measured, the rule adopted, status. The binary is the
public FAA package (`cari_7Aexe.zip`, SHA-256 `6e330e8b...3cf0cf`, Linux executable
`cari7a_4.2.0(intel_linux)`), run in the cloud container with `DIAGNOSE = YES` where noted. The
diagnostic file `DIAGNOSE/DIAGDAP.DAT` prints, for every ion Z and spectrum bin e, the response
`ftdcc`, the cumulative dose and the primary flux. Nothing here comes from FAA source code; all of
it is program output or published FAA documentation. Status: **settled** (rule reproduces the
binary to the stated precision), **approximated** (our own documented scheme; residual stated),
**derived** (a numerical table taken from program output), **unexplained**.

## F-ENERGY-AXIS: shower-table energies are total kinetic energy — settled
`ftdcc` becomes constant from the first spectrum bin whose *total* energy exceeds 1 TeV, for every
Z (H bin 84, He bin 74, Fe bin 55 = 18.7 GeV/n). The 19 table energies are 1, 2, 5 x 10^k MeV
total, 1 MeV to 1 TeV (AM-21/5; thesis MCNPX card `erg 1000.00 par 13027`).

## F-SPECTRUM: GCR model 4 = ISO LIS + force field — settled (0.1 %)
`GCR_MODELS/ISO_GCR2.OUT` is rewritten on every run for the run's date. Runs at U = 1, 50, 234,
389, 933, 1000, 1812 MV (MV-DATES.L99 edited for the 1 and 50 MV cases) all invert to one LIS with
E0 = E + U·Z (E total GeV, U GV), P = sqrt(E² + 2AEm), m = 0.938272 GeV (AM-21/4 Eqs 7–9), to
0.1 % (file rounding). Mass numbers read from the file: 1, 4, 7, 9, 11, 12, 14, 16, 19, 20, 23,
24, 27, 28, 31, 32, 35, 40, 39, 40, 45, 48, 51, 52, 55, 56, 59, 59. The grid is 100 points per
nucleon, 0.01·10^(6i/99) GeV/n. The U = 1 MV run inverted to U = 0 is stored as
`data/derived/iso_lis_model4.csv`. The engine reproduces the binary's spectrum files to a median
0.05 %, max 0.2 %. Monthly U comes from `SOLARMOD/MV-DATES.L99` (the "00/YYYY" rows are yearly
values); a month past the table uses the latest entry. `MORDATES.2K` overrides were not honored
by the binary in our test; implemented as documented but unverified.

## F-BINS and F-UNITS: integration weight and table normalization — settled (0.05 %)
Per-bin increment = `ftdcc` × F × 2π·W × 3600 × 1e-4 × ΔE with ΔE the central-difference bin
width E(r − 1/r)/2, r = 10^(6/99) (measured median 0.31675·W·E against 2π·0.36·0.13998 = 0.31665).
At the table nodes `ftdcc` = 0.81968 × table value for every dose quantity (E103, E60, H*(10),
WBD, Si doses), 1.2000e15 for secondary fluence and 2.5760e-11 for NM-64 counts (ratios measured
at bins 34 and 67 across depth nodes; the 918.35 node shows ±0.1 % jitter). The flux kind is per
second and the dose kinds per hour with the same 2π·W·0.36 factor by construction of the fit.

## F-SKY: horizon weight — settled (1e-5)
W = (1 + sin(dip))/2, cos(dip) = R/(R + h), R = 6371 km, h from FT-GM.DAT for a depth input,
h = 0 below sea level. Matches the printed `Skyweight` at 15 altitudes to 1e-5.

## F-DEPTH-AXIS: tally depths — settled
Index 1..19 = 1035.1, 918.35, 716.85, 483.06, 315.33, 198.77, 124.22, 77.662, 48.593, 30.568,
19.358, 12.338, 7.9173, 3.3999, 0.73092, 0.15083, 0.024616, 0.0029411, 0 g/cm2 (outer surfaces of
shells 1, 3, 6, …, 100 of AM-21/5 Table 3, plus sea level). `ftdcc` at bins 34/67 equals
0.81968 × the table value at indices 2, 5, 7, 9, 11, 14, 16 for the corresponding depths.

## F-MASK: cutoff pass band — settled (2e-4)
Bins are bounded by the arithmetic midpoints of the grid energies; a bin contributes the
fraction of its *energy* width above the cutoff kinetic energy E_c(Z) = sqrt((R_app·Z)² + (A m)²) −
A m. Fitted on the straddling bin for protons at seven forced cutoffs: ratio of the implied cutoff
to the apparent cutoff 1.0000 ± 1.4e-4 (rigidity-linear and log-energy variants are 2e-3 and
1.5e-2 off).

## F-APCUT: apparent cutoff — settled (exact)
R_app/R_v = 1.00005566 + 2.912e-4 R_v (R_v ≤ 8.66); 0.77372441 + 2.64169e-2 R_v (8.66 < R_v <
10.4); 1.0343751 + 1.362115e-3 R_v (R_v ≥ 10.4). Read from the binary's `SkyCut` for 45 forced
cutoffs (residual 5e-15). AM-19/04 prints the first and last constants with typos.

## F-ALT-ADJ: altitude adjustment of the cutoff — settled
R_v,adj = R_v ((R + 20 km)/(R + h))^2.0353 (AM-19/04 Eq. 7) is applied only above 20 km: the
printed VCR is unchanged at 0.27–15 km and follows the formula at 24–48 km.

## F-EPOCH: cutoff grid interpolation — settled (0.005 GV = print precision)
Bilinear on the 1°×1° grids (lat −89..89, lon 0..359 wrapped), linear in decimal year between
the six epochs (1965, 1980, 1990, 1995, 2000, 2010), clamped outside, decimal year = Y + day/365
with day 15 for a monthly average. 40 random points: |Δ| ≤ 0.005 GV. The 1965 file uses Fortran
carriage control in column 1.

## F-HOUR, F-KP, F-FORBUSH — settled
Hour code H1..H24 = UT hour 0..23; H0 = daily average (the binary prints "Found Kp= 5 for 2003 10
29 at 0 h" for H1). Kp = integer digit of the 3-hour slot (the +/− thirds ignored); storm
correction (Al Anid) when Kp ≥ 5; skipped for daily and monthly runs. Forbush factor = hourly
ratio column of FORBUSH.DAT (missing 99999 → 1); daily run = mean of the 24 hourly ratios
(0.881375 on 2003/10/29); monthly = 1. A BIG flight date "YYYY/MM/DD, 0000" (or ", 0") is the
daily average, not 00 UT; the flight clock advances across midnight into the next day.

## F-FLIGHT: flight integration — settled (1e-4° positions, 0.1 % rates)
WGS-84 Vincenty geodesic, constant ground speed over the whole BIG flight, altitude linear in
time, dose evaluated at t = k − 0.5 min and rate/60 added. Positions and depths of the DEG example
match the binary's long-form output to the printed digits. A later en-route altitude in a BIG
profile starts as a step at the beginning of its segment (two-step profiles up/down agree with
the binary to 0.5 %, the same as single-altitude flights).

## F-INTERP: response interpolation between table nodes — approximated
The binary's `ftdcc` between table energies and depths is not a plain interpolation of the
total column (non-monotonic values near thresholds; node mismatches of 0.1 %). Our scheme:
natural cubic spline of ln(response) vs ln(E) through the nonzero nodes at each depth node
(0 below the first nonzero node, held above 1 TeV), then natural cubic spline of ln(response)
vs ln(depth) through the depth nodes, evaluated on a 400-point log-depth grid. Residual against
the binary with EXT_FINAL = NO!: ≤ 0.5 % at 100–500 g/cm2 (flight levels), 1–3 % at 20–60 g/cm2,
and the region below 1 km altitude (depth > 950 g/cm2) where the binary dips 20–30 % below both
bracketing nodes (unexplained; up to ±10 % at 2,000 ft).

## F-EXT: the EXT_FINAL = YES term — derived
With the default `EXT_FINAL = YES` the binary adds, in the last spectrum bin of each ion, an
amount that is independent of the cutoff (0, 5, 12 GV) and of the solar modulation (389 and
1812 MV) to the printed precision, and depends on depth only (1.3 % of the dose at sea level,
7 % at 230 g/cm2 for E103, 10–12 % for absorbed doses, 92 % of the NM-64 count). It is not the
integral of the spectrum above the last bin (wrong by factors of 30–900) nor a power-law
extension of the response (no consistent index). The difference binary(YES) − binary(NO!) was
tabulated at 75 depths for the eight total quantities (`data/derived/ext_final_table.csv`) and
for secondaries 1–13 of FLUX, E103, E60, H*(10) and WBD (`ext_final_particles.csv`), and is
added by the engine (switchable). Question for the FAA: what EXT_FINAL computes.

## F-INTERP-E: energy interpolation — settled (5e-4), 4 Dec 2026
With `DIAGNOSE = YES` the binary prints, per ion and per spectral grid energy (100 points), the
response `ftdcc` it uses. At a tally depth given exactly (unit `G`, e.g. 198.77) the energy rule is
isolated: for every secondary, `ftdcc(E)` is a **natural cubic spline of D versus E on linear axes
through all 19 energy nodes, zeros included** (Numerical Recipes `spline`/`splint`; the thesis
cites T. Das's TDSpline, a copy of that routine). Reproduced to 5e-4 (the printing precision)
for neutrons, photons and protons from the first nonzero node upward. Where the spline misbehaves
(negative, or outside the two bracketing node values, which happens for secondaries whose column
rises from zero over several decades, e.g. protons 50–500 MeV), the binary's value is linear
between the bracketing nodes to within 0.1–3.5 %; the exact fallback was not identified, and it
acts only where the response is 10^3–10^6 below its cruise-energy values. Below the first nonzero
node the value is linear from zero. The earlier log-log spline (F-INTERP) is replaced by this.

## F-INTERP-X: depth interpolation — partly identified, 4 Dec 2026
At node energies (1 GeV, 100 GeV) a depth sweep shows `ftdcc(X)` is, within each interval
between tally depths, **two different cubics (in D versus X), one per half-interval, switching at
the arithmetic midpoint** (jump at the switch, e.g. 1.74e-6 at 400 g/cm2 versus 8.8e-6 at 410 for
protons at 1 GeV), each passing through both bracketing nodes, with slopes at a node that agree
from the two sides to 1–4 % (near-C1, not C1). Some halves are exactly linear between the nodes
(a fallback, seen where a cubic would overshoot). No single rule matched better than 0.08 % rms
at 100 GeV (7-node not-a-knot spline in X) and none matched the 1 GeV column: tested global and
windowed natural/not-a-knot/clamped splines, Lagrange 3–5 point stencils, pchip, Akima, in X,
ln X, sqrt X and altitude, for D and ln D. Question for the FAA. The engine keeps its own depth
spline (ln D versus ln X, natural, 400-point fine grid) and reports the residual against the
binary in docs/VALIDATION.md.

## F-GROUND: response below the 918.35 g/cm² node — identified (0.01 %), 4 Dec 2026
Below the 918.35 g/cm² tally depth the program does not interpolate toward the 1035.1 node at
all: for every ion, energy, quantity and secondary, and at any cutoff or date, the response is
the 918.35 value times exp(−(X − 918.35)/190.44 g/cm²) (ratio 0.54197 at 1035 g/cm², spread
0.54193–0.54201 over 2,600 ion × energy cells and six quantity/particle combinations). The 1035.1
node of the tables is unused. Where the 190.44 g/cm² attenuation length comes from is not in the
documentation (it is not the ratio of the two nodes of any column). Implemented in
`Response.at_depth`; the 2,000–8,000 ft random points went from ±10 % to 0.3 % (with the exact numerics of engine 0.2.9,
21 Dec 2026: 0.002 %).

## F-SIGMA: the printed sigma — identified (program/engine median 1.002, 90 % within −0.1/+14.4 % on reference totals ≥ 10,000 ft; 0.9998 and −0.2/+0.1 % on 2,592 grid points), 4 Dec 2026, numbers 9 Dec 2026
AM-21/5 (Uncertainty): the program combines standard uncertainties in quadrature assuming
independence; for GCR models other than the standard ISO model (model 4 is one of those) "a value
of 50 % has been assigned to each datum from the model". The printed SIGMA equals
sqrt(Σ_{ion, energy} (0.5 · c_ij)²) over the 26 × 100 contributions c_ij of the dose integral
(the 2.5 % per coefficient mentioned in the same paragraph is not in it; adding it makes the
match worse). The EXT_FINAL term carries no sigma, which is why the NM-64 count's sigma is 0.5 %.
Implemented as Result.sigma. It is a convention, not a measurement of accuracy: the physical
uncertainty the FAA quotes against measurements is 18–33 % (Copeland 2017).

## F-BIG: the binary's BIG-mode sampling — identified (≤ 0.4 % on 13 of 14 flights, 0.9 % on a 45-min hop), 4 Dec 2026
From the DIAGNOSE point list (`C7A_CHK.DAT`, "Finished:" lines with "Adjusted Dose") of
EXAMPLE.BIG: ground speed v = S / (climb/2 + Σ cruise + descent/2) along the WGS-84 geodesic;
climb points at every minute k = 0..climb at distance k·v/2, altitude linear from the origin
elevation to the first level; cruise points one per minute at climb_end + (k + 1.5)·v (the first
cruise minute starts 1.5 cruise-minutes past the top of climb, then +v per minute through every
level, no jump at level changes); the last cruise point repeated once; descent points at every
minute at v/2 from there with altitude linear down to the destination elevation (the last point
lands v/2 beyond the destination). Every point weighs one minute except the climb's last point,
which the program drops (its total equals Σ rates − rate(top of climb), 0.004 % on EXAMPLE.BIG).
Implemented as `flight.integrate_big_compat` (opt-in); `integrate_profile` keeps the better
per-minute DEG-style integration, which the program's own DEG mode reproduces to 0.2 %.

## F-BON14: GCR model 3 (Badhwar-O'Neill 2014) — reproduced through the NASA executable, 4 Dec 2026
CARI-7A calls the NASA BON2014 executable (shipped in the package, 32-bit Linux; it runs with
libgfortran3, libquadmath0 and libc6-i386) for the month and reads `allflux.dat`. The
executable's flux at 1 AU depends on one parameter, its modulation potential phi (monthly series
`OUT/running_month_phi.dat`; CARI's value for a month is the average over the month's days, which
the mean of the daily-interpolated series matches to 0.07 %). We tabulated the executable's flux
at 49 phi values from 425 to 1404 MV (`data/derived/bon14_flux_phi_table.npz`; ln flux linear in
phi reproduces the executable to 0.35 % at independent phi values) and its phi series
(`bon14_phi_monthly.csv`). The engine's model-3 spectrum matches the binary's to 0.05 % and its
doses to 0.4 % (39 points) once the EXT_FINAL term is taken from a model-3 table
(`ext_final_table_model3.csv`): the term is 12.3 % smaller than with model 4 at every depth, i.e.
it scales with the spectrum model (consistent with an extrapolation of the top bins).
The TP's LIS formula j0 β^δ (T+T0)^−γ reproduces the executable's high-energy fluxes only as
j0 β^δ ((T+T0)/35.938 GeV)^−γ (all 28 ions, 0.06 %), and our Fokker-Planck solver
(`opencari/bon14.py`, experimental) with the TP's κ = κ0 β P (1+(r/r0)²)/φ needs r0 ≈ 1.9 AU and a
per-ion κ0 to come within 4–8 % of the executable across φ: the executable's numerics are not
the TP's stated constants, so the table, not the solver, is what the engine uses.
Defect of the reference: past the end of its sunspot file the executable averages phi with
zeros (353 MV for May 2026 against ~740, 0 from June 2026), so CARI-7A's model-3 doses for those
months are wrong; the engine holds the last complete month instead and says so in
Result.warnings.

## F-MODEL1: GCR model 1 (ISO 15390 with sunspot-driven modulation) — not implemented, 4 Dec 2026
The LIS is the ISO one (the parameters published in Matthiä et al. 2013 reproduce our derived
LIS to 0.1 %), and AM-21/4 gives the modulation potential V(t,R) = 0.37 + 3e-4·W(t−Δt)^1.45 with
the lag Δt(n,R,t) (its eqs 2–4). The exponent Δ(R,t) of the (R/(R+V))^Δ factor and the exact
Wolf-number averaging are in ISO 15390:2004 (paid standard, CHF 44) and in Nymmik's paywalled
papers; 204 binary spectra (1976–2026) show Δ ≈ 5.5 at solar minima and 3.5–4.5 at maxima with
a rigidity dependence we could not pin down without the standard. Open decision: buy ISO
15390 and implement, or leave model 1 out (the FAA default and all its validations use model 4).
