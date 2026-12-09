# Methods: what the engine computes and where each piece comes from

The engine reproduces the FAA CARI-7A 4.2.0 method for its default configuration: GCR model 4
(ISO local interstellar spectrum modulated by the CARI-6 heliocentric potential), isotropic
showers with the apparent cutoff applied to the whole sky (NVCR = 0), nuclear transport (no
superposition), no vehicle shielding, `EXT_FINAL = YES`. Every equation below is cited to a
public FAA document; every convention the documents leave open was settled by experiment against
the binary and is recorded in `calib/findings.md` (F-codes).

## 1. Primary spectrum at the top of the magnetosphere (`spectrum.py`)

Flux per ion Z = 1..28 on CARI's 100-point grid in kinetic energy per nucleon, E_n(i) =
0.01·10^(6i/99) GeV/n, total energy E = A_Z E_n (mass numbers as the program uses them, F-SPECTRUM):

    F(E) = F0(E0) · (P(E)/P(E0))²,   E0 = E + U·Z,   P(E) = sqrt(E² + 2 A E m)

(AM-21/4 Eqs 7–9; Gleeson and Axford 1967), U the heliocentric potential of the month from
`SOLARMOD/MV-DATES.L99` (MV → GV), m = 0.938272 GeV. F0 is the ISO/Nymmik LIS as a numerical
table derived from the program's own spectrum output (`data/derived/iso_lis_model4.csv`,
PROVENANCE §2), interpolated log-log. Units: nuclei per (m² s sr GeV). Ions Z = 27, 28 are in the
spectrum but have no shower table and do not contribute (as in the binary).

### 1a. Dates before the program's table: reconstructed solar modulation, 1951–1957

The program's potential table starts in January 1958, and so does the program itself. For
1951–1957 the engine uses an **estimate**, kept apart from the table and labeled as such:
`data/derived/solarmod_reconstructed.csv`, 84 months, made by `calib/derive_solarmod_1951.py`
(report: `calib/solarmod-1951-fit.md`) from the published monthly modulation potential of
Usoskin, Gil, Kovaltsov, Mishev and Mikhailov (2017), J. Geophys. Res. Space Phys. 122, 3875–3887,
doi:10.1002/2016JA023819 (data file `Phi_Table_2017.txt`, University of Oulu, 1951-02 onward;
PROVENANCE §2 and §3).

The two series are not the same quantity: the published φ is the force-field parameter for the
Vos and Potgieter (2015) local interstellar spectrum, the program's U is its own heliocentric
potential for the ISO LIS, and the two detector sets differ. They are made comparable by a
quadratic fit U = a φ² + b φ + c on the 1958–1975 overlap (216 months; residual rms 29 MV, bias
0 by construction; the era next to the gap, and the one whose stations are nearest the 1951–1964
Climax / Mount Washington record behind the published series). Checked on the whole 1958–2025
overlap: rms 28 MV, with an era-to-era bias from −7/+9 MV (1958–1975) to +23/+30 MV (1996–2025)
and a phase dependence (rms 12–18 MV below 700 MV of φ, 40 MV above). The join is shown, not
hidden: reconstructed 1957-12 = 1,193 ± 44 MV against the table's 1958-01 = 1,151 MV, a jump of
42 MV inside the stated σ and well inside the table's own month-to-month scatter in 1958–1960
(rms 103 MV).

Each reconstructed month carries σ(U) = the fit's residual rms in that month's φ band with a
15 MV era bias in quadrature (19–44 MV; 1951-01, N/A in the source, takes 1951-02 with σ × 1.5).
A result for such a date has `potential_source = "reconstructed-solar-modulation"`,
`potential_sigma` (MV), `value_range` = the dose at U ± σ (about ±1 % of the rate at mid
latitudes and ±2 % at high latitude), and warnings that say the potential is an estimate, that
the Kp index (from 1958) and the Forbush factor (from July 1957) are unavailable for dated
hours (factor 1, no storm correction), and that the cutoff map is held at its earliest epoch
(1965). The dual mode does not compare these dates with the program (it cannot run them): they
are counted as "no reference", never as discrepancies. Dates before 1951 get a clear
`DataUnavailable` error (HTTP 400, "dates before 1951 are not supported: no solar-modulation
data …"). None of the validation in `docs/VALIDATION.md` covers 1951–1957; nothing certified or
validated is claimed for those dates.

### 1b. Space weather past the program's files: the Kp and Forbush feeds (`spaceweather.py`, `tools/spaceweather_update.py`)

The program's Kp file (KP_INDEX.TXT) and Forbush file (FORBUSH.DAT) end on 31 Jul 2026. For dated hours after
that the engine reads two feed files kept in a separate folder (`OPENCARI_FEED_DIR`, default `data/feed/`; the
program's files are never written, and are read first wherever they have the hour):

- `kp_feed.txt`: Kp per 3-hour slot from the GFZ Helmholtz Centre for Geosciences, Potsdam (JSON web service
  at https://kp.gfz.de, CC BY 4.0; Matzka et al. 2021, doi:10.1029/2020SW002641), definitive where published and
  the nowcast for the latest weeks (status D/N). The program's integer Kp is round(Kp): 2.333 (2+) → 2,
  2.667 (3−) → 3. Against the program's file, 1958–2017 agree to 0.07 % of the slots; from 2018 the program's
  file differs in 24 % of the slots (by one unit), 167 of them across the storm threshold
  (`calib/spaceweather-feed-validation.md`). The reason is the file's own sources (its KP_INDEX/Readme.txt, and
  checked month by month against the archived series on 6 Dec 2026): NOAA NGDC files to April 2018, NOAA SWPC's
  estimated Kp from May 2018 to August 2024 (0.32 % of slots differ from the NCEI archive), GFZ definitive for
  September–October 2024, and GFZ's nowcast Kp from November 2024 to the file's end (0 of 5,104 slots differ
  from GFZ's nowcast archive). The program's maintainer takes the series available at the time of each update
  and does not replace it with the definitive values; this feed does replace them. An hour computed on a
  nowcast value is marked `provisional` (`PointResult.provisional`, `FlightResult.provisional`), because the
  definitive value, published about a month later, can move Kp by a third and flip the storm correction at the
  Kp = 5 threshold; an application should recompute such a dose once, when it stops being provisional. When the
  FAA ships a new package whose file covers more days, the file wins over the feed for those days (the engine
  then gives the program's answer, nowcast digits included), so a package update is a second recompute trigger
  for flights in the newly covered span.
- `forbush_feed.txt`: the hourly factor from the Oulu neutron monitor (Sodankylä Geophysical Observatory,
  University of Oulu; hourly pressure-corrected count rate from the online query form) as count / the calendar
  month's mean, the same definition as the program's (AM-21/4 Eq. 1, Lantos 2005). The program's file itself holds
  Deep River's counts to September 1995 and Apatity's from October 1996 (identical hour by hour; the paper's
  section on the Forbush file); Oulu is the nearest station with an open query form. Hours at or below half the month's median are gaps; the running month's ratios are relative to its
  mean so far and labeled provisional. Over 532,000 overlap hours 1964–2026 the rebuilt ratio differs from the
  program's by 0.38 % (median), 1.32 % (95th percentile), 2.0 % (99th); on the sweep's 180 storm-hour cases the
  dose differs by 1.4 % (29 Oct 2003, a normalization offset of that month) and 0.5 % (May 2024) in the median,
  2.3 % at most; the storm-day flight by 1.0 %. The Bartol Research Institute's Thule and McMurdo monitors
  (NSF-supported; NOAA NCEI files 1957–2012) give 0.38 / 1.43 % and serve as the validation cross-check; nothing
  checked from them is available after 2017, and polar stations overstate the GLE spikes the program's file keeps.

A result for a dated hour carries `kp_source` and `forbush_source` (`faa-file`, `feed`, `feed-nowcast`,
`feed-provisional`, `none`) and `forbush_hours` (how many of the 24 hours a daily mean used); an hour with no data
gets factor 1 and no storm correction, and the warnings say which hour. A flight lists the hours it had no data for
in one line. `tools/spaceweather_update.py` is meant to run daily from any scheduler, one request per source with a
User-Agent naming the project, 40-day window, a `--since` backfill. The Forbush half is shipped disabled:
Oulu's data terms allow research and public non-commercial use and ask commercial users to contact the station;
it is turned on (`OPENCARI_FEED_FORBUSH=1`) once the written permission is in (PROVENANCE §3). Nothing in this
section is a certification: it is the measured agreement of open sources with the program's files.

### 1c. The solar inputs past the program's data, from open sources (`openinputs.py`, `tools/openfeed_update.py`)

Both of the program's solar inputs come from one neutron monitor. The monthly heliocentric potential U
(MV-DATES.L99) is a fixed curve of the month's mean hourly count R: Deep River's published monthly means to
September 1995 (U = 668.5 [(8057.7/N)^3.144 − 1], 0.29 MV median over 444 months), then Apatity rescaled to
Deep River's scale. Since August 2013 R is column 6 of FORBUSH.DAT, the mean of that month's hourly Apatity counts
in the same file, and the table follows it to the integer rounding (a degree-6 polynomial in R reproduces Nov 2016 –
Jul 2026 to 0.23 MV median; five months of 2024–2025 were not refreshed after their count changed). The hourly
Forbush factor is each hour's count over that mean (§1b). The executable only reads the table.
(`calib/open_inputs.md`; the table analysis is script s24 of the paper's dataset.)

After the package's last month the engine reads two feed files rebuilt from open data by
`tools/openfeed_update.py` (daily, after the Kp feed):

- `potential_feed.txt` (YYYY MM U sigma src cover R flag): first from Apatity itself, through NMDB (hourly counts
  corrected for pressure and efficiency; the Polar Geophysical Institute allows this use with credit to the Apatity
  NM station and the Institute, 9 Dec 2026). NMDB's Apatity is not the program's feed of the same monitor: the
  monthly ratio between them drifts by about 4 % over 2011–2026 and scatters 0.6 % month to month, so R = NMDB month
  mean × the median ratio over the Forbush file's last 6 months with hourly data, worked out at run time from the package. Held out
  against the program's file, R is within 0.12–0.25 % (median) and 0.8–1.5 % (95th percentile) at 1 to 12 months
  ahead; on the first months after the package (Aug–Oct 2026) U is 14–21 MV above the FAA table; sigma 0.7 % of R,
  src Y. When Apatity covers less than 70 % of a month, R on Apatity's scale from the Mawson neutron monitor
  (Australian Antarctic Division, CC BY 4.0; the Bureau of Meteorology's day files with per-tube counts),
  then U = curve(R). The 17-tube count is rebuilt tube by tube: pressure-corrected minutes (the files' own
  coefficient 0.9852 %/mmHg about 737.43 mmHg), a robust screen of minutes, hours and whole tube-days (1.5 %
  tolerance), and the healthy tubes scaled by their fixed shares, so tube dropouts do not move the level.
  ln R = gain + ln M + two seasonal harmonics (M = the month's mean Mawson count; gain and season fitted to the
  FAA monthly mean, Sep 2020 – Jul 2026). Held out, R is within 0.25–0.36 % (median) and 0.86 % (95th
  percentile), U within 9–19 MV median, about 2 %; sigma is 0.6 % of R, src M. When neither monitor covers 70 % of a
  month, R comes from ACE/CRIS heavy ions (NASA) and GOES-19 >500 MeV protons (NOAA; GOES-16 scale), log-linear:
  0.8–1.4 % median, 2.4–3.7 % p95 in R, 5–7 % in U; sigma 1.8 % of R, src A. Flag P for the running month.
- `forbush_open_feed.txt`, in the format of forbush_feed.txt: the hour over its month mean, from the monitor the
  month's potential used. Apatity (NMDB) against the program's file, 2011–2026: 0.12 % median, 0.54 % p95 (0.007 %
  median in 2011–2013, 0.13–0.21 % a year in 2014–2025, 0.39 % in 2026). Mawson since Nov 2016: 0.42 % median, 1.37 % p95, no time lag
  (backtest Oct 2024 – Jul 2026: 0.45 %, 1.63 %); solar proton events (ground-level enhancements) are larger at
  Mawson than at Apatity.

The engine reads the program's files first, then the opt-in Oulu Forbush feed (§1b), then these. A month from
the potential feed has `potential_source = 'open-estimate'`, `potential_sigma`, a `value_range` for U ± sigma
and a warning; a later month holds the last estimate. Hours from the open Forbush feed have `forbush_source`
`feed-open` or `feed-open-provisional`. The limit is Apatity itself: month to month it scatters 0.44–0.70 %
against every other station (Mawson against Oulu, Kerguelen, Terre Adélie: 0.33–0.36 %), most in northern
winter, partly from snow on its roof (cleared by mild weather; a melt-reset roof-snow term explains part of the
winter dips and is not used yet). The constants and their sources are in `data/derived/open_inputs.json`.

## 2. Geomagnetic cutoff (`geomag.py`)

1. Effective vertical cutoff at 20 km, R_v: bilinear interpolation on the shipped 1°×1° grids
   (`CUTOFFS/*.1X1`, Smart and Shea, epochs 1965–2010, AM-19/04), linear in decimal year between
   epochs (clamped outside; decimal year = Y + day/365, day 15 for a monthly average; F-EPOCH).
2. Geomagnetic storms (specific hour only): R_v,storm = 0.5 (R_v + 1 − 0.54 e^(−R_v/2.9)) when the
   3-hour Kp ≥ 5 (AM-19/04 Eqs 8–9, Al Anid et al. 2009; Kp from `KP_INDEX/KP_INDEX.TXT`, F-KP).
3. Altitude: R_v,adj = R_v ((R+20 km)/(R+h))^2.0353, applied above 20 km only (AM-19/04 Eq. 7; F-ALT-ADJ).
4. Apparent cutoff for the whole sky (three-zone fit to Dorman et al. 2008, AM-19/04 Eqs 4–6,
   constants as the binary applies them, F-APCUT):
   R_app = R_v (1.00005566 + 2.912e-4 R_v) for R_v ≤ 8.66; R_v (0.77372441 + 2.64169e-2 R_v) for
   8.66 < R_v < 10.4; R_v (1.0343751 + 1.362115e-3 R_v) above.

### 2a. Cutoff grids after 2010, for the current field (`geomag.py`, `tools/cutoffs/`, `data/derived/cutoff_grids/`)

The program's last grid is for 2010 (IGRF2010.1X1); for later dates it holds that grid. Earth's field has moved since
(the north magnetic pole toward Siberia, the South Atlantic weak spot west and deeper), so for later dates the engine
blends through open grids for 2015, 2020, 2025 and a 2030 forecast, linear in decimal year as between the program's own
epochs, and holds the last one after 2030.

- **How they are made.** The program's grids are Smart and Shea's trajectory-traced effective vertical cutoffs at 20 km
  in the internal field only (the report reprinted as Appendix A of DOT/FAA/AM-19/04; every grid file says "derived from
  internal magnetic field"). `tools/cutoffs/cutoff_tracer.py` does the same from the published method: a negative particle
  launched vertically from 20 km through IGRF-14 (IAGA, CC BY 4.0), allowed when it reaches 25 Earth radii, rigidity
  scanned down in 0.01 GV steps, effective cutoff = upper cutoff minus the allowed bands of the penumbra, then the
  smoothing described for the 2010 grid (5-point running mean in longitude, 3-point in latitude).
- **Check against the program.** Our 2010 grid (reference settings) against IGRF2010.1X1 over all 64,440 cells: median
  |dRc| 0.007 GV, 0.052 GV at the 95th percentile, 0.17 GV at most (25 S, 29 W). At 40,000 ft (January 2020) that is
  0.01 % of dose in the median, 0.25 % at the 95th percentile, 1.9 % at most.
- **Anchoring.** Each open grid is the program's 2010 grid plus our change since 2010 (our grid for the epoch minus our
  2010 grid), so the engine is continuous at 2010 and only the field change is added. The later epochs use the fast
  settings (RK4 step 0.10 of a gyroradius, 8,000-step cap), which agree with the reference settings within 0.05 GV.
- **Size of the change, 40,000 ft, January 2020 spectrum, against the program's 2010 grid:** by 2025 median |d| 0.40 %,
  5.2 % at the 95th percentile, 13.7 % at most (19 N, 70 W); 20 % of cells change by more than 2 %, 5 % by more than 5 %.
  By region at 37,000 ft: San Juan −8 %, Orlando and Miami −5 %, New York and Boston −4 %, São Paulo, Buenos Aires and
  Santiago +6.5 to +7 %, Beijing +3 %; London, Madrid, Tokyo, Anchorage, Sydney, Dubai within about 1 %.
- **Results and switches.** A result says which grids it used: `cutoff_source` = `faa-grid`, `open-computed`, or
  `open-forecast` when the 2030 forecast grid enters the blend (dates after 2025.0); flights report the latest met.
  `Overrides(faa_maps=True)` (or `faa_maps` in a service request) uses the program's grids alone, held at 2010, as
  CARI-7A does; `Engine(open_cutoffs=False)` turns the open grids off for the whole engine. The dual backend always
  compares the program with the engine on the program's grids, so the comparison measures the reimplementation, not the
  field update. Nothing here is an FAA product or a measurement: it is the program's method applied to the current field.

## 3. Altitude, depth and horizon (`atmosphere.py`)

Feet → depth with the shipped `ATMOSPHERE/FT-GM.DAT` (linear in kft); depth → altitude by
inverting the same table (for the horizon). Sky weight W = (1 + sin dip)/2, cos dip = R/(R + h),
R = 6371 km, h ≥ 0 (thesis Eq. 41, "WS = fraction of sky not occulted by Earth"; F-SKY).

## 4. Atmospheric response and dose integration (`tables.py`, `response.py`)

The shipped `SHOWERS/*.dat` tables give, per ion, per primary total energy E_k (1, 2, 5 × 10^j MeV,
1 MeV–1 TeV; F-ENERGY-AXIS) and per tally depth X_a (19 surfaces of the MCNPX model atmosphere,
AM-21/5 Table 3; F-DEPTH-AXIS), the dose per unit primary fluence D_Q for each output quantity Q
and secondary particle, already summed over the secondary spectra with the fluence-to-dose
coefficients of AM-21/5 Table 4. The engine evaluates (thesis Eqs 40–41 with the sector sum
collapsed, NVCR = 0):

    Q(X) = K_Q · 2π W · 3600 · 1e-4 · Σ_Z Σ_i D_Q(Z, E_i, X) · M_Z(E_i) · F_Z(E_i) · ΔE_i   [+ EXT_Q(X)]

* ΔE_i: central-difference width of bin i (edges at arithmetic midpoints), GeV (F-BINS);
* M_Z: pass-band mask — 1 above the cutoff energy E_c = sqrt((R_app Z)² + (A m)²) − A m, 0 below,
  the straddling bin pro-rated by its energy width above E_c (thesis 6.4; F-MASK);
* K_Q: normalization of the shipped tables, 0.81968 for the dose quantities, 1.2000e15 for
  secondary fluence (per second), 2.5760e-11 for NM-64 counts (F-UNITS);
* 2π W · 3600 · 1e-4: solid angle of the visible sky (sr, halved for isotropic incidence), s/h,
  m²→cm²;
* D_Q between nodes (the FAA program's own rules, identified from its diagnostic output,
  F-INTERP-E and F-INTERP-X): in primary energy, a natural cubic spline of D vs E on linear axes
  through all 19 nodes, zeros included (Numerical Recipes `spline`/`splint`), falling back to
  linear interpolation between the two bracketing nodes wherever the spline leaves their range,
  held at the 1 TeV value above it; in depth, a natural cubic spline of D vs X on linear axes
  through the 18 tally depths from 1035.1 to 0.0029 g/cm² (the 0 g/cm² row is not a node), with
  the same per-half-interval linear fallback, held above the 87-km node; below the 918.35 g/cm²
  node the program uses that node's value times exp(−(X − 918.35)/190.44 g/cm²) for everything
  (the 1035.1 row is unused; F-GROUND). Reproduces the program's interpolated response to 5e-4
  where no fallback acts; the fallback regions carry 10³–10⁶ less dose than the cruise energies;
* EXT_Q(X): the program's `EXT_FINAL = YES` addition, a depth-only function per quantity (and per
  secondary for the main kinds) tabulated from the binary at 377 depths
  (`data/derived/ext_final_*.csv`, F-EXT). It is 1–7 % of E103 at cruise (up to 22 % at high
  cutoff and 92 % of the NM-64 count), scales with the spectrum model (12.3 % smaller with
  model 3, its own table), and can be switched off.
* σ (Result.sigma): the program's SIGMA convention, sqrt(Σ (0.5·c_ij)²) over the ion × energy
  contributions c_ij of the integral (AM-21/5: 50 % per spectrum datum for models other than the
  standard ISO model, combined in quadrature; F-SIGMA). A convention, not an accuracy estimate:
  the FAA quotes 18–33 % against measurements (Copeland 2017).
* Forbush factor (specific day/hour): hourly or daily-mean neutron-monitor ratio from
  `FORBUSH/FORBUSH.DAT` multiplies the result (AM-21/4 Eq. 1; F-FORBUSH).

Outputs: ICRP 103 effective dose (E103), ICRP 60 effective dose (E60), ambient dose equivalent
H*(10), whole-body absorbed dose, absorbed dose in 0.5 and 0.3 mm Si, NM-64 counts, and secondary
particle fluence; total or per secondary particle (CARI "P" codes 1–37).

## 5. Flights (`flight.py`, `geodesic.py`)

Route: WGS-84 geodesic (Vincenty inverse/direct, the NOAA FORWARD/INVERSE method named in the
thesis and Copeland 2017) flown at constant ground speed; altitude linear in time between
waypoints; the dose rate is evaluated at the middle of each minute and rate/60 summed (F-FLIGHT;
the binary's DEG long-form output is reproduced to 0.2 %). BIG profiles: climb from the origin
elevation to the first en-route altitude in the stated minutes, en-route altitudes as steps,
descent in the stated minutes; a timed flight advances through hours and days for the Kp and
Forbush lookups. Airports from `AIRPORTS/AIRPORTS.DAT` (zoned-decimal signs; `NEWPORTS.DAT`
first). `integrate_big_compat` reproduces the program's own BIG-mode sampling (half ground speed
during climb and descent, the first cruise minute 1.5 minutes past the top of climb, the last
cruise point repeated, the top-of-climb point dropped; F-BIG) to 0.4 % for comparisons with the
program; `integrate_profile` is the better integration and the one the service uses.

## 5b. GCR model 3 (Badhwar–O'Neill 2014)

`Engine(gcr_model=3)` uses the NASA BON2014 flux at 1 AU as a function of its modulation
potential φ, tabulated from the NASA executable shipped in the FAA package (49 φ nodes,
`data/derived/bon14_flux_phi_table.npz`, ln flux linear in φ, 0.35 % of the executable), with
φ(t) from the executable's monthly series averaged over the days of the month as CARI does
(`bon14_phi_monthly.csv`); flux per MeV/n is converted to nuclei/(m² sr s GeV) of total energy on
the 100-point grid (F-BON14). The model-3 doses match the binary's to 0.4 %. The physics behind
the table — the Fokker–Planck transport of NASA/TP-2015-218569 — is implemented in
`opencari/bon14.py` as an experimental solver that agrees with the executable to 4–8 % only (the
executable's numerics differ from the TP's stated constants), so the table is what the engine
uses. Past the end of the executable's sunspot series its φ is wrong (averaged with zeros); the
engine holds the last complete month and reports it in `Result.warnings`.

## 5c. Dual mode and what is kept of every comparison

In dual mode (`backends.DualBackend`) the engine answers and the FAA program is run on the same
inputs in a background thread. Every comparison is stored (`comparisons`: kind, quantity, ours, faa,
relative difference, the compact conditions, both versions; 30 days), every one over the 2 %
tolerance is kept for good with its full conditions (`discrepancies`), and the per-day counts are
kept for good (`stats`). Dates before 1958 have no reference and are counted as such (§1a). The
store never touches the request path: writes run only in the comparison thread and a failed write
is counted, not raised. The point of the 30-day table is the distribution, not the outliers: it is
what says whether the engine's agreement with the program moves when either side's data changes
(`tools/discrepancies.py`, MANUAL §6).

## 5a. GCR model 1 (ISO 15390 with sunspot-driven modulation)

`Engine(gcr_model=1)` computes the ISO 15390:2004 spectrum (its Equations 1–8 and Table 1) with the
program's own conventions (`opencari/iso15390.py`, calibration `calib/model1_fit.py`, F-MODEL1):

- Wolf number W = 0.6 × the SILSO V2 monthly sunspot number in the program's `SUNSPOTS/SN_m_tot_V20.csv`
  (the file is read from the FAA package at run time; it is CC BY-NC and is not shipped here).
- Equation 2 (R0) uses W of the month containing t − Δt; Equations 1 and 6 use the mean of W over the 12
  months ending with the month of t (Equation 6: of t − 16 months).
- Each solar cycle has a start, a polarity reversal, Wmin and Wmax. The engine reads the program's cycle table
  from its executable in the package when present; otherwise it builds the same values from the package's
  `GCR_MODELS/ISSTMNX.DAT` (starts) and `GCR_MODELS/MONTHLY.TXT` (monthly maxima), with the corrections recovered
  from the program's spectra: cycle 24 starts at 2008.04; Wmin 1.9 (cycle 20), 0.9 (22), 0 (23–25); cycle 25
  Wmax 78.0 and reversal 2023.3.
- Equation 1's fraction (W − Wmin)/(Wmax − Wmin) is not limited to 1 (in cycle 25 the 12-month mean has
  exceeded 78 since mid-2024, so the program's M changes sign); Equation 6 divides by Wmax.
- The spectrum is evaluated at the 15th of each month on the program's energy grid; energy per nucleon uses
  whole mass numbers, rigidity the standard's elemental masses. The EXT_FINAL term has its own table for this
  model (`data/derived/ext_final_table_model1.csv`).

Against 139 spectra the program dumped (1958–2026): median 0.009 %, 95th percentile 0.045 %, max 0.13 %. On the
12,000 Monte Carlo points run with model 1: median |d| 0.10 %, 95th percentile 0.34 %, max 1.3 %.

## 6. What is not reproduced

The Badhwar–O'Neill 2011 model (2), the SPE spectra (5, 6), user
spectra (7), the angle-dependent transport options (NVCR 1–4), the superposition approximation,
vehicle shielding.
