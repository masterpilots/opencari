# Reading the FAA program's own routines (20 Dec 2026)

The Linux CARI-7A 4.2.0 executable is not stripped: its routine names are visible (dose_, shows_, ftd_, kcspline_,
tdspline_, structures_, hff_, pshows_, nshows_, ...). It is a US Government work; we read its routines (decompiler:
angr; runtime values: gdb on a LOC run) to reproduce the same numbers, and write our own code. Nothing is copied.

Tools: /tmp/dec/dec.py (angr decompile by symbol), /tmp/gd/run/{cap,kc,dump}.py (gdb captures). Scripts here.

## Found so far
- dose_ calls, per ion (26) and spectral energy (100): ftd_ (response at depth), shows_, hff_. Superposition branch:
  pftd_, nftd_, pshows_, nshows_. structures_ = VEHICLE shielding (adds depth per shield sector), findcut_ = cutoffs,
  getgcr_ = spectrum, forbush_.
- ftd_: for each of the 19 depth nodes, kcspline over the 19 primary energies; then kcspline over depth at the
  query depth. Energy axis = E_nodes(MeV) * float32(0.001) (= 0.0010000000474974513), so 200.00001, 500.00002,
  1000.00005 GeV at the top. Query energy = atomic WEIGHT (1.0, 4.0, 6.9, 9.0, 10.8, 12.0, 14.0, 16.0, 19.0, 20.2,
  23.0, 24.3, 27.0, 28.1, 31.0, 32.1, 35.4, 39.9, 39.1, 40.1, 44.9, ... float32 values) x energy per nucleon.
  The spectrum side uses integer mass numbers (1, 4, 7, 9, 11, ...).
- Energy-per-nucleon grid: the program's grid is rounded to 4 significant digits (0.01, 0.0115, 0.01322, 0.0152,
  0.01748, ...), not exact 0.01 * 10^(6i/99).
- Depth nodes are float32: 1035.0837, 918.3537, 716.8487, 483.0577, 315.3317, 198.7657, 124.2157, 77.6617, 48.5928,
  30.5677, 19.3575, 12.3383, 7.9173, 3.3999, 0.7309, 0.1508, 0.02462, 0.002941, 0.0 (19 nodes, 0.0 included).
- The response row used for the 0.0 g/cm2 node is NOT the table's Alt=19 row (about 1.01-1.05 x the Alt=18 row
  instead); set at load (loadftdccs_). To identify.
- kcspline(x, y, xq): sort ascending; clamp outside the range to the end value; find the bracketing interval;
  linear value there; replace a zero bracketing node by 1e-30 (in the copy); natural cubic spline (tdspline =
  Numerical Recipes spline/splint, bisection with (int)(float(klo+khi)*0.5f)); use the spline value if it lies
  between the two bracketing node values, else the linear value; a negative result with non-negative brackets
  becomes 1e-30.
- Below 918 g/cm2 (depth > 918.0): value at 918.0 times 0.5 ** ((X - 918.0) / 132.0) (F-GROUND, 132/ln 2 = 190.44).
- Quantity factors applied in ftd_/shows_: FLUX 1.198087403597632e15, N64 2.575075761410234e-11, all doses
  0.8196721119254039 (engine had 1.2000e15, 2.5760e-11, 0.81968).
- Sky weight in dose_: ((float32 pi/2 - asin(min(1, 6374.1/(h_km + 6374.1)))) * 57.29577791868205 + 90) / (2 nsec).
- ftd_ reproduction from the tables (calib/exact/ftd_check.py): within 0.1 % above ~1 GeV for protons once the
  above is applied; the 0.0-node row is the remaining difference.

## Integrated (20 Dec 2026): opencari/faanum.py, Engine(numerics='faa') default
- Also found: the 0 g/cm2 row is 0.13 x table row 19 + row 18 for the 7 dose kinds (loadftdccs_), raw for FLUX;
  the model-4 spectrum is the ISO 15390 LIS (parameters read at run time from the FAA executable in the data folder,
  sha256-checked) with the force field, written to ISO_GCR2.OUT in E10.3 and read back (4 significant digits);
  energy grid and masses in data/derived/faa_numerics.json; bins between midpoints; pass band by rigidity at the
  bin edges, partial bin from the cutoff energy with atomic weight x nucleon mass; constant 2.261946773529053;
  sky fraction with R = 6374.1 km (float32).
- Result, 400 random points, EXT_FINAL=NO! (tests/reference/points_ext_no.json, tests/test_faa_numerics.py):
  318 of 400 identical in all 5 printed digits, the rest within 1e-5 (median 8e-6, max 8e-5). Earlier engine:
  median 1e-3. Against the EXT_FINAL=YES! reference points: median 4.9e-5 (was 1.05e-3), max 1.6e-3: the rest is
  the EXT term (hff_: a power-law extension from the last two bins, to reproduce next).
- Still open for exactness: EXT_FINAL (hff_), the last digit on ~20 % of points (depth from feet, sky details),
  other GCR models on the program grid; then the missing options (SUPERPOS, NVCR 1-4, VEHICLE, model 2).

## 20 Dec 2026 (later): EXT_FINAL, altitude, BIG flights: all reproduced

- **EXT_FINAL (hff_)**: per ion, a power law through the flux at grid points 90 and 100 (energies as the program
  reads them back, 4 significant digits), normalized over the midpoints of bins 98-100; a response linear in energy
  between grid points 50 and 56 (slope weighted by 400); integrated from the last bin's lower edge up, divided by the
  last bin's flux x width; at least 1; multiplies the last bin's contribution. The response is always the TOTAL column
  of the quantity's block of 38 (whatever particle was asked); for DSI3 the program reads the DSI5 total (its
  block-7 branch points at column 228). faanum.ext_multipliers / ext_quantity.
- **Altitude -> depth**: natural cubic spline (tdspline_, end slopes 1e30) through FT-GM.DAT in feet; km -> feet with
  the float32 factor 0.00030479999259114265. faanum.depth_from_feet.
- Points: 399/400 identical in all 5 printed digits, EXT on and off (tests/reference/points_ext_yes.json added); the
  last one sits on a rounding edge (3.6e-5). Old points.json: max 4.8e-5.
- **BIG flights** (gdb capture of every dose_ call and of the sum at 0x46a787): weights 1/2 first and last climb
  point, 1 elsewhere, 1/2 repeated cruise point, (n-1)/n for each of the n descent points; the clock is
  start + int(0.1f + weights summed before the point) minutes, start minutes kept ("2130"); airports read with whole
  seconds of arc, deg + f32(min/60) + f32(sec/3600); elevations in tenths of feet (now everywhere). All 14 test
  flights to the printed digits (max 1.2e-5); DEG flight 6.7e-6.
- Deployed as engine 0.2.8 (opencari-api and opencari-api restarted; /v1/health shows 0.2.8). Backup of 0.2.7 on the
  server: ~/opencari-0.2.7-backup.tgz.
- Still open: SUPERPOS, NVCR 1-4, VEHICLE, GCR model 2 (BO11), LOC per-line C/S fields.

## 20 Dec 2026 (evening): machine precision

Full-precision references: gdb records every dose_ return value (validation/montecarlo/gdb_dose.py) and, in BIG runs,
every rate and weight the program sums (gdb_big.py). Found and reproduced:
- dt2dyear_: decimal year = year + (day of year)/(days in year), leap years counted (29 Feb and /366); hour unused.
  (This was the last printed-digit mismatch.)
- The spectrum grid: get_hpd_iso_ computes the flux on the float32 grid; everything after (response lookups, bin
  edges, pass band, EXT) uses the grid read back from the spectrum file, i.e. 4 significant digits (faanum.EN vs EN_SPEC).
- Sky weight: W = (1 + sin(((f32 pi/2 - asin(R/(R+h))) * 57.29577791868205) * f32 pi/180)) / 2, R = f32 6374.1.
- apcut_: float32 thresholds 8.663000106811523 and 10.399999618530273, double coefficients (geomag.apparent_cutoff).
- Storm correction: (R + 1 - exp(R / -2.9f) * 0.54f) * 0.5.
- km_: depth -> altitude by the kcspline rule through FT-GM.DAT, times float32 0.3048.
- Flights (BIG): NGS GPNHRI inverse and FORWARD/DIRCT1 direct on GRS 80 (f = 0.0033528106811836675), ground speed in
  nautical miles per minute (S * f32(1/1852) / (cruise + (climb + descent) * 0.5)), every point placed from the origin
  at 1852 m per nm; climb altitude elev + k*(level - elev)/n, descent level - k*(level - dest)/n (opencari/ngsgeo.py).
- Airports: at start the program rebuilds AIRPORTS/PORT.NDX as AIRPORTS.DAT + NEWPORTS.DAT sorted line by line and
  takes the first record of a code; a longitude ending in '{' is East (102 "sign errors" in our earlier airport audit
  were our misreading, now removed from airport_corrections.py). 313 of 5,124 codes make the program stop with an
  input conversion error in LOC mode (validation/montecarlo/airports_program_fails.json); VDTI gives coordinates
  that are not in its files.
Result: 4,000 random points: median |d| 1.1e-15, max 2.9e-10; 400 (tests/reference/points_full_precision.json) max
<1e-9; 14 BIG flights: per-point rates ~5e-15. Engine 0.2.9.

## Forbush ratios above 1.3 (20 December 2026, F-FORBUSH-GLE)

The 100,000-point Monte Carlo set found 3 points (of 100,000) off by 36 % to 178 %, all at hours whose FORBUSH.DAT
ratio is above 1.3 (ground-level enhancements: 29 Sep 1989, 6 and 8 Aug 2014). The program uses no hourly ratio
above 1.3: such an hour counts as 1, both as an hourly factor and inside the daily mean of 24. Bracketed on the
file's own values: 1.2999 (1960-11-13 00 UT) is applied, 1.3035 (1984-02-16 09 UT) is not; no file value equals
1.3000, so > and >= cannot be told apart. 48 file hours on 14 days are affected (1960, 1984, 1989, 2005, 2006,
2014, 2019); none is a date used in the paper. spaceweather._gle applies the rule to the file and to the feeds.
Checked under gdb on 21 hourly and 5 daily points: max 4.4e-15. Test: tests/test_options_exact.py.

## NVCR = 4 (20 December 2026)

NVCR=4 uses the altitude-adjusted vertical cutoff for the whole sky (no apparent-cutoff fit). Overrides(nvcr=4).
40 random points under gdb: max 1.0e-13. NVCR 1 to 3 (angular cutoffs, sectors) not done yet.

## A bare year (20 December 2026, F-BARE-YEAR)

A LOC date with month 0 ("2020/00/00") is read by the program as January of that year (potential, cutoff epoch and
everything else): the engine's earlier yearly average differed by up to 0.42 % on the sweep's three bare-year cases.
Engine.dose_rate now reads month 0 as January, with a warning. Checked under gdb: 3 points, max 7e-12.

## Speed without changing a bit (21 December 2026)

0.46 ms -> 0.08 ms per point (3,000 points, E103, June 2015). (1) The depth spline's second derivatives are
computed once per bracketing interval and response (Response._bracket), by the same recursion; (2) the edge
rigidities of bin_weights are precomputed (the cutoff energy stays scalar: an array square rounds differently);
(3) the spectrum-only part of EXT_FINAL is cached per spectrum, the response part done for all ions at once in the
reference's order; (4) the potential table's last month is cached. Checked: the 100,000 points and 300 flights of
validation/montecarlo give the same bits as before; tests/test_fast_paths.py holds the pieces to the reference forms.
