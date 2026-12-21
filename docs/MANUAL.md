# opencari manual

Version 0.2.1, 4 Dec 2026 (0.2.0 plus reconstructed solar modulation for 1951–1957). How to install, run, call, deploy and maintain the engine. For the
science see `METHODS.md` and the paper in `docs/paper/`; for every convention identified against
the FAA program see `calib/findings.md`; for the numbers see `VALIDATION.md`.

## 1. Install

- Python 3.10 or newer, `pip install numpy scipy` (pytest for the tests). Nothing else.
- The public CARI-7A package unpacked somewhere (in the project: `cari/extract/CARI_7A_DVD/`).
  The engine reads `SHOWERS/`, `CUTOFFS/`, `ATMOSPHERE/FT-GM.DAT`, `SOLARMOD/MV-DATES.L99`,
  `KP_INDEX/`, `FORBUSH/`, `AIRPORTS/` from it. Point to it with `OPENCARI_DATA` or `--data`.
- The first use writes a cache (`<data>/.opencari-cache/`, ~3 s); delete it after replacing any
  data file (the cache is keyed by file hash, so a changed file rebuilds by itself).
- Optional, for dual mode: the FAA Linux executable in a *run copy* of the package (see §6).

## 2. Command line

```
python3 -m opencari point --lat LAT --lon LON (--ft FEET | --km KM | --depth GCM2) --date YYYY/MM[/DD]
                        [--hour H] [--kind E103|E60|H10|WBD|DSI5|DSI3|N64|FLUX] [--particle P]
                        [--kp KP] [--rv GV] [--forbush F] [--by-ion] [--faa] [--data DIR]
python3 -m opencari run FILE.LOC | FILE.BIG | FILE.DEG   [--faa] [--faa-airports] [--data DIR]
```

`point` prints the rate, its unit, the depth, altitude, cutoffs, Kp, Forbush factor, sky weight and
the EXT_FINAL term. `run` writes the CARI output file next to the input (`.ANS` for LOC, `.OUT` for
BIG, `.DAT` with per-minute rates for DEG) in the program's format, so existing CARI tooling reads
it.

**Full compatibility with the FAA program.** `--faa` (library: `Engine(data, compat='faa')`) gives the program's
own results: only its own files are used, so the cutoff grids stay at the 2010 map for later dates, Kp, Forbush and
heliocentric-potential values come only from its tables (no feeds after them, no reconstruction before them), and
airport positions are those of its AIRPORTS.DAT, errors included. Every departure from the program that the engine
offers (open cutoff grids, feeds, airport corrections, and any added later) is switched off in this mode, and the
regression against the program's stored outputs (tests/test_regression.py) runs in it.

**Options of the current mode** (library: fields of `Overrides`; API: the names in brackets). Each is off by
default and switched off in FAA mode:
- `storm_form='source'` (`storm: "source"`): the Kp storm correction in the form of its CREME source, with the factor
  of the quiet cutoff that the printed formula lacks (paper Section 3.5, Table S32).
- `map_1980='interpolated'` (`map_1980`): dates between 1965 and 1990 interpolate between the program's 1965 and 1990
  cutoff maps, leaving out its 1980 map (paper Section 3.4).
- `kp_record='definitive'` (`kp_record`): GFZ's definitive Kp wherever it is published, in place of the program's file
  (which carries NOAA SWPC's estimated Kp from May 2018 and GFZ's nowcast from November 2024). Needs
  `kp_definitive.txt` in the feed folder (tools/spaceweather_update.py writes it weekly).

Every dated-hour result also carries `kp_quality` (definitive, estimated or nowcast: the series behind the Kp used),
with a warning when it is not definitive, and `provisional` when a feed value may still be revised. Doses of H*(10)
and effective dose carry `measured_range` (opencari/uncertainty.py): the range of measured H*(10) relative to the
engine's value on 63 flights with an onboard TEPC (0.91 to 1.24 for 95 % of them), labeled with its basis; it is
evidence from comparison, not a full uncertainty analysis.

**Flown tracks.** `flight.profile_from_track(points)` (API: `POST /v1/track` with `points: [{time, lat, lon,
alt_ft}]`) turns a flown track from ADS-B or FAA surveillance data into a profile: points sorted by time, thinned to
30 s, geodesic and linear altitude between them, dated by the first point; gaps over 30 min are reported.

Dates: `YYYY/MM` or `YYYY/MM/00` = monthly average; `YYYY/MM/DD` with `--hour 0` = daily average;
`--hour 1..24` = that UT hour + 1 (CARI's code; `--hour 13` is 12:00–13:00 UT). Longitudes east
positive, west negative (or 0–360).

## 3. Library

```python
import opencari
eng = opencari.Engine(data_dir, ext_final=True, gcr_model=4)
r = eng.dose_rate(lat, lon, alt_ft=None, depth=None, alt_km=None, year=..., month=..., day=0,
                  hour=0, quantity='E103', particle=0, overrides=None, by_ion=False)
```

`Result` fields: `value`, `unit`, `quantity` (CARI label), `particle`, `depth` (g/cm²), `alt_km`,
`rv_quiet`, `rv_storm`, `rv_adj`, `rapp` (GV), `sky_w`, `U_mv` (heliocentric potential, or the
BON14 φ with model 3), `forbush`, `kp`, `by_ion` (array, when asked), `ext` (the EXT_FINAL part of
`value`), `sigma` (the program's SIGMA convention), `warnings` (a tuple of strings: a held solar
modulation past the last data month, altitude above the 87-km node, depth below sea level, and for
1951–1957 the estimate notes below), `potential_source` (`faa-table`, `reconstructed-solar-modulation`
for 1951–1957, `open-estimate` after the program's table when the open feed is present, `bon2014-phi` with
model 3), `potential_sigma` (MV) and `value_range` (the dose at U ± σ), both only for reconstructed and
open-estimate months (METHODS §1a, §1c); for dated runs `kp_source`, `forbush_source`
(`faa-file`, `feed`, `feed-nowcast`, `feed-provisional`, `feed-open`, `feed-open-provisional`, `none`,
`override`) and `forbush_hours` (METHODS §1b, §1c), and
`cutoff_source` (`faa-grid`, `open-computed` or `open-forecast`: the program's cutoff grids or, after 2010, the open grids for the
current field; `Overrides(faa_maps=True)` keeps the program's grids, METHODS §2a), `provisional` (True when the hour used GFZ's nowcast Kp or a provisional Forbush hour, Oulu's or Mawson's: the dose may change
slightly once the definitive values are published, about a month later; the program's own files and the
definitive feed are final). A `FlightResult` carries the same: `kp_source` and `forbush_source` (the least
settled source met along the flight), `provisional` and `provisional_minutes`.

`gcr_model`: 4 (default; the FAA default: ISO LIS modulated by the CARI-6 heliocentric potential)
3 (Badhwar–O'Neill 2014 via the NASA executable's tabulated output) or 1 (ISO 15390 with sunspot-driven
modulation, METHODS §5a). Other models raise.

`Overrides(kp=None, rv=None, forbush=None)`: force the Kp used for the storm correction, the
quiet vertical cutoff at 20 km (GV) and the Forbush factor, as `FROMUSER.DAT` does.

Flights:

```python
from opencari import flight
airports = flight.Airports(data_dir)
profiles = flight.parse_big(open('x.BIG').read(), airports)           # list of Profile
prof = flight.parse_deg(open('x.DEG').read())                          # one Profile
res = flight.integrate_profile(eng, prof, quantity='E103')              # per-minute, mid-minute
res.dose, res.unit, res.steps                                           # steps: (t, lat, lon, depth, rate, cumulative)
resc = flight.integrate_big_compat(eng, prof)                           # the program's own BIG sampling
```

Build a profile yourself with `flight.Profile(name, year, month, day, hour, waypoints=[Waypoint(lat,
lon, alt_ft, t_min), ...])`; waypoints need increasing `t_min` from 0. `flight.sample_profile(prof,
stride)` yields the sample points without computing doses.

Errors: `ValueError` for a latitude outside ±90 or a month outside 0–12; `spectrum.DataUnavailable`
(a `ValueError`, readable message) for a date before 1951. 1951–1957 are answered from the
reconstructed potentials, labeled and with a range (METHODS §1a). A future month is computed with the
last available potential and flagged in `warnings` (this is what the FAA program does, silently).

## 4. Outputs and units

| quantity | meaning | unit |
|---|---|---|
| E103 | ICRP 103 effective dose rate | µSv/h |
| E60 | ICRP 60 effective dose rate | µSv/h |
| H10 | ambient dose equivalent rate H*(10) | µSv/h |
| WBD | whole-body absorbed dose rate | µGy/h |
| DSI5, DSI3 | absorbed dose rate in 0.5 / 0.3 mm silicon | µGy/h |
| N64 | NM-64 neutron monitor count rate | counts/h |
| FLUX | secondary particle fluence rate | particles/cm²/s |

`particle` 0 = total; 1–37 = one secondary (neutrons, photons, electrons, positrons, µ−, µ+,
protons, π+, π−, d, t, ³He, α, Li … Fe). Flight doses are the rate × time sums in the unit × h
(µSv for the dose kinds).

## 5. Accuracy and limits (what to tell users)

- At flight levels the engine reproduces CARI-7A 4.2.0 to 0.1 % (median) and 0.3 % (95th
  percentile), both for points and for per-minute flight integrations; the program's own BIG
  totals to 0.5 % (1.2 % worst), because its BIG mode samples the climb and descent differently.
- Below the 918 g/cm² node (about 3,000 ft) the program replaces its tables by an exponential
  attenuation with a 190.44 g/cm² length; the engine does the same (0.3 % there).
- `sigma` is the program's convention (50 % per spectrum datum combined in quadrature, about
  6 % of the dose), not an accuracy; the FAA's own validations put the model within 18–33 % of
  measurements.
- The physics (MCNPX shower tables, ISO spectrum, cutoff grids) is the FAA's; the engine is
  numerically equivalent to the program, not more accurate.

## 6. The service and dual mode

`opencari.backends.make_backend(mode)` returns `OursBackend`, `FaaBackend` or `DualBackend`
(`OPENCARI_MODE`, default `dual`). All three have `point(PointRequest)`, `points([...])` and
`flight(Profile, ...)`. In dual mode the engine answers immediately; a daemon thread batches the
same requests to the FAA executable (`opencari.faabin.FaaBinary`, one process per batch, ~4 s plus
25 ms per point) and records every comparison in `DiscrepancyStore` (SQLite, `OPENCARI_STORE`), in
three tables: `comparisons` (one row per comparison: ts, kind point|flight, quantity, ours, faa,
rel, compact conditions as JSON — lat, lon, altitude, date, UT hour for a point; flight name,
date, UT hour, minutes, stride for a flight — engine version, FAA version; kept 30 days,
`OPENCARI_COMPARISON_DAYS`), `discrepancies` (the comparisons whose |ours/faa − 1| exceeds
`OPENCARI_TOLERANCE`, default 0.02, with the full conditions; kept forever) and `stats` (per-day
counts; kept forever). The comparison thread deletes comparisons older than 30 days once a day
and runs VACUUM once a week; no write ever reaches a request: a failed insert is counted
(`store_failures` and `last_store_failure` in `/health`, with `store` = row counts and file size)
and the answer goes out as usual. Each row costs about 235 bytes with its index: 10,000
comparisons a day keep the table at about 70 MB, 100,000 a day at about 700 MB (`OPENCARI_SAMPLE`
or a shorter `OPENCARI_COMPARISON_DAYS` are the levers). Flights are compared as same-stride
totals (every 5th minute on both sides) so the sampling is not what differs. `OPENCARI_SAMPLE=N`
compares one request in N.

The HTTP service (`python3 -m opencari.service --host 127.0.0.1 --port 8790`, bearer key from
`OPENCARI_KEY_FILE`):

| route | body / query | answer |
|---|---|---|
| `GET /health` | – | mode, versions, pending comparisons, FAA errors, `no_reference` (requests before 1958, skipped, not failures), last 7 days of counts |
| | | (the feed's own status is `$OPENCARI_FEED_DIR/feed_status.json`) |
| `POST /point` | `{lat, lon, alt_ft|alt_km|depth, year, month, day?, hour?|ut_hour?, quantity?, particle?, kp?, rv?, forbush?, detail?}` | `{value, unit, quantity, source, potential_source, kp_source?, forbush_source?, provisional?, warnings?, potential_sigma_mv?, value_range?, depth, rapp, U_mv, forbush, kp, ext, ...}` |
| `POST /points` | `{points: [...]}` (≤ 20,000) | `{results: [...]}` |
| `POST /flight` | `{name?, origin?, destination?, year, month, day?, hour?|ut_hour?, quantity?, waypoints: [{lat, lon, alt_ft, t_min}], steps?}` | `{dose, unit, quantity, source, minutes, potential_source, kp_source?, forbush_source?, provisional?, provisional_minutes?, dose_range?, warnings?, steps?}` |
| `GET /discrepancies?since=ISO&limit=N` | – | the stored tuples above tolerance (kept) |
| `GET /comparisons?since=ISO&limit=N` | – | every comparison of the last 30 days |
| `GET /stats` | – | per-day counts |

`ut_hour` (0–23) is the natural input for a host application; the service converts to the CARI hour code.
Errors are JSON `{error: "<readable message>"}`: 400 for bad or missing input and for dates before
1951 (`code: "date-not-supported"`), 500 (`internal error: …`) for anything else; never a bare
exception name.
Deployment is left to the user. The run copy for the FAA
side: a second copy of the package with the Linux executable as `opencari` (chmod +x), `CARI.INI`
with `OS = UNIX` and `MENUS = NO!`, and, for model 3, `runBON2014` (see `calib/refbin.py` and
F-BON14 for the 32-bit libraries it needs).

Weekly review: `python3 tools/discrepancies.py ~/opencari-store.sqlite --since 2026-12-01` prints
the daily counts, the distribution of every comparison of the last 7 and 30 days (n, median, p95,
p99, max |rel| and the share above 2 %) by kind, quantity and altitude band, and the recorded
discrepancies grouped the same way. Expected
population of the store: nothing at the 2 % tolerance; anything that appears is new. A new
kind of discrepancy means either a data update on one side only (§7) or a new finding to add to
`calib/findings.md`.

## 7. Keeping the data current

| file | source | cadence | who |
|---|---|---|---|
| `SOLARMOD/MV-DATES.L99` | FAA heliocentric potentials (web page linked in README.TXT) | monthly | user (download) |
| `KP_INDEX/KP_INDEX.TXT` | GFZ Kp (NGDC format) | monthly | user |
| `FORBUSH/FORBUSH.DAT` | FAA-processed neutron monitor hourly ratios (Apatity) | with the FAA package | user |
| `SUNSPOTS/SN_m_tot_V20.csv`, `GCR_MODELS/BO14_lnx/IN/iss_sidc.dat` | SIDC | monthly (model 3 only) | user |
| `data/derived/bon14_phi_monthly.csv` | rerun the NASA executable after updating its SIDC file | with the SIDC update | engine maintainer |
| `data/derived/ext_final_*.csv`, `iso_lis_model4.csv`, `bon14_flux_phi_table.npz` | re-derive only after a new FAA or NASA program version (`calib/derive_ext_dense.py`, `calib/derive_bon14.py`, findings F-SPECTRUM) | per program release | engine maintainer |

Both sides of dual mode must read the same data folder version; the discrepancy rows carry the
engine and program versions, so a data-only update shows up as a step change in the daily
`sum_abs_rel`.

## 8. Tests and validation

`OPENCARI_DATA=... python3 -m pytest -q tests` (21 tests; the two dual-backend tests need
`OPENCARI_FAA_RUN`). `python3 calib/validate.py` rewrites `docs/VALIDATION.md` from the stored
references and, with `--grid DIR`, from the GRID and VCRMAP runs. To extend the references
where the Linux binary runs: `calib/refbin.py` (`run_loc`, `run_flight_file`, `parse_diag`).

## 9. Known defects of the reference program found on the way

- Model 3 past the end of its sunspot file: the NASA executable averages φ with zeros, so CARI-7A
  gives wrong (high) doses for the last partial month and nonsense after it (F-BON14).
- `MORDATES.2K` overrides are not honored by the 4.2.0 Linux binary (F-SPECTRUM).
- The BIG mode drops the top-of-climb minute and lands half a minute beyond the destination (F-BIG).
- Below the 918 g/cm² node the program ignores its 1035 g/cm² table row and attenuates
  exponentially with a 190.44 g/cm² length that is in no document (F-GROUND).
- LOC lines longer than 66 characters are read wrongly; depths given with more than one decimal are
  truncated by the LOC format (`G, 198.77` is fine, `198.770` is not).
