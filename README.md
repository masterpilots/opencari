# OpenCARI

OpenCARI is an open, independent Python implementation of the FAA's CARI-7A model (CARI-7A 4.2.0). It is not an FAA product and is not endorsed, reviewed, approved or certified by the FAA or any other authority.

Version 0.2.9. The package was written for, and is used in, the LogAloft aircrew logbook.

Use it online at https://opencari.org: a calculator for every option, and an API with free keys for research and
teaching (documentation at https://opencari.org/docs, or `docs/API.md` here).

CARI-7A is the FAA's name for its own program, which this software reproduces from public documents and the
program's printed outputs. Agreement is with the program, not with measurements.

It is built only from public material: the FAA documentation reports (AM-21/4, AM-21/5, AM-21/6, AM-19/04),
Copeland's 2017 paper and 2014 thesis, NASA/TP-2015-218569, and the data files that ship inside the FAA's public
CARI-7A package. No FAA source code is involved. The FAA executable was used as the numerical reference to
identify undocumented conventions and to validate the result (`calib/findings.md`, `VALIDATION.md`).

## The FAA package is not included

This release ships none of the FAA's files (shower tables, cutoff grids, atmosphere, heliocentric potentials, Kp,
Forbush, airports, sunspots, executables). To use it:

1. Download `cari_7Aexe.zip` from the FAA Civil Aerospace Medical Institute (CAMI) CARI-7 page yourself and
   extract it.
2. Point `OPENCARI_DATA` (or `--data`) at the extracted `CARI_7A_DVD` folder.

The engine reads those files in place and caches the parsed tables in `<data>/.opencari-cache/` on first use
(about 3 s).

## Install

```
pip install numpy scipy            # Python 3.10+
pip install -e .                   # from a checkout: the package reads data/derived/ from the source tree
export OPENCARI_DATA=/path/to/CARI_7A_DVD
```

## Quick start

Command line:

```
python3 -m opencari point --lat 85 --lon 5 --ft 35000 --date 1998/01
python3 -m opencari point --lat 40.6 --lon -73.8 --ft 37000 --date 2003/10/29 --hour 13 --kind H10
python3 -m opencari run flights.BIG            # writes flights.OUT (CARI format)
python3 -m opencari run route.DEG              # writes route.DAT with per-minute rates
python3 -m opencari run places.LOC             # writes places.ANS
```

Library:

```python
import opencari
eng = opencari.Engine(data_dir)                       # loads tables once; gcr_model=3 for BON14
r = eng.dose_rate(lat, lon, alt_ft=37000, year=2026, month=3, day=0, hour=0,
                  quantity='E103', particle=0)      # r.value microSv/h, r.sigma, r.rapp, r.U_mv, r.warnings

# dose over a flight
from opencari import flight
prof = flight.parse_big(open('x.BIG').read(), flight.Airports(data_dir))[0]
res = flight.integrate_profile(eng, prof)           # res.dose microSv, res.steps per minute
```

Hour codes follow CARI: 0 = daily (or monthly, with day 0) average, 1..24 = UT hour + 1. `Overrides(kp=, rv=,
forbush=)` force the storm index, the 20-km vertical cutoff and the Forbush factor, like `FROMUSER.DAT`.
`Engine(..., ext_final=False)` leaves out the EXT_FINAL term (binary `EXT_FINAL = NO`).

Speed, timed together with the FAA executable on the same 3,000 points, one process each, in three sessions
on two shared CPUs: 0.15 s to load (warm cache), 0.063 to 0.068 ms per point, a 905-minute flight in 81 ms; the
executable takes 2.6 s per run plus 20 to 23 ms per point, so a point is about 300 to 360 times faster (the paper's
Table S26). Timings vary between machines and sessions.

## Agreement with CARI-7A 4.2.0

Status, version 0.2.9. Differences are against the FAA executable run on the same inputs.

| set (against the FAA program) | points | median abs d | 95th pct | max |
|---|---|---|---|---|
| GRID, E103, 10,000–45,000 ft, cutoffs 0–20 GV | 2,592 | 0.0007 % | 0.0028 % | 0.0049 % |
| VCRMAP, E103, 10,000–45,000 ft | 5,256 | 0.0005 % | 0.0023 % | 0.0033 % |
| random points, all 8 kinds, 1965–2026, storms, 10,000–60,000 ft | 175 | 0.0007 % | 0.0026 % | 0.0047 % |
| random points, 2,000–8,000 ft | 46 | 0.0005 % | 0.0015 % | 0.0025 % |
| GCR model 3 (Badhwar–O'Neill 2014), random points (own numerics) | 39 | 0.09 % | 0.29 % | 0.41 % |
| GCR model 1 (ISO 15390 with sunspot modulation), Monte Carlo points 1958–2026, 0–60,000 ft (own numerics) | 12,000 | 0.10 % | 0.34 % | 1.3 % |
| flights, per-minute integration (BIG files) | 14 | 0.58 % | 1.03 % | 1.17 % |
| flights, the program's own BIG sampling (`integrate_big_compat`) | 14 | 0.0004 % | 0.0011 % | 0.0012 % |
| DEG per-minute rates | 25 | 0.001 % | 0.0023 % | 0.0028 % |
| NASEM 2026, 10 published GCR-only scenarios (rerun from the report's inputs) | 10 | 0.00 % | 0.01 % | 0.01 % |

The NASEM row: the National Academies report *Assessing Radiation Exposure, Health Outcomes, and Mitigation
Strategies for Flight Crewmembers* (2026) ran CARI-7A on 25 scenarios and printed the totals in whole
microsieverts. The ten GCR-only scenarios were rerun from the published inputs; the engine agrees with the FAA
executable to its printed digits on all ten (within 0.01 %) (`VALIDATION.md`, `tests/test_nas2026.py`). These are modeled doses, rounded,
not measurements, and the report did not review this engine.

## Known gaps

GCR model 2 and the angle-resolved options NVCR 1-3 are not implemented; GCR models 1, 3 and 5-7 use the
engine's own numerics. `docs/METHODS.md` section 6 lists what is not reproduced; `calib/findings.md` lists every
convention and how it was settled. The engine is not independent of CARI's own transport data: the MCNPX shower
tables are the FAA's.

## Space-weather feeds

The program's own Kp and Forbush files end at the date of the package. `tools/spaceweather_update.py` keeps two
feeds current for later dates (METHODS section 1b): the geomagnetic Kp index from GFZ Potsdam (CC BY 4.0), and an
hourly Forbush factor from the Oulu neutron monitor. **The Forbush feed is off by default.** The Oulu station's data
terms (https://cosmicrays.oulu.fi/readme.html) allow research, education and public non-commercial services and ask
commercial users to contact the station manager first. No count data ship with this package; the script fetches
them from Oulu into your own feed folder. The Forbush half runs only when you set `OPENCARI_FEED_FORBUSH=1`, and by
setting it you accept Oulu's terms for your own use: fine for research and non-commercial services, not for a
commercial service without the station's agreement. The script prints the terms on every run with the switch on.
A service that leaves it off still gets the program's own Forbush file up to its last date and, past it, a
"no Forbush correction" warning on each result. The feed folder
is `OPENCARI_FEED_DIR` (default `data/feed/`).

## Open solar inputs after the program's data

`tools/openfeed_update.py` rebuilds both solar inputs from open data for the months after the program's data
(METHODS section 1c): the monthly potential through the program's own count-to-potential curve, first from the
Apatity neutron monitor through NMDB (the monitor the program itself reads; the Polar Geophysical Institute allows
this use with credit to the Apatity NM station and the Institute), put on the program's scale by a gain worked out at
run time from the package; then from the Mawson neutron monitor (Australian Antarctic Division, CC BY 4.0); then
NASA ACE/CRIS and NOAA GOES. The hourly Forbush factor comes from the same monitor. Results for those months are
labeled `open-estimate` with a sigma and a dose range. Against the program's file: about 0.1-0.25 % in the monthly
count (Apatity; 0.3 % from Mawson) and 0.12 % in the hourly factor (Mawson 0.42 %). It needs numpy, and pyhdf and netCDF4 for the fallback. Credit the sources as `open_status.json` and the
feed headers say.

## Cutoff grids after 2010

The program holds its 2010 cutoff grid for every later date. The engine uses grids for 2015, 2020, 2025 and a 2030
forecast instead (`data/derived/cutoff_grids/`, METHODS section 2a), made with the program's method in IGRF-14
(International Association of Geomagnetism and Aeronomy, CC BY 4.0, https://doi.org/10.5281/zenodo.14012303) and
anchored to the program's 2010 grid; our own 2010 grid matches the program's to 0.007 GV in the median. By 2025
the field change moves the dose rate at 40,000 ft by 0.4 % in the median and up to 13.7 %. Results say which grid
they used (`cutoff_source`). For the program's grids alone use `Engine(open_cutoffs=False)` or `faa_maps=True` in
a request. `tools/cutoffs/` rebuilds the grids (needs numba; hours on many cores).

Solar modulation for 1951-1957 is reconstructed from the published
modulation-potential series of Usoskin et al. (2017) and is reported as an estimate with a range.

Optional: `opencari.backends` offers three modes (`OPENCARI_MODE`): `ours`, `faa` (runs the FAA executable you
supply, `OPENCARI_FAA_RUN`) and `dual` (ours answers, the executable runs on the same points, and differences beyond
a tolerance are stored in SQLite). `python3 -m opencari.service` serves them over HTTP with a bearer key.

## Tests

```
OPENCARI_DATA=/path/to/CARI_7A_DVD python3 -m pytest -q tests
OPENCARI_DATA=... OPENCARI_FAA_RUN=... python3 -m pytest -q tests    # includes the dual-backend tests
OPENCARI_DATA=... python3 calib/validate.py                        # regenerates VALIDATION.md
```

The tests that need the FAA data folder are skipped without `OPENCARI_DATA`. The regression references
(`tests/reference/*.json`) are numerical outputs of the FAA executable; `calib/refbin.py` regenerates them where the
Linux executable runs (x86-64).

## Citing

See `CITATION.cff`. The accompanying paper, "OpenCARI: an open, independent implementation of the FAA CARI-7A aircrew dose model", has been prepared for peer review (preprint: https://opencari.org/papers/opencari/). A comparison dataset
is deposited separately.

## License

Apache License 2.0 (`LICENSE`, `NOTICE`). Copyright 2026 Masterpilots LLC. Contact: the GitHub issues page.
Author: Carlos Bousono, ORCID 0009-0000-3999-0345.
