# Changelog

## 0.2.9

- FAA compatibility mode (`Engine(compat='faa')`, GCR model 4) agrees with CARI-7A 4.2.0 to one part in a billion
  and with its output to the five significant figures the program reports.
  With the FAA executable in the data folder the engine reads the program's remaining numerical parameters
  from it; it then agrees with the program's unrounded values to
  within 7 x 10^-10 (Monte Carlo: 100,000 points and 300 flights). Without the executable it uses its own
  numerics, about 0.3 % from the program at the 95th percentile. The conventions that make the difference are
  listed in METHODS and in the paper's Table 1. The release carries no FAA code or data file; the numerical
  constants it uses from the program are in data/derived/faa_numerics.json, with their source in calib/exact/NOTES.md.
- Program options: superposition, vehicle shielding and NVCR=4 (`Overrides(nvcr=4)`), each exact against the
  program.
- Flown tracks: `flight.profile_from_track(points)`; Kp quality (`kp_quality`) on every dated-hour result.
- About 300 times faster than the program per point (0.065 ms), with identical results.

## 0.2.5

- Software and comparison dataset are released together under one number. The package version string is
  corrected (the v0.2.2 tag still reported 0.2.1).
- The program's monthly heliocentric potential is now explained: a fixed curve of one neutron monitor's monthly
  mean count (Deep River to September 1995, then Apatity on Deep River's scale; since 2013 an exact function of
  the Forbush file's own monthly count). METHODS section 1c.
- Open solar inputs for months after the program's data: `tools/openfeed_update.py` rebuilds the monthly
  potential and the hourly Forbush factor from the Apatity neutron monitor through NMDB (with credit to the
  Apatity NM station and the Polar Geophysical Institute, which allow this use), then the Mawson neutron monitor
  (Australian Antarctic Division, CC BY 4.0), with ACE/CRIS and GOES as the monthly fallback. Results for those months carry
  `potential_source = 'open-estimate'`, a sigma and a dose range; hours carry `forbush_source = 'feed-open'`.
  The program's own files and the FAA's published table always come first.
- Geomagnetic cutoff grids after 2010: the program holds its 2010 grid for every later date; the engine now uses
  grids for 2015, 2020, 2025 and a 2030 forecast made with the program's method (trajectory tracing in IGRF-14,
  IAGA, CC BY 4.0), each anchored to the program's 2010 grid (METHODS section 2a). Results carry `cutoff_source`
  (`faa-grid`, `open-computed`, `open-forecast`). `Engine(open_cutoffs=False)` or a request's `faa_maps=True`
  gives the program's grids alone; comparisons with the program always use them. The tracer is in `tools/cutoffs/`.

## 0.2.2

- GCR model 1: the ISO 15390:2004 spectrum with sunspot-driven modulation (`Engine(gcr_model=1)`, METHODS
  section 5a), with the program's own conventions and per-cycle table; matches the FAA program to 0.10 % in the
  median and 1.3 % at most on 12,000 random points (1958-2026).
- Point and flight results carry `provisional` (and flights `provisional_minutes`, `kp_source`,
  `forbush_source`) when an hour used GFZ's nowcast Kp or a provisional Forbush hour.

## 0.2.1

0.2.1 (release): the package is published as OpenCARI (`opencari`); its earlier internal name was cari7a. Environment variables are now OPENCARI_*.

- Solar modulation for 1951-1957 reconstructed from the published modulation-potential series (labeled estimates
  with a range; METHODS section 1a).
- Kp and Forbush feeds that extend the geomagnetic storm and Forbush corrections past the dates of the FAA
  program's own files (METHODS section 1b). The Forbush feed is off by default.
- Comparison store: the dual backend records every difference between this engine and the FAA executable that
  exceeds a tolerance, with the conditions, in a SQLite file.

## 0.2.0 and earlier (summary)

- Engine for GCR model 4 (ISO/Nymmik local interstellar spectrum with the program's heliocentric potentials) and
  model 3 (Badhwar-O'Neill 2014, from a tabulated model output).
- Geomagnetic cutoff from the shipped vertical-cutoff grids, storm correction, atmosphere, shower-table response
  and the program's EXT_FINAL term.
- Flight integration: BIG and DEG profiles, Vincenty geodesics, the program's own BIG sampling
  (`integrate_big_compat`) and per-minute integration.
- LOC, BIG, DEG file readers and writers and a command line.
- Calibration notes identifying the program's undocumented conventions (`calib/findings.md`) and regression tests
  against stored outputs of the FAA program.
- Optional backends (ours, FAA executable, dual) and an HTTP service.
