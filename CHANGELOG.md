# Changelog

## 0.2.5

- Software and comparison dataset are released together under one number. The code is that of 0.2.2, with the
  package version string corrected (the v0.2.2 tag still reported 0.2.1).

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
