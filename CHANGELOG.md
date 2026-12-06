# Changelog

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
