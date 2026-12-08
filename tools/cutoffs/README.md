# Open cutoff grids (build-time tools)

`cutoff_tracer.py` computes the effective vertical cutoff rigidity at 20 km by tracing particle trajectories through
the internal geomagnetic field (IGRF-14), following the method of Shea, Smart & McCracken (1965) and Smart & Shea
(the report reprinted as Appendix A of DOT/FAA/AM-19/04), which made the FAA program's grids. `cutoff_grid.py` builds a
1 x 1 degree grid for one epoch (one latitude row at a time, resumable) and applies the smoothing described for the FAA
2010 grid (5-point running mean in longitude, then 3-point in latitude). The engine reads only the finished grids in
`data/derived/cutoff_grids/`; these tools need numba and are not imported by the engine.

    pip install numpy numba
    python3 tools/cutoffs/cutoff_grid.py --year 2025 --quality fast --out grids

A full grid is about 64,000 points: a few hours on a laptop, under an hour on a 32-core machine.

IGRF-14 coefficients (`data/igrf14coeffs.txt`): International Association of Geomagnetism and Aeronomy (IAGA),
Working Group V-MOD, CC BY 4.0 (https://doi.org/10.5281/zenodo.14012303). Credit IAGA when you use the grids.
