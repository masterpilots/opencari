"""Grid builder for the open cutoff grids (data/derived/cutoff_grids/; METHODS section 2a).

Computes raw effective vertical cutoffs at 20 km on the 1 x 1 degree grid (lat -89..89, lon 0..359 E)
for one IGRF epoch, one latitude row at a time (each finished row is saved, so a stopped run
resumes), then applies the smoothing Smart & Shea describe for the FAA 2010 grid (5-point running
mean in longitude, then 3-point in latitude) and writes an .npz with raw and smoothed grids.

  cutoff_grid.py --year 2025 [--lat-min -89 --lat-max 89] [--quality fast|reference] [--out DIR]
"""
import argparse, json, pathlib, time
import numpy as np
import cutoff_tracer as ct

QUALITY = {'fast': dict(alpha=0.10, maxsteps=8000), 'reference': dict(alpha=0.05, maxsteps=40000)}


def smooth(raw):
    """5-point running mean along longitude (wrapping), then 3-point along latitude (edges use
    the rows available). raw[lat index, lon]."""
    lon = sum(np.roll(raw, k, axis=1) for k in (-2, -1, 0, 1, 2)) / 5.0
    out = lon.copy()
    out[1:-1] = (lon[:-2] + lon[1:-1] + lon[2:]) / 3.0
    if raw.shape[0] > 1:
        out[0] = (lon[0] + lon[1]) / 2.0
        out[-1] = (lon[-1] + lon[-2]) / 2.0
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--year', type=float, required=True)
    ap.add_argument('--lat-min', type=int, default=-89)
    ap.add_argument('--lat-max', type=int, default=89)
    ap.add_argument('--quality', choices=QUALITY, default='fast')
    ap.add_argument('--out', default='grids')
    a = ap.parse_args()
    out = pathlib.Path(a.out) / f'{a.year:.0f}_{a.quality}'
    out.mkdir(parents=True, exist_ok=True)
    lons = np.arange(360, dtype=float)
    lats = list(range(a.lat_min, a.lat_max + 1))
    ct.compute(np.array([0.0]), np.array([0.0]), a.year)          # compile
    t0 = time.time(); done = 0
    for la in lats:
        f = out / f'row_{la:+03d}.npy'
        if f.exists():
            continue
        t = time.time()
        r = ct.compute(np.full(360, float(la)), lons, a.year, **QUALITY[a.quality])
        np.save(f, r)
        done += 1
        print(f'lat {la:+3d}: {time.time()-t:5.1f} s, undecided {int(r[:,5].sum())}, mean Rc {r[:,0].mean():.2f}', flush=True)
    raw = np.stack([np.load(out / f'row_{la:+03d}.npy')[:, 0] for la in lats])
    meta = dict(year=a.year, quality=a.quality, settings={**ct.DEFAULTS, **QUALITY[a.quality]}, lat_min=a.lat_min,
                lat_max=a.lat_max, field='IGRF-14 (IAGA, CC BY 4.0), internal field only',
                method='reverse trajectory tracing, RK4; RC = RU - allowed bands in the penumbra; 20 km, vertical',
                smoothing='5-point longitude then 3-point latitude running mean', seconds=round(time.time() - t0, 1))
    np.savez_compressed(out / 'grid.npz', raw=raw, smooth=smooth(raw), lats=np.array(lats), lons=lons, meta=json.dumps(meta))
    print(f'{done} rows computed in {time.time()-t0:.0f} s -> {out/"grid.npz"}')


if __name__ == '__main__':
    main()
