"""Derive the EXT_FINAL term per secondary particle (1..13) for the main output kinds."""
import sys, json, shutil, numpy as np
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent))
import refbin
depths = sorted(set(list(np.round(np.logspace(np.log10(1033.2), np.log10(0.001), 58), 5)) +
                    [918.35, 716.85, 483.06, 315.33, 198.77, 124.22, 77.662, 48.593, 30.568, 19.358, 12.338, 7.9173,
                     3.3999, 0.73092, 0.15083, 0.024616, 0.0029411]), reverse=True)
depths = [float(x) for x in depths]
out = {'depths': depths, 'ext': {}}
for D in (2, 3, 4, 5, 1):
    for P in range(1, 14):
        lines = []
        for X in depths:
            l = f"N, 85.000, E, 5.000, G, {X:.6g}, 1998/01/00, H0, D{D}, P{P}, C4, S0"; assert len(l) <= 66; lines.append(l)
        a, _, wd = refbin.run_loc(lines, fromuser=dict(vcr=0.0001)); shutil.rmtree(wd)
        b, _, wd = refbin.run_loc(lines, fromuser=dict(vcr=0.0001), ini=dict(EXT_FINAL='NO!')); shutil.rmtree(wd)
        assert len(a) == len(depths) == len(b)
        out['ext'][f'{D}:{P}'] = [x['dose'] - y['dose'] for x, y in zip(a, b)]
        print(D, P, flush=True)
        json.dump(out, open('./work/extp/ext_particles.json', 'w'))
