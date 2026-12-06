"""Derive the EXT_FINAL term on a dense depth grid (totals for the 8 kinds; particles 1..13 for the
five kinds with a particle table) as binary(EXT_FINAL=YES) - binary(EXT_FINAL=NO!) at 85N 5E,
Jan 1998, forced vertical cutoff 1e-4 GV. Writes data/derived/ext_final_table.csv and
ext_final_particles.csv. The term depends on depth only (findings F-EXT)."""
import sys, json, shutil, pathlib, time, os, numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import refbin
ROOT = HERE.parent
MODEL = int(os.environ.get('GCR_MODEL', '4'))          # 4: ISO LIS + heliocentric potential (default); 3: BON14
SUFFIX = '' if MODEL == 4 else f'_model{MODEL}'
PARTICLES = os.environ.get('EXT_PARTICLES', '1') == '1'
depths = sorted(set(list(np.round(np.logspace(np.log10(1033.2), np.log10(0.001), 360), 5)) +
                    [918.35, 716.85, 483.06, 315.33, 198.77, 124.22, 77.662, 48.593, 30.568, 19.358, 12.338, 7.9173,
                     3.3999, 0.73092, 0.15083, 0.024616, 0.0029411]), reverse=True)
depths = [float(x) for x in depths]
KINDS = {1: 'FLUX', 2: 'E103', 3: 'E60', 4: 'H10', 5: 'WBD', 6: 'DSI5', 7: 'DSI3', 8: 'N64'}
work = pathlib.Path('./work/extdense' + SUFFIX); work.mkdir(exist_ok=True)
state_f = work / 'state.json'
state = json.load(open(state_f)) if state_f.exists() else {'depths': depths, 'ext': {}}
assert state['depths'] == depths

def run(D, P):
    key = f'{D}:{P}'
    if key in state['ext']:
        return
    lines = []
    for X in depths:
        l = f"N, 85.000, E, 5.000, G, {X:.6g}, 1998/01/00, H0, D{D}, P{P}, C{MODEL}, S0"; assert len(l) <= 66; lines.append(l)
    t = time.time()
    a, _, wd = refbin.run_loc(lines, fromuser=dict(vcr=0.0001), ini=dict(GCR_MODEL=str(MODEL)), timeout=3600); shutil.rmtree(wd)
    b, _, wd = refbin.run_loc(lines, fromuser=dict(vcr=0.0001), ini=dict(EXT_FINAL='NO!', GCR_MODEL=str(MODEL)), timeout=3600); shutil.rmtree(wd)
    assert len(a) == len(depths) == len(b), (len(a), len(b))
    state['ext'][key] = [x['dose'] - y['dose'] for x, y in zip(a, b)]
    json.dump(state, open(state_f, 'w'))
    print(key, f'{time.time() - t:.0f}s', flush=True)

for D in range(1, 9):
    run(D, 0)
if PARTICLES:
    for D in (2, 3, 4, 5, 1):
        for P in range(1, 14):
            run(D, P)

hdr = open(ROOT / 'data' / 'derived' / 'ext_final_table.csv').read().split('depth_gcm2')[0]
if MODEL != 4:
    hdr = hdr.replace('# CARI-7A "EXT_FINAL = YES" term', f'# CARI-7A "EXT_FINAL = YES" term with GCR model {MODEL} (the term scales with the primary spectrum model)')
hdr = hdr.replace('Derived 2026-12-04', 'Derived 2026-12-04 (dense grid, 377 depths, 2026-12-05)')
with open(ROOT / 'data' / 'derived' / f'ext_final_table{SUFFIX}.csv', 'w') as f:
    f.write(hdr + 'depth_gcm2,' + ','.join(KINDS[d] for d in range(1, 9)) + '\n')
    for i, X in enumerate(depths):
        f.write(f'{X:g},' + ','.join(f"{state['ext'][f'{d}:0'][i]:.5e}" for d in range(1, 9)) + '\n')
if not PARTICLES:
    print('written (totals only)'); sys.exit(0)
hdr2 = open(ROOT / 'data' / 'derived' / 'ext_final_particles.csv').read().split('\n')
hdr2 = '\n'.join(l for l in hdr2 if l.startswith('#')) + '\n'
with open(ROOT / 'data' / 'derived' / f'ext_final_particles{SUFFIX}.csv', 'w') as f:
    f.write(hdr2)
    f.write('depth_gcm2,' + ','.join(f'{KINDS[D]}:{P}' for D in (2, 3, 4, 5, 1) for P in range(1, 14)) + '\n')
    for i, X in enumerate(depths):
        f.write(f'{X:g},' + ','.join(f"{state['ext'][f'{D}:{P}'][i]:.5e}" for D in (2, 3, 4, 5, 1) for P in range(1, 14)) + '\n')
print('written')
