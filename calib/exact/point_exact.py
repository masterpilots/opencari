import os
import sys, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from exact_resp import ExactResponse, EN, MW
import iso_flux as IF
from opencari.engine import Engine
DATA = os.environ['OPENCARI_DATA']
eng = Engine(DATA, compat='faa', ext_final=False)
def rd(va, n):
    off = va - 0x7996a0 + 0x1996a0; return np.array(IF.struct.unpack('<%dd' % n, IF._f[off:off + 8 * n]))
NUCM = rd(0x79b600, 80)[42:70]          # per-ion nucleon mass, Z=1..28
AWT = rd(0x79b9b8, 29)[1:29]            # atomic weights
AINT = (AWT + 0.5).astype(int).astype(float)
up = np.empty(100); up[:99] = EN[:99] + (EN[1:] - EN[:99]) * 0.5; up[99] = EN[99] + (EN[99] - EN[98]) * 0.5
lo = np.empty(100); lo[1:] = up[:99]; lo[0] = EN[0] - (EN[1] - EN[0]) * 0.5
def rig(e_n, zi):                        # rigidity (GV) at energy per nucleon e_n
    Z = zi + 1; return AWT[zi] / abs(Z) * np.sqrt(e_n * (e_n + 2 * NUCM[zi]))
def weights(rapp):
    W = np.zeros((26, 100))
    for zi in range(26):
        Z = zi + 1; Rup = rig(up, zi); Rlo = rig(lo, zi)
        Mc = NUCM[zi] * MW[zi]; Ec = np.sqrt((rapp * Z) ** 2 + Mc * Mc) - Mc
        full = (Rup >= rapp) & (Rlo > rapp); part = (Rup >= rapp) & ~(Rlo > rapp)
        W[zi] = np.where(full, AINT[zi] * (up - lo), 0) + np.where(part, AINT[zi] * up - Ec, 0)
    return W
_cache = {}
def dose(lat, lon, alt_ft, y, m, q='E103', p=0):
    if (q, p) not in _cache: _cache[(q, p)] = ExactResponse(eng.tabs, q, p)
    r = eng.dose_rate(lat, lon, alt_ft=alt_ft, year=y, month=m, quantity=q, particle=p)
    D = _cache[(q, p)].at_depth(r.depth)
    F, _ = IF.flux(r.U_mv / 1000.0)
    return float(np.sum(D * F[:26] * weights(r.rapp))) * 2.261946773529053, r
if __name__ == '__main__':
    meta = json.load(open('/tmp/ref/run/meta.json'))
    ans = [l for l in open('/tmp/ref/run/R.ANS').read().splitlines()[1:] if ',' in l and 'COMMENT' not in l]
    vals = [float(l.split(',')[8]) for l in ans]
    K = {1: 'FLUX', 2: 'E103', 3: 'E60', 4: 'H10', 5: 'WBD', 6: 'DSI5', 7: 'DSI3', 8: 'N64'}
    out = []
    for mm, v in zip(meta, vals):
        d, r = dose(mm['lat'], mm['lon'], mm['alt'], mm['y'], mm['m'], K[mm['D']], mm['P'])
        out.append((v, d, r.sky_w, r.alt_km, r.depth))
    o = np.array(out); ratio = o[:, 0] / o[:, 1]
    np.save('/tmp/ref/exact.npy', o)
    print('program/(no-sky) ratio: median %.6f  min %.6f max %.6f' % (np.median(ratio), ratio.min(), ratio.max()))
    print('corr with sky_w', np.corrcoef(ratio, o[:, 2])[0, 1])
    rel = ratio / o[:, 2] - 1
    print('with engine sky_w: median %.2e p95 %.2e max %.2e' % (np.median(np.abs(rel)), np.percentile(np.abs(rel), 95), np.abs(rel).max()))
