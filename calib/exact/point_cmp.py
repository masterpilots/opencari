import os
import sys, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from exact_resp import *
from opencari.engine import Engine
from opencari import spectrum as S, response as RR
DATA = os.environ['OPENCARI_DATA']
eng = Engine(DATA, compat='faa', ext_final=False)
tabs = eng.tabs
meta = json.load(open('/tmp/ref/run/meta.json'))
ans = [l for l in open('/tmp/ref/run/R.ANS').read().splitlines()[1:] if l.strip() and not l.strip().startswith('COMMENT') and ',' in l]
vals = [float(l.split(',')[8]) for l in ans]
KIND = {1: 'FLUX', 2: 'E103', 3: 'E60', 4: 'H10', 5: 'WBD', 6: 'DSI5', 7: 'DSI3', 8: 'N64'}
cache = {}
up = np.empty(100); up[:99] = EN[:99] + (EN[1:] - EN[:99]) * 0.5; up[99] = EN[99] + (EN[99] - EN[98]) * 0.5
lo = np.empty(100); lo[1:] = up[:99]; lo[0] = EN[0] - (EN[1] - EN[0]) * 0.5
def flux_prog(U):
    out = np.zeros((26, 100)); Uv = U / 1000.0
    for zi in range(26):
        Z = zi + 1; A = AI[zi]; E = A * EN; E0 = E + Uv * Z
        F0 = eng.spec.lis.flux_at(zi, E0)
        out[zi] = F0 * (S.momentum_gev(E, A) / S.momentum_gev(E0, A)) ** 2
    return out
res = []
for m, v in zip(meta, vals):
    q = KIND[m['D']]; key = (q, m['P'])
    if key not in cache: cache[key] = ExactResponse(tabs, q, m['P'])
    R = cache[key]
    r = eng.dose_rate(m['lat'], m['lon'], alt_ft=m['alt'], year=m['y'], month=m['m'], quantity=q, particle=m['P'])
    D = R.at_depth(r.depth)
    F = flux_prog(r.U_mv)
    Z = np.arange(1, 27, dtype=float); M = AI[:26] * S.NUCLEON_MASS_GEV
    Ec = np.sqrt((r.rapp * Z) ** 2 + M ** 2) - M
    upE = AI[:26, None] * up[None, :]; loE = AI[:26, None] * lo[None, :]
    w = np.clip(upE - np.maximum(loE, Ec[:, None]), 0, None)
    tot = float(np.sum(D * F * w)) * F32(2.261946773529053) * r.sky_w
    res.append((v, tot, r.value))
res = np.array(res, float)
rel = res[:, 1] / res[:, 0] - 1; reng = res[:, 2] / res[:, 0] - 1
print('exact-ish: median %.2e p95 %.2e max %.2e' % (np.median(np.abs(rel)), np.percentile(np.abs(rel), 95), np.abs(rel).max()))
print('engine   : median %.2e p95 %.2e max %.2e' % (np.median(np.abs(reng)), np.percentile(np.abs(reng), 95), np.abs(reng).max()))
np.save('/tmp/ref/res.npy', res)
