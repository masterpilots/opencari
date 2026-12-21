"""Program-exact response D[26,100] at a depth (from the rules of the program's compiled ftd_/kcspline_ routines), for testing."""
import os
import json, numpy as np, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from opencari import tables as T
G = json.load(open('/tmp/gd/run/glob.json'))
F32 = lambda v: float(np.float32(v))
EN = np.array(G['e79b198'][1:101]); MW = np.array(G['m79b668'][1:27]); AI = np.array(G['i79b5fc'][1:29], float)
XD = np.array(G['alt79b558'][1:20])[::-1].copy()          # ascending depth nodes, 0.0 first
XE = np.array(T.E_NODES_MEV) * F32(0.001)
KQ = {'FLUX': 1198087403597632.0, 'N64': 2.575075761410234e-11}

def natural_y2(x, Y):                                       # Y [n, m]; NR spline second derivatives, natural
    n = len(x); y2 = np.zeros_like(Y); u = np.zeros_like(Y)
    for i in range(1, n - 1):
        sig = (x[i] - x[i-1]) / (x[i+1] - x[i-1]); p = sig * y2[i-1] + 2.0
        y2[i] = (sig - 1.0) / p
        u[i] = (6.0 * ((Y[i+1] - Y[i]) / (x[i+1] - x[i]) - (Y[i] - Y[i-1]) / (x[i] - x[i-1])) / (x[i+1] - x[i-1]) - sig * u[i-1]) / p
    y2[n-1] = 0.0
    for k in range(n - 2, -1, -1): y2[k] = y2[k] * y2[k+1] + u[k]
    return y2

def kc_vec(x, Y, xq):                                       # kcspline for many columns at one xq; x ascending
    if xq <= x[0]: return Y[0].copy()
    if xq >= x[-1]: return Y[-1].copy()
    i = int(np.searchsorted(x, xq, side='right') - 1)
    ylo, yhi = Y[i].copy(), Y[i+1].copy()
    lin = yhi + (xq - x[i+1]) * (yhi - ylo) / (x[i+1] - x[i])
    Ym = Y.copy(); Ym[i][Ym[i] == 0] = 1e-30; Ym[i+1][Ym[i+1] == 0] = 1e-30
    y2 = natural_y2(x, Ym)
    h = x[i+1] - x[i]; a = (x[i+1] - xq) / h; b = (xq - x[i]) / h
    s = a*Ym[i] + b*Ym[i+1] + ((a**3 - a)*y2[i] + (b**3 - b)*y2[i+1]) * h*h / 6.0
    ok = ((ylo >= s) & (s >= yhi)) | ((s >= ylo) & (yhi >= s))
    v = np.where(ok, s, lin)
    v = np.where((v < 0) & (ylo >= 0) & (yhi >= 0), 1e-30, v)
    return v

class ExactResponse:
    def __init__(self, tabs, quantity, particle=0):
        V = tabs.values(quantity, particle).copy()          # [26, 19E, 19X], X index 0 = 1035.1
        if quantity != 'FLUX':                              # loadftdccs_: dose kinds only
            V[:, :, 18] = V[:, :, 18] * F32(0.13) + V[:, :, 17]
        self.K = KQ.get(quantity, 0.8196721119254039)
        # energy kcspline at each depth node for each ion and grid energy -> CE[26,100,19]
        CE = np.zeros((26, 100, 19))
        for zi in range(26):
            for k in range(100):
                CE[zi, k, :] = kc_vec(XE, V[zi], MW[zi] * EN[k])   # V[zi] is [19E, 19X]: columns = depths
        self.CEd = CE[:, :, ::-1].reshape(-1, 19).T.copy()    # [19 ascending depth, 2600]
    def at_depth(self, X):
        if X > 918.0:
            return (kc_vec(XD, self.CEd, 918.0) * 0.5 ** ((X - 918.0) / 132.0)).reshape(26, 100) * self.K
        return kc_vec(XD, self.CEd, X).reshape(26, 100) * self.K
