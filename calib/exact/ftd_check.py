"""Reproduce the program's per-call response (ftd_) from the shipped tables and compare with gdb captures."""
import os
import json, sys, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from opencari import tables as T
G = json.load(open('/tmp/gd/run/glob.json')); C = json.load(open('/tmp/gd/run/cap.json'))
F32_MILLI = float(np.float32(0.001))
EN = np.array(G['e79b198'][1:101]); MW = np.array(G['m79b668']); DEPTHS = np.array(G['alt79b558'][1:20])

def tdspline(x, y, xq):
    n = len(x); y2 = np.zeros(n); u = np.zeros(n)
    for i in range(1, n - 1):
        sig = (x[i] - x[i-1]) / (x[i+1] - x[i-1]); p = sig * y2[i-1] + 2.0
        y2[i] = (sig - 1.0) / p
        u[i] = (6.0 * ((y[i+1] - y[i]) / (x[i+1] - x[i]) - (y[i] - y[i-1]) / (x[i] - x[i-1])) / (x[i+1] - x[i-1]) - sig * u[i-1]) / p
    y2[n-1] = 0.0
    for k in range(n - 2, -1, -1): y2[k] = y2[k] * y2[k+1] + u[k]
    klo, khi = 1, n
    while khi - klo > 1:
        k = int(np.float32(klo + khi) * np.float32(0.5))
        if x[k-1] > xq: khi = k
        else: klo = k
    h = x[khi-1] - x[klo-1]; a = (x[khi-1] - xq) / h; b = (xq - x[klo-1]) / h
    return a*y[klo-1] + b*y[khi-1] + ((a**3 - a)*y2[klo-1] + (b**3 - b)*y2[khi-1]) * h*h / 6.0

def kcspline(x, y, xq):
    x = np.array(x, float); y = np.array(y, float)
    if x[-1] <= x[0]: x = x[::-1].copy(); y = y[::-1].copy()
    if xq <= x[0]: return y[0]
    if xq >= x[-1]: return y[-1]
    ylo = yhi = lin = 0.0
    for i in range(len(x) - 1):
        if x[i] <= xq < x[i+1]:
            ylo, yhi = y[i], y[i+1]
            lin = yhi + (xq - x[i+1]) * (yhi - ylo) / (x[i+1] - x[i])
            if y[i] == 0.0: y[i] = 1e-30
            if y[i+1] == 0.0: y[i+1] = 1e-30
            break
    s = tdspline(x, y, xq)
    v = s if (ylo >= s >= yhi or yhi >= s >= ylo) else lin
    if v < 0 and ylo >= 0 and yhi >= 0: v = 1e-30
    return v

tabs = T.ShowerTables(os.environ['OPENCARI_DATA'], os.path.join(os.environ['OPENCARI_DATA'], '.opencari-cache'))
V = tabs.values('E103', 0).copy()   # [26, 19E, 19depth]
V[:, :, 18] = V[:, :, 18] * float(np.float32(0.13)) + V[:, :, 17]   # loadftdccs_: top row = 0.13*row19 + row18
xE = np.array(T.E_NODES_MEV) * F32_MILLI
def ftd(ion, k, depth):
    e = MW[ion] * EN[k-1]
    col = [kcspline(xE, V[ion-1, :, a], e) for a in range(19)]
    if depth > 918.0:
        return kcspline(DEPTHS, col, 918.0) * 0.5 ** ((depth - 918.0) / 132.0) * 0.8196721119254039
    return kcspline(DEPTHS, col, depth) * 0.8196721119254039
rel = []
for ion, k, code, depth, v in C['ftd']:
    m = ftd(ion, k, depth)
    if v != 0: rel.append(m / v - 1)
rel = np.array(rel); print('n', len(rel), 'max |rel|', np.abs(rel).max(), 'median', np.median(np.abs(rel)))
bad = np.argsort(-np.abs(rel))[:5]; print([ (C['ftd'][i][:2], rel[i]) for i in bad])
