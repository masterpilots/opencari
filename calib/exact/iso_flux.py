"""Model-4 spectrum as the FAA program computes and writes it (get_hpd_iso_), read from the binary's data."""
import struct, numpy as np
BIN = '/tmp/faarun/opencari'
_f = open(BIN, 'rb').read()
def _rd(va, n):
    for b, o in [(0x52d100, 0x12d100), (0x7996a0, 0x1996a0)]:
        if b <= va < b + 0x80000:
            off = va - b + o; return np.array(struct.unpack('<%dd' % n, _f[off:off + 8 * n]))
ARR = {k: _rd(a, 29) for k, a in [('M', 0x79c358), ('m2', 0x79ba98), ('A', 0x79b9b8), ('mu', 0x79c278),
                                  ('alpha', 0x79c198), ('gamma', 0x79c0b8), ('C', 0x79bfd8)]}
GRID = _rd(0x531218, 101)[1:101]
F32M = float(np.float32(0.001))
def e10_3(x):                                  # Fortran E10.3 round trip (4 significant digits)
    return np.array([float('%.3E' % v) for v in np.ravel(x)]).reshape(np.shape(x))
def flux(U_gv, rounded=True):
    """[28, 100] flux and [28, 100] total energies (GeV), as written to ISO_GCR2.OUT."""
    F = np.zeros((28, 100)); E = np.zeros((28, 100))
    for Z in range(1, 29):
        M = ARR['M'][Z]; Ai = int(M + 0.5); Aa = ARR['A'][Z] / Z; m2 = ARR['m2'][Z] * 2.0
        shift = U_gv * Z / Ai; moz = (ARR['mu'][Z] * M) / Z; mz = (M / Z) * F32M
        e = GRID; e0 = e + shift
        R0 = np.sqrt(e0 * (e0 + m2)) * Aa
        b0 = R0 / np.sqrt(moz * moz + R0 * R0)
        R = np.sqrt((m2 + e) * e) * Aa / R0               # R/R0 (force field)
        F[Z-1] = ARR['C'][Z] * b0 ** ARR['alpha'][Z] / R0 ** ARR['gamma'][Z] * mz * R * R / b0 * 1000.0 / Ai
        E[Z-1] = e * Ai
    return (e10_3(F), e10_3(E)) if rounded else (F, E)
if __name__ == '__main__':
    import json
    for k, v in ARR.items(): print(k, np.round(v[1:9], 5))
    print('grid', GRID[:6])
    d = json.load(open('/tmp/gd/run/dose_state.json'))
    g = np.array(d['GRAMS'][:27 * 101]).reshape(101, 27)[1:101, 1:27].T
    for U in (0.904, 904.0):
        F, E = flux(U)
        rat = F[:26] / np.where(g > 0, g, np.nan)
        print(U, np.nanmin(rat), np.nanmax(rat))
