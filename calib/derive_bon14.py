"""Build data/derived/bon14_flux_phi_table.npz and bon14_phi_monthly.csv from the NASA BON2014
executable shipped in the public CARI-7A package (GCR_MODELS/BO14_lnx/BON2014, 32-bit Linux).

Usage: python3 calib/derive_bon14.py [--bon DIR] [--out data/derived]
  DIR: a writable copy of GCR_MODELS/BO14_lnx with the executable chmod +x. The executable needs
  the 32-bit libraries libc6-i386, libgcc-s1:i386, libquadmath0:i386 and libgfortran3 (not in
  current distributions: unpack libgfortran3_6.4.0-17ubuntu1_i386.deb from the Ubuntu archive and
  point LD_LIBRARY_PATH at its usr/lib/i386-linux-gnu), see calib/findings.md F-BON14.

Steps: (1) run once for any date to get OUT/running_month_phi.dat (the monthly phi series);
(2) pick the months whose phi is nearest to 52 targets from 380 to 1410 MV; (3) run the executable
for those months (one month each, duration = days of the month, as CARI-7A does) and keep
OUT/allflux.dat; (4) write the table (phi nodes ascending, flux [nphi, 1000 energies, 28 ions]).
"""
import argparse
import calendar
import os
import pathlib
import subprocess

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('--bon', default=os.environ.get('BON14_DIR', './work/bon14'))
ap.add_argument('--out', default=str(pathlib.Path(__file__).resolve().parents[1] / 'data' / 'derived'))
a = ap.parse_args()
bon = pathlib.Path(a.bon)
out = pathlib.Path(a.out)


def run(months):
    lines = [' #', ' #', ' #', ' #', ' 0']
    for k, (y, m) in enumerate(months):
        lines.append(f' {k + 1} {m} 1 {y} {calendar.monthrange(y, m)[1]}')
    (bon / 'IN' / 'daterange.dat').write_text('\n'.join(lines) + '\n')
    subprocess.run(['./BON2014'], cwd=bon, check=True, stdout=subprocess.DEVNULL, timeout=3600)
    phis = {}
    for l in (bon / 'OUT' / 'avephi.dat').read_text().splitlines():
        if l.startswith(' #'):
            continue
        p = l.split(); phis[int(p[0])] = float(p[6])
    flux = {}; cur = None
    for l in (bon / 'OUT' / 'allflux.dat').read_text().splitlines():
        if l.startswith('#Run'):
            cur = int(l.split()[-1]); flux[cur] = []
        elif cur and not l.startswith(' #') and l.strip():
            flux[cur].append([float(x) for x in l.split()[1:]])
    return {phis[k]: np.array(v) for k, v in flux.items()}


run([(2000, 1)])
ph = np.loadtxt(bon / 'OUT' / 'running_month_phi.dat')
with open(out / 'bon14_phi_monthly.csv', 'w') as f:
    f.write('# BON14 modulation potential phi (MV) by month, as written by the NASA BON2014 executable (OUT/running_month_phi.dat)\n')
    f.write('# from the SIDC monthly sunspot numbers shipped in the public CARI-7A package with its time-delay function\n')
    f.write('# (not published in NASA/TP-2015-218569; the executable is the source). Decimal year is the month centre.\n')
    f.write('decimal_year,phi_mv\n')
    for d, p in ph:
        f.write(f'{d:.5f},{p:.3f}\n')

p = ph[ph[:, 0] > 1950]
months = []
for t in np.linspace(380, 1410, 52):
    i = int(np.argmin(np.abs(p[:, 1] - t))); dec = p[i, 0]; y = int(dec)
    m = min(max(int(round((dec - y) * 12 + 0.5)), 1), 12)
    if (y, m) not in months:
        months.append((y, m))
nodes = {}
for k in range(0, len(months), 12):
    nodes.update(run(months[k:k + 12]))
phis = np.array(sorted(nodes))
E = nodes[phis[0]][:, 0]
F = np.stack([nodes[q][:, 1:] for q in phis]).astype(np.float32)
np.savez_compressed(out / 'bon14_flux_phi_table.npz', phi_mv=phis, energy_mev_per_n=E, flux=F,
                    note='BON14 differential flux at 1 AU, particles/(m2 sr s MeV/n), Z=1..28, as written by the NASA '
                         'BON2014 executable (April 2015, shipped in the public CARI-7A package) for months whose average '
                         'modulation potential is the phi node; interpolate ln(flux) linearly in phi. Built by calib/derive_bon14.py.')
print('written', len(phis), 'phi nodes', phis.min(), phis.max())
