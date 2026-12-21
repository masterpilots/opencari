"""Command line: `python -m opencari point ...`, `python -m opencari run FILE.LOC|.BIG|.DEG`.

Data directory: --data DIR, or the OPENCARI_DATA environment variable, or the project's
cari/extract/CARI_7A_DVD folder found by walking up from this package.
"""
from __future__ import annotations

import argparse
import os
import pathlib
import sys

from . import __version__
from .engine import Engine, Overrides
from . import flight as fl
from . import io as cio


def find_data_dir(explicit: str | None) -> pathlib.Path:
    if explicit:
        return pathlib.Path(explicit)
    env = os.environ.get('OPENCARI_DATA')
    if env:
        return pathlib.Path(env)
    here = pathlib.Path(__file__).resolve()
    for p in [here.parent.parent] + list(here.parents):
        cand = p / 'cari' / 'extract' / 'CARI_7A_DVD'
        if (cand / 'SHOWERS').is_dir():
            return cand
    sys.exit('CARI-7A data folder not found: give --data DIR or set OPENCARI_DATA')


def main(argv=None):
    def common(parser, default):
        parser.add_argument('--data', default=default, help='folder with the FAA CARI-7A package files (SHOWERS, CUTOFFS, ...)')
        parser.add_argument('--no-ext', action='store_true', default=default, help='leave out the EXT_FINAL term (binary EXT_FINAL = NO!)')
        parser.add_argument('--faa', action='store_true', default=default,
                            help="full compatibility with the FAA program: only its own files (cutoff grids held at 2010, Kp, Forbush, potentials, airport positions)")
    ap = argparse.ArgumentParser(prog='opencari', description=f'opencari {__version__}: an open, independent implementation of the FAA\'s CARI-7A model')
    common(ap, None)
    sub_common = argparse.ArgumentParser(add_help=False)
    common(sub_common, argparse.SUPPRESS)              # the same options also after the command
    sub = ap.add_subparsers(dest='cmd', required=True)

    p = sub.add_parser('point', help='dose rate at one location', parents=[sub_common])
    p.add_argument('--lat', type=float, required=True); p.add_argument('--lon', type=float, required=True)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument('--ft', type=float); g.add_argument('--km', type=float); g.add_argument('--depth', type=float)
    p.add_argument('--date', required=True, help='YYYY/MM, YYYY/MM/DD')
    p.add_argument('--hour', type=int, default=0, help='CARI hour code: 0 average, 1..24 = UT hour + 1')
    p.add_argument('--kind', default='E103', choices=['FLUX', 'E103', 'E60', 'H10', 'WBD', 'DSI5', 'DSI3', 'N64'])
    p.add_argument('--particle', type=int, default=0, help='0 total, 1 neutrons, 2 photons, ..., 7 protons, ... 37 iron')
    p.add_argument('--kp', type=float); p.add_argument('--rv', type=float); p.add_argument('--forbush', type=float)
    p.add_argument('--by-ion', action='store_true')

    r = sub.add_parser('run', help='run a CARI-format LOC, BIG or DEG file', parents=[sub_common])
    r.add_argument('file'); r.add_argument('-o', '--out', help='output file (default: next to the input, CARI naming)')
    r.add_argument('--kind', default='E103', choices=['FLUX', 'E103', 'E60', 'H10', 'WBD', 'DSI5', 'DSI3', 'N64'],
                   help='for BIG/DEG files')
    r.add_argument('--particle', type=int, default=0)
    r.add_argument('--kp', type=float); r.add_argument('--rv', type=float); r.add_argument('--forbush', type=float)
    r.add_argument('--faa-airports', action='store_true',
                   help='use the FAA airport file as the program reads it, without the coordinate corrections')

    a = ap.parse_args(argv)
    eng = Engine(find_data_dir(a.data), ext_final=not a.no_ext, compat='faa' if a.faa else None)
    ov = Overrides(kp=a.kp, rv=a.rv, forbush=a.forbush)

    if a.cmd == 'point':
        parts = [int(x) for x in a.date.split('/')]
        y, m = parts[0], parts[1]; d = parts[2] if len(parts) > 2 else 0
        res = eng.dose_rate(a.lat, a.lon, alt_ft=a.ft, alt_km=a.km, depth=a.depth, year=y, month=m, day=d, hour=a.hour,
                            quantity=a.kind, particle=a.particle, overrides=ov, by_ion=a.by_ion)
        print(f'{res.value:.5g} {res.unit}  ({res.quantity}, {res.particle})')
        print(f'depth {res.depth:.3f} g/cm2, altitude {res.alt_km:.3f} km, U = {res.U_mv:.0f} MV')
        print(f'cutoff: quiet {res.rv_quiet:.3f} GV, storm {res.rv_storm:.3f}, altitude-adjusted {res.rv_adj:.3f}, '
              f'apparent {res.rapp:.3f}; Kp {res.kp}; Forbush {res.forbush:.4f}; sky weight {res.sky_w:.5f}; '
              f'EXT_FINAL term {res.ext:.4g}')
        if a.by_ion and res.by_ion is not None:
            names = 'H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe'.split()
            for n, v in zip(names, res.by_ion):
                print(f'  {n:2s} {v:.4e}')
        return

    path = pathlib.Path(a.file)
    ext = path.suffix.upper().lstrip('.')
    text = path.read_text(encoding='latin-1')
    airports = fl.Airports(eng.data_dir, faa_raw=a.faa_airports or a.faa)
    if ext == 'BIG':
        profs = fl.parse_big(text, airports)
        lines = [f' FLIGHTS FROM {path.name}\n']
        for pr in profs:
            res = fl.integrate_profile(eng, pr, a.kind, a.particle, ov)
            lines.append(f'{pr.name:<30s} {pr.origin:<6s} {pr.destination:<6s} {res.dose:11.4E}     {res.unit}, '
                         f'{res.quantity}  TOTAL      {pr.year:04d}/{pr.month:02d}/{pr.day:02d} H{pr.hour}\n')
        for code, fix in sorted(airports.corrected.items()):
            lines.append(f' NOTE: airport {code} position corrected ({fix[2]} in the FAA file: {fix[3]:.4f}, {fix[4]:.4f};'
                         f' used: {fix[0]:.4f}, {fix[1]:.4f}). Use --faa-airports to keep the FAA position.\n')
        out = ''.join(lines); outpath = pathlib.Path(a.out) if a.out else path.with_suffix('.OUT')
    elif ext == 'DEG':
        pr = fl.parse_deg(text)
        res = fl.integrate_profile(eng, pr, a.kind, a.particle, ov)
        lines = [f' FLIGHT FROM {path.name}\n', f' DATE: {pr.year:04d}/{pr.month:02d}/{pr.day:02d} HOUR: {pr.hour}\n',
                 f' {res.dose:.4E} TOTAL          {res.unit}, {res.quantity}\n',
                 '  LAT(N)   LON(E)   DEPTH   STEP  DOSE RATE  TOTAL DOSE\n']
        for k, (t, lat, lon, depth, rate, cum) in enumerate(res.steps, 1):
            lines.append(f'{lat:8.4f} {lon % 360:8.4f} {depth:8.3f} {k:4d}  {rate:.4E}  {cum:.4E}\n')
        out = ''.join(lines); outpath = pathlib.Path(a.out) if a.out else path.with_suffix('.DAT')
    else:
        reqs = cio.parse_loc(text, airports)
        out = cio.format_ans(cio.run_loc(eng, reqs, ov)); outpath = pathlib.Path(a.out) if a.out else path.with_suffix('.ANS')
    outpath.write_text(out)
    print(out if len(out) < 4000 else out[:4000] + '...')
    print(f'written {outpath}')


if __name__ == '__main__':
    main()
