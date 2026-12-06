"""Harness to run the FAA CARI-7A 4.2.0 Linux binary (the numerical reference) with controlled
inputs. Calibration/validation only; not used by the engine.

Needs the public package unpacked at PKG and a run copy at RUN with the Linux executable copied
to RUN/opencari (chmod +x) and CARI.INI set to OS = UNIX, MENUS = NO!.
"""
import os
import pathlib
import shutil
import subprocess
import tempfile

PKG = pathlib.Path(os.environ.get('OPENCARI_PKG', './CARI_7A_DVD'))
RUN = pathlib.Path(os.environ.get('OPENCARI_RUN', './run'))

INI_DEFAULTS = dict(DIAGNOSE='NO!', VIEWER='WRITE', OUTPUT='FILE', OS='UNIX', DISPLAY='DOS', MENUS='NO!',
                    SUPERPOS='NO!', GCR_MODEL='4', NVCR='0', VEHICLE='NO!', CARI7RPT='NO!', EXT_FINAL='YES', FAST_FLT='NO!')


def write_ini(path, **over):
    v = dict(INI_DEFAULTS); v.update(over)
    lines = [f"{k:<10}= {str(val):<12}!\n" for k, val in v.items()]
    lines.append("END       = END\n")
    path.write_text(''.join(lines))


def write_fromuser(path, kp=-1, vcr=-1.0, forbush=-1.0):
    path.write_text(f" {kp}, 'Kp index'\n {vcr}, 'Vertical Cutoff Rigidity'\n {forbush}, 'Forbush scale factor'\n")


def loc_line(lat, lon, alt, unit='F', date='1998/01/00', hour=0, dose=2, part=0, gcr=4, sup=0):
    ns = 'N' if lat >= 0 else 'S'; ew = 'E' if lon >= 0 else 'W'
    alt_s = f"{alt:.1f}" if alt >= 10 else f"{alt:.6g}"
    line = f"{ns}, {abs(lat):.3f}, {ew}, {abs(lon):.3f}, {unit}, {alt_s}, {date}, H{hour}, D{dose}, P{part}, C{gcr}, S{sup}"
    assert len(line) <= 66, line       # the binary reads 66-character LOC lines
    return line


def new_workdir():
    wd = pathlib.Path(tempfile.mkdtemp(prefix='cari_'))
    shutil.copytree(RUN, wd, dirs_exist_ok=True)
    return wd


def _run(workdir, timeout=900):
    subprocess.run(['./opencari'], cwd=workdir, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                   stderr=subprocess.DEVNULL, timeout=timeout)


def run_loc(lines, name='X', diagnose=False, ini=None, fromuser=None, workdir=None, timeout=900):
    """lines: LOC data lines. Returns (results, diag or None, workdir)."""
    workdir = pathlib.Path(workdir) if workdir else new_workdir()
    write_ini(workdir / 'CARI.INI', DIAGNOSE='YES' if diagnose else 'NO!', **(ini or {}))
    write_fromuser(workdir / 'FROMUSER.DAT', **(fromuser or {}))
    (workdir / f'{name}.LOC').write_text('START-------------------------------------------------\n' + '\n'.join(lines) +
                                         '\nSTOP--------------------------------------------------------\n')
    (workdir / 'DEFAULT.INP').write_text(f'0000/00/00\n 0 \n 0 \n 2 \n {name}.LOC\n')
    for f in (workdir / 'DIAGNOSE').glob('*.DAT'):
        f.unlink()
    ans = workdir / f'{name}.ANS'
    if ans.exists():
        ans.unlink()
    _run(workdir, timeout)
    res = parse_ans(ans)
    diag = parse_diag(workdir / 'DIAGNOSE' / 'DIAGDAP.DAT') if diagnose else None
    return res, diag, workdir


def run_flight_file(text, ext, ini=None, fromuser=None, workdir=None, timeout=900):
    """Run a BIG or DEG file (text). Returns (output text, workdir): *.OUT for BIG, *.SUM + *.DAT for DEG."""
    workdir = pathlib.Path(workdir) if workdir else new_workdir()
    write_ini(workdir / 'CARI.INI', **(ini or {}))
    write_fromuser(workdir / 'FROMUSER.DAT', **(fromuser or {}))
    (workdir / f'F.{ext}').write_text(text)
    (workdir / 'DEFAULT.INP').write_text(f'0000/00/00\n 0 \n 0 \n 2 \n F.{ext}\n')
    for f in workdir.glob('F.OUT'):
        f.unlink()
    _run(workdir, timeout)
    if ext == 'BIG':
        return (workdir / 'F.OUT').read_text(), workdir
    return (workdir / 'F.SUM').read_text() + (workdir / 'F.DAT').read_text(), workdir


def parse_ans(path):
    out = []
    for l in path.read_text(errors='replace').splitlines()[1:]:
        if l.strip().startswith('C'):
            continue
        p = [x.strip() for x in l.split(',')]
        if len(p) < 10:
            continue
        try:
            out.append(dict(lat=float(p[0]), lon=float(p[1]), alt=float(p[2]), unit=p[3], date=p[4], hr=int(p[5]),
                            vcr=float(p[6]), particle=p[7], dose=float(p[8]), sigma=float(p[9]), unitstr=p[10], quantity=p[11]))
        except ValueError:
            pass
    return out


def parse_diag(path):
    """DIAGDAP.DAT: per-point dicts with 'ze' = (z, e, ftdcc, cumulative dose, flux) and sky weights."""
    pts = []
    cur = None
    for l in path.read_text(errors='replace').splitlines():
        if l.startswith('  Starting'):
            cur = dict(ze=[], sky=[], vcr=None, text=[])
            pts.append(cur)
        if cur is None:
            continue
        if l.startswith(' z,e,ftdcc'):
            p = l.split(); cur['ze'].append((int(p[1]), int(p[2]), float(p[3]), float(p[4]), float(p[5])))
        elif 'Vertical cutoff rigidity =' in l:
            cur['vcr'] = float(l.split('=')[1])
        else:
            p = l.split()
            if len(p) == 3:
                try:
                    cur['sky'].append(tuple(float(x) for x in p))
                except ValueError:
                    cur['text'].append(l)
            else:
                cur['text'].append(l)
    return pts


def read_spectrum(workdir, fname='GCR_MODELS/ISO_GCR2.OUT'):
    spec = {}
    for l in (pathlib.Path(workdir) / fname).read_text().splitlines()[2:]:
        p = l.split()
        if len(p) == 3:
            spec.setdefault(int(p[0]), []).append((float(p[1]), float(p[2])))
    return spec
