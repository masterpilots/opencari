"""Runner for the FAA CARI-7A 4.2.0 Linux executable, used as the reference backend.

Needs a *run copy* of the public package (the folder with CARI.INI, DEFAULT.INP, FROMUSER.DAT,
SHOWERS/, CUTOFFS/, ...) and the Linux executable copied into it as `opencari` (chmod +x).
Set OPENCARI_FAA_RUN to that folder. Each call copies the folder to a temporary directory
(the program writes its outputs next to its inputs), writes a LOC file and runs the program
with menus off. Many points go in one LOC file; the program's fixed cost is a few seconds
per run and about 25 ms per point.

The LOC line format (66 characters at most, see EXAMPLES.LOC in the package):
  N, lat, E, lon, F|K|G, alt, yyyy/mm/dd, Hh, Dk, Pp, Cg, Ss
"""
from __future__ import annotations

import dataclasses
import os
import pathlib
import shutil
import subprocess
import tempfile

KINDS = {'FLUX': 1, 'E103': 2, 'E60': 3, 'H10': 4, 'WBD': 5, 'DSI5': 6, 'DSI3': 7, 'N64': 8}

INI_DEFAULTS = dict(DIAGNOSE='NO!', VIEWER='WRITE', OUTPUT='FILE', OS='UNIX', DISPLAY='DOS', MENUS='NO!',
                    SUPERPOS='NO!', GCR_MODEL='4', NVCR='0', VEHICLE='NO!', CARI7RPT='NO!', EXT_FINAL='YES',
                    FAST_FLT='NO!')


@dataclasses.dataclass
class FaaPoint:
    lat: float
    lon: float
    alt: float
    unit: str = 'F'              # F feet, K km, G g/cm2
    year: int = 1998
    month: int = 1
    day: int = 0
    hour: int = 0                # CARI hour code: 0 average, 1..24 = UT hour + 1
    quantity: str = 'E103'
    particle: int = 0
    gcr_model: int = 4

    def loc_line(self) -> str:
        ns = 'N' if self.lat >= 0 else 'S'
        ew = 'E' if self.lon >= 0 else 'W'
        lon = abs(self.lon)
        if lon > 180:
            lon = 360 - lon
            ew = 'W' if ew == 'E' else 'E'
        if self.unit == 'F':
            alt_s = f"{self.alt:.0f}"
        else:
            alt_s = f"{self.alt:.6g}"
        line = (f"{ns}, {abs(self.lat):.3f}, {ew}, {lon:.3f}, {self.unit}, {alt_s}, "
                f"{self.year:04d}/{self.month:02d}/{self.day:02d}, H{self.hour}, D{KINDS[self.quantity]}, "
                f"P{self.particle}, C{self.gcr_model}, S0")
        if len(line) > 66:
            raise ValueError(f"LOC line too long ({len(line)}): {line}")
        return line


@dataclasses.dataclass
class FaaResult:
    value: float
    sigma: float
    vcr: float
    unit: str
    quantity: str


class FaaBinary:
    def __init__(self, run_dir: str | os.PathLike | None = None, executable: str = 'opencari', timeout: float = 1800.0):
        self.run_dir = pathlib.Path(run_dir or os.environ.get('OPENCARI_FAA_RUN', ''))
        if not (self.run_dir / executable).exists():
            raise FileNotFoundError(f"FAA executable not found: {self.run_dir / executable} (set OPENCARI_FAA_RUN)")
        self.executable = executable
        self.timeout = timeout
        self.version = (self.run_dir / 'VERSION').read_text().strip() if (self.run_dir / 'VERSION').exists() else '4.2.0'

    @staticmethod
    def _ini(**over) -> str:
        v = dict(INI_DEFAULTS)
        v.update(over)
        return ''.join(f"{k:<10}= {str(val):<12}!\n" for k, val in v.items()) + "END       = END\n"

    @staticmethod
    def _fromuser(kp=None, rv=None, forbush=None) -> str:
        return (f" {-1 if kp is None else int(kp)}, 'Kp index'\n"
                f" {-1.0 if rv is None else float(rv)}, 'Vertical Cutoff Rigidity'\n"
                f" {-1.0 if forbush is None else float(forbush)}, 'Forbush scale factor'\n")

    def run_points(self, points: list[FaaPoint], *, kp=None, rv=None, forbush=None, ext_final: bool = True,
                   gcr_model: int | None = None) -> list[FaaResult | None]:
        """Run the program once for all points. Returns one result per point (None where the
        program printed nothing usable)."""
        if not points:
            return []
        wd = pathlib.Path(tempfile.mkdtemp(prefix='opencari_faa_'))
        try:
            shutil.copytree(self.run_dir, wd, dirs_exist_ok=True)
            over = {'EXT_FINAL': 'YES' if ext_final else 'NO!'}
            if gcr_model is not None:
                over['GCR_MODEL'] = str(gcr_model)
            (wd / 'CARI.INI').write_text(self._ini(**over))
            (wd / 'FROMUSER.DAT').write_text(self._fromuser(kp, rv, forbush))
            lines = [p.loc_line() for p in points]
            (wd / 'X.LOC').write_text('START-------------------------------------------------\n' + '\n'.join(lines) +
                                      '\nSTOP--------------------------------------------------------\n')
            (wd / 'DEFAULT.INP').write_text('0000/00/00\n 0 \n 0 \n 2 \n X.LOC\n')
            ans = wd / 'X.ANS'
            if ans.exists():
                ans.unlink()
            subprocess.run([f'./{self.executable}'], cwd=wd, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                           stderr=subprocess.DEVNULL, timeout=self.timeout)
            return self._parse_ans(ans, len(points))
        finally:
            shutil.rmtree(wd, ignore_errors=True)

    @staticmethod
    def _parse_ans(path: pathlib.Path, n: int) -> list[FaaResult | None]:
        out: list[FaaResult | None] = []
        if not path.exists():
            return [None] * n
        for l in path.read_text(errors='replace').splitlines()[1:]:
            if l.strip().startswith('C'):
                continue
            p = [x.strip() for x in l.split(',')]
            if len(p) < 12:
                continue
            try:
                out.append(FaaResult(value=float(p[8]), sigma=float(p[9]), vcr=float(p[6]), unit=p[10], quantity=p[11]))
            except ValueError:
                out.append(None)
        while len(out) < n:
            out.append(None)
        return out[:n]
