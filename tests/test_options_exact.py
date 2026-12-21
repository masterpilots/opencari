"""The program's optional settings and its Forbush rule against its own double-precision results (gdb):
superposition (S1), aircraft shielding (VEHICLE.DAT), NVCR=4 (vertical cutoff for the whole sky) and the hourly
Forbush ratios above 1.3, which the program counts as 1."""
import json, os, pathlib
import numpy as np
import pytest
import opencari
from opencari import io
from opencari.engine import Overrides

DATA = os.environ.get('OPENCARI_DATA')
HERE = pathlib.Path(__file__).parent
pytestmark = pytest.mark.skipif(not DATA, reason='needs OPENCARI_DATA')
REF = json.load(open(HERE / 'reference' / 'options_full_precision.json'))


def _rel(lines, values, ov, ext):
    eng = opencari.Engine(DATA, compat='faa', ext_final=ext)
    reqs = [r for r in io.parse_loc('START-\n' + '\n'.join(lines) + '\nSTOP-\n') if not isinstance(r, str)]
    out = [0.0 if v == r.value == 0 else abs(r.value / v - 1) for (q, r), v in zip(io.run_loc(eng, reqs, overrides=ov), values)]
    assert len(out) == len(values)
    return np.array(out)


@pytest.mark.parametrize('ext', [True, False])
def test_superposition(ext):
    s = REF['superposition']
    assert _rel(s['loc'], s['ext_yes' if ext else 'ext_no'], Overrides(), ext).max() < 1e-11


@pytest.mark.parametrize('ext', [True, False])
def test_vehicle(ext):
    s = REF['vehicle']
    assert _rel(s['loc'], s['ext_yes' if ext else 'ext_no'], Overrides(vehicle=tuple(s['shield'])), ext).max() < 1e-11


def test_nvcr4():
    s = REF['nvcr4']
    assert _rel(s['loc'], s['value_full'], Overrides(nvcr=4), True).max() < 1e-11


def test_forbush_above_1p3_counts_as_one():
    s = REF['forbush_gle']
    assert _rel(s['loc'], s['value_full'], Overrides(), True).max() < 1e-11
