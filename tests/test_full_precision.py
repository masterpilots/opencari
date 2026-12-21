"""The FAA compatibility mode against the program's own double-precision results (not only its 5 printed digits):
400 random LOC lines whose dose_ return values were recorded from CARI-7A 4.2.0 under gdb."""
import json, os, pathlib
import numpy as np
import pytest
import opencari
from opencari import io

DATA = os.environ.get('OPENCARI_DATA')
HERE = pathlib.Path(__file__).parent
pytestmark = pytest.mark.skipif(not DATA, reason='needs OPENCARI_DATA')


def test_points_agree_to_machine_precision():
    ref = json.load(open(HERE / 'reference' / 'points_full_precision.json'))
    eng = opencari.Engine(DATA, compat='faa')
    reqs = [r for r in io.parse_loc('START-\n' + '\n'.join(ref['loc']) + '\nSTOP-\n') if not isinstance(r, str)]
    rel = []
    for (rq, r), v in zip(io.run_loc(eng, reqs), ref['value_full']):
        rel.append(0.0 if v == r.value == 0 else abs(r.value / v - 1))
    rel = np.array(rel)
    assert np.median(rel) < 1e-14 and rel.max() < 1e-9, (np.median(rel), rel.max())
