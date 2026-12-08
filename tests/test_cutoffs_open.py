"""Open cutoff grids after the program's last epoch (2010; METHODS section 2a)."""
import hashlib
import json
import os
import pathlib

import numpy as np
import pytest

import opencari
from opencari import geomag
from opencari.engine import Overrides

DATA = pathlib.Path(os.environ.get('OPENCARI_DATA', './CARI_7A_DVD'))
pytestmark = pytest.mark.skipif(not (DATA / 'CUTOFFS').exists(), reason='program package not available')
MAN = geomag.OPEN_DIR / 'manifest.json'


def test_manifest_and_checksums():
    m = json.loads(MAN.read_text())
    assert [g['epoch'] for g in m['grids']] == [2015.0, 2020.0, 2025.0, 2030.0]
    for g in m['grids']:
        assert hashlib.sha256((geomag.OPEN_DIR / g['file']).read_bytes()).hexdigest() == g['sha256']
        a = np.load(geomag.OPEN_DIR / g['file'])['smooth']
        assert a.shape == (179, 360) and np.isfinite(a).all() and a.min() >= 0 and a.max() < 20


def test_sources_and_continuity():
    cut = geomag.CutoffGrids(DATA)
    faa = geomag.CutoffGrids(DATA, open=False)
    assert cut.source(2005.5) == 'faa-grid' and cut.source(2018.0) == 'open-computed' and cut.source(2027.0) == 'open-forecast'
    assert cut.source(2018.0, faa_only=True) == 'faa-grid'
    for la, lo in ((40.6, 286.2), (-23.4, 313.5), (51.5, 359.5), (0.0, 100.0)):
        assert cut.rv_quiet(la, lo, 2010.0) == pytest.approx(faa.rv_quiet(la, lo, 2010.0), abs=1e-12)   # continuous at 2010
        assert cut.rv_quiet(la, lo, 2024.0, faa_only=True) == pytest.approx(faa.rv_quiet(la, lo, 2024.0), abs=1e-12)
        assert cut.rv_quiet(la, lo, 2004.0) == pytest.approx(faa.rv_quiet(la, lo, 2004.0), abs=1e-12)


def test_engine_labels_and_direction():
    e = opencari.Engine(DATA)
    ov = Overrides(faa_maps=True)
    mco = e.dose_rate(28.43, -81.31, alt_ft=37000, year=2024, month=6)
    mco_faa = e.dose_rate(28.43, -81.31, alt_ft=37000, year=2024, month=6, overrides=ov)
    gru = e.dose_rate(-23.43, -46.47, alt_ft=37000, year=2025, month=6)
    gru_faa = e.dose_rate(-23.43, -46.47, alt_ft=37000, year=2025, month=6, overrides=ov)
    assert mco.cutoff_source == 'open-computed' and mco_faa.cutoff_source == 'faa-grid'
    assert any('open grids' in w for w in mco.warnings) and not any('open grids' in w for w in mco_faa.warnings)
    assert -0.08 < mco.value / mco_faa.value - 1 < -0.02          # the field change lowers the dose over Florida
    assert 0.03 < gru.value / gru_faa.value - 1 < 0.10            # and raises it over Brazil
    assert e.dose_rate(28.43, -81.31, alt_ft=37000, year=2025, month=6).cutoff_source == 'open-forecast'   # past 2025.0
    old = e.dose_rate(28.43, -81.31, alt_ft=37000, year=2005, month=6)
    assert old.cutoff_source == 'faa-grid' and not any('open grids' in w for w in old.warnings)
