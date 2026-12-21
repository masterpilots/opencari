"""Full compatibility mode with the FAA program (Engine(compat='faa'), cli --faa).

The mode must switch off every departure the engine offers: open cutoff grids, feeds and reconstructions of the
space-weather and potential tables, and the airport-file corrections. The numbers themselves are checked against
the program's stored outputs in test_regression.py, which runs in this mode.
"""
import os
import pathlib

import pytest

import opencari
from opencari import flight

HERE = pathlib.Path(__file__).resolve().parent
DATA = pathlib.Path(os.environ.get('OPENCARI_DATA', './CARI_7A_DVD'))
pytestmark = pytest.mark.skipif(not (DATA / 'SHOWERS').is_dir(), reason='CARI-7A data folder not available')


@pytest.fixture(scope='module')
def faa():
    return opencari.Engine(DATA, compat='faa')


def test_rejects_unknown_mode():
    with pytest.raises(ValueError):
        opencari.Engine(DATA, compat='nearly-faa')


def test_uses_the_program_grids_after_2010(faa):
    r = faa.dose_rate(18.4, -66.0, alt_ft=40000, year=2025, month=6)
    assert r.cutoff_source == 'faa-grid'


def test_no_feeds(faa):
    assert not faa.kp.feed
    assert not faa.forbush.feed and not faa.forbush.open_feed
    assert not faa.spec.hp.open and not faa.spec.hp.recon


def test_same_as_program_grids_inside_the_files():
    ref = opencari.Engine(DATA, open_cutoffs=False)
    faa = opencari.Engine(DATA, compat='faa')
    for (y, m, d, h) in [(2003, 10, 29, 20), (1990, 3, 0, 0), (2008, 7, 15, 0)]:
        a = faa.dose_rate(20.0, 100.0, alt_ft=35000, year=y, month=m, day=d, hour=h).value
        b = ref.dose_rate(20.0, 100.0, alt_ft=35000, year=y, month=m, day=d, hour=h,
                          overrides=opencari.Overrides(faa_maps=True)).value
        assert a == b


def test_cli_flag_keeps_faa_airports(tmp_path):
    from opencari import cli
    import inspect
    src = inspect.getsource(cli)
    assert "faa_raw=a.faa_airports or a.faa" in src and "compat='faa' if a.faa else None" in src
    assert flight.Airports(DATA, faa_raw=True)['LECO'].lon > -2.0      # the file's own digit error kept with --faa-airports
