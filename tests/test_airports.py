"""Airport file parsing and the corrections to the FAA airport file (airport_corrections.py)."""
import os, pathlib
import pytest
from opencari.flight import Airports, parse_airport_line
from opencari.airport_corrections import CORRECTIONS

DATA = pathlib.Path(os.environ.get('OPENCARI_DATA', './CARI_7A_DVD'))
pytestmark = pytest.mark.skipif(not (DATA / 'AIRPORTS').is_dir(), reason='CARI-7A data folder not available')


def test_negative_elevation_is_read():
    line = 'SCHIPHOL                      EHAM  AMSTERDAM, NETHERLANDS        5218300000445480}00-110'
    ap = parse_airport_line(line)
    assert ap is not None and ap.elev_ft == -11 and ap.lon > 4.7


def test_every_line_parses():
    a = Airports(DATA, faa_raw=True)
    assert 'EHAM' in a.by_code and 'HEAX' in a.by_code


def test_brace_marks_east_as_the_faa_program_reads_it():
    # a longitude field ending in '{' is East: Paris is east of Greenwich in the file and in the program
    a, raw = Airports(DATA), Airports(DATA, faa_raw=True)
    assert a['LFPG'].lon > 2.5 and raw['LFPG'].lon > 2.5 and raw['LFPG'].lon_prog > 2.5
    assert 'LFPG' not in a.corrected and not raw.corrected


def test_corrections_still_apply_by_default():
    a = Airports(DATA)
    ap = a['LECO']
    assert abs(ap.lon - (-8.3773)) < 1e-3 and 'LECO' in a.corrected


def test_corrections_match_the_file_they_correct():
    raw = Airports(DATA, faa_raw=True)
    for code, (lat, lon, kind, flat, flon) in CORRECTIONS.items():
        ap = raw.by_code[code]
        assert abs(ap.lat - flat) < 1e-3 and abs(ap.lon - flon) < 2e-3, code
        assert kind in ('sign error', 'digit error')
