"""opencari (OpenCARI): an open, independent implementation of the FAA's CARI-7A model."""
from .engine import Engine, Overrides, Result  # noqa: F401

__version__ = '0.2.9'   # 20 Dec 2026: FAA mode exact to machine precision (leap-year date, 4-digit energy grid, sky and cutoff constants, NGS geodesics, airport index); 0.2.8: EXT_FINAL term
