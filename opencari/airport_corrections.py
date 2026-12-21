"""Corrections to the FAA CARI-7A 4.2.0 airport file (AIRPORTS/AIRPORTS.DAT).

Found by checking every entry against OurAirports (public domain, https://ourairports.com/data/, downloaded
18 December 2026): entries whose longitude or latitude has the wrong sign, or a wrong digit, for the airport the
file itself names. Corrected positions are the OurAirports reference points. Airports that moved, codes now used
by another airport and elevations are not changed here; see docs/AIRPORTS-AUDIT.md.

20 Dec 2026: 102 entries listed here earlier as longitude sign errors (the French block east of Greenwich, and others)
were removed. Their longitude field ends in '{', which marks East: the FAA program reads them east of Greenwich
(checked by running it on every airport code), and the engine's parser now does too. They were never wrong in the file.
"""

# icao: (lat, lon, kind, faa_lat, faa_lon)
CORRECTIONS = {
    'CYFB': (63.7564, -68.5558, 'digit error', 63.7564, -63.5558),
    'CYRB': (74.7169, -94.9694, 'digit error', 74.7169, -95.9692),
    'K80F': (34.1926, -95.6499, 'digit error', 34.1928, -95.2625),
    'KBBB': (45.3319, -95.6506, 'digit error', 45.3306, -94.6494),
    'KCBF': (41.2592, -95.7606, 'digit error', 41.8592, -95.7608),
    'KFFL': (41.0530, -91.9801, 'digit error', 42.0533, -91.9814),
    'KK82': (39.7624, -98.7945, 'digit error', 39.7611, -90.7931),
    'KPZQ': (45.4071, -83.8129, 'digit error', 45.7075, -83.8128),
    'KVYS': (41.3519, -89.1531, 'sign error', 41.3499, 89.1541),
    'LFBM': (43.9117, -0.5075, 'sign error', 43.9167, 0.5000),
    'LECO': (43.3021, -8.3773, 'digit error', 43.3019, -1.3733),
    'LEJR': (36.7446, -6.0601, 'digit error', 36.7447, -3.1100),
    'LPFR': (37.0159, -7.9709, 'sign error', 37.0133, 7.9700),
    'SKGI': (4.2762, -74.7967, 'digit error', 4.2767, -72.7950),
    'SKPD': (3.8535, -67.9062, 'digit error', 13.8536, -67.9061),
    'VTBU': (12.6799, 101.0050, 'digit error', 12.6800, 100.0050),
}
