"""Range of a dose from published comparisons with measurement (not the program's behavior: off in compat='faa').

63 flights measured with tissue-equivalent proportional counters, Madrid to the Americas, 2002-2009 (Sáez Vergara
et al., 2004; Sáez Vergara & Domínguez-Mompell, 2009), were recomputed with this engine in H*(10)
(cosmic-dose docs/research/7-contraste-tepc-63-vuelos.csv). The ratio engine / measured is 0.94 ± 0.08 (mean ±
sd), 0.79 to 1.16, with 2.5th and 97.5th percentiles 0.805 and 1.097. So, for 95 % of those flights, the measured
H*(10) lay between 1/1.097 = 0.912 and 1/0.805 = 1.242 times the engine's value. That band is returned with H*(10)
and, labeled as taken from H*(10), with effective dose; for other quantities none is given.

For comparison, the codes in routine use for aircrew agree within ±20 % of their median in all but two of the
EURADOS cases (Bottollier-Depois et al., 2009). That spread is between codes, not a band around this engine.
"""
MEASURED_RATIO_LOW = 0.912      # measured / engine, 2.5th percentile over 63 TEPC flights
MEASURED_RATIO_HIGH = 1.242     # measured / engine, 97.5th percentile
BASIS = ('measured H*(10) on 63 TEPC flights (Saez Vergara et al. 2004, 2009) lay between 0.91 and 1.24 times '
         'the engine\'s value for 95 % of them')
QUANTITIES = {'H10': BASIS, 'E103': BASIS + '; applied here to effective dose', 'E60': BASIS + '; applied here to effective dose'}


def measured_range(value: float, quantity: str):
    """(low, high, basis) or None."""
    b = QUANTITIES.get(quantity)
    if b is None or value is None:
        return None
    return (value * MEASURED_RATIO_LOW, value * MEASURED_RATIO_HIGH, b)
