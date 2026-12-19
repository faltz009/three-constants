"""Exact endpoint certificate for the six candidates in HELICITY_BOUND.md."""
from fractions import Fraction as F

lo, hi = F("3.1415"), F("3.1416")
eta_min, eta_max = lo**2 / 2, hi**2 / 2
assert 2*lo > F("6.28")
assert lo**3 / (hi**2 - 4) > F("5.28")

# (name, minimum length intercept, slope in w, k, retained coefficient of L)
# For the straight loop and figure-eight w is fixed at zero. For the last
# two knots k=0 discards the entire twist term for any writhe.
cases = [
    ("plain loop or Y", "0", "0", "4", "0"),
    ("coiled unknot", "6.28", "5.28", "2.95", "0.559"),
    ("figure-eight", "20.919", "0", "1", "0.94"),
    ("T(3,4)", "22.026", "0", "0", "1"),
    ("T(2,5)", "22.480", "0", "0", "1"),
]

for h in (4, 8):
    upper = F("15.183") + eta_max*(h-F("3.67"))**2/F("15.183")
    for label, *params in cases:
        length, slope, k, retained = map(F, params)
        assert 0 <= retained <= 1-k*k/(4*eta_min)
        if slope:
            assert retained*slope >= k
        lower = retained*length + k*h
        assert lower-upper > F("0.09"), (label, h)
        print(f"h={h}  {label:18s}  certified margin > {int((lower-upper)*1000)/1000:.3f}")
