"""Referee check of NOTE section 4.3, second criterion, by brute force.
Group SU(3) x SU(2)_L x U(1), U(1) charge c = a*T3R + b*(B-L). Is there an element acting as -1 on all sixteen?
An element acting as a scalar on (3,2) must be central in SU(3) and SU(2): (omega^j, (-1)^s, exp(i theta c)).
theta = pi * t / A with A = 6*|a|*|b| (or 6|a|, 6|b| when the other is zero), t over one full period (12 A steps).
All arithmetic in integers: phases in units of pi/(6A), modulo 12A.
Run: py -3.11 r2_criteria.py > r2_criteria_output.txt
"""
from fractions import Fraction
from math import gcd
import numpy as np

# (T3R, B-L, colour triality sign, weak doublet?) for the left-handed sixteen
F = [("Q", Fraction(0), Fraction(1, 3), +1, 1), ("L", Fraction(0), Fraction(-1), 0, 1),
     ("uc", Fraction(-1, 2), Fraction(-1, 3), -1, 0), ("dc", Fraction(1, 2), Fraction(-1, 3), -1, 0),
     ("ec", Fraction(1, 2), Fraction(1), 0, 0), ("nc", Fraction(-1, 2), Fraction(1), 0, 0)]

def exists(a, b):
    A = 6 * max(1, abs(a)) * max(1, abs(b))
    t = np.arange(12 * A, dtype=np.int64)
    for j in range(3):
        for s in range(2):
            ok = np.ones(len(t), bool)
            for _, t3, bl, tri, dbl in F:
                c6 = int(6 * (a * t3 + b * bl))                  # 6*charge, integer
                ph = t * c6 + 4 * A * j * tri + 6 * A * s * dbl  # units pi/(6A)
                ok &= (ph % (12 * A)) == 6 * A
            if ok.any():
                return True
    return False

def predicted(a, b):
    """note: b/a = (2m+1)/(4n) or m/(2n+1); in lowest terms: denominator odd, or divisible by 4 (a = 0 read as n = 0)"""
    if a == 0:
        return True
    g = gcd(abs(a), abs(b)); q = abs(a) // g
    return q % 2 == 1 or q % 4 == 0

bad = []; n = 0; yes = 0
for a in range(0, 10):
    for b in range(-9, 10):
        if (a, b) == (0, 0):
            continue
        n += 1
        e = exists(a, b); yes += e
        if e != predicted(a, b):
            bad.append((a, b, e))
print(f"pairs (a,b) tested: {n}; fermion-parity element exists in {yes}; disagreements with the note's formula: {bad}")
for a, b in ((2, 1), (2, -1), (1, 0), (0, 1), (4, 1), (1, 1), (3, 1), (6, 1), (2, 3), (4, 3), (8, 1), (6, 5)):
    print(f"  b/a = {b}/{a}: exists = {exists(a, b)}")

print("\nFirst criterion by charges (colour and weak singlets ec, nc only can pair; LL is antisymmetric):")
print("  ec ec: a/2 + b = 0;  nc nc: -a/2 + b = 0;  ec nc: 2b = 0.  So b/a = -1/2, +1/2, 0 each allow exactly one term.")
