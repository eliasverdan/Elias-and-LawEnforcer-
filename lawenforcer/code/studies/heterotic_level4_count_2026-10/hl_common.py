"""Shared exact helpers for the higher-level heterotic count (16 Oct 2026). Fractions only; no floats in any test.

SU(N) irreps are partitions lam = (l1 >= ... >= l_{N-1} >= 0); Dynkin labels a_i = l_i - l_{i+1}.
  dim(lam)      Weyl dimension formula.
  C2(lam)       quadratic Casimir, normalised so that C2(adjoint) = N (= h_dual):
                C2 = (1/2)[sum_i l_i (l_i - 2i + 1) + N|lam| - |lam|^2/N].
  N-ality       |lam| mod N.  For SU(4) this is the quadrality; the element c = -1 in SU(4)
                (c = exp(3 pi i (B-L)) on Pati-Salam) acts as (-1)^{|lam|}.
  integrable at level k   iff l1 <= k (l1 = a_1 + ... + a_{N-1}).
  h(lam, k)     = C2/(k + N).
Simple currents of SU(N)_k: J^a = k * omega_a, i.e. the partition (k^a) (a rows of length k).
  h(J^a) = k a (N - a)/(2N);   monodromy charge Q_{J^a}(lam) = a |lam| / N  (mod 1).
SU(2)_k: spin j <-> partition (2j); h = j(j+1)/(k+2); the current J = (k), h = k/4, Q_J(j) = j (mod 1).
Central charge of G_k: k dim G/(k + h_dual).
"""
from fractions import Fraction as Fr
from itertools import product


def norm(lam):
    return tuple(x for x in lam if x > 0)


def dimN(lam, N):
    l = list(lam) + [0] * (N - len(lam))
    num, den = 1, 1
    for i in range(N):
        for j in range(i + 1, N):
            num *= l[i] - l[j] + j - i
            den *= j - i
    assert num % den == 0
    return num // den


def C2N(lam, N):
    l = list(lam) + [0] * (N - len(lam))
    s = sum(l)
    t = sum(l[i] * (l[i] - 2 * (i + 1) + 1) for i in range(N))
    return Fr(1, 2) * (t + N * s - Fr(s * s, N))


def hN(lam, N, k):
    return C2N(lam, N) / (k + N)


def integrable(lam, k):
    lam = norm(lam)
    return (lam[0] if lam else 0) <= k


def nality(lam, N):
    return sum(lam) % N


def current(a, N, k):
    """The simple current J^a = k omega_a as a partition (a rows of length k)."""
    return tuple([k] * a)


def h_current(a, N, k):
    return Fr(k * a * (N - a), 2 * N)


def mono_charge(a, lam, N):
    """Q_{J^a}(lam) = a |lam| / N mod 1."""
    return Fr(a * sum(lam), N) % 1


def central_charge(dimG, hdual, k):
    return Fr(k * dimG, k + hdual)


def c_su(N, k):
    return central_charge(N * N - 1, N, k)


def partitions(N, maxpart):
    """All partitions with at most N-1 rows and parts <= maxpart."""
    out = []
    for l in product(range(maxpart + 1), repeat=N - 1):
        if all(l[i] >= l[i + 1] for i in range(N - 2)):
            out.append(norm(l))
    return sorted(set(out))


def h_su2(twoj, k):
    j = Fr(twoj, 2)
    return j * (j + 1) / (k + 2)


SU4_NAMES = {(): "1", (1,): "4", (1, 1, 1): "4b", (1, 1): "6", (2,): "10", (2, 2, 2): "10b", (2, 1, 1): "15",
             (2, 2): "20'", (2, 1): "20", (2, 2, 1): "20b", (3, 1): "45", (3, 3, 2): "45b", (3, 2, 1): "64",
             (4, 2): "126'", (4,): "35", (4, 4, 4): "35b"}


def name4(lam):
    lam = norm(lam)
    return SU4_NAMES.get(lam, f"{dimN(lam, 4)}{list(lam)}")
