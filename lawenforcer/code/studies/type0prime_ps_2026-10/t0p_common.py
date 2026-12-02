"""Common machinery for the type 0' Pati-Salam kill test (NOTE.md in this folder; 12 Oct 2026).

Conventions (BKL = Blumenhagen-Koers-Luest hep-th/0202024, sections 2-5).
  - T^6 = (T^2)^3; torus I has lattice parameter b_I in {0, 1/2}. A stack x wraps (n_x^I, mbar_x^I) with
    mbar = m + b n (m integer, gcd(n, m) = 1). We store M = 2*mbar (an integer) to stay exact.
  - Image x': (n, -mbar).
  - Tadpoles (BKL eq. 22): sum_x N_x prod n = 32; sum N_x prod mbar = 0; sum N_x n n mbar = 0 (3 placements);
    sum N_x n mbar mbar = 0 (3 placements). Stored as the integer vector
    (prod n, prod M, nnM[3 placements], nMM[3 placements]) -- zero conditions are scale-free.
  - Intersections (BKL eq. 27): I_xy = prod (n_y mbar_x - n_x mbar_y); I_xy' = prod (n_y mbar_x + n_x mbar_y);
    I_xx' = prod (2 n mbar); I^R_xx' = prod (2 mbar). Each torus factor is an integer.
  - Fermions (BKL Table 1): I_xy' copies of (N_x, N_y)_L [conjugate if negative]; I^R_xx' of A_x;
    (I_xx' - I^R_xx')/2 of A_x + S_x. Bosons only from same-type x-y (x != y) intersections, in (N_x, Nbar_y).
  - Angles: phi_x^I = atan2(mbar, n * u_I), u_I = R1/R2 = BKL's U_2^I. theta = (phi_y - phi_x)/pi reduced to (-1, 1].
    Lightest NS state at a same-type intersection with all theta != 0 (x_I = |theta_I|):
      E0 = min(1/2(-x1+x2+x3), 1/2(x1-x2+x3), 1/2(x1+x2-x3), 1 - 1/2(x1+x2+x3)).
  - Closed-string tachyon windows [derived in NOTE.md P5]: rectangular u >= 2; tilted u >= 1 + sqrt(3)/2 or
    u <= 1 - sqrt(3)/2.
"""
import math
from fractions import Fraction as Fr
from math import gcd

import numpy as np

U_TILT_HI = 1 + math.sqrt(3) / 2
U_TILT_LO = 1 - math.sqrt(3) / 2
U_RECT_LO = 2.0


def torus_options(b2, nmax=3, mbmax=3):
    """All (n, M) with M = 2*mbar on a torus with 2b = b2 in {0, 1}; |n| <= nmax, |mbar| <= mbmax, gcd(n, m) = 1."""
    out = []
    for n in range(-nmax, nmax + 1):
        for M in range(-2 * mbmax, 2 * mbmax + 1):
            # mbar = m + b n  ->  M = 2m + b2*n  ->  m = (M - b2*n)/2 must be an integer
            if (M - b2 * n) % 2:
                continue
            m = (M - b2 * n) // 2
            if n == 0 and m == 0:
                continue
            if gcd(abs(n), abs(m)) != 1:
                continue
            out.append((n, M))
    return out


def canonical(cyc):
    """Cycles equal up to sign flips of (n, M) on two tori are the same oriented 3-cycle; return the max variant."""
    (a, b, c) = cyc
    neg = lambda t: (-t[0], -t[1])
    variants = [(a, b, c), (neg(a), neg(b), c), (neg(a), b, neg(c)), (a, neg(b), neg(c))]
    return max(variants)


def all_cycles(b2s, nmax=3, mbmax=3):
    opts = [torus_options(b2, nmax, mbmax) for b2 in b2s]
    seen = set()
    out = []
    for t1 in opts[0]:
        for t2 in opts[1]:
            for t3 in opts[2]:
                cyc = canonical((t1, t2, t3))
                if cyc not in seen:
                    seen.add(cyc)
                    out.append(cyc)
    out.sort()
    return out


def tadpole_vec(cyc):
    """Integer tadpole vector (prod n, prod M, nnM x3, nMM x3) for one brane."""
    (n1, M1), (n2, M2), (n3, M3) = cyc
    return (n1 * n2 * n3, M1 * M2 * M3,
            n1 * n2 * M3, n1 * M2 * n3, M1 * n2 * n3,
            n1 * M2 * M3, M1 * n2 * M3, M1 * M2 * n3)


TARGET = (32, 0, 0, 0, 0, 0, 0, 0)


def total_tadpole(stacks):
    tot = [0] * 8
    for N, cyc in stacks:
        v = tadpole_vec(cyc)
        for i in range(8):
            tot[i] += N * v[i]
    return tuple(tot)


def I_xy(x, y):
    """Same-type intersection number prod (n_y mbar_x - n_x mbar_y)."""
    p = Fr(1)
    for (nx, Mx), (ny, My) in zip(x, y):
        p *= Fr(ny * Mx - nx * My, 2)
    assert p.denominator == 1
    return int(p)


def I_xyp(x, y):
    """x-y' intersection number prod (n_y mbar_x + n_x mbar_y)."""
    p = Fr(1)
    for (nx, Mx), (ny, My) in zip(x, y):
        p *= Fr(ny * Mx + nx * My, 2)
    assert p.denominator == 1
    return int(p)


def I_xxp(x):
    p = 1
    for (n, M) in x:
        p *= n * M  # 2 n mbar = n M
    return p


def IR_xxp(x):
    p = 1
    for (n, M) in x:
        p *= M  # 2 mbar = M
    return p


def parallel_tori(x, y):
    """Tori on which x and y are parallel (as lines, either orientation)."""
    return [I for I, ((nx, Mx), (ny, My)) in enumerate(zip(x, y)) if ny * Mx - nx * My == 0]


def chiral_spectrum(stacks):
    """List of (kind, i, j, mult) chiral fermions: kind 'bif' (N_i, N_j) from i-j', 'A' / 'AS' from i-i'."""
    out = []
    K = len(stacks)
    for i in range(K):
        Ni, xi = stacks[i]
        IR = IR_xxp(xi)
        Ix = I_xxp(xi)
        if IR:
            out.append(("A", i, i, IR))
        if Ix != IR:
            assert (Ix - IR) % 2 == 0
            out.append(("AS", i, i, (Ix - IR) // 2))
        for j in range(i + 1, K):
            Nj, xj = stacks[j]
            m = I_xyp(xi, xj)
            if m:
                out.append(("bif", i, j, m))
    return out


def anomaly_residuals(stacks):
    """BKL eq. (28): sum_{b != a} N_b I_ab' + (N_a - 4) I^R_aa' + N_a (I_aa' - I^R_aa') for each stack a."""
    res = []
    for a, (Na, xa) in enumerate(stacks):
        s = 0
        for b, (Nb, xb) in enumerate(stacks):
            if b != a:
                s += Nb * I_xyp(xa, xb)
        IR = IR_xxp(xa)
        s += (Na - 4) * IR + Na * (I_xxp(xa) - IR)
        res.append(s)
    return res


def phi(cyc, u):
    """Angles phi^I (radians) of a brane for complex-structure ratios u = (u1, u2, u3)."""
    return [math.atan2(M / 2.0, n * uI) for (n, M), uI in zip(cyc, u)]


def reduce_theta(t):
    """Reduce an angle in units of pi to (-1, 1]."""
    while t <= -1:
        t += 2
    while t > 1:
        t -= 2
    return t


def E0_from_thetas(th):
    x = [abs(t) for t in th]
    s = sum(x)
    return min(0.5 * (s - 2 * x[0]), 0.5 * (s - 2 * x[1]), 0.5 * (s - 2 * x[2]), 1 - 0.5 * s)


def E0_pair(x, y, u):
    px, py = phi(x, u), phi(y, u)
    th = [reduce_theta((b - a) / math.pi) for a, b in zip(px, py)]
    return E0_from_thetas(th), th


def closed_window_ok(u, b2s):
    for uI, b2 in zip(u, b2s):
        if b2 == 0:
            if uI < U_RECT_LO:
                return False
        else:
            if U_TILT_LO < uI < U_TILT_HI:
                return False
    return True


# ---------------- vectorised helpers for the search ----------------

def cycles_array(cycles):
    n = np.array([[t[0] for t in c] for c in cycles], dtype=np.int64)
    M = np.array([[t[1] for t in c] for c in cycles], dtype=np.int64)
    return n, M


def Ixyp_vec(xa, n, M):
    """I_{a y'} for a fixed cycle xa against all cycles (arrays n, M): prod_I (n_y M_a + n_a M_y)/2."""
    out = np.ones(n.shape[0], dtype=np.int64)
    num = np.ones(n.shape[0], dtype=np.int64)
    for I, (na, Ma) in enumerate(xa):
        num = num * (n[:, I] * Ma + na * M[:, I])
    # each torus factor is even (integer after /2), so the product is divisible by 8
    assert np.all(num % 8 == 0)
    out = num // 8
    return out


def phis_grid(cyc, ugrid):
    """Angles (in units of pi) of a brane on each torus over a 1D grid of u values: array shape (3, len(ugrid))."""
    out = np.empty((3, len(ugrid)))
    for I, (n, M) in enumerate(cyc):
        out[I] = np.arctan2(M / 2.0, n * ugrid) / math.pi
    return out


def E0_grid(px, py, mask_parallel=None):
    """E0 over the full 3D grid (u1, u2, u3) for two branes with per-torus angle arrays px, py (shape (3, G))."""
    th = (py - px)
    th = np.where(th > 1, th - 2, th)
    th = np.where(th <= -1, th + 2, th)
    x = np.abs(th)  # shape (3, G)
    x1 = x[0][:, None, None]
    x2 = x[1][None, :, None]
    x3 = x[2][None, None, :]
    s = x1 + x2 + x3
    e = np.minimum(np.minimum(0.5 * (s - 2 * x1), 0.5 * (s - 2 * x2)),
                   np.minimum(0.5 * (s - 2 * x3), 1 - 0.5 * s))
    return e
