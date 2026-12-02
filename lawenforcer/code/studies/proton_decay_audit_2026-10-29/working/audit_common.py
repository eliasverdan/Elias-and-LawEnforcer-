"""audit_common.py -- proton-decay audit, 29 Oct 2026: shared, independently written pieces.

Nothing here is copied from pt_engine.py or the record's scripts.  Contents:
  1. group theory of SU(4) x SU(2)_L x SU(2)_R from highest weights (Weyl dimension formula, Casimir (l, l + 2 rho));
  2. one- and two-loop gauge coefficients from the Machacek-Vaughn general formulas, written out afresh;
  3. a two-loop SM gauge RGE (Machacek-Vaughn / Arason et al. coefficients) with a one-loop top Yukawa;
  4. a two-loop PS gauge RGE with the one-loop top Yukawa;
  5. SM decompositions of PS multiplets (for the threshold scans).
Conventions: t = ln(mu/GeV); 1/alpha runs as d(1/alpha_a)/dt = -b_a/(2 pi) - (1/(8 pi^2)) sum_b b_ab alpha_b + ...
"""
import itertools
import math
from fractions import Fraction as Fr

import numpy as np

PI = math.pi
K1 = 1.0 / (16 * PI * PI)

# ----------------------------------------------------------------------------------------------------------------
# 1. group theory from highest weights
# ----------------------------------------------------------------------------------------------------------------


def sun_dim(dyn):
    """Weyl dimension formula for SU(N), N = len(dyn) + 1, Dynkin labels dyn."""
    n = len(dyn) + 1
    num, den = Fr(1), Fr(1)
    for i in range(n):
        for j in range(i + 1, n):
            num *= sum(dyn[k] + 1 for k in range(i, j))
            den *= (j - i)
    return int(num / den)


def sun_quadform(n):
    """Inverse Cartan matrix of SU(n) (quadratic form on weights in the Dynkin basis), long roots of length^2 2."""
    r = n - 1
    return [[Fr(min(i, j) + 1) * Fr(n - max(i, j) - 1) / n for j in range(r)] for i in range(r)]


def sun_casimir(dyn):
    n = len(dyn) + 1
    G = sun_quadform(n)
    lam = [Fr(x) for x in dyn]
    lr = [Fr(x + 2) for x in dyn]          # lambda + 2 rho, rho = (1, ..., 1)
    val = sum(lam[i] * G[i][j] * lr[j] for i in range(n - 1) for j in range(n - 1))
    return val / 2


def irrep(dyn):
    n = len(dyn) + 1
    d = sun_dim(dyn)
    c2 = sun_casimir(dyn)
    t = Fr(d) * c2 / (n * n - 1)
    return d, t, c2


SU4_DYN = {"1": (0, 0, 0), "4": (1, 0, 0), "4b": (0, 0, 1), "6": (0, 1, 0), "10": (2, 0, 0), "10b": (0, 0, 2),
           "15": (1, 0, 1), "20p": (0, 2, 0), "20": (1, 1, 0)}
SU2_DYN = {"1": (0,), "2": (1,), "3": (2,)}
SU4 = {k: irrep(v) for k, v in SU4_DYN.items()}
SU2 = {k: irrep(v) for k, v in SU2_DYN.items()}
CA = (Fr(4), Fr(2), Fr(2))                 # adjoint Casimirs of SU(4), SU(2)_L, SU(2)_R

# ----------------------------------------------------------------------------------------------------------------
# 2. gauge coefficients (Machacek-Vaughn), exact fractions
#    one loop:  b_a  = -11/3 C_A + 4/3 kappa S2_a(F) + 1/6 eta S2_a(S)     (kappa = 1/2 Weyl; eta = 2 complex, 1 real)
#    two loops: b_aa = -34/3 C_A^2 + kappa (4 C2_a(F) + 20/3 C_A) S2_a(F) + eta (2 C2_a(S) + 1/3 C_A) S2_a(S)
#               b_ab = kappa 4 C2_b(F) S2_a(F) + eta 2 C2_b(S) S2_a(S)       (a != b)
#    multiplets: (r4, rL, rR, n) with n = number of Weyl multiplets (fermions) or of COMPLEX multiplets (scalars;
#    n = 1/2 for a real multiplet).
# ----------------------------------------------------------------------------------------------------------------


def coeffs(fermions, scalars):
    b = [-Fr(11, 3) * c for c in CA]
    B = [[Fr(0)] * 3 for _ in range(3)]
    for a in range(3):
        B[a][a] = -Fr(34, 3) * CA[a] ** 2
    for kind, lst in (("F", fermions), ("S", scalars)):
        kap = Fr(1, 2) if kind == "F" else Fr(2)     # kappa for Weyl, eta for a complex scalar
        for (r4, rL, rR, n) in lst:
            n = Fr(n)
            data = (SU4[r4], SU2[rL], SU2[rR])
            dims = [x[0] for x in data]
            S2 = [data[a][1] * math.prod(dims[c] for c in range(3) if c != a) for a in range(3)]
            C2 = [x[2] for x in data]
            for a in range(3):
                if kind == "F":
                    b[a] += n * Fr(4, 3) * kap * S2[a]
                    B[a][a] += n * kap * (4 * C2[a] + Fr(20, 3) * CA[a]) * S2[a]
                else:
                    b[a] += n * Fr(1, 6) * kap * S2[a]
                    B[a][a] += n * kap * (2 * C2[a] + Fr(1, 3) * CA[a]) * S2[a]
                for c in range(3):
                    if c != a:
                        B[a][c] += n * kap * (4 if kind == "F" else 2) * C2[c] * S2[a]
    return b, B


FERMIONS_PS = [("4", "2", "1", 3), ("4b", "1", "2", 3)]
H = ("1", "2", "2", 1)
S15 = ("15", "2", "2", 1)
T_R = ("10", "1", "3", 1)
T_L = ("10", "3", "1", 1)
SIX2 = ("6", "1", "1", 2)
BASE = {"K0": [], "K1": [H, T_R, T_L], "K2": [H, S15, T_R, T_L, SIX2], "K3": [H, T_R, T_L, S15]}
R15 = ("15", "1", "1", Fr(1, 2))
C15 = ("15", "1", "1", 1)
R20 = ("20p", "1", "1", Fr(1, 2))
R133 = ("1", "3", "3", Fr(1, 2))
EXTRA = {"X1": [R15], "X2": [C15], "X3": [R20], "X4": [R133], "X5": [R20, R133], "X6": [R15, R20]}


def contents():
    out = dict(BASE)
    for k in ("K1", "K2"):
        for x, ext in EXTRA.items():
            out[f"{k}+{x}"] = BASE[k] + ext
    return out


# ----------------------------------------------------------------------------------------------------------------
# 3. SM two-loop gauge RGE (GUT-normalised g1), one-loop y_t; coefficients typed from Machacek-Vaughn / Arason et al.
# ----------------------------------------------------------------------------------------------------------------
B_SM = np.array([41 / 10, -19 / 6, -7.0])
BB_SM = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12.0], [11 / 10, 9 / 2, -26.0]])
CY_SM = np.array([17 / 10, 3 / 2, 2.0])        # two-loop top-Yukawa coefficients in the gauge betas


def sm_rhs_indep(t, y, loops=2):
    g = np.array(y[:3])
    yt = y[3]
    G = g * g
    dg = K1 * g ** 3 * B_SM
    if loops >= 2:
        dg = dg + K1 * K1 * g ** 3 * (BB_SM @ G - CY_SM * yt * yt)
    dyt = K1 * yt * (4.5 * yt * yt - 8 * G[2] - 2.25 * G[1] - 0.85 * G[0])
    if loops >= 2:   # two-loop QCD/top pieces of y_t (dominant terms; Arason et al.)
        dyt += K1 * K1 * yt * (-12 * yt ** 4 + 36 * G[2] * yt * yt - 108 * G[2] ** 2 + 9 * G[2] * G[1]
                               + 19 / 15 * G[2] * G[0] - 23 / 4 * G[1] ** 2 + 1187 / 600 * G[0] ** 2
                               + 225 / 16 * G[1] * yt * yt + 393 / 80 * G[0] * yt * yt - 9 / 20 * G[1] * G[0])
    return [*dg, dyt]


# ----------------------------------------------------------------------------------------------------------------
# 4. PS two-loop gauge RGE, one-loop y_t (same physics as the record, written independently)
# ----------------------------------------------------------------------------------------------------------------


def ps_rhs_indep(t, y, b, B, loops=2, yuk=True):
    g = np.array(y[:3])
    yt = y[3] if yuk else 0.0
    G = g * g
    dg = K1 * g ** 3 * b
    if loops >= 2:
        # (1/d(G_a)) Tr[C2_a(F) Y Y+] for the top-only Yukawa (Q_3, t^c, h_u): 3/2 y_t^2 in each factor
        dg = dg + K1 * K1 * g ** 3 * (B @ G - 1.5 * yt * yt)
    dyt = K1 * yt * (4.5 * yt * yt - (45 / 4 * G[0] + 9 / 4 * G[1] + 9 / 4 * G[2])) if yuk else 0.0
    return [*dg, dyt]


def as_float(b, B):
    return np.array([float(x) for x in b]), np.array([[float(x) for x in row] for row in B])


# ----------------------------------------------------------------------------------------------------------------
# 5. SM decomposition of PS multiplets: list of (dim3, T3, dim2, T2, Y, n_complex) per component, Y = T3R + (B-L)/2
# ----------------------------------------------------------------------------------------------------------------
SU4_TO_SU3 = {   # (su(3) irrep label, B-L)
    "1": [("1", 0.0)], "4": [("3", 1 / 3), ("1", -1.0)], "4b": [("3b", -1 / 3), ("1", 1.0)],
    "6": [("3", -2 / 3), ("3b", 2 / 3)], "10": [("6", 2 / 3), ("3", -2 / 3), ("1", -2.0)],
    "15": [("8", 0.0), ("3", 4 / 3), ("3b", -4 / 3), ("1", 0.0)],
    "20p": [("6", -4 / 3), ("6b", 4 / 3), ("8", 0.0)],
}
SU3_DATA = {"1": (1, 0.0), "3": (3, 0.5), "3b": (3, 0.5), "6": (6, 2.5), "6b": (6, 2.5), "8": (8, 3.0)}
SU2_DATA = {"1": (1, 0.0), "2": (2, 0.5), "3": (3, 2.0)}
T3_VALUES = {"1": [0.0], "2": [0.5, -0.5], "3": [1.0, 0.0, -1.0]}


def sm_components(r4, rL, rR, n):
    """SM components of n copies of the complex (or n = 1/2: real) PS multiplet (r4, rL, rR)."""
    out = []
    for (r3, bl) in SU4_TO_SU3[r4]:
        for t3r in T3_VALUES[rR]:
            d3, t3 = SU3_DATA[r3]
            d2, t2 = SU2_DATA[rL]
            out.append(dict(r3=r3, rL=rL, Y=t3r + bl / 2, d3=d3, T3=t3, d2=d2, T2=t2, n=float(n)))
    return out


def comp_b(c):
    """One-loop (b1, b2, b3) of a scalar component (n complex copies; GUT-normalised b1)."""
    n = c["n"]
    return np.array([n / 3 * 3 / 5 * c["Y"] ** 2 * c["d3"] * c["d2"], n / 3 * c["T2"] * c["d3"],
                     n / 3 * c["T3"] * c["d2"]])
