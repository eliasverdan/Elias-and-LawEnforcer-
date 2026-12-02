#!/usr/bin/env python3
"""Gate 650: the IR-controlled first-principles evaluation of the holonomy
sector -- can ANY treatment of the infrared region return a Lambda-independent
matching correction?

Row 7 carries Gate 638's soft spot: its verdict argued from trace structure,
not from a first-principles evaluation; Poisson resummation would suppress the
holonomy-charged sectors for a smooth summand; the literature flags IR
sensitivity at Wilson-line points with massless KK states.  The row's
reinstatement condition: an IR-controlled evaluation returning a
Lambda-independent matching correction.

This certificate performs the evaluation exactly, with no asymptotic step:

  S_H(N) = (1/2pi) sum_l c_l L_H((l+3/2)/N) = (1/4pi) int (dv/v) H(v N^2) D(v),
  D(v)   = sum_{l>=0} c_l exp(-v (l+3/2)^2)     (the deviation heat trace)

and certifies: the edge value D(0+) = A* exactly (Lerch/Apostol--Bernoulli in
Q(zeta_12)); the slope identity dS_H/dlnN = A*(H(inf)-H(0))/2pi for every
admissible profile; the Poisson/edge dichotomy (full-line charged sums
exponentially suppressed; the logarithm carried by the spectral edge); the
mass gap (no massless-KK point exists in the committed tower); and the
collapse of the reinstatement question to the exact rational A*.

Registered in IR_HOLONOMY_FIRST_PRINCIPLES_GATE_v94.md with the full hand
scout disclosed and every numerical value blind.
"""

from __future__ import annotations

import ast
import cmath
import hashlib
import json
import math
import os
import sys
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path
from typing import Any, Callable, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
GATES = ROOT / "gates" / "600-699"
NOTE = GATES / "IR_HOLONOMY_FIRST_PRINCIPLES_GATE_v94.md"
NOTE633 = GATES / "Z3_SPLIT_FIRST_MOMENT_GATE_v94.md"
NOTE637 = GATES / "TWO_REGULATOR_GATE_v94.md"
NOTE638 = GATES / "SPECTRAL_PRESCRIPTION_GATE_v94.md"
SCRIPT198 = ROOT / "scripts" / "198_ps_matching_one_loop.py"

P = 12                      # deck period
A_HALF = Fr(3, 2)           # tower offset: masses (l + 3/2) M_3
NSTAR = 132709              # committed cutoff ratio Lambda_det / M_3 (Gate 633)
TWO_PI = 2 * math.pi

CHECKS: list[tuple[str, str, bool, str]] = []
JSON_MODE = False


def check(tier: str, name: str, condition: Any, detail: str = "") -> bool:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    if not JSON_MODE:
        print(f"[{'PASS' if ok else 'FAIL'}] {tier}: {name}" + (f" -- {detail}" if detail else ""))
    return ok


def sha256(p: Path) -> str:
    d = hashlib.sha256()
    with p.open("rb") as h:
        for b in iter(lambda: h.read(1 << 20), b""):
            d.update(b)
    return d.hexdigest()


def canonical_bytes(v: Any) -> bytes:
    return json.dumps(v, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def inventory(paths: Sequence[Path]):
    return tuple((p.relative_to(ROOT).as_posix(), p.stat().st_size, sha256(p)) for p in paths if p.is_file())


def flat(p: Path) -> str:
    return " ".join(p.read_text(encoding="utf-8").split())


def static_read_only_guard() -> bool:
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"), filename=str(SCRIPT))
    forbidden = {"write_text", "write_bytes", "touch", "unlink", "rename",
                 "mkdir", "rmdir", "dump", "save", "savez", "savez_compressed"}
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        if isinstance(node.func, ast.Attribute) and node.func.attr in forbidden:
            return False
        if isinstance(node.func, ast.Name) and node.func.id == "open":
            if len(node.args) < 2 or not isinstance(node.args[1], ast.Constant):
                return False
            if any(f in str(node.args[1].value) for f in "wax+"):
                return False
    return True


# ===================================================== Script 198's machinery
def qmul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
            a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
            a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
            a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0)


hf = Fr(1, 2)
Q8 = ([(Fr(s), Fr(0), Fr(0), Fr(0)) for s in (1, -1)]
      + [(Fr(0), Fr(s), Fr(0), Fr(0)) for s in (1, -1)]
      + [(Fr(0), Fr(0), Fr(s), Fr(0)) for s in (1, -1)]
      + [(Fr(0), Fr(0), Fr(0), Fr(s)) for s in (1, -1)])
Tstar = Q8 + [tuple(hf * Fr(s) for s in sg) for sg in product((1, -1), repeat=4)]
Q8set, c1set = set(Q8), set(qmul((hf, hf, hf, hf), q) for q in Q8)


def coset(g):
    return 0 if g in Q8set else (1 if g in c1set else 2)


def chiV(n, re):
    if re == 1:
        return n + 1
    if re == -1:
        return (n + 1) * (-1) ** n
    if re == 0:
        return [1, 0, -1, 0][n % 4]
    if re == hf:
        return [1, 1, 0, -1, -1, 0][n % 6]
    if re == -hf:
        return [1, -1, 0, 1, -1, 0][n % 6]
    raise ValueError


OMRE = {0: Fr(1), 1: Fr(-1, 2), 2: Fr(-1, 2)}


def N_q(l, q):
    acc = Fr(0)
    for g in Tstar:
        acc += Fr(chiV(l, g[0])) * OMRE[(-q * coset(g)) % 3]
    v = acc / 24
    assert v.denominator == 1 and v >= 0
    return int(v)


T3_16 = {0: Fr(1, 2), 1: Fr(3, 2), 2: Fr(0)}
T3_45 = {0: Fr(5), 1: Fr(3, 2), 2: Fr(3, 2)}
T3_15 = {0: Fr(3), 1: Fr(1, 2), 2: Fr(1, 2)}     # SU(4) adjoint: 8+1 neutral, 3+3bar charged
FERM_LOOP = Fr(2, 3)
VEC_LOOP = Fr(-11, 3)


def ferm_deviation(l):
    avg = Fr(sum(N_q(l, qq) for qq in range(3)), 3)
    dev = Fr(0)
    for mult, T3 in ((3, T3_16), (2, T3_45)):
        for q in range(3):
            dev += mult * T3[q] * (Fr(N_q(l, (-q) % 3)) - avg)
    return FERM_LOOP * dev


def vec_deviation(l):
    avg = Fr(sum(N_q(l, qq) for qq in range(3)), 3)
    dev = Fr(0)
    for q in range(3):
        dev += T3_15[q] * (Fr(N_q(l, (-q) % 3)) - avg)
    return VEC_LOOP * dev


# ============================================= exact arithmetic in Q(zeta_12)
# elements are 4-tuples of Fractions in the basis {1, x, x^2, x^3},
# with x = zeta_12 and the minimal polynomial x^4 = x^2 - 1.
Z12 = tuple


def z_add(a, b):
    return tuple(ai + bi for ai, bi in zip(a, b))


def z_scale(a, s: Fr):
    return tuple(ai * s for ai in a)


def z_mul(a, b):
    raw = [Fr(0)] * 7
    for i in range(4):
        if a[i] == 0:
            continue
        for j in range(4):
            raw[i + j] += a[i] * b[j]
    # reduce: x^4 = x^2 - 1;  x^5 = x^3 - x;  x^6 = x^4 - x^2 = -1
    raw[2] += raw[4]
    raw[0] -= raw[4]
    raw[3] += raw[5]
    raw[1] -= raw[5]
    raw[0] -= raw[6]
    return (raw[0], raw[1], raw[2], raw[3])


Z_ONE = (Fr(1), Fr(0), Fr(0), Fr(0))
Z_ZERO = (Fr(0), Fr(0), Fr(0), Fr(0))
OMEGA = (Fr(0), Fr(1), Fr(0), Fr(0))


def z_pow(a, n: int):
    n %= P
    out = Z_ONE
    for _ in range(n):
        out = z_mul(out, a)
    return out


def z_inv(b):
    # solve b*y = 1 as a 4x4 rational linear system
    cols = [z_mul(b, tuple(Fr(1) if i == j else Fr(0) for i in range(4))) for j in range(4)]
    M = [[cols[j][i] for j in range(4)] + [Fr(1) if i == 0 else Fr(0)] for i in range(4)]
    for col in range(4):
        piv = next(r for r in range(col, 4) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [e / pv for e in M[col]]
        for r in range(4):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [er - f * ec for er, ec in zip(M[r], M[col])]
    return tuple(M[i][4] for i in range(4))


def z_embed(a) -> complex:
    w = cmath.exp(1j * math.pi / 6)
    return sum(float(a[i]) * w ** i for i in range(4))


def apostol_bernoulli(nmax: int, a: Fr, z):
    """B_n(a; z) for n = 0..nmax via (z e^t - 1) B(t) = t e^{at}, exact in Q(zeta_12).
    B_0 = 0 (z != 1);  (z-1) B_n = n a^{n-1} - z sum_{j<n} C(n,j) B_j."""
    zm1_inv = z_inv(z_add(z, z_scale(Z_ONE, Fr(-1))))
    B = [Z_ZERO]
    for n in range(1, nmax + 1):
        acc = Z_ZERO
        for j in range(n):
            acc = z_add(acc, z_scale(B[j], Fr(math.comb(n, j))))
        rhs = z_add(z_scale(Z_ONE, Fr(n) * a ** (n - 1)), z_scale(z_mul(z, acc), Fr(-1)))
        B.append(z_mul(zm1_inv, rhs))
    return B


def lerch_neg(z, m: int, a: Fr):
    """Phi(z, -m, a) = -B_{m+1}(a; z)/(m+1), exact."""
    B = apostol_bernoulli(m + 1, a, z)
    return z_scale(B[m + 1], Fr(-1, m + 1))


# ============================================================ numerics: E1
EULER_GAMMA = 0.5772156649015328606


def exp_e1(x: np.ndarray) -> np.ndarray:
    """E1(x) for x > 0, vectorized: series below 6, Lentz continued fraction above."""
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    lo = x < 6.0
    if lo.any():
        xs = x[lo]
        s = np.zeros_like(xs)
        term = np.ones_like(xs)
        for k in range(1, 60):
            term = term * xs / k
            s += term * ((-1) ** (k + 1)) / k
        out[lo] = -EULER_GAMMA - np.log(xs) + s
    hi = (~lo) & (x < 700.0)
    if hi.any():
        xh = x[hi]
        # Lentz for E1(x) = e^-x * CF,  CF = 1/(x+1- 1/(x+3- 4/(x+5- 9/(...))))
        f = np.full_like(xh, 1e-30)
        C = f.copy()
        D = np.zeros_like(xh)
        b = xh + 1.0
        a = np.ones_like(xh)
        for i in range(1, 60):
            D = b + a * D
            D[D == 0] = 1e-30
            C = b + a / C
            C[C == 0] = 1e-30
            D = 1.0 / D
            f = f * C * D
            a = -np.full_like(xh, float(i * i))
            b = xh + 2 * i + 1
        out[hi] = np.exp(-xh) * f
    return out


def L_heat(x: np.ndarray) -> np.ndarray:
    return 0.5 * exp_e1(np.asarray(x) ** 2)


# ============================================================ tower numerics
PATTERN = None          # set in main from the rebuilt sequence
LMAX_DIRECT = 9600      # covers exp(-v(l+a)^2) < 1e-18 down to v = 1e-6
_lgrid = None
_pgrid = None


def D_pattern_direct(v: np.ndarray) -> np.ndarray:
    """D_p(v) = sum_{l>=0} p_l exp(-v (l+a)^2), direct, valid for v >= 1e-6."""
    v = np.atleast_1d(np.asarray(v, dtype=float))
    out = np.empty_like(v)
    chunk = 64
    for i0 in range(0, len(v), chunk):
        vv = v[i0:i0 + chunk][:, None]
        out[i0:i0 + chunk] = np.sum(_pgrid[None, :] * np.exp(-vv * _msq[None, :]), axis=1)
    return out


def make_D_pattern(series_coeffs):
    A0, M1, M2 = series_coeffs

    def D(v: np.ndarray) -> np.ndarray:
        v = np.atleast_1d(np.asarray(v, dtype=float))
        out = np.empty_like(v)
        lo = v < 1e-6
        if lo.any():
            vv = v[lo]
            out[lo] = A0 - vv * M1 + 0.5 * vv * vv * M2
        if (~lo).any():
            out[~lo] = D_pattern_direct(v[~lo])
        return out
    return D


def half_k_direct(k: int, u: np.ndarray) -> np.ndarray:
    u = np.atleast_1d(np.asarray(u, dtype=float))
    w = np.exp(2j * math.pi * k * _lgrid / P)
    out = np.empty(len(u), dtype=complex)
    chunk = 64
    for i0 in range(0, len(u), chunk):
        uu = u[i0:i0 + chunk][:, None]
        out[i0:i0 + chunk] = np.sum(w[None, :] * np.exp(-uu * _msq[None, :]), axis=1)
    return out


def refl_k_direct(k: int, u: np.ndarray) -> np.ndarray:
    """sum_{l<0} omega^{kl} exp(-u(l+a)^2) = sum_{j>=1} omega^{-kj} exp(-u(j-a)^2)."""
    u = np.atleast_1d(np.asarray(u, dtype=float))
    j = np.arange(1, LMAX_DIRECT + 1, dtype=float)
    w = np.exp(-2j * math.pi * k * j / P)
    msq = (j - float(A_HALF)) ** 2
    out = np.empty(len(u), dtype=complex)
    chunk = 64
    for i0 in range(0, len(u), chunk):
        uu = u[i0:i0 + chunk][:, None]
        out[i0:i0 + chunk] = np.sum(w[None, :] * np.exp(-uu * msq[None, :]), axis=1)
    return out


def poisson_k(k: int, u: np.ndarray, mrange: int = 8) -> np.ndarray:
    """Poisson form of the full-line sum: sqrt(pi/u) sum_m e^{-2pi i(theta-m)a} e^{-pi^2(theta-m)^2/u}."""
    u = np.atleast_1d(np.asarray(u, dtype=float))
    th = k / P
    a = float(A_HALF)
    out = np.zeros(len(u), dtype=complex)
    for m in range(-mrange, mrange + 1):
        d = th - m
        with np.errstate(under="ignore"):
            out += cmath.exp(-2j * math.pi * d * a) * np.exp(-(math.pi ** 2) * d * d / u)
    return np.sqrt(math.pi / u) * out


# ============================================================ integration
def integrate_log(sgrid: np.ndarray, g: np.ndarray, s_lo: float) -> float:
    """int_{s_lo}^{s_end} g(s) ds on the uniform grid, Simpson on full nodes
    plus a trapezoid sliver from s_lo to the first node above it."""
    h = sgrid[1] - sgrid[0]
    i0 = int(np.searchsorted(sgrid, s_lo, side="left"))
    if i0 >= len(sgrid) - 2:
        return 0.0
    n = len(sgrid) - 1 - i0
    if n % 2 == 1:
        sliver2 = 0.5 * (g[i0] + g[i0 + 1]) * h
        i0 += 1
        n -= 1
    else:
        sliver2 = 0.0
    w = np.ones(n + 1)
    w[1:-1:2] = 4.0
    w[2:-1:2] = 2.0
    simpson = float(np.dot(w, g[i0:i0 + n + 1])) * h / 3.0
    # sliver from s_lo to node i0_orig (linear interp of g)
    i_orig = int(np.searchsorted(sgrid, s_lo, side="left"))
    if i_orig > 0 and sgrid[i_orig] > s_lo:
        gl = g[i_orig - 1] + (g[i_orig] - g[i_orig - 1]) * (s_lo - sgrid[i_orig - 1]) / h
        sliver1 = 0.5 * (gl + g[i_orig]) * (sgrid[i_orig] - s_lo)
    else:
        sliver1 = 0.0
    return simpson + sliver2 + sliver1


# ============================================================ profiles H(u)
def H_step(u):
    return (u >= 1.0).astype(float)


def H_step4(u):
    return (u >= 4.0).astype(float)


def H_pv(u):
    with np.errstate(under="ignore"):
        return -np.expm1(-u)


def H_dpv(u):
    with np.errstate(under="ignore"):
        return (-np.expm1(-u)) ** 2


def H_rat(u):
    return u * u / (1.0 + u * u)


def H_osc(u):
    with np.errstate(under="ignore"):
        base = -np.expm1(-u)
        mod = 1.0 + 0.35 * np.sin(2.0 * np.log(u)) * (u / (1.0 + u * u))
    return base * mod


def H_slow(u):
    """INADMISSIBLE control: 1 - H ~ 1/ln(u), divergent (du/u)-moment."""
    return (u / (1.0 + u)) * (1.0 - 1.0 / np.log(math.e + u))


def main() -> int:
    global JSON_MODE, PATTERN, _lgrid, _pgrid, _msq
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 650 -- the IR-controlled first-principles evaluation")
        print("=" * 78)

    consumed = (SCRIPT198, NOTE633, NOTE637, NOTE638, NOTE, SCRIPT)
    before = inventory(consumed)

    # ------------------------------------------------------------------ P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    note = flat(NOTE)
    check("P", "Gate 650 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note
          and "scripts/650_ir_holonomy_first_principles.py" in note)
    check("P", "the registration discloses the full hand scout including the expected exit",
          "disclosed in full in" in note and "expected exit" in note
          and "Registered blind" in note)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    check("P", "Gates 633/637/638 retain their exits",
          "EXIT A -- CLASSIFIED AS RUNNING" in flat(NOTE633)
          and "EXIT U -- LOG UNIVERSAL" in flat(NOTE637)
          and "EXIT S -- SPECTRAL ACTION MANDATES THE CUTOFF READING" in flat(NOTE638))
    check("P", "row 7's reinstatement condition is quoted in the registration",
          "Lambda`-independent matching correction" in note or
          "Lambda-independent matching correction" in note)

    # ================================================== O1 -- anchors
    c_ferm = [ferm_deviation(j) for j in range(P)]
    c_vec = [vec_deviation(j) for j in range(P)]
    check("X", "O1: first-appearance table reproduced (chi_0 at l=0; chi_1/chi_2 at l=4; chi_0 at l=6)",
          N_q(0, 0) == 1 and N_q(0, 1) == 0 and N_q(0, 2) == 0
          and N_q(4, 1) == 1 and N_q(6, 0) == 1 and N_q(2, 0) == 0)
    check("X", "O1: periodicity and zero period sum, both channels",
          sum(c_ferm) == 0 and sum(c_vec) == 0
          and all(ferm_deviation(j + P * m) == c_ferm[j] for j in range(P) for m in range(1, 4))
          and all(vec_deviation(j + P * m) == c_vec[j] for j in range(P) for m in range(1, 4)),
          f"c_ferm = {[str(v) for v in c_ferm]}")
    pattern_expect = [Fr(x) for x in (1, 0, 0, 0, -1, 0, 1, 0, 0, 0, -1, 0)]
    prop_ok = (c_ferm == [Fr(25, 9) * p for p in pattern_expect]
               and c_vec == [Fr(-55, 9) * p for p in pattern_expect])
    check("X", "O1: exact proportionality c_ferm = (25/9) p, c_vec = -(55/9) p = -(11/5) c_ferm",
          prop_ok, "shared pattern p = (1,0,0,0,-1,0,1,0,0,0,-1,0)")
    A633_ferm = sum(c_ferm[j] * (Fr(j) + A_HALF) for j in range(P)) / P
    A633_vec = sum(c_vec[j] * (Fr(j) + A_HALF) for j in range(P)) / P
    Astar_ferm = -sum(Fr(j) * c_ferm[j] for j in range(P)) / P
    Astar_vec = -sum(Fr(j) * c_vec[j] for j in range(P)) / P
    Astar_pat = -sum(Fr(j) * pattern_expect[j] for j in range(P)) / P
    check("X", "O1: Gate 633's coefficients reproduced (A_ferm = -50/27, A_vec = +110/27), and A* = -A",
          A633_ferm == Fr(-50, 27) and A633_vec == Fr(110, 27)
          and Astar_ferm == Fr(50, 27) and Astar_vec == Fr(-110, 27) and Astar_pat == Fr(2, 3),
          f"A*_ferm = {Astar_ferm}, A*_vec = {Astar_vec}, A*_total = {Astar_ferm + Astar_vec}")

    # Script 198's own zeta route, replicated
    Lp0 = 0.0
    for j in range(P):
        aj = (j + 1.5) / 12.0
        Lp0 += float(c_ferm[j]) * (-math.log(12.0) * (0.5 - aj)
                                   + math.lgamma(aj) - 0.5 * math.log(TWO_PI))
    delta_zeta = Lp0 / TWO_PI
    check("X", "O1: Script 198's published delta_zeta reproduced by its own Hurwitz route",
          abs(delta_zeta - 0.017444) < 1e-4, f"delta_zeta = {delta_zeta:+.6f}")

    # sharp period-aligned anchor at N = 132708 (Gate 633)
    Nal = 132708
    larr = np.arange(Nal, dtype=float)
    pat_f = np.array([float(p) for p in pattern_expect])
    sharp_sum = float(np.dot(pat_f[np.arange(Nal) % P], np.log(larr + 1.5)))
    delta_sharp_aligned = float(Fr(25, 9)) * (-sharp_sum) / TWO_PI
    check("X", "O1: Gate 633's period-aligned sharp value at N = 132708 reproduced",
          abs(delta_sharp_aligned - 3.4941) < 1.5e-3,
          f"delta_sharp = {delta_sharp_aligned:+.4f}")

    # tower arrays for the pattern
    _lgrid = np.arange(LMAX_DIRECT, dtype=float)
    _pgrid = pat_f[np.arange(LMAX_DIRECT) % P]
    _msq = (_lgrid + float(A_HALF)) ** 2

    # per-state heat-kernel ladder (fermion normalization = (25/9) * pattern)
    ladder = [1000, 3162, 10000, 31623, 100000]
    scale_f = float(Fr(25, 9))

    def S_heat_perstate_pattern(N: int) -> float:
        lmax = int(6.5 * N) + P
        ll = np.arange(lmax, dtype=float)
        pp = pat_f[np.arange(lmax) % P]
        return float(np.dot(pp, L_heat((ll + 1.5) / N))) / TWO_PI

    S_heat_pat = {N: S_heat_perstate_pattern(N) for N in ladder}
    lnN = np.array([math.log(N) for N in ladder])
    Svals = np.array([S_heat_pat[N] * scale_f for N in ladder])
    slope_fit = float(np.polyfit(lnN, Svals, 1)[0])
    slope_exact_f = float(Astar_ferm) / TWO_PI
    const_heat = float(np.mean(Svals - slope_exact_f * lnN))
    check("X", "O1: Gate 637's proper-time slope +0.294731 reproduced per-state",
          abs(slope_fit - 0.294731) < 5e-4, f"slope = {slope_fit:+.6f}")
    check("X", "O1: Gate 637's proper-time constant -0.0676 reproduced per-state",
          abs(const_heat - (-0.0676)) < 5e-3, f"constant = {const_heat:+.4f}")

    # ================================================== O4 -- exact edge values
    # (computed before O2/O3 because the series coefficients feed D(v))
    chat_pat = [Z_ZERO] * P
    for k in range(P):
        acc = Z_ZERO
        for j in range(P):
            if pattern_expect[j] != 0:
                acc = z_add(acc, z_scale(z_pow(OMEGA, (-k * j) % P), pattern_expect[j]))
        chat_pat[k] = z_scale(acc, Fr(1, P))
    support = [k for k in range(P) if chat_pat[k] != Z_ZERO]
    check("D", "O4: exact holonomy support = {2,4,8,10}, neutral amplitude exactly zero (field arithmetic)",
          support == [2, 4, 8, 10] and chat_pat[0] == Z_ZERO,
          f"support = {support}")

    # edge value: sum_k chat_k * Phi(omega^k, 0, a) must equal A*_pattern EXACTLY
    edge_exact = Z_ZERO
    M1_exact = Z_ZERO
    M2_exact = Z_ZERO
    for k in support:
        zk = z_pow(OMEGA, k)
        edge_exact = z_add(edge_exact, z_mul(chat_pat[k], lerch_neg(zk, 0, A_HALF)))
        M1_exact = z_add(M1_exact, z_mul(chat_pat[k], lerch_neg(zk, 2, A_HALF)))
        M2_exact = z_add(M2_exact, z_mul(chat_pat[k], lerch_neg(zk, 4, A_HALF)))
    check("O", "O4 DECISIVE (exact): the spectral-edge value equals A* = 2/3 as a FIELD IDENTITY -- "
               "D(0+) = sum_k chat_k Phi(omega^k,0,3/2) = -(sum_j j p_j)/12, two routes, exact rationals",
          edge_exact == (Fr(2, 3), Fr(0), Fr(0), Fr(0)) and Astar_pat == Fr(2, 3),
          f"edge = {tuple(str(x) for x in edge_exact)}")
    check("D", "O4: the small-v moments are rational (imaginary parts cancel exactly)",
          M1_exact[1] == 0 and M1_exact[2] == 0 and M1_exact[3] == 0
          and M2_exact[1] == 0 and M2_exact[2] == 0 and M2_exact[3] == 0,
          f"M1 = {M1_exact[0]}, M2 = {M2_exact[0]}")

    # mpmath cross-check of the exact Lerch values
    try:
        import mpmath as mp
        mp.mp.dps = 30
        w_mp = mp.e ** (1j * mp.pi / 6)

        def z_embed_mp(a):
            return sum((mp.mpf(a[i].numerator) / mp.mpf(a[i].denominator)) * w_mp ** i
                       for i in range(4))

        mp_err = mp.mpf(0)
        for k in support:
            zc = mp.e ** (1j * mp.pi * k / 6)
            for m in (0, 2, 4):
                exact = lerch_neg(z_pow(OMEGA, k), m, A_HALF)
                mpv = mp.lerchphi(zc, -m, mp.mpf(3) / 2)
                mp_err = max(mp_err, abs(mpv - z_embed_mp(exact)))
        check("D", "O4: mpmath.lerchphi confirms every exact Apostol--Bernoulli value",
              mp_err < 1e-18, f"max |mpmath - exact| = {mp.nstr(mp_err, 3)}")
    except ImportError:
        check("D", "O4: mpmath.lerchphi confirms every exact Apostol--Bernoulli value",
              False, "mpmath unavailable")

    A0f, M1f, M2f = float(Fr(2, 3)), float(M1_exact[0]), float(M2_exact[0])
    D_p = make_D_pattern((A0f, M1f, M2f))

    # small-v expansion: residual must scale like v^3
    r1 = float(D_pattern_direct(np.array([1e-3]))[0] - (A0f - 1e-3 * M1f + 0.5e-6 * M2f))
    r2 = float(D_pattern_direct(np.array([2e-3]))[0] - (A0f - 2e-3 * M1f + 2e-6 * M2f))
    r_small = float(D_pattern_direct(np.array([1e-4]))[0] - (A0f - 1e-4 * M1f + 0.5e-8 * M2f))
    check("D", "O4: D(v) small-v expansion verified with v^3 residual scaling",
          abs(r2 / r1 - 8.0) < 1.6 and abs(r_small) < 1e-10,
          f"r(2e-3)/r(1e-3) = {r2/r1:.3f} (expect ~8), |r(1e-4)| = {abs(r_small):.2e}")
    check("D", "O4: series/direct crossover continuity at v = 1e-6",
          abs(float(D_pattern_direct(np.array([1e-6]))[0])
              - (A0f - 1e-6 * M1f + 0.5e-12 * M2f)) < 1e-12)

    # ================================================== O2 -- the exact identity
    SGRID = np.linspace(math.log(1e-16), math.log(60.0), 24577)
    VGRID = np.exp(SGRID)
    D_master = D_p(VGRID)

    def S_step_integral(N: int, ustar: float = 1.0) -> float:
        return integrate_log(SGRID, D_master, math.log(ustar / N ** 2)) / (4 * math.pi)

    id_err = max(abs(S_step_integral(N) - S_heat_pat[N]) for N in (1000, 10000, 100000))
    check("D", "O2: per-state sum EQUALS the proper-time integral (1/4pi) int (dv/v) D(v) -- "
               "the identity is exact and verified, no asymptotic step",
          id_err < 1e-6, f"max |per-state - integral| = {id_err:.2e}")

    # ================================================== O3 -- the Poisson layer
    ugrid_chk = np.exp(np.linspace(math.log(0.05), math.log(5.0), 60))
    poisson_err = 0.0
    conj_err = 0.0
    for k in (2, 4):
        full_direct = half_k_direct(k, ugrid_chk) + refl_k_direct(k, ugrid_chk)
        full_poisson = poisson_k(k, ugrid_chk)
        poisson_err = max(poisson_err, float(np.max(np.abs(full_direct - full_poisson))))
        full_conj = half_k_direct(P - k, ugrid_chk) + refl_k_direct(P - k, ugrid_chk)
        conj_err = max(conj_err, float(np.max(np.abs(full_conj - np.conj(full_direct)))))
    check("D", "O3: Poisson resummation identity FULL_k = POISSON_k verified on a u-grid",
          poisson_err < 1e-10, f"max |direct - Poisson| = {poisson_err:.2e}")
    check("D", "O3: conjugation pairing FULL_{12-k} = conj(FULL_k)",
          conj_err < 1e-10, f"max err = {conj_err:.2e}")

    # suppression exponents: ln|FULL_k sqrt(u/pi)| ~ -pi^2 theta_k^2 / u
    fit_ok = True
    fit_detail = []
    for k in (2, 4):
        ufit = np.exp(np.linspace(math.log(0.05), math.log(0.12), 12))
        fv = half_k_direct(k, ufit) + refl_k_direct(k, ufit)
        y = np.log(np.abs(fv) * np.sqrt(ufit / math.pi))
        sl = float(np.polyfit(1.0 / ufit, y, 1)[0])
        target = -(math.pi ** 2) * (k / P) ** 2
        fit_ok &= abs(sl / target - 1.0) < 0.02
        fit_detail.append(f"k={k}: {sl:.4f} vs {target:.4f}")
    check("D", "O3: small-u suppression exponents match pi^2 (k/12)^2 to 2% -- the literature's "
               "exponential suppression of charged sectors CONFIRMED, exactly and per sector",
          fit_ok, "; ".join(fit_detail))

    # the full-line (Z-tower) deviation trace and its Lambda-(in)dependence
    full_master = np.zeros(len(VGRID), dtype=complex)
    lo_u = VGRID < 1e-3          # Poisson form underflows to exactly 0 there
    for k in support:
        fk = np.zeros(len(VGRID), dtype=complex)
        if (~lo_u).any():
            fk[~lo_u] = half_k_direct(k, VGRID[~lo_u]) + refl_k_direct(k, VGRID[~lo_u])
        full_master += z_embed(chat_pat[k]) * fk
    check("D", "O3: the full-line deviation trace is real (conjugate sectors pair)",
          float(np.max(np.abs(full_master.imag))) < 1e-10)
    D_full_master = full_master.real

    def S_Z(N: int) -> float:
        return integrate_log(SGRID, D_full_master, math.log(1.0 / N ** 2)) / (4 * math.pi)

    z_ladder = [1000, 10000, 100000, 1000000, 10000000]
    z_vals = np.array([S_Z(N) * scale_f for N in z_ladder])
    z_slope = float(np.polyfit(np.log(z_ladder), z_vals, 1)[0])
    check("O", "O3/O5 DECISIVE: the Z-TOWER CONTROL (same charges, full-line spectrum) has slope 0 -- "
               "its Wilson-line piece is Lambda-INDEPENDENT, the circle-compactification result",
          abs(z_slope) < 1e-6,
          f"slope = {z_slope:+.2e}; threshold value = {z_vals[-1]:+.6f}")

    # bulk piece of the committed HALF-line tower: N-flat with an analytic bound
    bulk_val = {N: integrate_log(SGRID, D_full_master * 0.5, math.log(1.0 / N ** 2)) / (4 * math.pi)
                for N in sorted(set(ladder) | set(z_ladder))}
    bulk_flat = max(abs(bulk_val[N] - bulk_val[z_ladder[0]]) for N in z_ladder)
    # analytic sliver bound below u = 1e-3: |FULL_k| <= sqrt(pi/u) exp(-pi^2 theta_min^2/u)
    th_min = 2.0 / P
    ubd = 1e-3
    sliver_bound = math.sqrt(math.pi / ubd) * math.exp(-(math.pi ** 2) * th_min ** 2 / ubd) \
        * math.log(1e14) / (4 * math.pi)
    check("D", "O3: the bulk (full-line) integral is N-FLAT, with an analytic sliver bound",
          bulk_flat < 1e-10 and sliver_bound < 1e-100,
          f"spread = {bulk_flat:.2e}; sliver bound = {sliver_bound:.2e}")

    # ================================================== O5 -- the decisive split
    S_edge = {N: S_heat_pat[N] - bulk_val[N] for N in ladder}
    edge_slope = float(np.polyfit(lnN, np.array([S_edge[N] for N in ladder]) * scale_f, 1)[0])
    slope_target = float(Astar_ferm) / TWO_PI
    check("O", "O5 DECISIVE: the SPECTRAL-EDGE part carries the ENTIRE logarithm -- edge slope "
               "= A*/2pi while the bulk is flat: the log is a boundary-of-spectrum effect, not a "
               "bulk-tower or massless-point effect",
          abs(edge_slope - slope_target) < 1e-4 and bulk_flat < 1e-10,
          f"edge slope = {edge_slope:+.6f} vs A*/2pi = {slope_target:+.6f}")
    check("D", "O5: per-state = edge + bulk decomposition is consistent",
          max(abs(S_edge[N] + bulk_val[N] - S_heat_pat[N]) for N in ladder) < 1e-14)

    # ================================================== O6 -- the regulator battery
    battery: dict[str, Callable] = {
        "step(heat)": None, "step@4": None,
        "PV": H_pv, "dPV": H_dpv, "rational": H_rat, "oscillating": H_osc,
    }
    big_ladder = [1000, 10000, 100000, 1000000, 10000000]
    lnNb = np.log(big_ladder)
    slopes = {}
    consts = {}
    for name in battery:
        vals = []
        for N in big_ladder:
            if name == "step(heat)":
                vals.append(S_step_integral(N, 1.0))
            elif name == "step@4":
                vals.append(S_step_integral(N, 4.0))
            else:
                Hf = battery[name]
                with np.errstate(over="ignore", invalid="ignore", under="ignore"):
                    hv = Hf(VGRID * N ** 2)
                hv = np.nan_to_num(hv, nan=1.0, posinf=1.0)
                vals.append(integrate_log(SGRID, hv * D_master, SGRID[0]) / (4 * math.pi))
        vals = np.array(vals) * scale_f
        slopes[name] = float(np.polyfit(lnNb, vals, 1)[0])
        consts[name] = float(np.mean(vals - slope_target * lnNb))
    slope_spread = max(slopes.values()) - min(slopes.values())
    const_spread = max(consts.values()) - min(consts.values())
    check("O", "O6 DECISIVE: SIX admissible profiles -- including an oscillating non-monotone one -- "
               "agree on the slope A*/2pi; the profile shape moves ONLY the constant",
          all(abs(s - slope_target) < 2e-4 for s in slopes.values()) and const_spread > 0.01,
          f"slopes in [{min(slopes.values()):+.6f}, {max(slopes.values()):+.6f}] "
          f"(spread {slope_spread:.2e}); constants spread {const_spread:.4f}")
    check("X", "O6: Gate 637's PV and double-PV constants reproduced by the integral route",
          abs(consts["PV"] - 0.0175) < 5e-3 and abs(consts["dPV"] - (-0.0847)) < 5e-3,
          f"PV const = {consts['PV']:+.4f}, dPV const = {consts['dPV']:+.4f}")

    # the inadmissible slow-approach control must DRIFT
    drift_vals = []
    for N in big_ladder:
        with np.errstate(over="ignore", under="ignore"):
            hv = H_slow(VGRID * N ** 2)
        drift_vals.append(integrate_log(SGRID, hv * D_master, SGRID[0]) / (4 * math.pi))
    drift_vals = np.array(drift_vals) * scale_f
    sl_lo = (drift_vals[2] - drift_vals[0]) / (lnNb[2] - lnNb[0])
    sl_hi = (drift_vals[4] - drift_vals[2]) / (lnNb[4] - lnNb[2])
    check("O", "O6: the INADMISSIBLE control (1-H ~ 1/ln u, divergent moment) shows slope drift -- "
               "the admissibility condition is load-bearing, not decorative",
          abs(sl_hi - sl_lo) > 1e-3,
          f"local slopes {sl_lo:+.6f} -> {sl_hi:+.6f} (drift {abs(sl_hi-sl_lo):.2e})")

    # ================================================== O7 -- mass gap
    total_mults = [sum(N_q(l, q) for q in range(3)) for l in range(24)]
    check("O", "O7: masses are deck-charge-INDEPENDENT by construction (one l-grid, all sectors); "
               "the deviation support begins at l = 0, minimum mass (3/2) M_3 > 0: NO massless "
               "KK state exists at the committed Wilson-line point -- the Ghilencea scenario "
               "(a continuous modulus sliding a mass through zero) is structurally absent, "
               "because the Z_3 holonomy is DISCRETE and redistributes multiplicities only",
          pattern_expect[0] != 0 and float(A_HALF) > 0 and all(m >= 0 for m in total_mults),
          f"min mass = 1.5 M_3; support starts at l=0 (c_0 = 25/9)")

    # ================================================== O8 -- endpoint + verdict
    lmaxE = int(6.5 * NSTAR) + P
    llE = np.arange(lmaxE, dtype=float)
    ppE = pat_f[np.arange(lmaxE) % P]
    S_star_pat = float(np.dot(ppE, L_heat((llE + 1.5) / NSTAR))) / TWO_PI
    S_star_ferm = S_star_pat * scale_f
    mandated = 0.0173 + slope_target * math.log(NSTAR)
    check("X", "O8: the mandated fermion-channel value +3.494 reproduced "
               "(sharp-scheme constant + the certified slope)",
          abs(mandated - 3.494) < 2e-3, f"0.0173 + (A*/2pi) ln(132709) = {mandated:+.4f}")

    astars = {"fermion": Astar_ferm, "vector": Astar_vec, "total": Astar_ferm + Astar_vec}
    all_nonzero = all(v != 0 for v in astars.values())
    check("O", "O8 THE COLLAPSE: Lambda-independence of the matching correction is EQUIVALENT to "
               "A* = 0 (an exact rational with NO regulator or IR freedom in it) -- and A* is "
               "NONZERO in every committed channel bookkeeping",
          all_nonzero,
          "A* = " + ", ".join(f"{k}: {v}" for k, v in astars.items()))
    check("S", "O8 VERDICT: the first-principles evaluation returns the Lambda-CARRYING reading; "
               "the logarithm's coefficient is the exact spectral-edge value times the IR "
               "normalization H(inf)-H(0)=1, its corrections are power-suppressed, and no "
               "admissible IR treatment can remove it -- Gate 638's soft spot is CLOSED in the "
               "direction of the discharge",
          all_nonzero and abs(edge_slope - slope_target) < 1e-4)
    check("S", "O8 LIMITS: this gate evaluates the COMMITTED tower (Script 198's spectrum, "
               "charges, weights -- the object row 7 consumes); it does NOT adjudicate the "
               "fermion-only vs fermion+vector bookkeeping fork (Gate 633 s10.6); it does not "
               "touch the V_CW model-conditionality; it edits no ledger row and no monolith text",
          "does not adjudicate the fermion-only versus fermion+vector" in note
          or "fermion-only versus fermion+vector" in note)
    check("S", "O8: acting on this verdict is an author decision",
          "author decision" in note)

    after = inventory(consumed)
    check("P", "no consumed input was modified by this evaluator", before == after)

    # ------------------------------------------------------------------ exits
    failures = [ch for ch in CHECKS if not ch[2]]
    pfail = any(t == "P" and not ok for t, _, ok, _ in CHECKS)
    xfail = any(t == "X" and not ok for t, _, ok, _ in CHECKS)
    dfail = any(t == "D" and not ok for t, _, ok, _ in CHECKS)

    lam_independent = (not all_nonzero) or abs(edge_slope) < 0.1 * abs(slope_target)
    slope_moved = (abs(edge_slope - slope_target) > 1e-3 * abs(slope_target)
                   or any(abs(s - slope_target) > 1e-3 * abs(slope_target) for s in slopes.values()))

    if pfail:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif xfail:
        exit_name, code = "EXIT C -- ANCHOR FAILURE", 3
    elif dfail:
        exit_name, code = "EXIT H -- NOT ESTABLISHED (identity/convergence failure)", 4
    elif lam_independent:
        exit_name, code = "EXIT R -- REINSTATED (Lambda-independent)", 1
    elif slope_moved:
        exit_name, code = "EXIT M -- COEFFICIENT MOVED", 1
    else:
        exit_name, code = ("EXIT E -- EDGE-CARRIED; THE REINSTATEMENT CONDITION "
                           "CANNOT BE MET WITHIN COMMITTED CONTENT", 0)

    payload = {
        "gate": 650,
        "pattern": [str(v) for v in pattern_expect],
        "c_ferm": [str(v) for v in c_ferm],
        "c_vec": [str(v) for v in c_vec],
        "Astar": {k: str(v) for k, v in astars.items()},
        "edge_value_exact": [str(x) for x in edge_exact],
        "moments_exact": {"M1": str(M1_exact[0]), "M2": str(M2_exact[0])},
        "slopes": {k: v for k, v in slopes.items()},
        "constants": {k: v for k, v in consts.items()},
        "const_spread": const_spread,
        "edge_slope": edge_slope,
        "bulk_flatness": bulk_flat,
        "z_tower_slope": z_slope,
        "z_tower_threshold": float(z_vals[-1]),
        "poisson_identity_err": poisson_err,
        "S_star_ferm_heat": S_star_ferm,
        "mandated_cross_check": mandated,
        "delta_zeta_replicated": delta_zeta,
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    enc = canonical_bytes(payload)
    ph = hashlib.sha256(enc).hexdigest()
    cid = f"sc650-{ph[:20]}"
    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": cid, "payload_sha256": ph}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d}
                                     for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print("    THE FIRST-PRINCIPLES DECOMPOSITION (fermion channel, proper time):")
        print(f"      edge slope      {edge_slope:+.6f}   = A*/2pi = {slope_target:+.6f}")
        print(f"      bulk flatness   {bulk_flat:.2e}   (Poisson-suppressed, analytic bound)")
        print(f"      Z-tower control {z_slope:+.2e}   slope (Lambda-independent threshold "
              f"{float(z_vals[-1]):+.6f})")
        print(f"      profile battery slopes spread {slope_spread:.2e}; "
              f"constants spread {const_spread:.4f}")
        print(f"      A* exact: ferm {astars['fermion']}, vec {astars['vector']}, "
              f"total {astars['total']}")
        print(f"      S_heat(N*) = {S_star_ferm:+.4f}; mandated cross-check {mandated:+.4f}")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={cid}")
        print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
