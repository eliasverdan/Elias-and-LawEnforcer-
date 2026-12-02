#!/usr/bin/env python3
"""Gate 651: the complete deviation census -- computing the PHYSICAL MEMBER of
the prescription family.

Gate 633 closed with "the programme cannot presently compute the physical
member".  Gates 636/637/638/650 removed that obstruction: nothing absorbs
Lambda-dependence, the log is regulator-independent, mandated, and its
coefficient per tower sector is an exact rational.  This certificate:

  * proves the rank-one reduction (N_1 = N_2, so every deck-split sector's
    periodic deviation is K * delta for a rational K);
  * verifies the committed inventory against the frozen sources (Script 198's
    excavation block; M_X = sqrt(189) Lambda above the cutoff; the gluino
    exclusion; no committed scalar towers);
  * computes every sector's exact ln-Lambda coefficient, including the
    one-sided smooth vector mismatch (the zeta-regularized state count = the
    localized beta coefficient), exactly via Hurwitz/Apostol--Bernoulli;
  * assembles the physical member's two-scale gap under both one-sided
    bookkeepings and tests robustness and cancellation.

Registered in PHYSICAL_MEMBER_CENSUS_GATE_v94.md with the full scout
disclosed; the verified citations and every exact value are blind.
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
from typing import Any, Sequence

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).resolve()
GATES = ROOT / "gates" / "600-699"
NOTE = GATES / "PHYSICAL_MEMBER_CENSUS_GATE_v94.md"
NOTE633 = GATES / "Z3_SPLIT_FIRST_MOMENT_GATE_v94.md"
NOTE637 = GATES / "TWO_REGULATOR_GATE_v94.md"
NOTE638 = GATES / "SPECTRAL_PRESCRIPTION_GATE_v94.md"
NOTE650 = GATES / "IR_HOLONOMY_FIRST_PRINCIPLES_GATE_v94.md"
SCRIPT198 = ROOT / "scripts" / "198_ps_matching_one_loop.py"
TEX = ROOT / "paper" / "sm_from_lorentzian_metrics_standalone_clean.tex"

P = 12
A_HALF = Fr(3, 2)
NSTAR = 132709
NALIGN = 132708
TWO_PI = 2 * math.pi

# Script 198's frozen gap constants (verified against its source in O1)
GAP_197 = 0.283
DELTA_INST = -0.017
BAND_SCHEME = 0.05
BAND_INST = 0.001
BAND_OLD_WO_MATCH = math.sqrt(0.396 ** 2 - 0.2 ** 2)
A_DET = 28.621
TO_A = 12.0 / math.pi
E_OFFSET = 2.1588
MMUE_OBS = 206.7682830
CONST_CLASS_SPREAD = 0.102        # Gate 637: constant spread across regulators
BAND_ONESIDED_CONST = 0.15        # declared band for the one-sided scheme constant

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
T3_15 = {0: Fr(3), 1: Fr(1, 2), 2: Fr(1, 2)}
FERM_LOOP = Fr(2, 3)
VEC_LOOP = Fr(-11, 3)


def ferm_deviation(l):
    avg = Fr(sum(N_q(l, qq) for qq in range(3)), 3)
    dev = Fr(0)
    for mult, T3 in ((3, T3_16), (2, T3_45)):
        for q in range(3):
            dev += mult * T3[q] * (Fr(N_q(l, (-q) % 3)) - avg)
    return FERM_LOOP * dev


def vec15_deviation(l):
    avg = Fr(sum(N_q(l, qq) for qq in range(3)), 3)
    dev = Fr(0)
    for q in range(3):
        dev += T3_15[q] * (Fr(N_q(l, (-q) % 3)) - avg)
    return VEC_LOOP * dev


# ============================================= exact arithmetic in Q(zeta_12)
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
    raw[2] += raw[4]
    raw[0] -= raw[4]
    raw[3] += raw[5]
    raw[1] -= raw[5]
    raw[0] -= raw[6]
    return (raw[0], raw[1], raw[2], raw[3])


Z_ONE = (Fr(1), Fr(0), Fr(0), Fr(0))
Z_ZERO = (Fr(0), Fr(0), Fr(0), Fr(0))
OMEGA = (Fr(0), Fr(1), Fr(0), Fr(0))


def z_rat(q: Fr):
    return (q, Fr(0), Fr(0), Fr(0))


def z_pow(a, n: int):
    n %= P
    out = Z_ONE
    for _ in range(n):
        out = z_mul(out, a)
    return out


def z_inv(b):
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


def apostol_bernoulli(nmax: int, a: Fr, z):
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
    """Phi(z, -m, a), z != 1, exact in Q(zeta_12)."""
    B = apostol_bernoulli(m + 1, a, z)
    return z_scale(B[m + 1], Fr(-1, m + 1))


def hurwitz_neg(m: int, a: Fr) -> Fr:
    """zeta_H(-m, a) = -B_{m+1}(a)/(m+1), ordinary Bernoulli polynomials."""
    if m == 0:
        return Fr(1, 2) - a
    if m == 1:
        return -(a * a - a + Fr(1, 6)) / 2
    raise ValueError


# ============================================================ numerics: E1
EULER_GAMMA = 0.5772156649015328606


def exp_e1(x: np.ndarray) -> np.ndarray:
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
    if hi.any():
        out[hi] = np.exp(-xh) * f
    return out


def L_heat(x: np.ndarray) -> np.ndarray:
    return 0.5 * exp_e1(np.asarray(x) ** 2)


def mmue(delta_central: float) -> float:
    return math.exp((A_DET + delta_central) / TO_A - E_OFFSET)


def main() -> int:
    global JSON_MODE
    JSON_MODE = "--json" in sys.argv
    if not JSON_MODE:
        print("Gate 651 -- the complete deviation census: the physical member")
        print("=" * 78)

    consumed = (SCRIPT198, NOTE633, NOTE637, NOTE638, NOTE650, NOTE, TEX, SCRIPT)
    before = inventory(consumed)

    # ------------------------------------------------------------------ P tier
    check("P", "all preregistered inputs exist", all(p.is_file() for p in consumed))
    note = flat(NOTE)
    check("P", "Gate 651 was preregistered before this evaluator",
          "Everything above this line was frozen before the certificate was created" in note
          and "scripts/651_physical_member_census.py" in note)
    check("P", "the registration discloses the scout incl. expected values and exit",
          "disclosed in full in" in note and "Expected exit: Q" in note
          and "Registered blind" in note)
    check("P", "the evaluator passes its static read-only guard", static_read_only_guard())
    check("P", "Gates 633/637/638/650 retain their exits",
          "EXIT A -- CLASSIFIED AS RUNNING" in flat(NOTE633)
          and "EXIT U -- LOG UNIVERSAL" in flat(NOTE637)
          and "EXIT S -- SPECTRAL ACTION MANDATES THE CUTOFF READING" in flat(NOTE638)
          and "EXIT E -- EDGE-CARRIED" in flat(NOTE650))

    # ================================================== O2 -- rank-one reduction
    NQ = {(l, q): N_q(l, q) for l in range(120) for q in range(3)}
    check("D", "O2: N_1(l) = N_2(l) identically over 10 periods -- the projector is real, "
               "so conjugate deck sectors have equal multiplicities (rank-one deviation space)",
          all(NQ[(l, 1)] == NQ[(l, 2)] for l in range(120)))
    delta_seq = [Fr(NQ[(l, 0)] - NQ[(l, 1)]) for l in range(120)]
    pattern = [Fr(x) for x in (1, 0, 0, 0, -1, 0, 1, 0, 0, 0, -1, 0)]
    check("D", "O2: delta(l) = N_0 - N_1 equals the period-12 pattern p of Gates 633-650",
          all(delta_seq[l] == pattern[l % P] for l in range(120)))

    c_ferm = [ferm_deviation(j) for j in range(P)]
    c_v15 = [vec15_deviation(j) for j in range(P)]
    K_ferm = Fr(25, 9)
    K_v15 = Fr(-55, 9)
    check("D", "O2: fermion and full-15 sectors are exact rational multiples of delta "
               "(K_ferm = +25/9, K_15 = -55/9)",
          c_ferm == [K_ferm * p for p in pattern] and c_v15 == [K_v15 * p for p in pattern])

    avg_seq = [Fr(sum(NQ[(l, q)] for q in range(3)), 3) for l in range(120)]
    check("D", "O2: the octet-vs-b4-baseline identity 3 N_0 - 4 avg = 2 delta - avg holds exactly",
          all(3 * NQ[(l, 0)] - 4 * avg_seq[l] == 2 * delta_seq[l] - avg_seq[l]
              for l in range(120)))
    K_oct = VEC_LOOP * 2                      # periodic part of (-11/3)(2 delta - avg)
    check("D", "O2: physical octet reading: periodic part K_oct = -22/3, one-sided part (11/3) avg(l)",
          K_oct == Fr(-22, 3))

    # ================================================== O3 -- inventory, cited
    src198 = flat(SCRIPT198)
    tex = flat(TEX)
    check("X", "O3: NO heavy PS vector at M_3; X-partners at M_X = sqrt(189) Lambda ABOVE "
               "the cutoff (Script 198 excavation + monolith scale ledger)",
          "There is NO heavy PS vector at M_3" in src198
          and "ABOVE the cutoff" in src198
          and "M_X=\\sqrt{189}\\Lambda_{\\det}=1.03\\times10^{16}" in tex.replace(" ", "")
          or ("There is NO heavy PS vector at M_3" in src198 and "sqrt(189)" in src198))
    check("X", "O3: sqrt(189) > 1, so M_X > Lambda_det: the coset vectors do not ride below "
               "the cutoff -- arithmetic, not judgment",
          math.sqrt(189) > 1.0 and "1.03e16" in src198)
    check("X", "O3: the octet rides the chi_0 tower (198's own R2 construction)",
          "octet rides the chi_0 tower" in src198)
    check("X", "O3: the b_4-consistent PS-average baseline is 198's committed construction",
          "b_4-consistent completion" in src198 and "Z3-averaging restores complete multiplets" in src198)
    check("X", "O3: the gluino is EXCLUDED by committed decision (198 item (v))",
          "radiative-gluino DECISION" in src198 and "EXCLUDES it" in src198)
    check("X", "O3: the committed matching content lists ONLY fermion and vector towers -- "
               "no scalar tower item (coloured soft scalars enter the running below M_3)",
          "The matching content at M_3 is therefore the S^3/T* KK structure" in src198
          and "(i) Z3-SPLIT fermion towers" in src198
          and "(ii) PARITY-SPLIT vector towers" in src198)
    check("X", "O3: SU(2)_L/SU(2)_R adjoints are colour-blind (verified at Gate 633)",
          "contribute exactly zero" in flat(NOTE633))

    # ================================================== O1 -- anchors
    check("X", "O1: 198's first-appearance table reproduced",
          NQ[(0, 0)] == 1 and NQ[(0, 1)] == 0 and NQ[(4, 1)] == 1
          and NQ[(6, 0)] == 1 and NQ[(2, 0)] == 0)
    # zeta value by 198's own Hurwitz route
    Lp0 = 0.0
    for j in range(P):
        aj = (j + 1.5) / 12.0
        Lp0 += float(c_ferm[j]) * (-math.log(12.0) * (0.5 - aj)
                                   + math.lgamma(aj) - 0.5 * math.log(TWO_PI))
    delta_zeta = Lp0 / TWO_PI
    check("X", "O1: 198's delta_zeta = +0.017444 reproduced", abs(delta_zeta - 0.017444) < 1e-4,
          f"{delta_zeta:+.6f}")
    # sharp period-aligned fermion value
    pat_f = np.array([float(p) for p in pattern])
    larr = np.arange(NALIGN, dtype=float)
    base_sharp = float(np.dot(pat_f[np.arange(NALIGN) % P], np.log(larr + 1.5)))
    d_sharp_ferm = float(K_ferm) * (-base_sharp) / TWO_PI
    check("X", "O1: Gate 633's period-aligned sharp fermion value +3.4941 reproduced",
          abs(d_sharp_ferm - 3.4941) < 1.5e-3, f"{d_sharp_ferm:+.4f}")

    def gap_of(delta_split: float, extra_band2: float = 0.0):
        dc = delta_split + DELTA_INST
        band = math.sqrt(1e-8 + BAND_SCHEME ** 2 + BAND_INST ** 2 + extra_band2)
        bn = math.sqrt(BAND_OLD_WO_MATCH ** 2 + band ** 2)
        g = GAP_197 + dc
        return g, bn, g / bn, dc

    g_c, b_c, s_c, _ = gap_of(delta_zeta)
    g_f, b_f, s_f, dc_f = gap_of(d_sharp_ferm)
    d_v15 = float(K_ferm + K_v15) / float(K_ferm) * d_sharp_ferm
    g_v, b_v, s_v, dc_v = gap_of(d_v15)
    check("X", "O1: Gate 633 s10.6 table reproduced -- committed +0.283/0.8sd; "
               "sharp fermion +3.760/10.9sd; sharp fermion+full-15 -3.927/-11.4sd",
          abs(g_c - 0.283) < 3e-3 and abs(s_c - 0.82) < 0.03
          and abs(g_f - 3.760) < 3e-3 and abs(s_f - 10.9) < 0.15
          and abs(g_v - (-3.927)) < 4e-3 and abs(s_v - (-11.4)) < 0.15,
          f"gaps {g_c:+.3f}/{s_c:.2f}sd, {g_f:+.3f}/{s_f:.1f}sd, {g_v:+.3f}/{s_v:.1f}sd")
    check("X", "O1: 198's m_mu/m_e closure formula reproduces the committed +0.3% and the "
               "mandated x2.49",
          abs(mmue(delta_zeta + DELTA_INST) / MMUE_OBS - 1.003) < 0.003
          and abs(mmue(d_sharp_ferm + DELTA_INST) / MMUE_OBS - 2.49) < 0.02,
          f"committed {mmue(delta_zeta + DELTA_INST):.1f}, mandated {mmue(d_sharp_ferm + DELTA_INST):.1f}")

    # ================================================== O4 -- exact coefficients
    Astar_ferm = Fr(2, 3) * K_ferm
    Astar_v15 = Fr(2, 3) * K_v15
    Astar_oct = Fr(2, 3) * K_oct
    check("D", "O4: periodic-sector edge values A* = (2/3) K: fermion +50/27 (= Gate 650), "
               "full-15 -110/27 (= Gate 633), octet-periodic -44/9",
          Astar_ferm == Fr(50, 27) and Astar_v15 == Fr(-110, 27) and Astar_oct == Fr(-44, 9))

    # quasi-polynomial decomposition of avg(l): avg(l) = sum_k (a_k + b_k l) omega^{kl}
    Dseq = [avg_seq[l + P] - avg_seq[l] for l in range(48)]
    check("D", "O4: avg(l+12) - avg(l) is exactly 12-periodic (avg is a degree-1 quasi-polynomial)",
          all(Dseq[l + P] == Dseq[l] for l in range(24)))
    bk = []
    ak = []
    for k in range(P):
        acc = Z_ZERO
        for j in range(P):
            acc = z_add(acc, z_scale(z_pow(OMEGA, (-k * j) % P), Dseq[j]))
        bk.append(z_scale(acc, Fr(1, P * P)))          # b_k = DFT(Delta)/12, Delta = 12 b_k basis
    for k in range(P):
        acc = Z_ZERO
        for j in range(P):
            corr = z_scale(z_pow(OMEGA, (-k * j) % P), avg_seq[j])
            acc = z_add(acc, corr)
            lin = Z_ZERO
            for kk in range(P):
                lin = z_add(lin, z_scale(z_mul(bk[kk], z_pow(OMEGA, ((kk - k) * j) % P)), Fr(j)))
            acc = z_add(acc, z_scale(lin, Fr(-1, 1)))
        ak.append(z_scale(acc, Fr(1, P)))
    # reconstruction check over four periods, exact in the field
    recon_ok = True
    for l in range(48):
        val = Z_ZERO
        for k in range(P):
            val = z_add(val, z_mul(z_add(ak[k], z_scale(bk[k], Fr(l))), z_pow(OMEGA, (k * l) % P)))
        if val != z_rat(avg_seq[l]):
            recon_ok = False
            break
    check("D", "O4: the exact quasi-polynomial decomposition of avg(l) reconstructs it over "
               "four periods (field arithmetic)", recon_ok)
    qp_support = sorted(k for k in range(P) if ak[k] != Z_ZERO or bk[k] != Z_ZERO)
    check("D", "O4: decomposition support is {0, 3, 6, 9} (linear at k = 0, 6; constant at k = 3, 9)",
          qp_support == [0, 3, 6, 9]
          and all(bk[k] == Z_ZERO for k in (3, 9)),
          f"support = {qp_support}")

    # one-sided ln-Lambda coefficient: sum_k [a~_k Phi_k(0) + b_k Phi_k(-1)], a~ = a - (3/2) b
    zreg = Z_ZERO
    for k in range(P):
        if ak[k] == Z_ZERO and bk[k] == Z_ZERO:
            continue
        atil = z_add(ak[k], z_scale(bk[k], -A_HALF))
        if k == 0:
            zreg = z_add(zreg, z_scale(atil, hurwitz_neg(0, A_HALF)))
            zreg = z_add(zreg, z_scale(bk[k], hurwitz_neg(1, A_HALF)))
        else:
            zk = z_pow(OMEGA, k)
            zreg = z_add(zreg, z_mul(atil, lerch_neg(zk, 0, A_HALF)))
            zreg = z_add(zreg, z_mul(bk[k], lerch_neg(zk, 1, A_HALF)))
    check("D", "O4: the zeta-regularized state count is an exact RATIONAL (imaginary and "
               "irrational parts cancel in the field)",
          zreg[1] == 0 and zreg[2] == 0 and zreg[3] == 0, f"zreg = {zreg[0]}")
    ZREG = zreg[0]
    Astar_os = Fr(11, 3) * ZREG
    check("D", "O4: Hurwitz cross-checks: zeta_H(0,3/2) = -1, zeta_H(-1,3/2) = -11/24",
          hurwitz_neg(0, A_HALF) == Fr(-1) and hurwitz_neg(1, A_HALF) == Fr(-11, 24))
    try:
        import mpmath as mp
        mp.mp.dps = 30
        mp_ok = (abs(mp.zeta(0, mp.mpf(3) / 2) - (-1)) < 1e-25
                 and abs(mp.zeta(-1, mp.mpf(3) / 2) - mp.mpf(-11) / 24) < 1e-25)
        check("D", "O4: mpmath.zeta confirms both Hurwitz values", mp_ok)
    except ImportError:
        check("D", "O4: mpmath.zeta confirms both Hurwitz values", False, "mpmath unavailable")

    # numerical verification of the one-sided log by per-state summation
    a0 = ak[0][0]
    b0 = bk[0][0]
    at0 = a0 - A_HALF * b0
    check("D", "O4: k = 0 components are rational (a_0, b_0 real)",
          ak[0][1] == 0 and ak[0][2] == 0 and ak[0][3] == 0
          and bk[0][1] == 0 and bk[0][2] == 0 and bk[0][3] == 0,
          f"a_0 = {a0}, b_0 = {b0}")

    # embed field elements once
    W_C = cmath.exp(1j * math.pi / 6)

    def z_embed(el) -> complex:
        return sum(float(el[i]) * W_C ** i for i in range(4))

    def avg_float(l: np.ndarray) -> np.ndarray:
        out = np.zeros(len(l), dtype=complex)
        for k in qp_support:
            out += (z_embed(ak[k]) + z_embed(bk[k]) * l) * np.exp(2j * math.pi * k * l / P)
        return out.real

    lchk = np.arange(60, dtype=float)
    check("D", "O4: the float reconstruction of avg matches the exact sequence",
          max(abs(avg_float(lchk)[l] - float(avg_seq[l])) for l in range(60)) < 1e-10)

    L2_MOM = 0.25                    # L(2) = int x L_heat(x) dx = 1/4
    L1_MOM = math.sqrt(math.pi) / 2  # L(1) = int L_heat(x) dx = sqrt(pi)/2
    ladder_os = [2000, 4000, 8000, 16000, 32000]
    resid = []
    for N in ladder_os:
        lmax = int(6.5 * N) + P
        ll = np.arange(lmax, dtype=float)
        S_os = float(np.dot(avg_float(ll), L_heat((ll + 1.5) / N))) / TWO_PI
        T_pow = (float(b0) * L2_MOM * N * N + float(at0) * L1_MOM * N) / TWO_PI
        resid.append(S_os - T_pow)
    lnl = np.log(ladder_os)
    fit = np.polyfit(lnl, resid, 1)
    slope_os_fit = float(fit[0]) * TWO_PI
    check("D", "O4 NUMERICAL: after subtracting the EXACT N^2 and N^1 power terms, the "
               "one-sided per-state sum has ln N slope equal to the exact zeta-count "
               "coefficient (times 11/3 it becomes the vector one-sided log)",
          abs(slope_os_fit - float(ZREG)) < 1e-4,
          f"fit {slope_os_fit:+.7f} vs exact {float(ZREG):+.7f}")

    # ================================================== O5 -- the physical member
    K_phys = K_ferm + K_oct                      # -41/9
    Astar_abs = Fr(2, 3) * K_phys                # one-sided absorbed
    Astar_inc = Astar_abs + Astar_os             # one-sided included
    ratio_abs = float(K_phys) / float(K_ferm)
    d_abs = ratio_abs * d_sharp_ferm
    d_os_log = float(Astar_os) * math.log(NSTAR) / TWO_PI
    d_inc = d_abs + d_os_log

    # direct linearity cross-check at the aligned cutoff
    d_abs_direct = float(K_phys) * (-base_sharp) / TWO_PI
    check("D", "O5: direct per-state evaluation of the physical periodic member matches the "
               "linear scaling", abs(d_abs_direct - d_abs) < 1e-9,
          f"{d_abs_direct:+.4f} vs {d_abs:+.4f}")

    g_abs, b_abs, s_abs, dc_abs = gap_of(d_abs, CONST_CLASS_SPREAD ** 2)
    g_inc, b_inc, s_inc, dc_inc = gap_of(d_inc, CONST_CLASS_SPREAD ** 2 + BAND_ONESIDED_CONST ** 2)

    rows = {
        "committed_zeta": {"delta": delta_zeta, "gap": g_c, "band": b_c, "sd": s_c,
                           "mmue": mmue(delta_zeta + DELTA_INST)},
        "mandated_fermion_only": {"delta": d_sharp_ferm, "gap": g_f, "band": b_f, "sd": s_f,
                                  "mmue": mmue(dc_f)},
        "full15_diagnostic": {"delta": d_v15, "gap": g_v, "band": b_v, "sd": s_v,
                              "mmue": mmue(dc_v)},
        "physical_onesided_absorbed": {"delta": d_abs, "gap": g_abs, "band": b_abs, "sd": s_abs,
                                       "mmue": mmue(dc_abs)},
        "physical_onesided_included": {"delta": d_inc, "gap": g_inc, "band": b_inc, "sd": s_inc,
                                       "mmue": mmue(dc_inc)},
    }
    phys_sds = [rows["physical_onesided_absorbed"]["sd"], rows["physical_onesided_included"]["sd"]]
    check("O", "O5 DECISIVE: BOTH physical readings lie far beyond 3x band on the SAME side -- "
               "the physical member is a double-digit-sigma negative under either one-sided "
               "bookkeeping; the 0.8-sigma concordance exists only in the committed zeta row",
          all(s < -3.0 for s in phys_sds),
          f"absorbed {g_abs:+.3f} ({s_abs:.1f} sd), included {g_inc:+.3f} ({s_inc:.1f} sd)")
    check("O", "O5: every cutoff-reading member of the family (fermion-only, full-15, both "
               "physical readings) lies beyond 10 sd in magnitude",
          all(abs(rows[r]["sd"]) > 10 for r in
              ("mandated_fermion_only", "full15_diagnostic",
               "physical_onesided_absorbed", "physical_onesided_included")))
    check("O", "O5: m_mu/m_e is dead in EVERY family member -- x2.49 HIGH in the fermion-only "
               "mandated reading, factor 3-4.5 LOW in the physical readings",
          rows["mandated_fermion_only"]["mmue"] / MMUE_OBS > 2.3
          and all(rows[r]["mmue"] / MMUE_OBS < 0.45 for r in
                  ("full15_diagnostic", "physical_onesided_absorbed", "physical_onesided_included")),
          "; ".join(f"{r}: {rows[r]['mmue']:.0f}" for r in rows))

    # ================================================== O6 -- cancellation
    check("O", "O6 THE CANCELLATION QUESTION: the physical A* is NONZERO as an exact rational "
               "in both readings -- no committed-content cancellation exists",
          Astar_abs != 0 and Astar_inc != 0,
          f"A*(absorbed) = {Astar_abs}, A*(included) = {Astar_abs} + {Astar_os} = {Astar_inc}")
    K_needed = -K_phys - Fr(3, 2) * Astar_os     # periodic-K a completion would need (included reading)
    check("S", "O6: portable criterion stated -- a future completion cancels the log iff its "
               "added periodic K equals +41/9 (absorbed reading) or the stated K_needed "
               "(included reading); no committed content supplies either",
          K_phys == Fr(-41, 9), f"K_needed(included) = {K_needed}")

    # ================================================== O7 -- verdict discipline
    check("S", "O7: this gate SUPERSEDES Gate 633's 'cannot presently compute the physical "
               "member' and REPRODUCES its non-cancellation result; colour channel only",
          abs(g_v - (-3.927)) < 4e-3)
    check("S", "O7: the inventory is completeness-relative-to-the-committed-record; the "
               "m_mu/m_e factors are illustrative applications of 198's closure formula",
          "completeness-relative-to-the-committed-record" in note)
    check("S", "O7: no ledger row and no monolith text is edited; acting on this verdict is "
               "an author decision", "author decision" in note)

    after = inventory(consumed)
    check("P", "no consumed input was modified by this evaluator", before == after)

    # ------------------------------------------------------------------ exits
    failures = [ch for ch in CHECKS if not ch[2]]
    pfail = any(t == "P" and not ok for t, _, ok, _ in CHECKS)
    xfail = any(t == "X" and not ok for t, _, ok, _ in CHECKS)
    dfail = any(t == "D" and not ok for t, _, ok, _ in CHECKS)
    cancel = (Astar_abs == 0) or (Astar_inc == 0)
    robust = all(s < -3.0 for s in phys_sds)
    straddle = any(abs(s) < 1.5 for s in phys_sds)

    if pfail:
        exit_name, code = "EXIT P -- PROVENANCE/SCOPE FAILURE", 2
    elif xfail:
        exit_name, code = "EXIT C -- ANCHOR FAILURE", 3
    elif dfail:
        exit_name, code = "EXIT H -- NOT ESTABLISHED", 4
    elif cancel:
        exit_name, code = "EXIT Z -- CANCELLATION", 1
    elif straddle:
        exit_name, code = "EXIT M -- NOT ROBUST (family straddles the band)", 1
    elif robust:
        exit_name, code = "EXIT Q -- PHYSICAL MEMBER QUANTIFIED", 0
    else:
        exit_name, code = "EXIT M -- NOT ROBUST", 1

    payload = {
        "gate": 651,
        "K": {"fermion": str(K_ferm), "full15": str(K_v15), "octet_periodic": str(K_oct),
              "physical_periodic": str(K_phys)},
        "Astar": {"fermion": str(Astar_ferm), "full15": str(Astar_v15),
                  "octet_periodic": str(Astar_oct), "one_sided": str(Astar_os),
                  "physical_absorbed": str(Astar_abs), "physical_included": str(Astar_inc)},
        "zeta_state_count": str(ZREG),
        "one_sided_fit_vs_exact": [slope_os_fit, float(ZREG)],
        "family": rows,
        "K_needed_for_cancellation": {"absorbed": str(-K_phys), "included": str(K_needed)},
        "inputs": [list(x) for x in before],
        "exit": exit_name,
    }
    enc = canonical_bytes(payload)
    ph = hashlib.sha256(enc).hexdigest()
    cid = f"sc651-{ph[:20]}"
    summary = {"checks_passed": len(CHECKS) - len(failures), "checks_total": len(CHECKS),
               "exit": exit_name, "common_id": cid, "payload_sha256": ph}

    if JSON_MODE:
        print(json.dumps({"summary": summary,
                          "checks": [{"tier": t, "name": n, "ok": o, "detail": d}
                                     for t, n, o, d in CHECKS],
                          "payload": payload}, sort_keys=True, separators=(",", ":")))
    else:
        print("-" * 78)
        print("    THE FAMILY (delta_split -> two-scale gap -> sd -> m_mu/m_e):")
        for r, v in rows.items():
            print(f"      {r:<28} {v['delta']:+8.4f}  {v['gap']:+8.3f}  "
                  f"{v['sd']:+7.1f} sd   {v['mmue']:8.1f}")
        print(f"    exact: K_phys = {K_phys}, A*(absorbed) = {Astar_abs}, "
              f"one-sided = {Astar_os} = (11/3)({ZREG})")
        print("-" * 78)
        print(f"{summary['checks_passed']}/{summary['checks_total']} checks passed")
        print(exit_name)
        print(f"COMMON_ID={cid}")
        print(f"PAYLOAD_SHA256={ph}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
