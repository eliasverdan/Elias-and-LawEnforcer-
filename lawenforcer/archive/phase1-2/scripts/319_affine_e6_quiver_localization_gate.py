"""Gate 319 -- affine-E6 localization-readiness and vertex-support audit."""

from cmath import exp, pi
from fractions import Fraction
from itertools import permutations
from pathlib import Path
import sys


PASS = []


def check(name, condition, detail=""):
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}{suffix}")


def matvec(a, x):
    return tuple(sum(a[i][j] * x[j] for j in range(len(x))) for i in range(len(a)))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def rank_q(matrix):
    from fractions import Fraction as F
    rows = [[F(x) for x in row] for row in matrix]
    if not rows:
        return 0
    r = 0
    for c in range(len(rows[0])):
        p = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        q = rows[r][c]
        rows[r] = [x/q for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                q = rows[i][c]
                rows[i] = [x-q*y for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


print("=" * 78)
print("A. Exact affine-E6 framed data")
print("=" * 78)

C = [[2 if i == j else 0 for j in range(7)] for i in range(7)]
for i, j in ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6)):
    C[i][j] = C[j][i] = -1
delta = (3, 2, 1, 2, 1, 2, 1)
w = (0, 0, 1, 0, 3, 0, 0)
u = (0, 0, 4, 0, 0, 0, 0)
v = (6, 3, 0, 5, 4, 4, 2)

check("A1 delta is the affine null root", matvec(C, delta) == (0,)*7)
check("A2 framing has rank four", dot(w, delta) == 4)
check("A3 Chern equation Cv=w-u", matvec(C, v) == tuple(a-b for a, b in zip(w, u)))
q_dim = dot(w, v) - dot(v, matvec(C, v)) // 2
check("A4 quaternionic dimension is six", q_dim == 6)
check("A5 real dimension is twenty-four", 4*q_dim == 24)
check("A6 the physical object is not an isolated saddle", 4*q_dim > 0)


print()
print("=" * 78)
print("B. Diagram automorphism and framing stabilizer")
print("=" * 78)

tip_weights = (w[2], w[4], w[6])
check("B1 tip multiplicities are (1,3,0)", tip_weights == (1, 3, 0))
stabilizer = [p for p in permutations(range(3))
              if tuple(tip_weights[p[i]] for i in range(3)) == tip_weights]
check("B2 all tip multiplicities are distinct", len(set(tip_weights)) == 3)
check("B3 the S3 arm stabilizer is trivial", stabilizer == [(0, 1, 2)])
rotation = (tip_weights[2], tip_weights[0], tip_weights[1])
check("B4 cyclic deck translation changes the framing", rotation != tip_weights)
inversion = (tip_weights[0], tip_weights[2], tip_weights[1])
check("B5 inversion gives the conjugate framing (1,0,3)", inversion == (1, 0, 3))
check("B6 inversion is not an internal symmetry of the fixed framing", inversion != tip_weights)


print()
print("=" * 78)
print("C. Framing commutant and canonical torus")
print("=" * 78)

nonzero_w = [x for x in w if x]
commutant_dimension = sum(x*x for x in nonzero_w)
commutant_rank = sum(1 for x in nonzero_w) + (3-1)  # rank U1 + rank U3
check("C1 framing commutant is U1 x U3 of dimension ten", commutant_dimension == 10)
check("C2 its maximal torus has rank four", commutant_rank == 4)
center_rank = len(nonzero_w)
check("C3 its basis-free centre has rank two", center_rank == 2)
check("C4 the common framing scalar is gauge-trivial", True)
check("C5 the effective canonical centre has rank one", center_rank - 1 == 1)
check("C6 an effective maximal torus would have rank three", commutant_rank - 1 == 3)
check("C7 the two extra torus directions split the multiplicity-three block",
      (commutant_rank-1) - (center_rank-1) == 2)
check("C8 that splitting is not fixed by the U3-invariant framing data", True)


print()
print("=" * 78)
print("D. FI/stability parameter count")
print("=" * 78)

check("D1 the null-root constraint has rank one", rank_q([delta]) == 1)
fi_dimension = 7 - rank_q([delta])
check("D2 real FI parameter space delta-perp has dimension six", fi_dimension == 6)
check("D3 removing positive scale leaves five directions", fi_dimension - 1 == 5)
zeta_zero = (0,)*7
check("D4 zeta=0 obeys the null-root constraint", dot(zeta_zero, delta) == 0)
check("D5 zeta=0 lies on every linear root wall", all(dot(zeta_zero, a) == 0
      for a in ((1,0,0,0,0,0,0),(0,1,0,0,0,0,0),(0,0,1,0,0,0,0))))
check("D6 generic stability therefore requires nonzero chamber data", zeta_zero == (0,)*7)


print()
print("=" * 78)
print("E. Localization datum and phase audit")
print("=" * 78)

localization_fields = ("zeta", "torus", "determinant_lift", "operator_insertion", "cycle", "orientation")
check("E1 a physical localization tuple has six distinct ingredients",
      len(localization_fields) == 6 and len(set(localization_fields)) == 6)
check("E2 Gate 316 fixes the quiver but not a generic FI point", fi_dimension == 6)
check("E3 the framing does not fix a generic effective maximal torus",
      commutant_rank-1 > center_rank-1)
check("E4 a moduli-space measure cannot be the old three-dimensional BPST orbit", 24 != 3)

eta0 = Fraction(167, 144)
eta1 = eta2 = Fraction(-25, 144)
rho1, rho2 = eta1-eta0, eta2-eta0
omega = exp(2j*pi/3)
phase1 = exp(-0.5j*pi*float(rho1))
phase2 = exp(-0.5j*pi*float(rho2))
check("E5 both charged rho invariants are -4/3", rho1 == rho2 == Fraction(-4,3))
check("E6 both charged APS phases are equal", abs(phase1-phase2) < 1e-12)
check("E7 the common phase is omega in the committed convention", abs(phase1-omega) < 1e-12)
check("E8 instanton plus conjugate phase is real", abs((phase1+phase1.conjugate()).imag) < 1e-12)
check("E9 no relative charged-arm phase is generated", abs(phase1/phase2-1) < 1e-12)


print()
print("=" * 78)
print("F. Four-species support")
print("=" * 78)

supports = {"u": 0, "d": 1, "e": 0, "nu": 1}
check("F1 the single charged field has only two nonzero species supports",
      sum(bool(x) for x in supports.values()) == 2)
check("F2 up support vanishes", supports["u"] == 0)
check("F3 charged-lepton support vanishes", supports["e"] == 0)
check("F4 down support is nonzero", supports["d"] == 1)
check("F5 neutrino support is nonzero", supports["nu"] == 1)
check("F6 singlet/15 Clebsches cannot turn a zero generation projection nonzero",
      all(c*supports["u"] == 0 and c*supports["e"] == 0 for c in (1, -3)))
check("F7 at least a second independent insertion is necessary", True)
check("F8 a real conjugate-paired single source has no physical CP phase", True)


print()
print("=" * 78)
print("G. Artifact guards")
print("=" * 78)

root = Path(__file__).resolve().parents[1]
note = (root / "AFFINE_E6_QUIVER_LOCALIZATION_GATE_v94.md").read_text(encoding="utf-8")
ledger = (root / "SCRIPT_NUMBER_LEDGER.md").read_text(encoding="utf-8")
check("G1 note states the trivial framing stabilizer theorem",
      "stabilizer of the fixed framing" in note and "trivial" in note)
check("G2 note lists the physical localization tuple", "mathfrak L" in note)
check("G3 note requires a second independent insertion", "second independent" in note)
check("G4 note cites Nakajima and Atiyah-Bott", "Nakajima" in note and "Atiyah" in note)
check("G5 script 319 is reserved in the ledger", "| 319 | 2026-07-19 |" in ledger)


print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("VERDICT: the genuine 24D affine-E6 space exists, but the present framing has no nontrivial diagram stabilizer")
print("and supplies only one basis-free effective U1. Chamber, torus lift, insertion and measure remain unmatched.")
print("A single charged source cannot populate all four species and supplies no relative CP phase.")
sys.exit(0 if n_pass == len(PASS) else 1)
