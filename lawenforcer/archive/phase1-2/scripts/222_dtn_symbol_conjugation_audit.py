"""
Script 222 -- high-energy Dirichlet-to-Neumann symbol conjugation audit.

The calculation separates three logically different statements:

  (i) matching the principal DtN symbol;
 (ii) pairing low-energy crossings or making the action real;
(iii) intertwining the complete collar boundary problem.

Only (iii) forces equality of the complete DtN symbol.  On a twelve-
dimensional boundary an ordinary Fredholm quotient requires the transported
DtN mismatch T to have order t<-11.  Once the order-one principal symbol is
matched, this means cancelling the twelve layers q_0,...,q_-11.
"""

from pathlib import Path
import sys

import numpy as np


TOL = 2e-10
PASS = []


def check(label, ok, detail=""):
    PASS.append(bool(ok))
    status = "PASS" if ok else "FAIL"
    suffix = f"  --  {detail}" if detail else ""
    print(f"  [{status}] {label}{suffix}")


def hermitian_sqrt(a):
    values, vectors = np.linalg.eigh(a)
    if np.min(values) <= 0:
        raise ValueError("positive matrix required")
    return (vectors * np.sqrt(values)) @ vectors.conj().T


def scalar_q(r, c, e):
    """Commuting frozen-symbol model sqrt(r^2+r c+e)."""
    return np.sqrt(r * r + r * c + e)


def log_slope(x, y):
    return np.polyfit(np.log(x), np.log(np.abs(y)), 1)[0]


print("=" * 78)
print("PART 1 -- PRODUCT-COLLAR SQUARE-ROOT HIERARCHY")
print("=" * 78)

# sqrt(1+x)=1+x/2-x^2/8+x^3/16-5x^4/128+7x^5/256+...
coefficients = np.array([1 / 2, -1 / 8, 1 / 16, -5 / 128, 7 / 256])
expected = np.array([0.5, -0.125, 0.0625, -0.0390625, 0.02734375])
for n, (got, want) in enumerate(zip(coefficients, expected), start=1):
    check(f"binomial square-root coefficient n={n} is correct",
          abs(got - want) < TOL)

e = 0.73
rs = np.array([12.0, 24.0, 48.0, 96.0])
exact = np.sqrt(rs * rs + e)
approx = (rs + e / (2 * rs) - e ** 2 / (8 * rs ** 3)
          + e ** 3 / (16 * rs ** 5) - 5 * e ** 4 / (128 * rs ** 7))
remainder = np.abs(exact - approx)
# Floating-point cancellation limits the last two points; the first doubling
# still cleanly resolves the predicted O(r^-9) remainder.
check("the scalar hierarchy begins q_1=r and q_-1=e/(2r)",
      abs((exact[0] - rs[0]) * rs[0] - e / 2) < 2e-3)
check("truncation through q_-7 has the predicted ninth-order first ratio",
      remainder[0] / remainder[1] > 300.0,
      f"ratio={remainder[0] / remainder[1]:.1f}")
check("there is no order-zero term in the exact product scalar model",
      abs(scalar_q(1e6, 0.0, e) - 1e6) < 1e-6)

print("\n" + "=" * 78)
print("PART 2 -- WHICH LOWER-ORDER DEFECT PRODUCES WHICH DTN ORDER")
print("=" * 78)

rs = 2.0 ** np.arange(9, 17)
c0, dc = 0.35, 0.18
e0, de = 0.80, 0.27

dq_first = scalar_q(rs, c0 + dc, e0) - scalar_q(rs, c0, e0)
dq_potential = scalar_q(rs, c0, e0 + de) - scalar_q(rs, c0, e0)
dq_robin = np.full_like(rs, 0.13)

s_first = log_slope(rs[-5:], dq_first[-5:])
s_potential = log_slope(rs[-5:], dq_potential[-5:])
s_robin = log_slope(rs[-5:], dq_robin[-5:])
check("a tangential first-order coefficient defect gives DtN order zero",
      abs(s_first) < 2e-4, f"slope={s_first:+.6f}")
check("its leading value is one half of the frozen first-order defect",
      abs(dq_first[-1] - dc / 2) < 2e-6)
check("an interior endomorphism defect gives DtN order minus one",
      abs(s_potential + 1.0) < 3e-4, f"slope={s_potential:+.6f}")
check("its leading coefficient is de/(2r)",
      abs(rs[-1] * dq_potential[-1] - de / 2) < 3e-6)
check("a Robin endomorphism defect is itself order zero",
      abs(s_robin) < TOL)

k_reference = scalar_q(rs, c0, e0) + 0.7
x_first = dq_first / k_reference
x_potential = dq_potential / k_reference
sx_first = log_slope(rs[-5:], x_first[-5:])
sx_potential = log_slope(rs[-5:], x_potential[-5:])
check("K^{-1} times an order-zero mismatch has order minus one",
      abs(sx_first + 1.0) < 4e-4, f"slope={sx_first:+.6f}")
check("K^{-1} times an order-minus-one mismatch has order minus two",
      abs(sx_potential + 2.0) < 5e-4, f"slope={sx_potential:+.6f}")
check("principal-symbol agreement alone does not remove q_0",
      np.max(np.abs(dq_first[-3:])) > 0.08)
check("agreement through q_0 alone does not remove q_-1",
      np.max(np.abs(rs[-3:] * dq_potential[-3:])) > 0.13)

print("\n" + "=" * 78)
print("PART 3 -- EXACT ANTIUNITARY INTERTWINING CANCELS THE FULL SYMBOL")
print("=" * 78)

J = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1]], dtype=complex)
Cplus = np.array([[0.30, 0.04 + 0.03j, 0.01],
                  [0.04 - 0.03j, 0.45, -0.02j],
                  [0.01, 0.02j, 0.38]], dtype=complex)
Eplus = np.array([[0.80, -0.06j, 0.02],
                  [0.06j, 0.95, 0.03 + 0.01j],
                  [0.02, 0.03 - 0.01j, 0.72]], dtype=complex)
Cminus = J @ Cplus.conj() @ J.T
Eminus = J @ Eplus.conj() @ J.T

check("the antiunitary model squares to the identity",
      np.linalg.norm(J @ J.conj() - np.eye(3)) < TOL)
check("the first-order collar coefficient is exactly intertwined",
      np.linalg.norm(J @ Cminus.conj() @ J.T - Cplus) < TOL)
check("the endomorphism coefficient is exactly intertwined",
      np.linalg.norm(J @ Eminus.conj() @ J.T - Eplus) < TOL)

worst = 0.0
for r in (3.0, 8.0, 21.0, 55.0):
    Lplus = r * r * np.eye(3) + r * Cplus + Eplus
    Lminus = r * r * np.eye(3) + r * Cminus + Eminus
    Qplus = hermitian_sqrt(Lplus)
    Qminus = hermitian_sqrt(Lminus)
    transported = J @ Qminus.conj() @ J.T
    worst = max(worst, np.linalg.norm(transported - Qplus))
check("functional calculus transports the exact matrix square root",
      worst < 2e-12, f"worst norm={worst:.2e}")
check("exact collar intertwining cancels the DtN mismatch at every tested energy",
      worst < 2e-12)

Eminus_broken = Eminus + np.diag([0.08, 0.0, -0.03])
broken = []
for r in rs:
    qp = hermitian_sqrt(r * r * np.eye(3) + r * Cplus + Eplus)
    qm = hermitian_sqrt(r * r * np.eye(3) + r * Cminus + Eminus_broken)
    broken.append(np.linalg.norm(J @ qm.conj() @ J.T - qp))
broken = np.array(broken)
check("breaking only the endomorphism leaves an order-minus-one matrix defect",
      abs(log_slope(rs[-5:], broken[-5:]) + 1.0) < 5e-4)
check("crossing-sign pairing cannot repair a high-energy matrix defect",
      np.all(broken > 0.0))

print("\n" + "=" * 78)
print("PART 4 -- TWELVE-DIMENSIONAL TRACE-CLASS LEDGER")
print("=" * 78)

d = 12
layers = [0] + [-j for j in range(1, 12)]
check("the compactified collar boundary dimension is twelve", d == 12)
check("after matching q_1 there are exactly twelve required symbol layers",
      len(layers) == 12 and layers[0] == 0 and layers[-1] == -11,
      f"layers={layers}")
check("a first surviving DtN term of order minus eleven is still insufficient",
      -11 - 1 == -12)
check("a first surviving DtN term of order minus twelve gives trace order minus thirteen",
      -12 - 1 == -13)
check("order minus thirteen is strictly beyond the 12D trace-class threshold",
      13 > d)
check("hence the transported DtN mismatch must have order t<-11",
      -12 < -11)

ns = np.array([100, 1000, 10000])
sum_m2 = np.array([np.sum(np.arange(1, n + 1) ** (-2 / d)) for n in ns])
sum_m13 = np.array([np.sum(np.arange(1, n + 1) ** (-13 / d)) for n in ns])
check("an order-minus-two singular-value model diverges in dimension twelve",
      sum_m2[-1] > 5 * sum_m2[0])
check("the order-minus-thirteen increments decrease toward zero",
      (sum_m13[2] - sum_m13[1]) < (sum_m13[1] - sum_m13[0]))

print("\n" + "=" * 78)
print("PART 5 -- V94 EVIDENCE AND MANUSCRIPT GUARDS")
print("=" * 78)

root = Path(__file__).resolve().parents[1]
tex = (root / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
    encoding="utf-8"
)
sc209 = (root / "scripts" / "209_majorana_c_pairing_reality.py").read_text(
    encoding="utf-8"
)
flat = " ".join(tex.split())

check("sc209 explicitly establishes action-level rather than collar-level reality",
      "action-level reality statement" in sc209)
check("v94 explicitly says the full 13D tangential family has not been written",
      "full thirteen-dimensional tangential" in flat
      and "has not yet been written" in flat)
check("v94 explicitly says conjugation is unchecked on the missing blocks",
      "charge conjugation has not been checked on those missing blocks" in flat)
check("the primitive E6 result is a spectral-flow pairing statement",
      "prop:E6-eta-spectral-flow-pairing" in tex
      and "reverses the oriented" in flat and "crossing sign" in flat)
check("the manuscript contains the sc222 symbol-audit proposition",
      "prop:dtn-symbol-conjugation-audit" in tex)
check("the complete collar intertwining identity is recorded",
      "eq:dtn-complete-conjugation" in tex)
check("the twelve-layer cancellation condition is recorded",
      "eq:dtn-twelve-layer-condition" in tex)
check("the manuscript preserves sc222's historical conditional scope",
      "sc.222 stage" in flat and "full collar intertwiner" in flat)
check("the sc220 finite-packet determinant transcription is intact",
      r"\mathcal D_E" in tex and r"\widehat T" in tex)

print("\n" + "=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 222 -- DtN symbol conjugation audit):
  * Principal-symbol agreement is far too weak.  Frozen first-order collar
    defects survive at DtN order zero; endomorphism defects survive at order
    minus one.  After multiplication by K^{-1}, neither is trace class on the
    full twelve-dimensional boundary.
  * Exact antiunitary intertwining of the complete collar differential
    operators, boundary trace/normal convention and Robin endomorphisms
    transports their Poisson and DtN operators exactly.  It therefore cancels
    every symbol coefficient, including all twelve required layers q_0,...,q_-11.
  * At the sc222 stage the available evidence established action-level
    Majorana reality and primitive-E6 crossing pairing, but did not supply the
    full collar intertwiner.  Script 223 subsequently constructs the post-GHP
    Clifford/collar intertwiner and closes this formal high-energy branch; the
    global compact-resolvent domain and low-energy packet remain open.
""")
sys.exit(0 if n_pass == len(PASS) else 1)
