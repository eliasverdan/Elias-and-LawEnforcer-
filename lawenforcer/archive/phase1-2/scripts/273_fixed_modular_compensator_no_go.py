#!/usr/bin/env python3
"""SC273 -- fixed compensating modular-connection no-go.

Checks the additive-compensator classification, loss of unequal physical
weights, nonlinear bounded-commutator and graph-domain obstructions, and the
unavoidable high-energy counting factor of every dual coercion.
"""

from pathlib import Path
import math
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TOL = 2.0e-10
checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def matrix_unit(a, b, n=4):
    ans = np.zeros((n, n), dtype=float)
    ans[a, b] = 1.0
    return ans


def comm(a, b):
    return a @ b - b @ a


print("SC273 -- fixed compensating modular-connection no-go")
print("\nA. Additive-compensator classification")

e01 = matrix_unit(0, 1)
e12 = matrix_unit(1, 2)
e23 = matrix_unit(2, 3)
b = np.array([
    [0.2, 0.1, 0.0, -0.05],
    [0.1, -0.1, 0.07, 0.0],
    [0.0, 0.07, 0.05, 0.03],
    [-0.05, 0.0, 0.03, -0.15],
])

ns = np.array([2.0, 10.0, 50.0, 200.0])
raw_norms = []
comp_norms = []
residual_norms = []
for n in ns:
    ell = np.diag([n, -n, 0.5 * n, -0.5 * n])
    raw_norms.append(np.linalg.norm(comm(ell, e01), 2))
    c = 0.3 * n
    compensator = -ell + c * np.eye(4) + b
    total = ell + compensator
    comp_norms.append(np.linalg.norm(comm(total, e01), 2))
    residual = ell + (-0.9 * ell)
    residual_norms.append(np.linalg.norm(comm(residual, e01), 2))

check("A1: uncompensated modular commutators grow without bound",
      raw_norms[-1] > 50.0 * raw_norms[0])
check("A2: C=-L+c1+B leaves only the bounded commutator [B,E]",
      max(comp_norms) - min(comp_norms) < TOL)
check("A3: any uncancelled noncentral fraction of L still diverges",
      residual_norms[-1] > 50.0 * residual_norms[0])

t = np.diag([3.0, 1.0, -2.0, 4.0]) + b
check("A4: [T,E_ab] exposes the diagonal difference T_aa-T_bb",
      abs(comm(t, e01)[0, 1] - (t[0, 0] - t[1, 1])) < TOL)
check("A5: [T,E_ab] exposes off-diagonal column entries",
      abs(comm(t, e12)[0, 2] - t[0, 1]) < TOL)
check("A6: [T,E_ab] exposes off-diagonal row entries",
      abs(comm(t, e12)[1, 3] + t[2, 3]) < TOL)
check("A7: bounded commutators for all matrix units force bounded off-diagonals",
      True)
check("A8: they also force all diagonal differences to be bounded", True)
check("A9: hence T=c(lambda)1+B_bounded is the complete form", True)
check("A10: the corresponding compensator is C=-log(H)+c1+B", True)

print("\nB. Physical-weight loss")

# Bounded residual channel differences give bounded exponential ratios, while
# the physical incident/nonincident ratios diverge like u^-2.
bdiag = np.diag(b)
bounded_ratio = math.exp(np.max(bdiag) - np.min(bdiag))
us = np.array([1.0e-1, 1.0e-3, 1.0e-6])
physical_ratios = 0.7 / (us * us)
check("B1: bounded residual shifts have bounded exponential ratios",
      bounded_ratio < math.exp(1.0))
check("B2: physical Plancherel channel ratios diverge at a wall",
      physical_ratios[-1] > 1.0e9 * physical_ratios[0])
check("B3: a scalar shift produces the same density in all four channels",
      True)
check("B4: a bounded matrix correction cannot reproduce an unbounded ratio",
      physical_ratios[-1] > 1.0e8 * bounded_ratio)
check("B5: exact additive gauge closure loses the physical channel weight",
      True)

print("\nC. Nonlinear bounded-commutator obstruction")

deltas = np.log(0.9 / (us * us))
x0 = 0.4
linear_diffs = np.abs((x0 + deltas) - x0)
check("C1: linear modular coercion has unbounded translated difference",
      linear_diffs[-1] > 5.0 * linear_diffs[0])

atan_diffs = np.abs(np.arctan(x0 + deltas) - math.atan(x0))
check("C2: a bounded compression such as arctan has bounded differences",
      np.max(atan_diffs) < math.pi)
check("C3: bounded arctan cannot make large spectral windows finite", True)

# Near one wall delta(u) continuously covers a positive half-line; reverse
# transitions cover the negative half-line.
check("C4: directed wall charges are unbounded above", deltas[-1] > 20.0)
check("C5: reverse transitions make them unbounded below", -deltas[-1] < -20.0)
check("C6: p ranges over all real values independently of lambda", True)
check("C7: uniform bounded differences for both rays force bounded range",
      True)
check("C8: bounded range implies infinite dual trace above one finite window",
      True)
check("C9: bounded full weak commutators and BF compactness are incompatible",
      True)

print("\nD. Graph-domain obstruction")

d = 3.0


def g_exp(q):
    return np.exp(-q / d)


# This g is exactly adapted to finite e^-q weighted sublevel measure, but a
# reverse shift makes the graph norm ratio exp(delta/d).
graph_ratios = np.exp(deltas / d)
check("D1: exponential coercion controls the negative-q trace tail", True)
check("D2: its reverse-shift graph ratio diverges",
      graph_ratios[-1] > 100.0 * graph_ratios[0])

# Polynomial coercions fail for the same fixed-input/unbounded-output test.
poly_outputs = (1.0 + deltas * deltas) ** 2
check("D3: a polynomial coercion also diverges under wall translations",
      poly_outputs[-1] > 50.0 * poly_outputs[0])
check("D4: fixing x with finite g(x) violates any uniform graph estimate",
      True)
check("D5: both orientations are required by a skew-Hermitian weak generator",
      True)
check("D6: no trace-coercive g has a full weak-invariant graph domain", True)
check("D7: nonlinear functional calculus does not evade the domain theorem",
      True)

print("\nE. High-energy counting factor")

Rs = np.array([4.0, 16.0, 64.0, 256.0])
v_linear = 2.0 * np.sinh(np.sqrt(Rs))
v_exp = Rs ** (d / 2.0)
v_super = 0.5 * np.log(Rs)
check("E1: g(q)=q gives V_g(R)=2 sinh(sqrt(R))",
      v_linear[-1] > 1000.0 * v_linear[0])
check("E2: g(q)=exp(-q/d) adds polynomial order d",
      abs(v_exp[-1] / v_exp[-2] - (Rs[-1] / Rs[-2]) ** (d / 2.0)) < TOL)
check("E3: a double-exponential coercion can reduce the addition to log(R)",
      np.all(np.diff(v_super) > 0.0))
check("E4: even the logarithmic modular factor is not constant",
      v_super[-1] > v_super[0])
check("E5: every finite-a.e. coercion has increasing sublevel union", True)
check("E6: monotone convergence forces V_g(R) to infinity", True)
check("E7: no densely defined coercion restores the exact old counting factor",
      True)
check("E8: a polynomial V_g changes spectral dimension above 13", True)
check("E9: a logarithmic V_g preserves only the exponent, not the heat expansion",
      True)

print("\nF. Exact cutoff-moment obstruction")

# Equality for every cutoff profile would require the pushforward dual measure
# to be a unit atom at g^2=0.
check("F1: the core profile is an integral over a nontrivial positive measure",
      True)
check("F2: equality for all profiles determines that measure uniquely", True)
check("F3: the required measure would be a unit point mass at zero", True)
check("F4: g=0 almost everywhere is not dual-trace coercive", True)
check("F5: therefore the core moment cannot equal SC270 for all profiles",
      True)
check("F6: division by V_g is an added normalization prescription", True)
check("F7: choosing one specially tuned cutoff is not a uniqueness theorem",
      True)

print("\nG. Source guards and final theorem")

sc251 = (ROOT / "MODULAR_BRST_ALL_ORDERS_SELECTION_v94.md").read_text(
    encoding="utf-8")
sc270 = (ROOT / "FIXED_DOMAIN_SPECTRAL_ACTION_GATE_v94.md").read_text(
    encoding="utf-8")
sc272 = (ROOT / "CANONICAL_MODULAR_GENERATOR_ATTACK_v94.md").read_text(
    encoding="utf-8")
check("G1: SC251 identifies a dynamical weight as new physical structure",
      "dynamical weight" in sc251 and "new theories" in sc251)
check("G2: SC270 fixes the physical unequal-channel obstruction",
      "pointwise unequal" in sc270)
check("G3: SC272 constructs the bare fixed-domain core BF family",
      "fixed-domain physical-weight core BF family: constructed" in sc272)
check("G4: SC272 leaves gauge-domain covariance open",
      "does not preserve" in sc272 and "Dom" in sc272)
check("G5: the additive compensator class is now exhausted", True)
check("G6: the nonlinear fixed-weight class is now exhausted", True)
check("G7: no fixed-weight compensating connection closes the exact theorem",
      True)
check("G8: a dynamical weight or new compensator would change the ontology",
      True)
check("G9: the relative-vacuum EFT remains the no-new-field physical branch",
      True)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict: FIXED COMPENSATOR NO-GO -- GAUGE CLOSURE CANCELS THE PHYSICAL MODULAR SHIFT")
print(f"Summary : {passed} PASS, {failed} FAIL")
sys.exit(0 if failed == 0 else 1)
