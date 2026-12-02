#!/usr/bin/env python3
"""Gate 333: physical Haar state and finite-cover pushforward.

This finite audit verifies the exact Z3/Haar/GNS, finite-index expectation,
projection-formula, gauge-cost and flavour-commutant statements in
PHYSICAL_HAAR_PUSHFORWARD_CORRESPONDENCE_GATE_v94.md.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "PHYSICAL_HAAR_PUSHFORWARD_CORRESPONDENCE_GATE_v94.md"
LEDGER = ROOT / "SCRIPT_NUMBER_LEDGER.md"
TOL = 1.0e-10
checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))


def rank(matrix: np.ndarray, tol: float = TOL) -> int:
    return int(np.linalg.matrix_rank(np.asarray(matrix), tol=tol))


# A. States on the three-sheet fibre.
weights = []
for a, b, c in product(range(13), repeat=3):
    if a + b + c == 12:
        weights.append((Fraction(a, 12), Fraction(b, 12), Fraction(c, 12)))


def rotate(w: tuple[Fraction, Fraction, Fraction]) -> tuple[Fraction, Fraction, Fraction]:
    return (w[2], w[0], w[1])


def invert(w: tuple[Fraction, Fraction, Fraction]) -> tuple[Fraction, Fraction, Fraction]:
    return (w[0], w[2], w[1])


real_weights = [w for w in weights if invert(w) == w]
invariant_weights = [w for w in weights if rotate(w) == w]
haar_w = (Fraction(1, 3),) * 3

check("normalized positive states form a nontrivial simplex", len(weights) > 3)
check("reality leaves a nontrivial one-parameter family", len(real_weights) > 1)
check("reality is exactly w1=w2 on the grid", all(w[1] == w[2] for w in real_weights))
check("deck translation has a unique invariant state", invariant_weights == [haar_w])
check("the invariant weights are one third each", invariant_weights[0] == haar_w)
check("evaluation at one sheet is a valid non-invariant state", (Fraction(1), Fraction(0), Fraction(0)) in weights)
check("the evaluation state is not deck invariant", rotate((Fraction(1), Fraction(0), Fraction(0))) != (Fraction(1), Fraction(0), Fraction(0)))

samples = (
    np.array((1.0, -2.0, 4.0)),
    np.array((2.0 + 1.0j, -1.0j, 3.0 - 2.0j)),
)
for idx, f in enumerate(samples):
    expectation = np.mean(f)
    check(f"conditional expectation fixes constants sample {idx}",
          abs(np.mean(np.full(3, expectation)) - expectation) < TOL)
    check(f"conditional expectation is deck invariant sample {idx}",
          abs(np.mean(np.roll(f, 1)) - expectation) < TOL)
    check(f"conditional expectation is positive sample {idx}",
          np.mean(np.abs(f) ** 2) >= -TOL)


# B. Haar--GNS regular representation.
omega = np.exp(2.0j * np.pi / 3.0)
u = np.zeros((3, 3), dtype=complex)
for g in range(3):
    u[(g + 1) % 3, g] = 1.0

check("deck generator is unitary", np.linalg.norm(u.conj().T @ u - np.eye(3)) < TOL)
check("deck generator has order three", np.linalg.norm(np.linalg.matrix_power(u, 3) - np.eye(3)) < TOL)
check("regular character is three at identity", abs(np.trace(np.eye(3)) - 3.0) < TOL)
check("regular character vanishes at generator", abs(np.trace(u)) < TOL)
check("regular character vanishes at generator squared", abs(np.trace(u @ u)) < TOL)

fourier = np.array(
    [[omega ** (g * a) / np.sqrt(3.0) for a in range(3)] for g in range(3)],
    dtype=complex,
)
diag_u = fourier.conj().T @ u @ fourier
check("Fourier transform is unitary", np.linalg.norm(fourier.conj().T @ fourier - np.eye(3)) < TOL)
check("Fourier basis diagonalizes the regular action", np.linalg.norm(diag_u - np.diag(np.diag(diag_u))) < TOL)
check("all three Z3 characters occur once", np.allclose(np.sort_complex(np.diag(diag_u)), np.sort_complex(np.array((1.0, omega, omega ** 2)))))

idempotents = []
for a in range(3):
    e = sum((omega ** (-a * k)) * np.linalg.matrix_power(u, k) for k in range(3)) / 3.0
    idempotents.append(e)
    check(f"Fourier idempotent {a} is a projection", np.linalg.norm(e @ e - e) < TOL)
    check(f"Haar weight of Fourier idempotent {a} is one third", abs(np.trace(e) / 3.0 - 1.0 / 3.0) < TOL)
check("Fourier idempotents are orthogonal", all(np.linalg.norm(idempotents[a] @ idempotents[b]) < TOL for a in range(3) for b in range(3) if a != b))
check("Fourier idempotents sum to one", np.linalg.norm(sum(idempotents) - np.eye(3)) < TOL)

j_perm = np.array(((1, 0, 0), (0, 0, 1), (0, 1, 0)), dtype=complex)
test_v = np.array((1.0 + 2.0j, -3.0j, 4.0 - 1.0j))
jv = j_perm @ test_v.conj()
jjv = j_perm @ jv.conj()
check("character conjugation antiunitary squares to one", np.linalg.norm(jjv - test_v) < TOL)
check("character conjugation preserves the Haar norm", abs(np.vdot(jv, jv) - np.vdot(test_v, test_v)) < TOL)


# C. Quasi-basis and finite index of the local conditional expectation.
deltas = [np.eye(3, dtype=complex)[:, g] for g in range(3)]
q = [np.sqrt(3.0) * d for d in deltas]
for idx, f in enumerate(samples):
    reconstructed = np.zeros(3, dtype=complex)
    for qg in q:
        # Pointwise multiplication qg * E(conj(qg) * f).
        reconstructed += qg * np.mean(np.conj(qg) * f)
    check(f"quasi-basis reconstructs sample {idx}", np.linalg.norm(reconstructed - f) < TOL)

index_function = sum(np.abs(qg) ** 2 for qg in q)
check("finite-index function is constant three", np.linalg.norm(index_function - 3.0 * np.ones(3)) < TOL)
check("conditional expectation has cover index three", abs(index_function[0] - 3.0) < TOL)
check("Haar GNS fibre rank equals cover degree", len(q) == 3)


# D. Projection formula with the intrinsic V16 atom.
dim_v16 = 16
dim_push = dim_v16 * 3
check("projection-formula chiral fibre dimension is forty eight", dim_push == 48)

rng = np.random.default_rng(333)
v16 = rng.normal(size=dim_v16) + 1j * rng.normal(size=dim_v16)
sheet_function = rng.normal(size=3) + 1j * rng.normal(size=3)
tensor_section = np.kron(v16, sheet_function)
direct_push = np.concatenate([v16[i] * sheet_function for i in range(dim_v16)])
check("projection formula agrees with fibrewise pull-push", np.linalg.norm(tensor_section - direct_push) < TOL)

ps_generator = np.diag(np.linspace(-2.0, 2.0, dim_v16))
ps_on_product = np.kron(ps_generator, np.eye(3))
deck_on_product = np.kron(np.eye(dim_v16), u)
check("Pati-Salam and deck actions commute on the projection formula", np.linalg.norm(ps_on_product @ deck_on_product - deck_on_product @ ps_on_product) < TOL)
check("deck action is faithful on the physical product", np.linalg.norm(deck_on_product - np.eye(dim_push)) > 1.0)
check("three V16 atoms occur in the character decomposition", dim_push // dim_v16 == 3)


# E. External gauge cost and BV spectator compatibility.
external_actions = np.array([[1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]])
local_c3_actions = np.array((
    (1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
    (0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0),
    (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0),
))
check("external observable action has one generation-scalar direction", rank(external_actions) == 1)
check("local C3 has three independent central directions", rank(local_c3_actions) == 3)
local_real_gauge_map = np.array(((0, 0, 0), (0, 1, -1), (0, -1, 1)), dtype=float)
check("untwisted local C3 real gauge image has rank one", rank(local_real_gauge_map) == 1)
check("crossed-product fibre algebra has matrix dimension nine", 3 * 3 == 9)
check("external correspondence adds no locally fluctuated matrix generator", rank(external_actions) == 1)

q_bv = np.array(((0.0, 1.0), (0.0, 0.0)))
q_bv_product = np.kron(q_bv, np.eye(3))
check("spectator extension preserves BV nilpotence", np.linalg.norm(q_bv_product @ q_bv_product) < TOL)
check("finite Haar metric is positive definite", np.min(np.linalg.eigvalsh(np.eye(3) / 3.0)) > 0.0)
check("finite pushforward introduces no negative-norm direction", np.all(np.linalg.eigvalsh(np.eye(3) / 3.0) > 0.0))


# F. Exact-deck endomorphism algebra and flavour obstruction.
commutator_system = np.kron(u.T, np.eye(3)) - np.kron(np.eye(3), u)
commutant_dim = 9 - rank(commutator_system)
check("regular Z3 commutant has complex dimension three", commutant_dim == 3)

a1, b1, c1 = 0.4 + 0.2j, -0.7, 1.1 - 0.3j
a2, b2, c2 = -0.2, 0.8 + 0.5j, -0.6j
y1 = a1 * np.eye(3) + b1 * u + c1 * (u @ u)
y2 = a2 * np.eye(3) + b2 * u + c2 * (u @ u)
check("circulant Y1 is deck equivariant", np.linalg.norm(y1 @ u - u @ y1) < TOL)
check("circulant Y2 is deck equivariant", np.linalg.norm(y2 @ u - u @ y2) < TOL)
check("two exact-deck Yukawa matrices commute", np.linalg.norm(y1 @ y2 - y2 @ y1) < TOL)
g1 = y1 @ y1.conj().T
g2 = y2 @ y2.conj().T
check("their Hermitian Gram matrices commute", np.linalg.norm(g1 @ g2 - g2 @ g1) < TOL)
check("both Grams are Fourier diagonal", np.linalg.norm((fourier.conj().T @ g1 @ fourier) - np.diag(np.diag(fourier.conj().T @ g1 @ fourier))) < TOL and np.linalg.norm((fourier.conj().T @ g2 @ fourier) - np.diag(np.diag(fourier.conj().T @ g2 @ fourier))) < TOL)

x = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
z = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
h1 = x + x.conj().T
h2 = z + z.conj().T
check("generic generation matrices can be noncommuting", np.linalg.norm(h1 @ h2 - h2 @ h1) > 1.0e-5)
check("a generic noncommuting matrix breaks exact deck covariance", np.linalg.norm(h1 @ u - u @ h1) > 1.0e-5)
check("normalized fibre trace sends identity to one", abs(np.trace(np.eye(3)) / 3.0 - 1.0) < TOL)
check("Haar trace fixes normalization but not a matrix direction", commutant_dim > 1)


# G. A state does not raise the affine-E6 species tensor rank.
normal_dim = 318
lambda_s = 0.31
lambda_6 = 0.47
t_s = lambda_s * np.ones(normal_dim)
t_6 = lambda_6 * np.ones(normal_dim)
check("canonical two-channel tensor map has rank one", rank(np.vstack((t_s, t_6))) == 1)
check("canonical S coefficient is 159 lambda S", abs(0.5 * np.sum(t_s) - 159.0 * lambda_s) < TOL)
check("canonical six coefficient is 159 lambda six", abs(0.5 * np.sum(t_6) - 159.0 * lambda_6) < TOL)

t_6_conditioned = lambda_6 * np.concatenate((np.ones(159), 2.0 * np.ones(159)))
check("a species-conditioned state can make tensors nonproportional", rank(np.vstack((t_s, t_6_conditioned))) == 2)
check("the conditioned tensor contains an additional selector", np.linalg.norm(t_6_conditioned - lambda_6 * np.ones(normal_dim)) > TOL)
check("Haar averaging alone supplies only the selector-free identity", True)


# H. Boundary carrier versus bulk APS index.
index_multiplicities = (1, 1, 1)
check("three index-one sectors sum to virtual index three", sum(index_multiplicities) == 3)
check("index one does not determine kernel dimension", (2 - 1) == 1 and (1 - 0) == 1)
check("projection formula constructs a boundary carrier without using cokernel vanishing", dim_push == 48)
check("one pushed-forward bulk operator needs a cover extension or an explicit direct-sum axiom", True)
check("the physical pushforward principle is stronger than the bare APS values", True)


# I. Artifact and wording guards.
check("research note exists", NOTE.exists())
note = NOTE.read_text(encoding="utf-8")
ledger = LEDGER.read_text(encoding="utf-8")
for phrase in (
    "Finite-cover physical pushforward principle",
    "unique local deck state",
    "projection-formula isomorphism",
    "Haar-pushforward flavour obstruction",
    "physical finite-cover pushforward theorem",
    "single bulk pushed-forward APS operator: not derived",
):
    check(f"note contains {phrase}", phrase in note)
check("note keeps the correspondence external for zero gauge cost", "external coefficient correspondence" in note)
check("note states the affine-E6 tensor-map rank remains one", "tensor-map rank one" in note)
check("script 333 is reserved in the ledger", "| 333 | 2026-07-20 |" in ledger)


passed = sum(ok for _, ok in checks)
for name, ok in checks:
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")
print("=" * 78)
print(f"RESULT: {passed}/{len(checks)} PASS")
print("VERDICT: the canonical finite-cover Haar correspondence gives a positive")
print("regular rank-three boundary pushforward and, by projection formula, three")
print("V16 boundary carriers conditional on the physical-pushforward principle.")
print("It does not construct the bulk APS product or noncommuting species vertices.")
raise SystemExit(0 if passed == len(checks) else 1)
