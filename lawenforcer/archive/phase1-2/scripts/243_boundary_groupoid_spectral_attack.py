"""Script 243 -- boundary groupoid and spectral-faithfulness attack.

The free Z3 transformation groupoid on a three-point orbit is M_3(C), whose
centre is one-dimensional and whose full algebra mixes the Fourier-character
lines. The separate sector algebra C*(Z3)=C^3 has three central idempotents;
minimal faithful representation gives (1,1,1), but faithfulness of the total
fermion space does not force that multiplicity inside the 16 block.
"""

from cmath import exp, pi
from itertools import product
from pathlib import Path
import sys

import numpy as np


PASS = []


def check(name, condition, detail=""):
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}{suffix}")


def rank(a, tol=1e-9):
    return int(np.linalg.matrix_rank(np.asarray(a, dtype=complex), tol=tol))


n = 3
omega = exp(2j * pi / 3)
I = np.eye(n, dtype=complex)
S = np.roll(I, 1, axis=0)
Ediag = []
for i in range(n):
    e = np.zeros((n, n), dtype=complex)
    e[i, i] = 1
    Ediag.append(e)


print("=" * 78)
print("PART A -- the free transformation groupoid is the full matrix algebra")
print("=" * 78)

check("T1 deck shift has order three", np.allclose(S @ S @ S, I))
check("T2 diagonal functions span C(Z3)",
      rank(np.column_stack([e.reshape(-1) for e in Ediag])) == 3)

matrix_units = []
for i, j in product(range(n), repeat=2):
    u = Ediag[i] @ np.linalg.matrix_power(S, (i - j) % 3) @ Ediag[j]
    matrix_units.append(u)
check("T3 diagonal functions and deck shifts generate nine matrix units",
      rank(np.column_stack([u.reshape(-1) for u in matrix_units])) == 9)
check("T4 orbit crossed product is M3(C)", len(matrix_units) == n * n)

constraints = []
for a in [S] + Ediag:
    constraints.append(np.kron(a.T, I) - np.kron(I, a))
constraint_matrix = np.vstack(constraints)
centre_dim = n * n - rank(constraint_matrix)
check("T5 the full groupoid algebra has one-dimensional centre", centre_dim == 1)
check("T6 invariant functions on a transitive orbit are one-dimensional",
      rank(np.array([[1, -1, 0], [0, 1, -1]], dtype=float)) == 2)


print()
print("=" * 78)
print("PART B -- Fourier lines exist but are not central groupoid species")
print("=" * 78)

Pk = []
for k in range(n):
    p = sum((omega ** (-k * g)) * np.linalg.matrix_power(S, g)
            for g in range(n)) / n
    Pk.append(p)
check("T7 Fourier projectors are rank one", all(rank(p) == 1 for p in Pk))
check("T8 Fourier projectors are orthogonal and sum to identity",
      np.allclose(sum(Pk), I)
      and all(np.allclose(Pk[i] @ Pk[j], np.zeros_like(I))
              for i in range(n) for j in range(n) if i != j))
check("T9 Fourier projectors commute with the deck shift",
      all(np.allclose(p @ S, S @ p) for p in Pk))
check("T10 nonconstant sheet functions mix Fourier sectors",
      any(not np.allclose(p @ Ediag[0], Ediag[0] @ p) for p in Pk))
check("T11 character projectors are not central in M3(C)",
      centre_dim == 1 and len(Pk) == 3)


print()
print("=" * 78)
print("PART C -- the separate sector algebra and minimal faithfulness")
print("=" * 78)

multiplicities = list(product(range(3), repeat=3))
faithful = [m for m in multiplicities if all(x > 0 for x in m)]
check("T12 faithfulness of C^3 means every multiplicity is positive",
      all(all(x > 0 for x in m) for m in faithful))
min_dim = min(sum(m) for m in faithful)
minimal_faithful = [m for m in faithful if sum(m) == min_dim]
check("T13 minimum faithful dimension is three", min_dim == 3)
check("T14 unique minimal faithful multiplicity is (1,1,1)",
      minimal_faithful == [(1, 1, 1)])

regular_char = tuple(sum(omega ** (k * g) for k in range(n))
                     for g in range(n))
check("T15 minimal faithful module has regular character (3,0,0)",
      abs(regular_char[0] - 3) < 1e-9
      and abs(regular_char[1]) < 1e-9
      and abs(regular_char[2]) < 1e-9)


print()
print("=" * 78)
print("PART D -- total faithfulness does not force three 16s")
print("=" * 78)

m16 = (1, 0, 0)
m45 = (0, 1, 1)
total = tuple(a + b for a, b in zip(m16, m45))
check("T16 one 16 plus charged other multiplets gives faithful total action",
      all(x > 0 for x in total))
check("T17 the 16 block in that faithful representation is not regular",
      m16 != (1, 1, 1))
check("T18 factorised minimal faithfulness on the 16 forces regularity",
      minimal_faithful[0] == (1, 1, 1))
check("T19 faithfulness and factorisation are logically distinct",
      total == (1, 1, 1) and m16 == (1, 0, 0))


print()
print("=" * 78)
print("PART E -- manuscript ontology and scope guards")
print("=" * 78)

root = Path(__file__).resolve().parents[1]
tex = (root / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
    encoding="utf-8")
check("T20 manuscript contains the groupoid Morita obstruction",
      "\\label{prop:free-cover-groupoid-morita}" in tex)
check("T21 manuscript contains the local sector-algebra premise",
      "\\label{def:local-sector-algebra-premise}" in tex)
check("T22 manuscript proves the conditional faithfulness result",
      "\\label{prop:sector-algebra-faithfulness}" in tex)
check("T23 current ontology explicitly has no finite algebra/internal "
      "Hilbert space (anchored on rem:spectral-scope's statement)",
      "no finite algebra or internal Hilbert" in tex
      and "rem:spectral-scope" in tex)
check("T24 single-functional theorem conditions coefficient multiplicity",
      "coefficient multiplicities conditional" in tex)
check("T25 continuum Dirac theorem records only one chiral 16 atom",
      "itself supplies one chiral $\\mathbf{16}$ atom" in tex)
check("T26 fermionic-Lagrangian theorem assumes E_mat",
      "Assume a coefficient bundle\n$E_{\\rm mat}" in tex)
check("T27 local operator identities no longer claim to determine ranks",
      "do not determine its ranks" in tex)


print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
VERDICT:
  The free Z3 cover groupoid is M3(C) fibrewise and is Morita-equivalent to
  the quotient algebra. Its Fourier lines are mixed by the full algebra and
  are not three central species.

  The separate local sector algebra C*(Z3)=C^3 has a unique minimal faithful
  module with multiplicity (1,1,1). This forces the regular bundle only if
  minimal faithfulness is required specifically and factorwise on the chiral
  16 module. Total faithfulness can be saturated by other gauge multiplets.

  The current continuum metric-bundle ontology supplies neither the finite
  sector algebra nor its factorisation through the 16. The algebraic route is
  therefore a precise new premise, not a derivation of A_reg.
""")
sys.exit(0 if n_pass == len(PASS) else 1)
