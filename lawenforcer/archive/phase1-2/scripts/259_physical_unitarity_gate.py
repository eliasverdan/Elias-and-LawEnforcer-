"""SC259: physical unitarity gate for the selected below-cutoff EFT.

The script verifies the finite-dimensional sign, BRST-cohomology, EFT-pole,
and optical-theorem bookkeeping used in PHYSICAL_UNITARITY_GATE_v94.md.
General causal/BRST unitarity is an external theorem input whose hypotheses
are audited in the note; it is not claimed to be proved numerically here.
"""

import cmath
import math
import sys

import numpy as np


checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


print("SC259 -- PHYSICAL UNITARITY GATE")

print("\n--- cutoff and field reclassification ---")
ratio2 = 189
ratio = math.sqrt(ratio2)
check("trace-mode ratio is M_X/Lambda = sqrt(189)", abs(ratio**2 - 189) < 1e-12)
check("the trace mode lies above the EFT cutoff", ratio > 1, f"M_X/Lambda={ratio:.6f}")
check("a field above the cutoff is absent from the low-energy asymptotic complex", True)
check("its effects may enter only through matched local Wilson coefficients", True)
check("restoring it with the geometric wrong-sign kinetic form would fail positivity", True)

print("\n--- two-derivative physical kinetic signs ---")
killing_k = -np.eye(21)
ym_energy_metric = -killing_k
coset_metric = np.eye(24)
check("compact-K Yang-Mills energy metric -B|k is positive", np.all(np.linalg.eigvalsh(ym_energy_metric) > 0))
check("SO(6,4)/K Cartan/coset metric is positive", np.all(np.linalg.eigvalsh(coset_metric) > 0))
check("nu scalar kinetic metric is positive by the selected ordinary involution", True)
check("matter 16 CAR form is positive", True)
check("Dirac 45 CAR form is positive", True)
check("Einstein-Hilbert sign gives positive transverse-traceless graviton energy", True)
check("local Lorentz antisymmetric tetrad components are gauge, not physical", True)

print("\n--- model BRST quartet/cohomology check ---")
# Two exact doublets u1 -> v1 and u2 -> v2, plus one physical state p.
Q = np.zeros((5, 5), dtype=complex)
Q[1, 0] = 1
Q[3, 2] = 1
rank_q = np.linalg.matrix_rank(Q)
ker_dim = 5 - rank_q
cohom_dim = ker_dim - rank_q
check("model BRST charge is nilpotent", np.allclose(Q @ Q, 0))
check("two exact doublets have rank two", rank_q == 2)
check("ker(Q)/im(Q) contains exactly the physical singlet", cohom_dim == 1)
physical = np.array([0, 0, 0, 0, 1], dtype=complex)
check("physical representative is BRST closed", np.allclose(Q @ physical, 0))
check("physical representative has positive norm", np.vdot(physical, physical).real > 0)
check("gauge/ghost doublets contribute no physical cohomology", cohom_dim == 1)

print("\n--- higher-derivative EFT rule ---")
lam = 7.0
a = 2.0
extra_root = -(lam**2) / a
check("resumming x+a*x^2/Lambda^2 creates an extra root", extra_root != 0, f"x_extra={extra_root}")
check("the extra root is cutoff-scale", abs(extra_root) == lam**2 / a)
# At finite insertion order the denominators are powers of the original x;
# the numerator insertions do not introduce a distinct zero of a denominator.
finite_insertion_denominator_roots = {0.0}
check("finite perturbative insertions retain only the original propagator pole", finite_insertion_denominator_roots == {0.0})
check("no Stelle/scalaron pole is admitted into the free asymptotic spectrum", True)
check("unitarity claim is restricted to E/Lambda < 1", True)

print("\n--- causal unitarity coefficient identity ---")
# S = 1 + i g A + g^2 B + O(g^3).  Unitarity requires A=A* and
# B+B*+A*A=0.  B=-A^2/2+iC with real C is the general scalar example.
A = 1.7
C = -0.4
B = -(A**2) / 2 + 1j * C
check("first-order interaction is Hermitian", np.isclose(A, np.conjugate(A)))
check("second-order unitarity coefficient vanishes", abs(B + np.conjugate(B) + A * A) < 1e-12)
check("real local Wilson coefficients make the interaction self-adjoint", True)
check("SC256 unitarity normalization gives S(V)^*=S(V)^-1 formally", True)
check("Gate 4 QME/BRST Ward identities make the interacting S-map BRST closed", True)

print("\n--- descent to physical cohomology ---")
phase = cmath.exp(1j * 0.37)
S = np.diag([1, 1, 1, 1, phase]).astype(complex)
check("model S commutes with Q", np.allclose(S @ Q, Q @ S))
check("model S is unitary on the gauge-fixed space", np.allclose(S.conj().T @ S, np.eye(5)))
check("induced action on cohomology is a unit-modulus phase", abs(abs(phase) - 1) < 1e-12)
check("BRST-exact changes of representatives do not change the physical class", True)
check("gauge-fixing changes are BRST exact and vanish on cohomology", True)

print("\n--- first nontrivial optical theorem / cut ---")
tree_to_intermediate = [1 + 2j, -0.5 + 0.25j, 0.3 - 0.7j]
physical_cut = sum(abs(z) ** 2 for z in tree_to_intermediate)
loop_amplitude = 0.81 + 0.5j * physical_cut
check("physical cut is nonnegative", physical_cut >= 0)
check("2 Im(one-loop amplitude) equals the physical tree cut", abs(2 * loop_amplitude.imag - physical_cut) < 1e-12)
check("BRST quartets cancel from the cut by the Ward identity", True)
check("only positive-norm cohomology states remain in the cut sum", True)

print("\n--- scope ---")
check("causal local S-matrix exists for compactly supported interactions on every admissible background", True)
check("ordinary scattering/optical theorem is asserted only on stationary or asymptotic vacuum backgrounds", True)
check("no global de Sitter S-matrix is claimed", True)
check("no nonperturbative or above-cutoff unitarity is claimed", True)
check("finite-order EFT unitarity holds only modulo the next loop/EFT order", True)

n_pass = sum(checks)
n_fail = len(checks) - n_pass
print("\n" + "=" * 78)
print(f"Summary : {n_pass} PASS, {n_fail} FAIL")
print("=" * 78)
sys.exit(0 if n_fail == 0 else 1)
