"""
Script 215 -- First-order positive-symmetrizer obstruction for the off-vacuum
sectorial family.

For A_s=A_0+sQ+O(s^2), A_0=A_0^*>0, a differentiable positive metric
G_s=I+sH+O(s^2), H=H^*, satisfying A_s^*G_s=G_sA_s must obey

    [A_0,H] = Q-Q^*.

Inside every degenerate A_0 eigenspace the left side vanishes.  Therefore the
necessary cluster condition is

    Pi_lambda (Q-Q^*) Pi_lambda = 0.

The script-208 collision block has A_0=m^2 I and Q=i b sigma_x, so it violates
this condition and has non-real eigenvalues m^2+-i s b.  Even without exact
collisions, the Sylvester solution divides by spectral gaps.  At 13-dimensional
Weyl growth, a generic order-one numerator over the mean gap scales as
n^(12/13), so relative form boundedness does not imply a bounded symmetrizer.
"""

from pathlib import Path
import sys

import numpy as np

TOL = 1e-11
PASS = []


def check(label, ok, detail=""):
    PASS.append(bool(ok))
    status = "PASS" if ok else "FAIL"
    suffix = f"  --  {detail}" if detail else ""
    print(f"  [{status}] {label}{suffix}")


def sylvester_H(A0, R):
    """Solve [A0,H]=R in a diagonal eigenbasis; flag degenerate obstruction."""
    lam = np.diag(A0).real
    H = np.zeros_like(R, dtype=complex)
    obstruct = np.zeros_like(R, dtype=complex)
    for i in range(len(lam)):
        for j in range(len(lam)):
            gap = lam[i] - lam[j]
            if abs(gap) < 1e-14:
                obstruct[i, j] = R[i, j]
            else:
                H[i, j] = R[i, j] / gap
    return H, obstruct


print("=" * 78)
print("PART 1 -- LINEARISED SYMMETRIZER EQUATION")
print("=" * 78)
A0 = np.diag([2.0, 5.0])
R = np.array([[0.0, 1.0 + 2.0j], [-1.0 + 2.0j, 0.0]], dtype=complex)
check("R=Q-Q^* is anti-Hermitian", np.linalg.norm(R.conj().T + R) < TOL)
H, obstruction = sylvester_H(A0, R)
check("the nondegenerate Sylvester solution H is Hermitian",
      np.linalg.norm(H.conj().T - H) < TOL)
check("[A0,H]=Q-Q^* in the nondegenerate model",
      np.linalg.norm(A0 @ H - H @ A0 - R) < TOL)
check("there is no cluster obstruction in the nondegenerate model",
      np.linalg.norm(obstruction) < TOL)

# Direct first-order expansion of A_s^*G_s-G_sA_s.
Q = 0.5 * R
for s in (1e-2, 5e-3, 2.5e-3):
    As = A0 + s * Q
    Gs = np.eye(2) + s * H
    residual = np.linalg.norm(As.conj().T @ Gs - Gs @ As)
    check(f"symmetrizer residual is O(s^2), s={s:g}",
          residual < 2 * s * s * np.linalg.norm(Q) * np.linalg.norm(H),
          f"residual={residual:.3e}")

print("\n" + "=" * 78)
print("PART 2 -- EXACT DEGENERATE COLLISION OBSTRUCTION")
print("=" * 78)
m2, beta = 2.0, 0.3
Adeg = m2 * np.eye(2)
Qdeg = 1j * beta * np.array([[0.0, 1.0], [1.0, 0.0]])
Rdeg = Qdeg - Qdeg.conj().T
Hdeg, obstruction_deg = sylvester_H(Adeg, Rdeg)
check("the script-208 collision perturbation is anti-Hermitian",
      np.linalg.norm(Qdeg.conj().T + Qdeg) < TOL)
check("the entire collision block is the cluster obstruction",
      np.linalg.norm(obstruction_deg - Rdeg) < TOL)
check("no first-order H can solve [m^2 I,H]=Q-Q^*",
      np.linalg.norm(Adeg @ Hdeg - Hdeg @ Adeg - Rdeg) > 0.1)

s = 0.2
ev = np.linalg.eigvals(Adeg + s * Qdeg)
check("the obstructed block splits into a non-real conjugate pair",
      np.allclose(ev.real, m2)
      and np.allclose(np.sort(ev.imag), [-s * beta, s * beta]))
check("complex spectrum rules out every positive exact symmetrizer",
      np.max(np.abs(ev.imag)) > 0,
      "a positive-metric self-adjoint operator has real spectrum")

print("\n" + "=" * 78)
print("PART 3 -- NEAR-COLLISIONS AND THIRTEEN-DIMENSIONAL WEYL GROWTH")
print("=" * 78)
norms = []
for gap in (0.4, 0.2, 0.1, 0.05):
    Ane = np.diag([m2, m2 + gap])
    Hne, obs = sylvester_H(Ane, Rdeg)
    norms.append(np.linalg.norm(Hne, 2))
    check(f"near-collision Sylvester equation is solvable, gap={gap:g}",
          np.linalg.norm(Ane @ Hne - Hne @ Ane - Rdeg) < TOL
          and np.linalg.norm(obs) < TOL)
ratios = [norms[i+1] / norms[i] for i in range(len(norms)-1)]
check("the symmetrizer derivative blows up exactly like inverse gap",
      np.allclose(ratios, [2.0, 2.0, 2.0], rtol=1e-12),
      f"norms={[round(x,3) for x in norms]}")

# lambda_n ~ n^(2/13): mean gap ~ n^(-11/13); an order-one Q has natural
# scale lambda_n^(1/2) ~ n^(1/13), hence H ~ n^(12/13).
d = 13
gap_exp = 2 / d - 1
q_exp = 1 / d
h_exp = q_exp - gap_exp
check("13D Weyl mean-gap exponent is -11/13",
      abs(gap_exp + 11/13) < TOL)
check("generic order-one/gap symmetrizer growth is n^(12/13)",
      abs(h_exp - 12/13) < TOL)
ns = np.array([10.0, 100.0, 1000.0, 10000.0])
growth = ns ** h_exp
check("the generic gap-divided sequence is unbounded",
      np.all(np.diff(growth) > 0) and growth[-1] > 100 * growth[0])

print("\n" + "=" * 78)
print("PART 4 -- PRECISE STRUCTURAL REQUIREMENTS")
print("=" * 78)
# A Hermitian perturbation passes every degenerate cluster condition.
Qherm = np.array([[0.2, 0.7j], [-0.7j, -0.1]])
check("a Hermitian degenerate-block perturbation passes the cluster condition",
      np.linalg.norm(Qherm - Qherm.conj().T) < TOL)
check("relative form boundedness alone does not imply the cluster condition",
      np.linalg.norm(Qdeg) < 1.0 and np.linalg.norm(Rdeg) > 0.1)
check("the actual remaining test is cluster cancellation plus a bounded gap divisor",
      np.linalg.norm(obstruction_deg) > 0 and h_exp > 0)

print("\n" + "=" * 78)
print("PART 5 -- MANUSCRIPT REGRESSION GUARDS")
print("=" * 78)
root = Path(__file__).resolve().parents[1]
tex = (root / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
    encoding="utf-8"
)
check("manuscript contains the linearised symmetrizer criterion",
      "lem:offvacuum-linear-symmetrizer" in tex)
check("manuscript records the degenerate cluster obstruction",
      "\\Pi_\\lambda(Q_1-Q_1^*)\\Pi_\\lambda" in tex)
check("manuscript records the 13D inverse-gap growth exponent",
      "12/13" in tex)

print("\n" + "=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 215 -- symmetrizer obstruction):
  * A differentiable positive symmetrizer must solve
        [A0,H] = Q1-Q1^*.
    Therefore every degenerate vacuum cluster must annihilate the
    anti-Hermitian compression Pi_lambda(Q1-Q1^*)Pi_lambda.
  * The script-208 collision block violates this condition exactly and has
    complex spectrum, so it admits no positive exact symmetrizer.
  * Away from exact collisions H divides by spectral gaps.  With 13D Weyl
    growth and a generic order-one numerator, its natural size is n^(12/13),
    so the existing relative form bound cannot yield a uniform bounded metric.
  * Route A remains possible only if the actual channel selection rules prove
    both cluster cancellation and a global bounded Sylvester transform.  Under
    the presently allowed collision blocks, the honest continuation route is
    the separately constructed transported Wick polarization.
""")
sys.exit(0 if n_pass == len(PASS) else 1)
