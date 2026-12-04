"""Mass rules on the ladder and the colour-only rule (NOTE.md sections 2-4; 8 Oct 2026).

Exact rational arithmetic (minrep_common.py), except E, which is linear algebra in numpy.
  A  K-Casimirs on the rungs, from sphere Laplacian eigenvalues: C_p(rung n) = n(n+p-2), C_q = b(b+q-2),
     b = n + (p-q)/2.
  B  Raising and lowering strengths R(n) = sum_ij ||X+ f||^2 / ||f||^2 and L(n) = sum_ij ||X- f||^2 / ||f||^2 in
     the invariant norm.
     - Closed forms: R(n) = (w_{n+1}/w_n)(n+p-2)(b+q-2) and L(n) = (w_{n-1}/w_n) n b, with w_n = n + (p-2)/2.
     - Casimir check: C_p + C_q - (R + L) must be the same on every rung.
     - Control: O(4,2), the massless scalar of the 4D conformal group, must give Delta(Delta-4) = -3.
  C  The quadratic mass rules on the (6,4) ladder; the colour-only rule and its equivalent forms.
  D  Which rungs can couple to two families: weights of 16 x 16 and 16 x 16bar under (T3L, T3R).
  E  The Goldstone coset inside so(6,4).
     - so(6,4) has no (1,2,2) piece: the so(6)-fixed part is so(4), whose so(4) Casimir is 4 (adjoint), not 3
       (vector).
     - su(3) in so(6) fixes no vector of R^6, so choosing a fifth direction e in V+ breaks SU(3)_c.
"""
import pathlib
import random
import sys

sys.stdout.reconfigure(newline="\n")
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from fractions import Fraction as Fr  # noqa: E402
from itertools import product  # noqa: E402

import numpy as np  # noqa: E402

from minrep_common import (boost_terms, harmonic_basis, padd, pdiff, rand_comb, sinner,  # noqa: E402
                           terms_norm2, terms_proj_norm2)

rng = random.Random(11)
ALL_OK = True


def check(cond, label):
    global ALL_OK
    ALL_OK &= bool(cond)
    return f"{label}: {'ok' if cond else 'FAIL'}"


def sphere_casimir(h, a, m):
    """<-Laplacian_S h, h>/<h,h> from |grad_S h|^2 = |grad h|^2 - a^2 h^2 on the unit sphere (Euler)."""
    grad2 = sum((sinner(pdiff(h, i), pdiff(h, i)) for i in range(m)), Fr(0))
    return (grad2 - a * a * sinner(h, h)) / sinner(h, h)


def ladder(p, q, nmax, label):
    s = (p - q) // 2
    d = -(p + q - 4) // 2
    w = lambda n: Fr(2 * n + p - 2, 2)  # noqa: E731
    print(f"\n=== {label}: O({p},{q}), rungs H^n(R^{p}) x H^(n+{s})(R^{q}), d = {d}, weight w_n = n + {Fr(p - 2, 2)} ===")
    consts = []
    for n in range(nmax + 1):
        b = n + s
        h = rand_comb(harmonic_basis(n, p), rng)
        k = rand_comb(harmonic_basis(b, q), rng)
        Cp, Cq = sphere_casimir(h, n, p), sphere_casimir(k, b, q)
        f2 = sinner(h, h) * sinner(k, k)
        R = L = Fr(0)
        for i, j in product(range(p), range(q)):
            T = boost_terms(h, n, k, b, i, j, d)
            tot = terms_norm2(T)
            down = terms_proj_norm2(T, n - 1, b - 1, p, q) if n >= 1 else Fr(0)
            up = tot - down                      # no leakage (minrep_check.py C1), K-types L2-orthogonal
            R += w(n + 1) / w(n) * up / f2
            if n >= 1:
                L += w(n - 1) / w(n) * down / f2
        R_cf = w(n + 1) / w(n) * (n + p - 2) * (b + q - 2)
        L_cf = w(n - 1) / w(n) * n * b
        const = Cp + Cq - (R + L)
        consts.append(const)
        print(f"  rung {n}: C_SO{p} = {Cp} (n(n+{p - 2}) = {n * (n + p - 2)}), C_SO{q} = {Cq} (b(b+{q - 2}) = {b * (b + q - 2)})")
        print(f"          R = {R} [{check(R == R_cf, 'closed form')}],  L = {L} [{check(L == L_cf, 'closed form')}],"
              f"  C_SO{p} + C_SO{q} - (R + L) = {const}")
    print("  " + check(len(set(consts)) == 1, f"Casimir constant on all rungs ({consts[0]})"))
    return consts[0]


print("A/B  Casimirs, raising/lowering strengths and the Casimir constant")
c42 = ladder(4, 2, 3, "Control (4D conformal group, massless scalar)")
print("  " + check(c42 == -3, "control equals Delta(Delta-4) = -3 at Delta = 1"))
c64 = ladder(6, 4, 3, "The fibre's frame group")
print("  " + check(c64 == Fr(-(10 * 6), 4), "(6,4) constant equals -N(N-4)/4 at N = 10, the same formula as the "
                   "control at N = 6"))

print("\nC  Quadratic mass rules on the (6,4) ladder (lambda = n + 2)")
print("  rung  C_SU4~C_SO6=n(n+4)  C_SO4=(n+1)(n+3)  C_L=C_R=C_SO4/4  lambda^2  "
      "A=0: m ~ lambda   colour-only: m ~ sqrt(n(n+4))")
for n in range(5):
    lam = n + 2
    c6, c4 = n * (n + 4), (n + 1) * (n + 3)
    print(f"  {n:4d}  {c6:18d}  {c4:16d}  {Fr(c4, 4)!s:>15}  {lam * lam:8d}  {lam:15d}"
          f"   {np.sqrt(c6):.3f}")
    ALL_OK &= (c6 == lam * lam - 4) and (c4 == lam * lam - 1)
print("  On the ladder C_SO6 = lambda^2 - 4 and C_SO4 = lambda^2 - 1: any quadratic rule is m^2 = A + B lambda^2.")
print("  A = 0: m_1/m_0 = 3/2 (sextet at 1.5 x the Higgs-rung mass). Light Higgs rung: A = -4B, m^2 = B n(n+4).")
print("  Colour-only = (weak-sphere Laplacian - 3): l(l+2) - 3 = (l-1)(l+3), zero only at l = 1:",
      check(all(l * (l + 2) - 3 == (l - 1) * (l + 3) for l in range(10))
            and [l for l in range(10) if (l - 1) * (l + 3) == 0] == [1], "identity"))

print("\nD  Which rungs can couple to two families (weights (T3L, T3R))")
half = Fr(1, 2)
fam = [(t, Fr(0)) for t in (half, -half)] * 4 + [(Fr(0), t) for t in (half, -half)] * 4   # (4,2,1) + (4bar,1,2)
fambar = [(-x, -y) for x, y in fam]
for name, other in (("16 x 16", fam), ("16 x 16bar", fambar)):
    ws = [(a1 + a2, b1 + b2) for (a1, b1) in fam for (a2, b2) in other]
    both = [wt for wt in ws if abs(wt[0]) >= 1 and abs(wt[1]) >= 1]
    has122 = any(abs(wt[0]) == half and abs(wt[1]) == half for wt in ws)
    print(f"  {name}: {len(ws)} states; states with |T3L| >= 1 and |T3R| >= 1: {len(both)};"
          f" (1/2,1/2)-type weights present: {has122}")
    ALL_OK &= (not both) and has122
print("  Rung n >= 1 has j_L = j_R = (n+1)/2 >= 1, so it needs a weight with |T3L| = |T3R| = 1: absent.")
print("  Only rung 0, the (1,2,2), can have a Yukawa coupling to two families.")

print("\nE  The Goldstone coset inside so(6,4)")
N = 10
eta = np.diag([1.0] * 6 + [-1.0] * 4)


def gen(A, B):
    M = np.zeros((N, N))
    M[A, B], M[B, A] = 1.0, -1.0
    return M @ eta                       # M^T eta + eta M = 0


basis = [gen(A, B) for A in range(N) for B in range(A + 1, N)]
so6 = [gen(A, B) for A in range(6) for B in range(A + 1, 6)]
so4 = [gen(A, B) for A in range(6, N) for B in range(A + 1, N)]
cons = []
for Y in so6:
    cons.append(np.array([(Y @ X - X @ Y).flatten() for X in basis]).T)
Cmat = np.vstack(cons)
_, sv, vt = np.linalg.svd(Cmat)
fixed = vt[np.sum(sv > 1e-10):]
print(f"  dim of the so(6)-fixed part of so(6,4): {fixed.shape[0]} (expected 6 = so(4))")
fixed_mats = [sum(c * X for c, X in zip(v, basis)) for v in fixed]
B = np.array([F.flatten() for F in fixed_mats]).T
cas = np.zeros((len(fixed_mats), len(fixed_mats)))
for Y in so4:
    adY = np.array([np.linalg.lstsq(B, (Y @ F - F @ Y).flatten(), rcond=None)[0] for F in fixed_mats]).T
    cas += adY @ adY
ev = np.sort(np.linalg.eigvals(-cas).real)
print(f"  so(4) Casimir on it (vector normalisation: vector 3, adjoint 4): {np.round(ev, 6)}")
ALL_OK &= fixed.shape[0] == 6 and np.allclose(ev, 4.0)

J = np.zeros((6, 6))
for c in range(3):
    J[2 * c, 2 * c + 1], J[2 * c + 1, 2 * c] = -1.0, 1.0
so6_6 = [Y[:6, :6] for Y in so6]
Ccomm = np.array([(Y @ J - J @ Y).flatten() for Y in so6_6]).T
_, sv2, vt2 = np.linalg.svd(Ccomm)
u3 = [sum(c * Y for c, Y in zip(v, so6_6)) for v in vt2[np.sum(sv2 > 1e-10):]]
su3 = [X - np.trace(J @ X) / np.trace(J @ J) * J for X in u3]
rank_su3 = np.linalg.matrix_rank(np.array([X.flatten() for X in su3]), tol=1e-10)
stack = np.vstack(su3)
_, sv3, _ = np.linalg.svd(stack)
fixed_vecs = 6 - np.sum(sv3 > 1e-10)
print(f"  u(3) inside so(6): dim {len(u3)}; su(3): rank {rank_su3}; vectors of R^6 fixed by su(3): {fixed_vecs}")
ALL_OK &= len(u3) == 9 and rank_su3 == 8 and fixed_vecs == 0
print("  So any fifth direction e in V+ breaks SU(3)_c, and SO(1,4) inside SO(6,4) costs colour.")

print(f"\nRESULT: {'ALL CHECKS PASS' if ALL_OK else 'SOME CHECK FAILED'}")
