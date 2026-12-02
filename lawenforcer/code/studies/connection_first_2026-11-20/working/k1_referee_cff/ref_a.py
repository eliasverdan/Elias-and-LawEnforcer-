"""Referee K1, claim (a): the CDJM coupling for G = SU(2).  Run: py -3.11 ref_a.py > out_a.txt
EXPECTATIONS (written before the first run)
 a1 vacuum B = Sigma: 12 x 8 constraint matrix (hmm: 3*4*2 = 24 rows, of which 16 independent spin-3/2 x 3-form
    equations) has rank 6, kernel 2; restricted kinetic symbol has |det| proportional to k^2.  One orientation of
    (t_i vs Sigma^i) only: with the anti-self-dual forms in place of Sigma the kernel should still be 2 (the
    constraint does not know the orientation) -- no firm expectation.
 a2 B = Sigma(e): kernel 2, cone = metric of e = Urbantke metric.
 a3 B = b Sigma(e), b generic GL(3): kernel 0.  b in SO(3): kernel 2.  b = 1 + eps s (s symmetric traceless):
    the two smallest singular values scale like eps^1 (first-order removal).
 a4 ALTERNATIVE (referee's): normalise Bt = X^{-1/2} B, X^{ij} = B^i ^ B^j (positive definite near the vacuum).
    Bt is simple for EVERY non-degenerate triple, so the CDJM constraint on Bt has kernel 2 and the cone is the
    Urbantke cone of B.  Expect kernel 2 exactly for b Sigma(e) and for a generic triple of 18 components.
    If so, non-simplicity removes the fermion only for the polynomial constraint, not in principle.
"""
import numpy as np
from ref_common import *

rng = np.random.default_rng(777001)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]])
s3 = np.diag([1.0 + 0j, -1.0])
t = [-0.5j * s1, -0.5j * s2, -0.5j * s3]
print("su(2): [t1,t2]=t3:", np.allclose(t[0] @ t[1] - t[1] @ t[0], t[2]),
      "  t_i t_i = -3/4:", np.allclose(sum(x @ x for x in t), -0.75 * np.eye(2)))


def report(label, B, Bkin=None, gmet=None):
    C = literal(B, t)
    s = svals(C)
    nul = int((s < 1e-9 * s[0]).sum())
    line = "  %-52s rank %d  kernel %d  smallest sv %.2e %.2e" % (label, len(s) - nul, nul, s[-2], s[-1])
    if nul == 2 and gmet is not None:
        N, _ = kernel(C, 2)
        line += "  cone spread %.1e" % cone_ratio(B if Bkin is None else Bkin, t, N, gmet, rng)
    print(line)
    return nul


print("a1")
report("vacuum, self-dual Sigma", SD, gmet=np.eye(4))
report("vacuum, anti-self-dual forms in place of Sigma", ASD, gmet=np.eye(4))
print("a2")
e = np.eye(4) + 0.4 * rng.normal(size=(4, 4))
Be = sigma_of(e)
g_e = e.T @ e
gu = urbantke(Be)
print("  Urbantke(Sigma(e)) proportional to e^T e: spread of ratio %.1e" % np.ptp(gu / g_e / (gu[0, 0] / g_e[0, 0])))
report("B = Sigma(e)", Be, gmet=g_e)
print("a3")
b = np.eye(3) + 0.4 * rng.normal(size=(3, 3))
Bb = np.einsum('ij,jmn->imn', b, Be)
report("B = b Sigma(e), b generic", Bb)
a = rng.normal(size=(3, 3)); O = expm_sym(np.zeros((3, 3)))  # placeholder identity
w = rng.normal(size=3)
A = np.einsum('ijk,k->ij', E3, w)
O = np.real(expm_ah(A.astype(complex)))
report("B = O Sigma(e), O in SO(3) (gauge rotation)", np.einsum('ij,jmn->imn', O, Be), gmet=g_e)
s = rng.normal(size=(3, 3)); s = s + s.T; s -= np.trace(s) / 3 * np.eye(3); s /= np.linalg.norm(s)
for eps in (1e-2, 1e-3, 1e-4):
    sv = svals(literal(np.einsum('ij,jmn->imn', np.eye(3) + eps * s, SD), t))
    print("  b = 1 + eps s, eps = %.0e: two smallest sv / eps = %.4f %.4f" % (eps, sv[-2] / eps, sv[-1] / eps))
hh = rng.normal(size=(4, 4)); hh /= np.linalg.norm(hh)
for eps in (1e-2, 1e-3):
    sv = svals(literal(sigma_of(np.eye(4) + eps * hh), t))
    print("  B = Sigma(1 + eps h), eps = %.0e: two smallest sv = %.1e %.1e (exact metric direction)" % (eps, sv[-2], sv[-1]))
print("a4  ALTERNATIVE: Bt = X^{-1/2} B")
for label, B in (("b Sigma(e)", Bb),
                 ("generic triple, Sigma + 0.25 random (18 comps)", SD + 0.25 * (lambda r: r - r.transpose(0, 2, 1))(rng.normal(size=(3, 4, 4)))),
                 ("generic triple, Sigma + 0.6 random", SD + 0.6 * (lambda r: r - r.transpose(0, 2, 1))(rng.normal(size=(3, 4, 4))))):
    X = wedge(B, B)
    ev = np.linalg.eigvalsh(X)
    if ev.min() <= 0:
        print("  %-40s X not positive definite (eigs %s): skipped" % (label, np.round(ev, 3)))
        continue
    Bt = np.einsum('ij,jmn->imn', psd_invsqrt(X), B)
    Xt = wedge(Bt, Bt)
    gB = urbantke(B)
    gB = gB * np.sign(gB[0, 0])
    print("  %-50s X eigs %s ; Bt simple: |Xt - 1| = %.1e ; Urbantke(B) definite: %s"
          % (label, np.round(ev, 3), np.abs(Xt - np.eye(3)).max(), np.all(np.linalg.eigvalsh(gB) > 0)))
    report("    literal constraint on B itself", B)
    report("    literal constraint on Bt, kinetic term with Bt", Bt, gmet=gB)
