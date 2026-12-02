# ref_fact1.py - Referee of Scoping EMJ. Fact 1: even-even theorem, the three fibre signatures, D5's class,
# the tetrad end (10,0) and the Euclidean null degeneration.
import numpy as np
from ref_common import *

rng = np.random.default_rng(20261115)
np.set_printoptions(precision=4, suppress=True, linewidth=140)

print("=" * 100)
print("1a. DeWitt fibre signatures (own Gram matrices, Frobenius basis)")
print("=" * 100)
bases = {"Lorentzian (-+++)": ETA, "Lorentzian (+---)": -ETA, "Euclidean (++++)": np.eye(4),
         "split (--++)": np.diag([-1.0, -1, 1, 1]), "Lorentzian, random point": None}
for name, g in bases.items():
    if g is None:
        A = rng.normal(size=(4, 4)); g = A.T @ ETA @ A      # a generic Lorentzian metric
    print(f"  {name:28s} lam=-1/2: inertia {inertia(dewitt(g))}")
print("  lambda scan, Lorentzian / Euclidean / split base:")
for lam in (-1.0, -0.5, -0.3, -0.26, -0.25, -0.24, 0.0):
    print(f"    lam={lam:+.2f}: L {inertia(dewitt(ETA, lam))}  E {inertia(dewitt(np.eye(4), lam))}"
          f"  S {inertia(dewitt(np.diag([-1.0, -1, 1, 1]), lam))}")
ok = inertia(dewitt(ETA)) == (6, 4, 0) and inertia(dewitt(np.eye(4))) == (9, 1, 0) \
    and inertia(dewitt(np.diag([-1.0, -1, 1, 1]))) == (5, 5, 0)
chk("(6,4) / (9,1) / (5,5) at lam = -1/2", ok)
# the same signatures as real slices of one complex bilinear form (L, E, T slices of V_C over eta)
GLf = F.T @ GL_ @ F
chk("adapted basis is G-orthonormal, G = diag(1^6,(-1)^4)", np.linalg.norm(GLf - EPS) < 1e-12)
BE = np.hstack([np.eye(10)[:, :6], 1j * np.eye(10)[:, 6:9], np.eye(10)[:, 9:]])    # real basis of V_E (f-coords)
BT = np.hstack([np.eye(10)[:, :6], 1j * np.eye(10)[:, 6:]])                         # real basis of V_T
print(f"  slice inertias: L {inertia(EPS)}, E {inertia(np.real(BE.T @ EPS @ BE))}, T {inertia(np.real(BT.T @ EPS @ BT))}")
chk("E-slice real basis is c_E-real", np.linalg.norm(cE(BE) - BE) < 1e-12)
chk("T-slice real basis is c_T-real", np.linalg.norm(cT(BT) - BT) < 1e-12)

print("\n" + "=" * 100)
print("1b. Orthogonal complex structures on R^{p,q} (p+q = 10): LM search over J = B A, A antisymmetric")
print("    [A] proof of 'only if': B J = A is antisymmetric for orthogonal J; det J = det A/det B has sign (-1)^q")
print("        (det A = Pf(A)^2 > 0), while a real J with J^2 = -1 has det J = +1. So q is even, hence p is even.")
print("=" * 100)


def lm_search(p, q, starts=8, iters=250):
    n = p + q; B = np.diag([1.0] * p + [-1.0] * q)
    basis = []
    for i in range(n):
        for j in range(i + 1, n):
            E = np.zeros((n, n)); E[i, j] = 1; E[j, i] = -1; basis.append(E)
    best = np.inf
    for s in range(starts):
        a = rng.normal(size=len(basis))
        mu = 1e-2
        for it in range(iters):
            A = sum(c * E for c, E in zip(a, basis)); M = B @ A
            r = (M @ M + np.eye(n)).ravel()
            Jac = np.array([(B @ E @ M + M @ B @ E).ravel() for E in basis]).T
            H = Jac.T @ Jac; g = Jac.T @ r
            step = -np.linalg.solve(H + mu * np.eye(len(a)), g)
            a2 = a + step
            A2 = sum(c * E for c, E in zip(a2, basis)); M2 = B @ A2
            if np.linalg.norm(M2 @ M2 + np.eye(n)) < np.linalg.norm(r):
                a = a2; mu = max(mu / 3, 1e-12)
            else:
                mu *= 5
        A = sum(c * E for c, E in zip(a, basis)); M = B @ A
        best = min(best, np.linalg.norm(M @ M + np.eye(n)))
    return best


for (p, q) in [(10, 0), (8, 2), (6, 4), (9, 1), (7, 3), (5, 5)]:
    res = lm_search(p, q)
    print(f"  ({p},{q}): min ||J^2 + 1|| over orthogonal-type J = {res:.2e}   ({'exists' if res < 1e-8 else 'none found'})")

print("\n" + "=" * 100)
print("1c. The reference D5-class J (own pairing) and its four majorant-commuting classes")
print("=" * 100)
J = JREF
chk("J^2 = -1", np.linalg.norm(J @ J + np.eye(10)) < 1e-12)
chk("J orthogonal for G (6,4)", is_orth(J))
chk("[J, R] = 0 (majorant-commuting)", np.linalg.norm(J @ EPS - EPS @ J) < 1e-12)
JT = np.real(np.linalg.inv(BT) @ J @ BT)
chk("J preserves V_T and is orthogonal for the (10,0) form there", np.linalg.norm(JT.T @ JT - np.eye(10)) < 1e-12
    and np.linalg.norm(np.imag(np.linalg.inv(BT) @ J @ BT)) < 1e-12)
reps = {"J": J, "-J": -J, "R6 J R6": REFL6 @ J @ REFL6, "R4 J R4": REFL4 @ J @ REFL4,
        "-R6 J R6": -REFL6 @ J @ REFL6, "R6R4 J R4R6": REFL6 @ REFL4 @ J @ REFL4 @ REFL6}
for name, Jr in reps.items():
    W = plus_i_space(Jr); s = pure_spinor(W)
    print(f"  {name:12s}: pure spinor dim {s.shape[1]}, (CHI, C6, C4) = {classes(s[:, 0])},"
          f" real index L/T/E = {real_index(W, cL)}/{real_index(W, cT)}/{real_index(W, cE)}")
print("  [A] -J flips the V+ orientation (dim 6 = 2*3, odd) and keeps the V- one (dim 4 = 2*2): (C6,C4) -> (-C6,C4).")

print("\n" + "=" * 100)
print("1d. 200 random PS-conjugates K J K^-1 of each class; generic orthogonal J; generic pure spinors")
print("=" * 100)
okc = True; idx = set()
for name, Jr in [("J", J), ("R4 J R4", REFL4 @ J @ REFL4)]:
    cl0 = classes(pure_spinor(plus_i_space(Jr))[:, 0])
    for _ in range(200):
        K = rand_K(rng); Jk = K @ Jr @ K.T
        W = plus_i_space(Jk); s = pure_spinor(W)[:, 0]
        okc &= classes(s) == cl0
        idx.add((real_index(W, cL), real_index(W, cT), real_index(W, cE)))
chk("PS-conjugates keep the (CHI,C6,C4) block of their class", okc)
print(f"  real index (L,T,E) over PS-conjugates: {sorted(idx)}")


def rand_so64(rng, scale=0.7):
    A = rand_so(6, rng, scale); D = rand_so(4, rng, scale); Bm = rng.normal(size=(6, 4)) * scale
    X = np.zeros((10, 10)); X[:6, :6] = A; X[6:, 6:] = D; X[:6, 6:] = Bm; X[6:, :6] = Bm.T
    return X


gen = []
for _ in range(100):
    K = np.real(expm(rand_so64(rng))); Jg = K @ J @ np.linalg.inv(K)
    W = plus_i_space(Jg); s = pure_spinor(W)[:, 0]
    gen.append((is_orth(Jg, tol=1e-7), np.linalg.norm(Jg @ EPS - EPS @ Jg), real_index(W, cL), round(ev(C4, s), 3)))
print(f"  generic orthogonal J (SO_0(6,4)-conjugates): orthogonal {all(g[0] for g in gen)};"
      f" min ||[J,R]|| = {min(g[1] for g in gen):.3f}; real index L = {sorted(set(g[2] for g in gen))};"
      f" <C4> range [{min(g[3] for g in gen):.3f}, {max(g[3] for g in gen):.3f}]")
print("  => real index 0 alone does NOT define D5's class; the majorant-commuting (PS-block) condition is needed.")
ridx = []
for _ in range(200):
    Xc = rand_so64(rng, 0.8) + 1j * rand_so64(rng, 0.8)
    K = expm(Xc); W = K @ plus_i_space(J)
    ridx.append((real_index(W, cL), real_index(W, cT), real_index(W, cE)))
print(f"  generic SO(10,C) pure spinors: real index (L,T,E) values {sorted(set(ridx))}")

print("\n" + "=" * 100)
print("1e. Euclidean slice: the D5-type pure spinor degenerates to a null structure along (conformal mode, shift n)")
print("=" * 100)
W = plus_i_space(J)
r_vec = np.zeros(10, complex); r_vec[9] = 1.0; r_vec = r_vec - 1j * (J @ r_vec)       # g^ - i J g^
in_W = rank(np.hstack([W, r_vec[:, None]])) == 5
chk("r = g^ - i J g^ lies in W", in_W)
chk("r is c_E-real (a real Euclidean tensor)", np.linalg.norm(cE(r_vec) - r_vec) < 1e-12)
chk("G(r, r) = 0 (null)", abs(r_vec @ EPS @ r_vec) < 1e-12)
print(f"  r in tensor components (x-coords -> matrix):\n{np.round(x2m(F @ r_vec), 4)}")
print("  -> (eta/2) - i (shift along n = J g^): in Euclidean components a real null tensor (conformal + h_tau,n).")

print("\n" + "=" * 100)
print("1f. Tetrad end: the classes (C6,C4) = (a,b) and (-a,-b) are joined inside SO(10)/U(5); at L they are not")
print("=" * 100)
ok_path = True
for t in np.linspace(0, np.pi, 13):
    Rt = np.eye(10, dtype=complex)
    Rt[5, 5] = np.cos(t); Rt[9, 9] = np.cos(t); Rt[9, 5] = 1j * np.sin(t); Rt[5, 9] = 1j * np.sin(t)
    Jt = Rt @ J @ np.linalg.inv(Rt)
    JtT = np.linalg.inv(BT) @ Jt @ BT                          # in the real basis of V_T
    ok_path &= np.linalg.norm(np.imag(JtT)) < 1e-10 and np.linalg.norm(np.real(JtT).T @ np.real(JtT) - np.eye(10)) < 1e-10 \
        and np.linalg.norm(Jt @ Jt + np.eye(10)) < 1e-10
    if abs(t - np.pi) < 1e-9 or t == 0:
        s = pure_spinor(plus_i_space(Jt))[:, 0]
        print(f"  t = {t:.3f}: (CHI,C6,C4) = {classes(s)}, ||[J(t),R]|| = {np.linalg.norm(Jt @ EPS - EPS @ Jt):.2e}")
chk("J(t) real and Q_T-orthogonal along the whole compact path (rotation in the (f6, i f10) plane of V_T)", ok_path)
print("  [A] At L the same plane carries a boost (non-compact): (C6,C4) label the 4 components of O(6,4)/U(3,2)")
print("      (U(3,2) is connected, so O(6,4)/U(3,2) has |O(6,4)/SO_0(6,4)| = 4 components); at T, O(10)/U(5) has 2.")
