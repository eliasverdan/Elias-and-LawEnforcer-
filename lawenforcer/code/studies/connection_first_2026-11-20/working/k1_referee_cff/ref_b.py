"""Referee K1, claim (b): G = Spin(7), V = 8, su(2)_grav = so(3) on axes 1-3, H = so(4).  Run: py -3.11 ref_b.py > out_b.txt
Diagnostic used throughout (mine, not the note's): the 8 smallest singular values of the constraint matrix at
B0 + eps dB (dB of unit norm), eps = 1e-2 and 1e-3.  Exponent p = log10 ratio.  p ~ 1: the kernel is removed at
first order; p ~ 2: second order; values at round-off: kernel survives exactly.

EXPECTATIONS (written before the first run)
 b0 vacuum: note's cubic X constraint has kernel 8, Weyl (x) 1_4 symbol.
 b1 NOTE'S X CONSTRAINT.  exact metric background Sigma(e): survives.  su(2) non-simple: p = 1.  H directions
    (self-dual, anti-self-dual): p = 1.  (3,4) directions random: p = 1.  This would REPRODUCE the note.
    EXACT GAUGE ROTATION B = Ad_g B0, g = exp(theta), theta in the (3,4) directions: survives (covariance).  So a
    random (3,4) self-dual direction mixes gauge and physical parts.
 b2 where does the first-order failure come from?  Count rows of the constraint that vanish identically at the
    vacuum (J outside su(2)): expect 18*4*8 = 576 of 672 rows.  With those rows dropped (not covariant): H
    anti-self-dual still p = 1, because Y^I T_I contains dB^a ^ rho T_a (my hand estimate; not sure).
 b3 ALTERNATIVE A (covariant, non-polynomial): Bt = X_+^{-1/2} B, X_+ = the positive rank-3 part of X^{IJ}; note's
    constraint evaluated on Bt.  Expect: metric, su(2) non-simple, H anti-self-dual, (3,4) anti-self-dual, gauge:
    survive exactly.  H self-dual and physical (3,4) self-dual: p = 1 (the positive 3-plane W tilts out of the
    G-orbit of su(2), so its generators stop closing).
 b4 ALTERNATIVE B (covariant, non-polynomial; a retraction onto the vacuum orbit): W as in A; s(B) = the su(2)
    subalgebra Ad_g su(2)_0 nearest to W (Gauss-Newton over the 12 (3,4) parameters); Bh^i = <Ad_g t_i, Bt>,
    renormalised to a simple triple; CDJM constraint and kinetic term with (Bh^i, g t_i g^-1).
    Expect: kernel 8 EXACTLY at finite perturbations in every direction (including a generic 126-component one),
    symbol = Weyl (x) 1_4 on the Urbantke cone of Bh, and covariance under a random Spin(7) element (kernel maps
    to kernel).  If so the "obstruction 8 of 8" is a property of the cubic constraint, not of the framework.
"""
import numpy as np
from ref_common import *

rng = np.random.default_rng(777002)
I2 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]])
sz = np.diag([1.0 + 0j, -1.0])


def k3(a, b, c):
    return np.kron(a, np.kron(b, c))


gam = [k3(sx, I2, I2), k3(sy, I2, I2), k3(sz, sx, I2), k3(sz, sy, I2), k3(sz, sz, sx), k3(sz, sz, sy), k3(sz, sz, sz)]
assert all(np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * (a == b) * np.eye(8)) for a in range(7) for b in range(7))
pairs = [(p, q) for p in range(7) for q in range(p + 1, 7)]
T = [0.5 * gam[p] @ gam[q] for (p, q) in pairs]
ng, dV = len(T), 8
TT = np.array(T)
assert all(abs(np.trace(a @ b) + 2 * (i == j)) < 1e-12 for i, a in enumerate(T) for j, b in enumerate(T))
idx = {pq: n for n, pq in enumerate(pairs)}
# su(2): t1 = T_32, t2 = T_13, t3 = T_21  (so that [t1,t2] = t3)
su2 = [(idx[(1, 2)], -1.0), (idx[(0, 2)], +1.0), (idx[(0, 1)], -1.0)]
t0 = [sg * T[n] for n, sg in su2]
assert np.allclose(t0[0] @ t0[1] - t0[1] @ t0[0], t0[2])
E0 = np.zeros((3, ng))
for i, (n, sg) in enumerate(su2):
    E0[i, n] = sg
hset = [idx[pq] for pq in pairs if pq[0] >= 3]
mset = [idx[pq] for pq in pairs if pq[0] <= 2 and pq[1] >= 3]
B0 = np.einsum('iI,imn->Imn', E0, SD)


def Xcons(B, rows=None):
    """note's cubic constraint  C^J = X^{JK} Y^I T_I T_K + (3/4)(tr X/3) Y^J ;  matrix (ng*4*dV) x (4*dV)"""
    W = Wof(B)
    X = wedge(B, B)
    A = np.einsum('jk,ist,iab,kbc->jtcsa', X, W, TT, TT)
    C = A + 0.75 * (np.trace(X) / 3.0) * np.einsum('jst,ac->jtcsa', W, np.eye(dV))
    if rows is not None:
        C = C[rows]
    return C.reshape(-1, 4 * dV)


def plus_part(B):
    X = wedge(B, B)
    w, U = np.linalg.eigh(X)
    order = np.argsort(w)[::-1]
    w, U = w[order], U[:, order]
    return w, U[:, :3], (U[:, :3] / np.sqrt(w[:3])) @ U[:, :3].T      # eigenvalues, frame of W, X_+^{-1/2}


def altA(B):
    w, UW, Xm = plus_part(B)
    Bt = np.einsum('ij,jmn->imn', Xm, B)
    return Xcons(Bt), Bt


def Ad_of(g):
    gi = g.conj().T
    return np.array([[(-0.5 * np.trace(T[J] @ g @ T[I] @ gi)).real for I in range(ng)] for J in range(ng)])


def gexp(theta12):
    A = sum(th * T[n] for th, n in zip(theta12, mset))
    return expm_ah(A)


P0 = E0.T @ E0


def altB(B, verbose=False):
    w, UW, Xm = plus_part(B)
    PW = UW @ UW.T
    Bt = np.einsum('ij,jmn->imn', Xm, B)

    def res(th):
        Ad = Ad_of(gexp(th))
        return (Ad @ P0 @ Ad.T - PW).reshape(-1)
    th = np.zeros(12)
    for it in range(30):
        r = res(th)
        J = np.array([(res(th + 1e-6 * np.eye(12)[a]) - res(th - 1e-6 * np.eye(12)[a])) / 2e-6 for a in range(12)]).T
        step = np.linalg.lstsq(J, -r, rcond=None)[0]
        th = th + step
        if np.linalg.norm(step) < 1e-12:
            break
    g = gexp(th)
    Ad = Ad_of(g)
    Eg = E0 @ Ad.T                                   # rows: Ad_g t_i as vectors in g
    th3 = [g @ x @ g.conj().T for x in t0]
    Bh = np.einsum('iI,Imn->imn', Eg, Bt)
    Xh = wedge(Bh, Bh)
    Bh = np.einsum('ij,jmn->imn', psd_invsqrt(Xh), Bh)
    if verbose:
        print("      [altB] GN iterations %d, |theta| = %.3e, residual |P_s - P_W| = %.3e, X eigs top 3 %s, next %s"
              % (it + 1, np.linalg.norm(th), np.linalg.norm(res(th)), np.round(w[:3], 3), np.round(w[3:6], 4)))
    return literal(Bh, th3), Bh, th3, g


def unit(dB):
    return dB / np.linalg.norm(dB)


def emb(idxs, forms, coef):
    dB = np.zeros((ng, 4, 4))
    for n, I in enumerate(idxs):
        dB[I] = np.einsum('i,imn->mn', coef[n], forms)
    return dB


def exponent(cfun, mk):
    out = []
    for eps in (1e-2, 1e-3):
        s = svals(cfun(mk(eps)))
        out.append(s[-8:].max() / s[0])
    if out[0] < 1e-11:
        return "survives (8 sv < 1e-11)          "
    return "sv8/sv0 = %.2e, %.2e  p = %.2f" % (out[0], out[1], np.log10(out[0] / out[1]))


# ------------------------------------------------------------------ directions
hmet = rng.normal(size=(4, 4)); hmet /= np.linalg.norm(hmet)
ssym = rng.normal(size=(3, 3)); ssym = ssym + ssym.T; ssym -= np.trace(ssym) / 3 * np.eye(3)
dB_ns = unit(np.einsum('iI,ij,jmn->Imn', E0, ssym, SD))
dB_Hsd = unit(emb(hset, SD, rng.normal(size=(6, 3))))
dB_Hasd = unit(emb(hset, ASD, rng.normal(size=(6, 3))))
dB_Msd = unit(emb(mset, SD, rng.normal(size=(12, 3))))
dB_Masd = unit(emb(mset, ASD, rng.normal(size=(12, 3))))
th_g = rng.normal(size=12); th_g /= np.linalg.norm(th_g)
Fa = rng.normal(size=(6, 4, 4)); Fa = Fa - Fa.transpose(0, 2, 1)
dB_F = np.zeros((ng, 4, 4))
for n, I in enumerate(hset):
    dB_F[I] = Fa[n]
dB_F = unit(dB_F)
# physical part of the (3,4) self-dual direction: remove the gauge-orbit directions [theta, B0]
gauge_dirs = []
for a in range(12):
    e1 = np.eye(12)[a] * 1e-5
    gauge_dirs.append(((np.einsum('JI,Imn->Jmn', Ad_of(gexp(e1)), B0) - np.einsum('JI,Imn->Jmn', Ad_of(gexp(-e1)), B0)) / 2e-5).reshape(-1))
Gd = np.linalg.qr(np.array(gauge_dirs).T)[0]
v = dB_Msd.reshape(-1)
dB_Mphys = unit((v - Gd @ (Gd.T @ v)).reshape(ng, 4, 4))
print("gauge-orbit directions [theta in (3,4), B0]: rank %d; share of a random (3,4) self-dual direction lying in them: %.3f"
      % (np.linalg.matrix_rank(np.array(gauge_dirs)), np.linalg.norm(Gd.T @ v) ** 2))

dirs = [
    ("exact metric background Sigma(1+eps h)", lambda eps: np.einsum('iI,imn->Imn', E0, sigma_of(np.eye(4) + eps * hmet))),
    ("exact gauge rotation Ad_exp(eps theta) B0", lambda eps: np.einsum('JI,Imn->Jmn', Ad_of(gexp(eps * th_g)), B0)),
    ("su(2) non-simple (sym traceless)", lambda eps: B0 + eps * dB_ns),
    ("H = so(4), anti-self-dual", lambda eps: B0 + eps * dB_Hasd),
    ("H = so(4), self-dual", lambda eps: B0 + eps * dB_Hsd),
    ("H = so(4), generic two-form (like *F)", lambda eps: B0 + eps * dB_F),
    ("(3,4), anti-self-dual", lambda eps: B0 + eps * dB_Masd),
    ("(3,4), self-dual, random", lambda eps: B0 + eps * dB_Msd),
    ("(3,4), self-dual, gauge part removed", lambda eps: B0 + eps * dB_Mphys),
]

print("\nb0  vacuum")
C0 = Xcons(B0)
s = svals(C0)
nul = int((s < 1e-9 * s[0]).sum())
N0, _ = kernel(C0, 8)
print("  note's X constraint: %d x %d, rank %d, kernel %d ; cone spread (flat metric) %.1e"
      % (C0.shape[0], C0.shape[1], len(s) - nul, nul, cone_ratio(B0, T, N0, np.eye(4), rng)))
print("  same with the anti-self-dual forms in place of Sigma: kernel %d" % int((svals(Xcons(np.einsum('iI,imn->Imn', E0, ASD))) < 1e-9).sum()))

print("\nb1  NOTE'S X CONSTRAINT, behaviour off the vacuum")
for name, mk in dirs:
    print("  %-44s %s" % (name, exponent(Xcons, mk)))


def obstruction(cfun, dB):
    Cv = cfun(B0)
    N, sv = kernel(Cv, 8)
    U, s_, _ = np.linalg.svd(Cv)
    r = int((s_ > 1e-9 * s_[0]).sum())
    Q = U[:, r:]                                     # complement of the range of C0
    e = 1e-5
    dC = (cfun(B0 + e * dB) - cfun(B0 - e * dB)) / (2 * e)
    M = Q.conj().T @ dC @ N
    sm = np.linalg.svd(M, compute_uv=False)
    return int((sm > 1e-6 * max(1.0, s_[0])).sum())


print("  first-order obstruction dimension (rank of dC N0 modulo range C0), note's constraint:")
for name, dB in (("metric-type (linear)", unit(np.einsum('iI,iab,am,bn->Imn', E0, SD, hmet, np.eye(4)) + np.einsum('iI,iab,am,bn->Imn', E0, SD, np.eye(4), hmet))),
                 ("gauge direction (linear)", unit((Gd @ rng.normal(size=12)).reshape(ng, 4, 4))),
                 ("su(2) non-simple", dB_ns), ("H anti-self-dual", dB_Hasd), ("H self-dual", dB_Hsd),
                 ("(3,4) anti-self-dual", dB_Masd), ("(3,4) self-dual random", dB_Msd), ("(3,4) self-dual physical", dB_Mphys)):
    print("     %-28s %d of 8" % (name, obstruction(Xcons, dB)))

print("\nb2  origin of the failure")
rowsJ = np.array([np.abs(C0.reshape(ng, -1)[J]).max() for J in range(ng)])
print("  generators J whose constraint rows vanish identically at the vacuum: %d of %d  (rows: %d of %d)"
      % (int((rowsJ < 1e-12).sum()), ng, int((rowsJ < 1e-12).sum()) * 4 * dV, ng * 4 * dV))
su2rows = [n for n, _ in su2]
for name, dB in (("H anti-self-dual", dB_Hasd), ("H self-dual", dB_Hsd), ("su(2) non-simple", dB_ns)):
    print("  rows J in su(2) only (not covariant): obstruction for %-20s %d of 8" % (name, obstruction(lambda B: Xcons(B, su2rows), dB)))

print("\nb3  ALTERNATIVE A: note's constraint evaluated on Bt = X_+^{-1/2} B")
for name, mk in dirs:
    print("  %-44s %s" % (name, exponent(lambda B: altA(B)[0], mk)))

print("\nb4  ALTERNATIVE B: retraction onto the vacuum orbit (nearest su(2) to the positive 3-plane)")
for name, mk in dirs:
    print("  %-44s %s" % (name, exponent(lambda B: altB(B)[0], mk)))
print("  finite perturbations (eps = 0.15, unit-norm direction; |B0| = %.2f):" % np.linalg.norm(B0))
gen = rng.normal(size=(ng, 4, 4)); gen = unit(gen - gen.transpose(0, 2, 1))
for name, dB in (("generic, all 126 components", gen), ("H generic two-form (Yang-Mills-like)", dB_F),
                 ("H self-dual", dB_Hsd), ("(3,4) self-dual physical", dB_Mphys)):
    B = B0 + 0.15 * dB
    C, Bh, th3, g = altB(B, verbose=True)
    s = svals(C)
    nul = int((s < 1e-9 * s[0]).sum())
    N, _ = kernel(C, 8)
    gu = urbantke(Bh); gu = gu * np.sign(gu[0, 0])
    closes = np.allclose(th3[0] @ th3[1] - th3[1] @ th3[0], th3[2])
    spread = cone_ratio(Bh, th3, N, gu, rng)
    # covariance: transform B by a random group element and repeat
    hV = expm_ah(sum(c * Ti for c, Ti in zip(0.7 * rng.normal(size=ng), T)))
    Bp = np.einsum('JI,Imn->Jmn', Ad_of(hV), B)
    Cp, Bhp, th3p, gp = altB(Bp)
    Np, _ = kernel(Cp, 8)
    Nmap = (N.reshape(4, dV, 8).transpose(0, 2, 1) @ hV.conj().T).transpose(0, 2, 1).reshape(4 * dV, 8)   # rho' = rho h^-1
    rk = np.linalg.matrix_rank(np.hstack([Np, Nmap]), tol=1e-6)
    kin1 = np.linalg.svd(N.T @ kin(Bh, th3, np.array([0.3, -1.1, 0.7, 0.4])), compute_uv=False)
    kin2 = np.linalg.svd(Np.T @ kin(Bhp, th3p, np.array([0.3, -1.1, 0.7, 0.4])), compute_uv=False)
    print("    %-38s kernel %d ; su(2) closes %s ; cone spread vs Urbantke(Bh) %.1e ; Urbantke definite %s"
          % (name, nul, closes, spread, np.all(np.linalg.eigvalsh(gu) > 0)))
    print("        covariance under random Spin(7): rank[N', N h^-1] = %d (8 = same subspace); symbol sv agree: %s"
          % (rk, np.allclose(kin1, kin2, rtol=1e-6)))
    # the note's own constraint at the same point
    sn = svals(Xcons(B))
    print("        note's X constraint at the same B: kernel %d (smallest sv/largest %.1e)" % (int((sn < 1e-9 * sn[0]).sum()), sn[-1] / sn[0]))
