# REFEREE CHECK 3 (item 4 and a completion of S2): total space Y over flat X.
# EXPECTATIONS written before the first run:
#  T1 the 2-jet map S -> delta_S has rank 40 (Christoffel isomorphism).
#  T2 Levi-Civita of hat-g = g_mu_nu dx dx + c G_g(dg,dg) (flat background, 14 coordinates), from MY Christoffel
#     symbols by central differences: Gamma(X,U): vertical 0, horizontal g^-1 U X / 2; Gamma(X,Y): vertical S with
#     c G(S,W) = -W(X,Y)/2; Gamma(U,W) = -(U g^-1 W + W g^-1 U)/2, no horizontal part.
#  T3 B_X skew for hat-g, rank 8, eigenvalues +-i/(2 sqrt(2c)) for unit timelike X (c>0); VV block of [B_X,B_Y]
#     proportional to rho(X^Y) with coefficient -1/(8c) (up to the sign convention of X^Y).
#  S2' k-projected connection of LC + t(tau^g) with the full p-part (boost part of LC in the observer's frame
#     included): curvature generates 21.
import itertools
import numpy as np
from refcommon import *

rng = np.random.default_rng(11)
A = np.eye(4) + 0.3 * rng.standard_normal((4, 4))
g = A.T @ ETA @ A
gi = np.linalg.inv(g)

# T1
rows = []
for c in range(4):
    for a in range(4):
        for d in range(a, 4):
            S = np.zeros((4, 4, 4)); S[c, a, d] = S[c, d, a] = 1.0
            # delta_S(v)_ab = g_cb S^c_ad v^d + g_ac S^c_bd v^d  -> tensor [d,a,b]
            dl = np.einsum('cb,cad->dab', g, S) + np.einsum('ac,cbd->dab', g, S)
            rows.append(dl.ravel())
print("T1 rank of S -> delta_S:", np.linalg.matrix_rank(np.array(rows)), "of 40 ; image symmetric in ab:",
      all(np.allclose(r.reshape(4, 4, 4), r.reshape(4, 4, 4).transpose(0, 2, 1)) for r in rows))


def hatg(gv_, c):
    gg = mat(gv_)
    M = np.zeros((14, 14))
    M[:4, :4] = gg
    M[4:, 4:] = c * Gmat(gg, -0.5)
    return M


for c in (1.0, -1.0, 2.5):
    y0 = vec(g)
    H0 = hatg(y0, c)
    sig = np.linalg.eigvalsh(H0)
    eps = 1e-5
    dH = np.zeros((14, 14, 14))  # dH[L] = d_L hatg ; zero for L < 4
    for I in range(10):
        e = np.zeros(10); e[I] = eps
        dH[4 + I] = (hatg(y0 + e, c) - hatg(y0 - e, c)) / (2 * eps)
    Hi = np.linalg.inv(H0)
    # Gamma^I_JK = 1/2 H^{IL} (d_J H_LK + d_K H_LJ - d_L H_JK)
    Gm = 0.5 * np.einsum('il,jlk->ijk', Hi, dH) + 0.5 * np.einsum('il,klj->ijk', Hi, dH) - 0.5 * np.einsum('il,ljk->ijk', Hi, dH)
    e1 = e2 = e3 = e4 = 0.0
    for _ in range(6):
        X = rng.standard_normal(4); Yv = rng.standard_normal(4)
        U = rng.standard_normal(10); W = rng.standard_normal(10)
        XX = np.concatenate([X, np.zeros(10)]); YY = np.concatenate([Yv, np.zeros(10)])
        UU = np.concatenate([np.zeros(4), U]); WW = np.concatenate([np.zeros(4), W])
        nXU = np.einsum('ijk,j,k->i', Gm, XX, UU)
        e1 = max(e1, np.abs(nXU[4:]).max(), np.abs(nXU[:4] - gi @ mat(U) @ X / 2).max())
        nXY = np.einsum('ijk,j,k->i', Gm, XX, YY)
        e2 = max(e2, np.abs(nXY[:4]).max(), abs(c * Gform(mat(nXY[4:]), mat(W), g) + X @ mat(W) @ Yv / 2))
        nUW = np.einsum('ijk,j,k->i', Gm, UU, WW)
        e3 = max(e3, np.abs(nUW[:4]).max(), np.abs(mat(nUW[4:]) + (mat(U) @ gi @ mat(W) + mat(W) @ gi @ mat(U)) / 2).max())
    print("c = %4.1f signature (+,-) = (%d,%d) ; T2 residuals: nabla_X U %.1e ; nabla_X Y %.1e ; nabla_U W %.1e"
          % (c, (sig > 0).sum(), (sig < 0).sum(), e1, e2, e3))
    # T3
    Ainv = np.linalg.inv(A)       # frame: e_a = columns of Ainv are g-orthonormal with eta signature
    fr = Ainv
    assert np.allclose(fr.T @ g @ fr, ETA)
    def Bop(X):
        return np.einsum('ijk,j->ik', Gm, np.concatenate([X, np.zeros(10)]))
    for name, X in (("timelike", fr[:, 0]), ("spacelike", fr[:, 1]), ("null", fr[:, 0] + fr[:, 1])):
        Bx = Bop(X)
        offdiag = max(np.abs(Bx[:4, :4]).max(), np.abs(Bx[4:, 4:]).max())
        skew = np.abs(Bx.T @ H0 + H0 @ Bx).max()
        ev = np.linalg.eigvals(Bx)
        nz = ev[np.abs(ev) > 1e-4]
        print("   B_X %-9s: diagonal blocks %.1e ; skew residual %.1e ; rank %d ; |nonzero eigenvalues| %s (1/(2 sqrt(2|c|)) = %.4f) ; real parts max %.1e, imag parts max %.1e"
              % (name, offdiag, skew, np.linalg.matrix_rank(Bx, tol=1e-6), np.unique(np.round(np.abs(nz), 4)),
                 1 / (2 * np.sqrt(2 * abs(c))), np.abs(ev.real).max(), np.abs(ev.imag).max()))
    res = []; kap = []
    for (a, b) in itertools.combinations(range(4), 2):
        X, Yv = fr[:, a], fr[:, b]
        Q = (Bop(X) @ Bop(Yv) - Bop(Yv) @ Bop(X))
        QV = Q[4:, 4:]
        Lxy = np.outer(X, g @ Yv) - np.outer(Yv, g @ X)   # (X^Y)^a_b
        # action on Sym^2 T* at g: h -> -(L^T h + h L)
        rr = np.array([vec(-(Lxy.T @ s + s @ Lxy)) for s in SB]).T
        k_ = np.sum(QV * rr) / np.sum(rr * rr)
        res.append(np.abs(QV - k_ * rr).max()); kap.append(k_ * c)
        res.append(max(np.abs(Q[:4, 4:]).max(), np.abs(Q[4:, :4]).max()))
        kh = np.sum(Q[:4, :4] * Lxy) / np.sum(Lxy * Lxy)
        res.append(np.abs(Q[:4, :4] - kh * Lxy).max()); kap.append(kh * c)
    print("   T3 Gauss term: residual %.1e ; (kappa_V c, kappa_H c) over the six planes: %s" % (max(res), np.unique(np.round(kap, 5))))

# ---------- S2'
GM = Gmat()
Ls = lorentz_gens(); rL = [rho(X) for X in Ls]
R, Pp, Pm, Vp, Vm = observer_polarisation()
gv = vec(ETA)
def random_riemann():
    T = rng.standard_normal((4, 4, 4, 4))
    T = T - T.transpose(1, 0, 2, 3); T = T - T.transpose(0, 1, 3, 2); T = T + T.transpose(2, 3, 0, 1)
    Aa = np.zeros_like(T)
    for p in itertools.permutations(range(4)):
        Aa += np.linalg.det(np.eye(4)[list(p)]) * T.transpose(p)
    return T - Aa / 24
for trial in range(2):
    Riem = random_riemann(); Ric = np.einsum('ac,abcd->bd', ETA, Riem)
    tau = rng.standard_normal((4, 4, 4)); tau = tau + tau.transpose(0, 2, 1)
    for _ in range(100):
        defect = np.einsum('ma,mab->b', ETA, tau) - 0.5 * np.einsum('ab,mab->m', ETA, tau)
        y = -defect / 4.0
        tau = tau + np.einsum('ma,b->mab', ETA, y) + np.einsum('mb,a->mab', ETA, y)
    t = 0.8
    Lam = [t * wedge(vec(tau[m]), gv, GM) for m in range(4)]
    Bb = rng.standard_normal((4, 3))          # nabla_mu u^i of the metric-defined observer: generic
    Ap = [ppart(Lam[m], R) + sum(Bb[m, i] * rL[3 + i] for i in range(3)) for m in range(4)]
    Fk = []
    for m in range(4):
        for n in range(m + 1, 4):
            Rmn = rho(ETA @ Riem[:, :, m, n])
            Ffull = Rmn + t * wedge(Rmn @ vec(Ric), gv, GM) + Lam[m] @ Lam[n] - Lam[n] @ Lam[m]
            Fk.append(kpart(Ffull, R) - (Ap[m] @ Ap[n] - Ap[n] @ Ap[m]))
    ok = all(np.allclose(ppart(x, R), 0) for x in Fk)
    d, _ = lie_closure(Fk)
    # control: t = 0 (the plain so(3) part of Levi-Civita in the observer's frame)
    Fk0 = []
    for m in range(4):
        for n in range(m + 1, 4):
            b0 = [sum(Bb[q, i] * rL[3 + i] for i in range(3)) for q in (m, n)]
            Fk0.append(kpart(rho(ETA @ Riem[:, :, m, n]), R) - (b0[0] @ b0[1] - b0[1] @ b0[0]))
    d0, _ = lie_closure(Fk0)
    print("S2' trial %d: curvature of the k-projected connection is k-valued: %s ; generates %d ; control t = 0: %d" % (trial, ok, d, d0))
