# rf3_reach.py  (referee FH, items 4 and 5)
# EXPECTATION, written before the first run (hand derivations in REFEREE_FH.txt):
#  P1  Background split with background derivative nabla-bar = d + S (torsion-free): relative to Levi-Civita the
#      canonical member acts on V by rho(Omega_mu), Omega = g-antisymmetric part of S_mu (Lorentz-valued); a
#      densitised member adds  (s/2) tr(g^-1 nabla-bar g) Id + t (nabla-bar_mu g ^ g),  t = s/(2(1+4 lam)).
#  P2  NEW CHECK (not in the authors' report).  Take nabla-bar = Levi-Civita connection of the observer's
#      Euclideanised metric g_E = g - 2 u_b u_b.  Hand prediction: (i) nabla-bar_mu g = 2 u (.) beta_mu is a pure
#      shift; (ii) the canonical part preserves u (rotation-valued); (iii) the densitised extra term is
#      c beta^i T_i with T_i = shift_i ^ conformal mode, generators of so(V_-)/so(3); so the whole pulled-back
#      connection preserves the observer's polarisation: it is k_u-valued, in so(3)_rot + span T = 6 of the 9
#      dimensions of so(4)+so(3).  (iv) In flat spacetime its curvature is QUADRATIC in grad u (no term linear
#      in the perturbation of u), and nonzero.
#  P3  Lie transport along u (item 4c): canonical member = rho(antisymmetric part of nabla u); densitised member
#      adds t (Lie_u g ^ g): shear^g, expansion^g (noncompact), (u (.) a)^g (compact, = a^i T_i up to a factor).
#  P4  TT pair: R_F(h+,hx) = +-(1/2) rho(J_z) + kappa h+ ^ hx; both pieces in k_u; on the 16 the kappa-term is a
#      Cartan generator of su(4) with eigenvalues +-i (norm 2 x 1/2), four-fold each on the 4 (+,+,-,-);
#      it ACTS on the graviton polarisations (h+ -> hx).
import numpy as np, itertools
from rfcommon import *

np.set_printoptions(linewidth=170, precision=5, suppress=True)
lam = -0.5
x0 = vec(ETA)
rng = np.random.default_rng(11)


def sym(i, j):
    H = np.zeros((4, 4)); H[i, j] += 1; H[j, i] += 1; return H


def onb_for(u):
    """G-orthonormal basis adapted to the unit timelike u (components u^a), via the boost taking d_t to u."""
    u = np.asarray(u, float)
    L = np.eye(4)
    gam = u[0]; v = u[1:]
    if np.linalg.norm(v) > 1e-14:
        n = v / np.linalg.norm(v)
        L[0, 0] = gam; L[0, 1:] = v; L[1:, 0] = v
        L[1:, 1:] = np.eye(3) + (gam - 1) * np.outer(n, n)
    Li = np.linalg.inv(L)
    Vp = [np.diag([0, 1., -1, 0]), sym(1, 2), sym(1, 3), sym(2, 3), np.diag([0, 1., 1, -2]), np.diag([1, 1 / 3, 1 / 3, 1 / 3])]
    Vm = [sym(0, 1), sym(0, 2), sym(0, 3), ETA.copy()]
    out = []
    for H in Vp + Vm:
        H = Li.T @ H @ Li
        out.append(vec(H) / np.sqrt(abs(Gform(ETA, H, H, lam))))
    return np.array(out)


SIG = np.array([1.] * 6 + [-1.] * 4)


def Rpol_coord(u):
    Bs = onb_for(u)
    return np.linalg.inv(Bs) @ np.diag(SIG) @ Bs       # acts on coordinate ROW vectors from the right: v -> v @ this
    # we use column convention below, see opcol


def opcol(f):
    """matrix of a linear map on V in chart coordinates, column convention: (M v) = vec(f(mat(v)))."""
    return np.array([vec(f(E[a])) for a in range(10)]).T


def Rpol_col(u):
    Bs = onb_for(u)                    # rows e_I (coordinates)
    return Bs.T @ np.diag(SIG) @ np.linalg.inv(Bs.T)


def wedge_col(a, b):
    """(a ^ b) w = G(b,w) a - G(a,w) b, a, b symmetric matrices; column-convention matrix in chart coordinates."""
    return opcol(lambda W: Gform(ETA, b, W, lam) * a - Gform(ETA, a, W, lam) * b)


def N_ops(w, dw, s):
    """Operators N_mu on V (chart coords, column convention) for the pull-back with nabla-bar = LC(g_E),
    g_E = eta - 2 w w, relative to the flat derivative.  dw[mu,a] = d_mu w_a."""
    gE = ETA - 2 * np.outer(w, w)
    gEi = np.linalg.inv(gE)
    dgE = -2 * (np.einsum('ma,b->mab', dw, w) + np.einsum('a,mb->mab', w, dw))       # d_mu gE_ab
    S = 0.5 * np.einsum('ad,mdc->amc', gEi, dgE + np.einsum('cdm->mdc', dgE) - np.einsum('dmc->mdc', dgE))
    Gam = gamma(x0, s, lam)
    Ns, hs, Om = [], [], []
    for mu in range(4):
        Sm = S[:, mu, :]
        h = -(Sm.T @ ETA + ETA @ Sm)
        hv = vec(h)
        N = opcol(lambda W: -(Sm.T @ W + W @ Sm)) + np.einsum('abc,b->ac', Gam, hv)
        Ns.append(N); hs.append(h); Om.append(0.5 * (Sm - ETA @ Sm.T @ ETA))
    return np.array(Ns), np.array(hs), np.array(Om), S


print("=== P1/P2: pull-back with nabla-bar = LC(g - 2 u u) at a point (u = d_t, random nabla w, spatial) ===")
u0 = np.array([1., 0, 0, 0]); w0 = ETA @ u0
Bm = rng.standard_normal((4, 4)); Bm[:, 0] = 0.0         # B[mu,a] = nabla_mu w_a, B.u = 0
du = Bm @ ETA                                            # nabla_mu u^a
Bs = onb_for(u0); BsT = Bs.T; BsTi = np.linalg.inv(BsT)
RP = Rpol_col(u0)
shifts = [sym(0, i) / np.sqrt(2) for i in (1, 2, 3)]
egc = ETA / np.sqrt(abs(Gform(ETA, ETA, ETA, lam)))
T = [wedge_col(shifts[i], egc) for i in range(3)]
Jm = [wedge_col(shifts[j], shifts[k]) for (j, k) in [(1, 2), (2, 0), (0, 1)]]
print("so(V_-) algebra: |[T_1,T_2] - x J^-_3| for x=+1,-1:", np.abs(T[0] @ T[1] - T[1] @ T[0] - Jm[2]).max(),
      np.abs(T[0] @ T[1] - T[1] @ T[0] + Jm[2]).max(), "  |[J^-_1,J^-_2] -+ J^-_3|:",
      np.abs(Jm[0] @ Jm[1] - Jm[1] @ Jm[0] - Jm[2]).max(), np.abs(Jm[0] @ Jm[1] - Jm[1] @ Jm[0] + Jm[2]).max())


def rho_col(X):
    return opcol(lambda W: -(X.T @ W + W @ X))


for s in [0.0, 0.5, 8 ** -0.5, 1.0]:
    t = s / (2 * (1 + 4 * lam))
    N, hs, Om, S = N_ops(w0, Bm, s)
    N0, _, _, _ = N_ops(w0, Bm, 0.0)
    r1 = max(np.abs(N0[m] - rho_col(-Om[m])).max() for m in range(4))    # sign fixed by the test below
    r1b = max(np.abs(N0[m] - rho_col(Om[m])).max() for m in range(4))
    r2 = max(np.abs(du[m] + Om[m] @ u0).max() for m in range(4))
    # pure-shift test of h_mu: components along V_+ and along g
    hc = np.array([BsTi @ vec(hs[m]) for m in range(4)])                  # o.n. components
    r3 = np.abs(hc[:, :6]).max(); r3g = np.abs(hc[:, 9]).max()
    # extra term
    ex = N - N0
    fit = []
    r4 = 0
    for m in range(4):
        A = np.array([T[i].ravel() for i in range(3)] + [np.eye(10).ravel()]).T
        c, *_ = np.linalg.lstsq(A, ex[m].ravel(), rcond=None)
        r4 = max(r4, np.abs(A @ c - ex[m].ravel()).max())
        fit.append(c)
    fit = np.array(fit)
    # relation of c^i_mu to B: try c = alpha B_mu i
    Bsp = Bm[:, 1:]
    al = (fit[:, :3] * Bsp).sum() / (Bsp * Bsp).sum()
    r5 = np.abs(fit[:, :3] - al * Bsp).max()
    # predicted: t (h_mu ^ g)
    r6 = max(np.abs(ex[m] - t * wedge_col(hs[m], ETA) - fit[m, 3] * np.eye(10)).max() for m in range(4))
    # polarisation preserved: D_mu Rpol = [rho(X_mu) + N_mu, Rpol], X_mu = boost with nabla_mu u = X_mu u
    r7 = 0
    for m in range(4):
        X = np.outer(du[m], w0) - np.outer(u0, Bm[m])
        assert np.allclose(ETA @ X + X.T @ ETA, 0) and np.allclose(X @ u0, du[m])
        tot = rho_col(X) + N[m]
        r7 = max(r7, np.abs(tot @ RP - RP @ tot).max())
    print(f"s={s:.4f}: canonical N=rho(-Omega): {r1:.1e} (rho(+Omega): {r1b:.1e}); nabla-tilde u = 0: {r2:.1e}; "
          f"nabla-bar g pure shift (V_+ part {r3:.1e}, g part {r3g:.1e});")
    print(f"          extra = c^i T_i + d Id: resid {r4:.1e}; = t (nabla-bar g ^ g) + d Id: {r6:.1e}; c^i_mu = alpha B_mu^i "
          f"with alpha = {al:+.5f} (resid {r5:.1e}; -2 sqrt2 s = {-2 * np.sqrt(2) * s:+.5f}); max|d| = {np.abs(fit[:, 3]).max():.1e};"
          f" [D, R_pol] = {r7:.1e}")

print()
print("=== P2(iv): curvature of the pulled-back connection in FLAT spacetime for a non-constant observer field ===")


def ufield(xp, eps):
    # rapidity vector field, generic quadratic polynomial
    phi = eps * np.array([0.3 * xp[1] + 0.2 * xp[0] * xp[2] - 0.1 * xp[3] ** 2 + 0.25 * xp[0],
                          -0.2 * xp[0] + 0.15 * xp[1] * xp[3] + 0.3 * xp[2],
                          0.1 * xp[2] ** 2 - 0.25 * xp[0] * xp[1] + 0.2 * xp[3] - 0.15 * xp[1]])
    r = np.linalg.norm(phi)
    n = phi / r if r > 0 else np.zeros(3)
    return np.r_[np.cosh(r), np.sinh(r) * n]


def fd4(f, xp, h=1e-3):
    out = []
    for m in range(4):
        e = np.zeros(4); e[m] = h
        out.append((-f(xp + 2 * e) + 8 * f(xp + e) - 8 * f(xp - e) + f(xp - 2 * e)) / (12 * h))
    return np.array(out)


def Nfield(xp, eps, s):
    w = ETA @ ufield(xp, eps)
    dw = fd4(lambda y: ETA @ ufield(y, eps), xp)
    return N_ops(w, dw, s)[0]


xp0 = np.array([0.3, -0.2, 0.5, 0.1])
for s in [0.0, 0.5, 8 ** -0.5]:
    out = []
    for eps in [0.4, 0.2, 0.1]:
        N = Nfield(xp0, eps, s)
        dN = fd4(lambda y: Nfield(y, eps, s), xp0)
        u = ufield(xp0, eps)
        RP = Rpol_col(u)
        Fmax = 0; kviol = 0; Fl = []
        for m in range(4):
            for n in range(m + 1, 4):
                F = dN[m, n] - dN[n, m] + N[m] @ N[n] - N[n] @ N[m]
                Fmax = max(Fmax, np.abs(F).max())
                kviol = max(kviol, np.abs(F @ RP - RP @ F).max())
                Fl.append(F)
        # polarisation parallel?
        dRP = fd4(lambda y: Rpol_col(ufield(y, eps)), xp0)
        par = max(np.abs(dRP[m] + N[m] @ RP - RP @ N[m]).max() for m in range(4))
        # dimension of the span of F values and blocks
        Bsu = onb_for(u); BT = Bsu.T; BTi = np.linalg.inv(BT)
        Fo = np.array([BTi @ F @ BT for F in Fl])
        plus = np.abs(Fo[:, :6, :6]).max(); minus = np.abs(Fo[:, 6:, 6:]).max(); mixed = np.abs(Fo[:, :6, 6:]).max()
        # T-part of F in the V_- block: entries (shift_i, g)
        Tpart = np.abs(Fo[:, 6:9, 9]).max(); Jpart = np.abs(Fo[:, 6:9, 6:9]).max()
        out.append((eps, Fmax, kviol, par, plus, minus, mixed, Tpart, Jpart))
    print(f"s={s:.4f}")
    for o in out:
        print(f"   eps={o[0]:.2f}: max|F|={o[1]:.3e}  |[F,R_pol]|={o[2]:.1e}  |D R_pol|={o[3]:.1e}  so(V_+) block {o[4]:.3e}"
              f"  so(V_-) block {o[5]:.3e} (T-part {o[7]:.2e}, rot-part {o[8]:.3e})  mixed {o[6]:.1e}")
    print(f"   scaling of max|F| per halving of eps: {out[0][1] / out[1][1]:.2f}, {out[1][1] / out[2][1]:.2f}  (4 = quadratic, 2 = linear);"
          f"  ratio so(V_-) rot-part / so(V_+) block ~ {out[2][8] / out[2][4]:.4f} (hand: (1+c^2) x fixed factor, c^2 = 8 s^2 -> {1 + 8 * s * s:.4f} x same factor)")

print()
print("=== P3: Lie transport along u at a point (u = d_t; generic nabla u with acceleration, shear, expansion, vorticity) ===")
U = du.T.copy()                      # U[c,a] = nabla_a u^c
for s in [0.0, 0.5]:
    t = s / (2 * (1 + 4 * lam))
    Gam = gamma(x0, s, lam)
    hL = U.T @ ETA + ETA @ U         # Lie_u g
    Nu = opcol(lambda W: U.T @ W + W @ U) + np.einsum('abc,b->ac', Gam, vec(hL))
    asym = 0.5 * (U - ETA @ U.T @ ETA)          # eta-antisymmetric part of nabla u (as an endomorphism)
    can_pred = rho_col(-asym)
    ex = Nu - can_pred
    hLhat = hL - np.trace(ETA @ hL) / 4 * ETA
    pred = t * wedge_col(hLhat, ETA) + (s / 2) * np.trace(ETA @ hL) * np.eye(10)
    print(f"s={s}: |N_u - rho(-/+ antisym(nabla u))| = {np.abs(Nu - can_pred).max() if s == 0 else float('nan'):.1e}"
          f" / {np.abs(Nu - rho_col(asym)).max() if s == 0 else float('nan'):.1e};  extra - [t (Lie_u g ^ g) + (s/2) tr Id] = {np.abs(ex - pred).max():.1e}")
    if s > 0:
        exo = BsTi @ (t * wedge_col(hLhat, ETA)) @ BsT
        acc = du[0]                  # a^a = u^mu nabla_mu u^a = nabla_0 u^a
        print("   extra generator, o.n. basis: block V_+ x g (noncompact; shear, expansion):", exo[:6, 9].round(4))
        print("   block shift x g (compact, T_i):", exo[6:9, 9].round(4), "  acceleration a^i:", acc[1:].round(4),
              "  ratio:", (exo[6:9, 9] / acc[1:]).round(4), f" (t*2*sqrt2 = {2 * np.sqrt(2) * t:+.4f})")
        # is the total generator compact for a geodesic, shear-free, expansion-free observer? then extra = 0.

print()
print("=== P4: the TT pair on V and on the vertical spinors ===")
hp = np.diag([0, 1., -1, 0]); hx = sym(1, 2)
Jz = np.zeros((4, 4)); Jz[1, 2] = -1; Jz[2, 1] = 1        # rotation generator about z on vectors
# Clifford algebra Cl(6,4)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex); I2 = np.eye(2)
def kron(*a):
    out = np.array([[1]], complex)
    for m in a: out = np.kron(out, m)
    return out
gE = []
for k in range(5):
    gE.append(kron(*([s3] * k + [s1] + [I2] * (4 - k))))
    gE.append(kron(*([s3] * k + [s2] + [I2] * (4 - k))))
Gam10 = [gE[I] if SIG[I] > 0 else 1j * gE[I] for I in range(10)]
for I in range(10):
    for J in range(10):
        ac = Gam10[I] @ Gam10[J] + Gam10[J] @ Gam10[I]
        assert np.allclose(ac, 2 * (SIG[I] if I == J else 0) * np.eye(32))
chi = np.eye(32, dtype=complex)
for I in range(10): chi = chi @ gE[I]
chi = chi / np.sqrt((chi @ chi)[0, 0])


def spin(Xo):
    """spin representation of X in so(V,G) given in the o.n. basis (column convention): [rho_S(X), Gamma(v)] = Gamma(Xv)."""
    out = np.zeros((32, 32), complex)
    for I in range(10):
        for J in range(10):
            # X = sum_{I<J} x_IJ e_I^e_J with (e_I^e_J) e_J = sig_J e_I : x_IJ = Xo[I,J]/sig_J
            if I < J:
                out += (Xo[I, J] / SIG[J]) * 0.5 * Gam10[I] @ Gam10[J]
    return out


# verify the spin map on a random element
Xr = np.zeros((10, 10))
for I in range(10):
    for J in range(I + 1, 10):
        c = rng.standard_normal(); Xr[I, J] += c * SIG[J]; Xr[J, I] -= c * SIG[I]
v = rng.standard_normal(10)
Gv = sum(v[I] * Gam10[I] for I in range(10)); GXv = sum((Xr @ v)[I] * Gam10[I] for I in range(10))
sp = spin(Xr)
print("spin map check |[rho_S(X),Gamma(v)] - Gamma(Xv)| (+ sign / - sign):", np.abs(sp @ Gv - Gv @ sp - GXv).max(), np.abs(sp @ Gv - Gv @ sp + GXv).max())
sgn = 1.0 if np.abs(sp @ Gv - Gv @ sp - GXv).max() < 1e-10 else -1.0
for s in [0.0, 0.5, 8 ** -0.5]:
    kap = -s * s / (1 + 4 * lam)
    R = riemann(x0, s, lam)
    RF = np.einsum('abcd,c,d->ab', R, vec(hp), vec(hx))            # column-convention operator R(h+,hx)
    kterm = kap * wedge_col(hp, hx)
    rJ = rho_col(Jz)
    dplus = np.abs(RF - kterm - 0.5 * rJ).max(); dminus = np.abs(RF - kterm + 0.5 * rJ).max()
    RP = Rpol_col(u0)
    RFo = BsTi @ RF @ BsT
    print(f"s={s:.4f} kappa={kap:.4f}: |R_F(h+,hx) - kappa h+^hx -/+ (1/2)rho(J_z)| = {dplus:.1e} / {dminus:.1e};  "
          f"|[R_F, R_pol]| = {np.abs(RF @ RP - RP @ RF).max():.1e}")
    print(f"     components: (h+,hx) plane {RFo[0, 1]:+.4f}; (xz,yz) plane {RFo[2, 3]:+.4f}; (shift x, shift y) plane {RFo[6, 7]:+.4f};"
          f" others max {np.abs(RFo - RFo[0, 1] * (np.eye(10)[[0]].T @ np.eye(10)[[1]] - np.eye(10)[[1]].T @ np.eye(10)[[0]]) - RFo[2, 3] * (np.eye(10)[[2]].T @ np.eye(10)[[3]] - np.eye(10)[[3]].T @ np.eye(10)[[2]]) - RFo[6, 7] * (np.eye(10)[[6]].T @ np.eye(10)[[7]] - np.eye(10)[[7]].T @ np.eye(10)[[6]])).max():.1e}")
    if s > 0:
        ko = BsTi @ kterm @ BsT
        Sk = sgn * spin(ko)
        Pp = (np.eye(32) + chi) / 2
        ev = np.linalg.eigvals(Sk)
        evp = np.linalg.eigvals(Sk @ Pp + 0 * Pp)
        vals, counts = np.unique((np.linalg.eigvals(Sk).imag / kap).round(6), return_counts=True)
        print(f"     kappa-term on the 32 spinors: anti-Hermitian {np.abs(Sk + Sk.conj().T).max():.1e}; commutes with chirality "
              f"{np.abs(Sk @ chi - chi @ Sk).max():.1e}; eigenvalues / (i kappa): {dict(zip(vals.tolist(), counts.tolist()))}")
        # action on gravitons
        print(f"     kappa-term acting on h+: = {(-Gform(ETA, hp, hp, lam) * kap):+.4f} x hx  (so it rotates the graviton polarisations): "
              f"{np.abs(kterm @ vec(hp) + kap * Gform(ETA, hp, hp, lam) * vec(hx)).max():.1e}")
        # commutes with so(V_-) = su(2)_L + su(2)_R, and with which part of so(6)?
        cm = max(np.abs(kterm @ X - X @ kterm).max() for X in T + Jm)
        print(f"     commutes with so(V_-) (SU(2)_L x SU(2)_R): {cm:.1e}")
