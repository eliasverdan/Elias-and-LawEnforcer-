"""Referee's independent implementation of the E2E potential (imports neither e2e_common nor ro_common).

Conventions re-derived from E2E_FROZEN D1-D4:
  H complex symmetric 8x8, index 2c + alpha (colour c = 0..3, weak alpha = 0 (R-up), 1 (R-down)).
  Canonical real coordinates: any real basis E_A of Sym^2(C^8) orthonormal for <X, Y> = 2 Re tr(X^dag Y)
  (so tr H H^dag = |q|^2/2).  Here: the natural basis followed by a seeded random rotation O in SO(72), so the
  coordinates differ from the record's Hbasis; every spectrum used below is basis independent.
  V_tree = m0^2 T + (1/b)[(1 - kappa) S + (kappa/8) T^2],  T = tr G, S = tr G^2, G = H H^dag,  b = 1/(8 g^2).
  Vector masses: own orthonormal su(4) (Gram-Schmidt of random traceless Hermitian matrices, tr T^a T^b = delta/2) and
  su(2)_R generators acting as delta H = T H + H T^T;  M^2_ab = 2 g^2 Re tr(X_a^dag X_b), X_a = T_a H + H T_a^T.
  Fermions: 8 Weyl, masses^2 = eig(yM^2 H H^dag), yM^2 = 8 g^2.   Bidoublet: a + eig(Tr_colour G)/(2b), each x4.
  CW (MS-bar, Landau): scalar x^2(ln|x|/mu^2 - 3/2), vector 3x^2(ln x/mu^2 - 5/6), Weyl -2x^2(ln x/mu^2 - 3/2), /64pi^2.
"""
import numpy as np

G_C = 0.53513
GSQ = G_C**2
B = 1/(8*GSQ)
YM2 = 8*GSQ
P64 = 64*np.pi**2
P16 = 16*np.pi**2
LAM, MN, MR = 9.766e14, 1.479e14, 4.431e13
_CFG = {'R': (1.0, MN/LAM, 0.0), 'M1': (0.5, MN/LAM, 0.0), 'M2': (2.0, MN/LAM, 0.0), 'W': (1.0, MR/LAM, 0.0),
        'A': (1.0, MN/LAM, 1.0)}


def cfg(name):
    mu0, w, aos = _CFG[name]
    s = w*w/2
    return dict(name=name, mu0=mu0, mu2=mu0**2, w=w, sigma=s, a=aos*s, r_w=w*np.sqrt(B), t=float(np.log(w/mu0)))


# ---------------- own real basis of Sym^2(C^8) ----------------
def _natural_basis():
    out = []
    for i in range(8):
        for j in range(i, 8):
            M = np.zeros((8, 8), complex)
            if i == j:
                M[i, i] = 1/np.sqrt(2)
            else:
                M[i, j] = M[j, i] = 0.5
            out.append(M)
            out.append(1j*M)
    return np.array(out)


def _rotation(n, seed):
    rng = np.random.default_rng(seed)
    Q, R = np.linalg.qr(rng.normal(size=(n, n)))
    return Q*np.sign(np.diag(R))


EB = np.tensordot(_rotation(72, 90210), _natural_basis(), axes=(1, 0))    # (72, 8, 8)
EBf = EB.reshape(72, 64)


def H_of(q):
    return np.tensordot(q, EB, axes=(0, 0))


def q_of(H):
    return 2*np.real(np.conj(EBf) @ H.reshape(64))


# ---------------- own generators ----------------
def _herm_basis(n, seed):
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < n*n - 1:
        X = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
        X = (X + X.conj().T)/2
        X -= np.trace(X)/n*np.eye(n)
        for Y in out:
            X -= 2*np.real(np.trace(Y @ X))*Y
        nr = np.sqrt(2*np.real(np.trace(X @ X)))
        if nr > 1e-8:
            out.append(X/nr)
    return out


T4 = _herm_basis(4, 11)
T2 = _herm_basis(2, 12)
GEN = [np.kron(t, np.eye(2)) for t in T4] + [np.kron(np.eye(4), t) for t in T2]    # 15 SU(4) + 3 SU(2)_R
GEN4, GEN2 = GEN[:15], GEN[15:]


def vec_m2(H, g=G_C):
    X = np.array([T @ H + H @ T.T for T in GEN]).reshape(18, 64)
    M2 = 2*g*g*np.real(np.conj(X) @ X.T)
    return np.linalg.eigvalsh(M2)


def casimir(H, gens):
    """sum_a |T_a.H|^2 / |H|^2 with |X|^2 = 2 Re tr X^dag X (= C2 on an irrep)."""
    s = sum(2*np.real(np.trace((T @ H + H @ T.T).conj().T @ (T @ H + H @ T.T))) for T in gens)
    return s/(2*np.real(np.trace(H.conj().T @ H)))


# ---------------- tree pieces ----------------
def TS(H):
    G = H @ H.conj().T
    return float(np.real(np.trace(G))), float(np.real(np.trace(G @ G))), G


def V_tree(H, m0sq, kap):
    T, S, _ = TS(H)
    return m0sq*T + ((1 - kap)*S + kap*T*T/8)/B


def hess_quartic_parts(H):
    """Hessians (72x72, own basis) of S and of T^2 at H, from D^2S[X,Y] = 2 tr(DG_X DG_Y) + 4 Re tr(G X Y^dag),
    D^2 T^2 = 2 DT_X DT_Y + 2 T D^2T, DT_X = 2 Re tr(X H^dag), D^2T[X,Y] = 2 Re tr(X Y^dag) (= delta in this basis)."""
    T, S, G = TS(H)
    Hd = H.conj().T
    DG = np.einsum('aij,jk->aik', EB, Hd) + np.einsum('ij,akj->aik', H, np.conj(EB))     # X H^dag + H X^dag
    DGf = DG.reshape(72, 64)
    t1 = 2*np.real(DGf @ np.transpose(DG, (0, 2, 1)).reshape(72, 64).T)                    # 2 tr(DG_A DG_B)
    GX = np.einsum('ij,ajk->aik', G, EB).reshape(72, 64)                                    # (G X_A)
    t2 = 4*np.real(GX @ np.conj(EBf).T)                                                      # 4 Re tr(G X_A X_B^dag)
    HS = t1 + t2
    HS = (HS + HS.T)/2
    DT = 2*np.real(np.einsum('aij,ji->a', EB, Hd))
    HT2 = 2*np.outer(DT, DT) + 2*T*np.eye(72)
    return HS, HT2


def hess_tree(H, m0sq, kap):
    HS, HT2 = hess_quartic_parts(H)
    return m0sq*np.eye(72) + ((1 - kap)*HS + kap*HT2/8)/B


def hess_tree_fd(H, m0sq, kap, h=1e-4):
    """Own finite-difference Hessian of V_tree (independent check of hess_tree)."""
    q0 = q_of(H)
    hh = h*max(1.0, np.linalg.norm(q0))
    f = lambda q: V_tree(H_of(q), m0sq, kap)
    n = 72
    M = np.zeros((n, n))
    f0 = f(q0)
    for i in range(n):
        ei = np.zeros(n); ei[i] = hh
        M[i, i] = (f(q0 + ei) - 2*f0 + f(q0 - ei))/hh**2
        for j in range(i):
            ej = np.zeros(n); ej[j] = hh
            M[i, j] = M[j, i] = (f(q0 + ei + ej) - f(q0 + ei - ej) - f(q0 - ei + ej) + f(q0 - ei - ej))/(4*hh*hh)
    return M


# ---------------- CW functions ----------------
def cw(x, mu2, c, n):
    x = np.asarray(x, float)
    ax = np.abs(x)
    m = ax > 1e-300
    out = np.zeros_like(x)
    out[m] = x[m]**2*(np.log(ax[m]/mu2) - c)
    return n*out/P64


def fs(x, mu2):
    return cw(x, mu2, 1.5, 1.0)


def fv(x, mu2):
    return cw(np.clip(x, 0, None), mu2, 5/6, 3.0)


def fF(x, mu2):
    return cw(np.clip(x, 0, None), mu2, 1.5, -2.0)


# first and second derivatives of n x^2 (ln|x|/mu2 - c)/64pi^2
def d1(x, mu2, c, n):
    x = np.asarray(x, float)
    out = np.zeros_like(x)
    m = np.abs(x) > 1e-300
    out[m] = x[m]*(2*np.log(np.abs(x[m])/mu2) - 2*c + 1)
    return n*out/P64


def d2(x, mu2, c, n):
    x = np.asarray(x, float)
    out = np.full_like(x, -np.inf)
    m = np.abs(x) > 1e-300
    out[m] = 2*np.log(np.abs(x[m])/mu2) - 2*c + 3
    return n*out/P64


def bidoublet_m2(H, a):
    _, _, G = TS(H)
    Bc = sum(G[2*c:2*c + 2, 2*c:2*c + 2] for c in range(4))
    return np.repeat(a + np.linalg.eigvalsh(Bc)/(2*B), 4)


def ferm_m2(H):
    _, _, G = TS(H)
    return np.linalg.eigvalsh(YM2*G)


def pieces(H, m0sq, kap, c, hloop=True):
    mu2 = c['mu2']
    out = dict(tree=V_tree(H, m0sq, kap), vec=float(np.sum(fv(vec_m2(H), mu2))), ferm=float(np.sum(fF(ferm_m2(H), mu2))),
               phi=float(np.sum(fs(bidoublet_m2(H, c['a']), mu2))))
    out['hloop'] = float(np.sum(fs(np.linalg.eigvalsh(hess_tree(H, m0sq, kap)), mu2))) if hloop else 0.0
    return out


# ---------------- named directions (unit T) ----------------
def e(i):
    v = np.zeros(8, complex); v[i] = 1; return v


def unitT(H):
    return H/np.sqrt(np.real(np.trace(H @ H.conj().T)))


D5 = unitT(np.outer(e(6), e(6)))                                    # lepton colour 3, R-up
C4 = unitT(sum(np.outer(e(2*c), e(2*c)) for c in range(4)))         # I_4 x u u^T
E_pt = unitT(np.outer((e(6) + e(1))/np.sqrt(2), (e(6) + e(1))/np.sqrt(2)))   # maximally entangled rank one


def ray_spectrum(Hhat, kap):
    """Along H = r Hhat (unit T) every mass^2 is alpha + beta r^2 with fixed eigenvectors:
       H loop: m0^2 + k_i r^2 (k = eig of the quartic Hessian at Hhat); vectors v_i r^2; fermions f_i r^2;
       bidoublet a + mu_i r^2 (x4)."""
    HS, HT2 = hess_quartic_parts(Hhat)
    K = ((1 - kap)*HS + kap*HT2/8)/B
    T, S, G = TS(Hhat)

    def clean(x):
        x = np.array(x, float)
        x[np.abs(x) < 1e-12*max(1.0, np.max(np.abs(x)))] = 0.0      # exact zero modes (unbroken generators etc.)
        return x
    return dict(k=np.linalg.eigvalsh(K), v=clean(vec_m2(Hhat)), f=clean(ferm_m2(Hhat)), mu=clean(bidoublet_m2(Hhat, 0.0)),
                Qtree=((1 - kap)*S + kap*T*T/8)/B)


def ray_pieces(sp, r, m0sq, c, mu2=None, which=('tree', 'vec', 'ferm', 'phi', 'hloop')):
    """V, dV/dr, d2V/dr2 of each piece on the ray (exact mode sums; a mode with x = 0 and beta != 0 gives d2 = -inf)."""
    mu2 = c['mu2'] if mu2 is None else mu2
    a = c['a']
    res = {}
    if 'tree' in which:
        Q = sp['Qtree']
        res['tree'] = (m0sq*r*r + Q*r**4, 2*m0sq*r + 4*Q*r**3, 2*m0sq + 12*Q*r*r)
    groups = dict(vec=(0.0, sp['v'], 5/6, 3.0, True), ferm=(0.0, sp['f'], 1.5, -2.0, True),
                  phi=(a, sp['mu'], 1.5, 1.0, False), hloop=(m0sq, sp['k'], 1.5, 1.0, False))
    for name, (al, be, cc, n, clip) in groups.items():
        if name not in which:
            continue
        x = al + be*r*r
        if clip:
            x = np.clip(x, 0, None)
        V = float(np.sum(cw(x, mu2, cc, n)))
        xp = 2*be*r
        xpp = 2*be
        D1 = float(np.sum(d1(x, mu2, cc, n)*xp))
        with np.errstate(invalid='ignore'):
            t2 = d2(x, mu2, cc, n)*xp*xp
        t2 = np.where(np.abs(xp) < 1e-300, 0.0, t2)
        D2 = float(np.sum(t2 + d1(x, mu2, cc, n)*xpp))
        res[name] = (V, D1, D2)
    return res


def tune_ray(sp, c, kap, hloop=True, r=None, extra_force=None):
    """m0^2 with dV_eff/dr = 0 at r (default r_w) on the ray; returns m0^2, V, d2."""
    from scipy.optimize import brentq
    r = c['r_w'] if r is None else r
    which = ('tree', 'vec', 'ferm', 'phi', 'hloop') if hloop else ('tree', 'vec', 'ferm', 'phi')

    def force(m):
        p = ray_pieces(sp, r, m, c, which=which)
        f = sum(v[1] for v in p.values())
        if extra_force is not None:
            f += extra_force(m)
        return f
    mt = -2*sp['Qtree']*r*r
    D = max(abs(mt), 0.05*r*r/B)          # same bracketing rule as the record's tune_m0 (so the same root is found)
    lo, hi = mt - D, mt + D
    k = 0
    while force(lo)*force(hi) > 0 and k < 40:
        D *= 2
        lo, hi = mt - D, mt + D
        k += 1
    m = brentq(force, lo, hi, xtol=1e-18, rtol=1e-15, maxiter=500)
    p = ray_pieces(sp, r, m, c, which=which)
    return m, p, sum(v[0] for v in p.values()), sum(v[2] for v in p.values())


def str4(sp):
    """r^4 coefficient of STr M^4 on the unit-T ray: tr K^2 + sum_8 mu^2 (mu already repeated x4) + 3 sum v^2
    - 2 sum f^2, and its parts."""
    parts = dict(hloop=float(np.sum(sp['k']**2)), phi=float(np.sum(sp['mu']**2)), vec=3*float(np.sum(sp['v']**2)),
                 ferm=-2*float(np.sum(sp['f']**2)))
    return sum(parts.values()), parts
