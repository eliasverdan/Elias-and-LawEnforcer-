"""O lens, O1: orbit-space stratification of the composite cone and of Sym^2(C^8) under Pati-Salam,
Michel's critical-orbit criterion, and Morse indices of the rank-one (SM) orbit.

Conventions copied from the referee's r1_cone_casimir.py (own re-implementation, nothing imported):
C^8 = C^4 (colour I, lepton = index 3) x C^2 (SU(2)_R a, up = 0), index 2I+a.
X in M_{4x2}(C) transforms X -> U X V^T; H in Sym^2(C^8) transforms H -> g H g^T, g = U (x) V.
Cone: H_(Ia),(Jb) = X_(Ja) X_(Ib).  SU(2)_L acts trivially on both (adds 3 to every PS stabiliser).
Stabiliser dimensions are Lie-algebra dimensions in su(4)+su(2)_R (18); PS numbers = +3.
Michel: an orbit isolated in its stratum is critical for every invariant smooth function; locally this is
N^{G_x} = 0, where N is the normal slice inside the unit sphere and G_x the stabiliser (checked on the Lie algebra).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
rng = np.random.default_rng(230923)
np.set_printoptions(precision=5, suppress=True, linewidth=170)

def gm(n):
    out = []
    for i in range(n):
        for j in range(i+1, n):
            A = np.zeros((n, n), complex); A[i, j] = A[j, i] = 0.5; out.append(A)
            B = np.zeros((n, n), complex); B[i, j] = -0.5j; B[j, i] = 0.5j; out.append(B)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        out.append(np.diag(d).astype(complex)/np.sqrt(2*k*(k+1)))
    return out
T4 = gm(4); T2 = gm(2)
GEN8 = [np.kron(T, np.eye(2)) for T in T4] + [np.kron(np.eye(4), t) for t in T2]
GENX = [(T, np.zeros((2, 2))) for T in T4] + [(np.zeros((4, 4)), t) for t in T2]

def composite(X):
    # H_(Ia),(Jb) = X_(Ja) X_(Ib)
    return np.einsum('ja,ib->iajb', X, X).reshape(8, 8)
def P6(H):
    Ht = H.reshape(4, 2, 4, 2)
    return ((Ht - Ht.transpose(2, 1, 0, 3))/2).reshape(8, 8)

# real vectorisation
def rX(X): return np.concatenate([X.real.ravel(), X.imag.ravel()])
def cX(v): return (v[:8] + 1j*v[8:]).reshape(4, 2)
IU = np.triu_indices(8)
WT = np.where(IU[0] == IU[1], 1.0, np.sqrt(2.0))       # isometric coordinates on Sym^2
def rH(H):
    u = H[IU]*WT
    return np.concatenate([u.real, u.imag])
def cH(v):
    u = (v[:36] + 1j*v[36:])/WT
    H = np.zeros((8, 8), complex); H[IU] = u; H = H + H.T - np.diag(np.diag(H)); return H

def actX(k, X):
    T, t = GENX[k]; return -1j*(T@X + X@t.T)
def actH(k, H):
    T = GEN8[k]; return -1j*(T@H + H@T.T)

def stab_and_fixed(v, arena):
    """returns (stab dim in su4+su2R, dim of stabiliser-fixed normal slice inside the sphere)"""
    if arena == 'X':
        c, r, act = cX, rX, actX
    else:
        c, r, act = cH, rH, actH
    x = c(v)
    M = np.array([r(act(k, x)) for k in range(18)]).T            # columns: tangent vectors
    U, s, Vt = np.linalg.svd(M)
    rank = int(np.sum(s > 1e-9*max(1, s.max())))
    stab_basis = Vt[rank:].T                                    # coefficient vectors of stabiliser algebra
    n = len(v)
    # orbit tangent + radial
    T_or = U[:, :rank]
    B = np.column_stack([T_or, v/np.linalg.norm(v)])
    Qb, _ = np.linalg.qr(B)
    Pn = np.eye(n) - Qb@Qb.T                                    # projector on normal slice in the sphere
    # fixed space of stabiliser algebra: common kernel of the real matrices of stabiliser elements
    if stab_basis.shape[1] == 0:
        return 18 - rank, int(np.linalg.matrix_rank(Pn, tol=1e-8))
    mats = []
    for cvec in stab_basis.T:
        L = np.zeros((n, n))
        for j in range(n):
            e = np.zeros(n); e[j] = 1
            L[:, j] = r(sum(cvec[k]*act(k, c(e)) for k in range(18)))
        mats.append(L)
    K = np.vstack(mats)
    _, sk, Vk = np.linalg.svd(K)
    rk = int(np.sum(sk > 1e-9*max(1, sk.max())))
    F = Vk[rk:].T                                               # fixed subspace basis
    fixed_in_slice = np.linalg.matrix_rank(Pn@F, tol=1e-8) if F.shape[1] else 0
    return 18 - rank, int(fixed_in_slice)

def unit(v): return v/np.linalg.norm(v)
e = np.eye(4); f = np.eye(2)
LEP, UP, DN = 3, 0, 1

print("=== O1(a) composite cone = image of the linear rep X in (4,1,2), X ~ -X ===")
print("Orbit invariants on the unit sphere: delta = det(X^dag X)/(tr X^dag X)^2 in [0, 1/4] (Schmidt data).")
Xpts = {
    'rank one  X = e_lep (x) e_up  (nu_R line)': np.outer(e[LEP], f[UP]).astype(complex),
    'rank one, other orientation (quark,up)': np.outer(e[0], f[UP]).astype(complex),
    'generic (random X)': rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)),
    's2/s1 = 0.5: e_lep e_up + 0.5 e_q3 e_dn': np.outer(e[LEP], f[UP]) + 0.5*np.outer(e[2], f[DN]) + 0j,
    'max spread: e_lep e_up + e_q3 e_dn': np.outer(e[LEP], f[UP]) + np.outer(e[2], f[DN]) + 0j,
    'max spread, other: e_lep e_up + e_q3 e_dn (rotated)': (np.outer(e[LEP]+e[1], f[UP]) + np.outer(e[2]-1j*e[0], f[DN]))/np.sqrt(2),
}
for name, X in Xpts.items():
    X = X/np.linalg.norm(X)
    G = X.conj().T@X; delta = np.real(np.linalg.det(G))/np.real(np.trace(G))**2
    sd, fx = stab_and_fixed(rX(X), 'X')
    print("  %-52s delta = %.4f  stab(su4+su2R) = %2d  PS stab = %2d  orbit dim = %2d  fixed normal-slice dim = %d  -> %s"
          % (name, delta, sd, sd+3, 18-sd, fx, "ISOLATED in stratum (critical for all invariant f)" if fx == 0 else "not isolated"))

print("\n=== O1(b) linear arena Sym^2(C^8) = (10,1,3)+(6,1,1) (real dim 72) ===")
def wprod(c, r): return np.kron(c, r)
Hpts = {}
w = wprod(e[LEP], f[UP]); Hpts['rank-one product w w^T, w = e_lep x e_up (= cone rank one)'] = np.outer(w, w)
for s2 in (0.3, 1/np.sqrt(2)):
    s1 = np.sqrt(1 - s2**2); w = s1*wprod(e[LEP], f[UP]) + s2*wprod(e[2], f[DN])
    Hpts['rank-one entangled w w^T, Schmidt s2 = %.3f' % s2] = np.outer(w, w)
Hpts['cone max-spread point H(X_ms)'] = composite(np.outer(e[LEP], f[UP]) + np.outer(e[2], f[DN]) + 0j)
eps = np.array([[0, 1], [-1, 0]], complex)
m_null = np.zeros((4, 4), complex); m_null[0, 1], m_null[1, 0] = 1, -1          # e1^e2 decomposable (null 6-vector)
Hpts['pure sextet, null (decomposable) e1^e2 (x) eps'] = np.kron(m_null, eps)
m_real = np.zeros((4, 4), complex); m_real[0, 1], m_real[1, 0], m_real[2, 3], m_real[3, 2] = 1, -1, 1, -1   # self-dual real
Hpts['pure sextet, real (non-null) e12+e34 (x) eps'] = np.kron(m_real, eps)
Hpts['eight equal singular values H = 1_8'] = np.eye(8, dtype=complex)
Hr = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); Hr = Hr + Hr.T
Hpts['generic random H'] = Hr
Hpts['generic pure decuplet (1-P6)H'] = Hr - P6(Hr)
for name, H in Hpts.items():
    H = H/np.linalg.norm(H)
    sv = np.linalg.svd(H, compute_uv=False)
    sd, fx = stab_and_fixed(rH(H), 'H')
    print("  %-58s rank %d  sextet frac %.3f  stab = %2d  PS stab = %2d  fixed slice = %2d  -> %s"
          % (name, int(np.sum(sv > 1e-9)), np.linalg.norm(P6(H))**2, sd, sd+3, fx, "ISOLATED" if fx == 0 else "not isolated"))

# ---------------- Michel numerics: random PS-invariant smooth functions ----------------
def invariants(H):
    G = H.conj().T@H
    Gt = G.reshape(4, 2, 4, 2)
    Mc = np.einsum('iaja->ij', Gt); MR = np.einsum('iaib->ab', Gt)
    S = P6(H); GS = S.conj().T@S
    s = S.reshape(4, 2, 4, 2)[:, 0, :, 1]                      # sextet s_IJ (times eps_{01})
    pf = s[0, 1]*s[2, 3] - s[0, 2]*s[1, 3] + s[0, 3]*s[1, 2]
    dh = np.linalg.det(H)                                        # holomorphic PS (indeed SU(8)) invariant, degree 8
    return np.array([np.real(np.trace(G)), np.real(np.trace(G@G)), np.real(np.trace(GS)), np.real(np.trace(GS@GS)),
                     np.real(np.trace(Mc@Mc)), np.real(np.trace(MR@MR)), np.real(np.trace(G@G@G)), abs(pf)**2,
                     np.real(np.trace(G@GS)), np.real(np.trace(Mc@Mc@Mc)),
                     np.real(pf), np.imag(pf), np.real(dh), np.imag(dh)])   # phase-sensitive (holomorphic) invariants
NI = 14
def make_random_f(seed):
    r = np.random.default_rng(seed)
    a = r.normal(size=NI); b = r.normal(size=(NI, NI)); c = r.normal(size=3)
    def F(I):
        return a@I + 0.3*I@b@I + np.sin(c[0]*I[1] + c[1]*I[2]) + np.exp(-c[2]**2*I[4]) + np.cos(I[7] + I[3])
    return F
def grad_fd(fun, v, h=1e-6):
    g = np.zeros_like(v)
    for i in range(len(v)):
        d = np.zeros_like(v); d[i] = h
        g[i] = (fun(v + d) - fun(v - d))/(2*h)
    return g
def tang_ratio(fun, v):
    v = unit(v); g = grad_fd(fun, v); gt = g - (g@v)*v
    return np.linalg.norm(gt)/max(np.linalg.norm(g), 1e-300)
print("\n=== O1(c) Michel check: |grad tangential to the unit sphere| / |grad| for 6 random PS-invariant smooth functions ===")
fs = [make_random_f(100 + k) for k in range(6)]
print("  cone (functions of H(X), X on the unit sphere of C^8 = R^16):")
for name, X in Xpts.items():
    X = X/np.linalg.norm(X)
    rat = [tang_ratio(lambda v, F=F: F(invariants(composite(cX(v)))), rX(X)) for F in fs]
    print("    %-52s %s" % (name, " ".join("%.1e" % x for x in rat)))
print("  linear arena (functions of H on the unit sphere of R^72):")
for name, H in Hpts.items():
    H = H/np.linalg.norm(H)
    rat = [tang_ratio(lambda v, F=F: F(invariants(cH(v))), rH(H)) for F in fs]
    print("    %-58s %s" % (name, " ".join("%.1e" % x for x in rat)))

# ---------------- Morse indices at the rank-one orbit ----------------
def hess_fd(fun, v, h=1e-4):
    n = len(v); Hm = np.zeros((n, n)); f0 = fun(v)
    for i in range(n):
        for j in range(i, n):
            di = np.zeros(n); di[i] = h; dj = np.zeros(n); dj[j] = h
            val = (fun(v+di+dj) - fun(v+di-dj) - fun(v-di+dj) + fun(v-di-dj))/(4*h*h)
            Hm[i, j] = Hm[j, i] = val
    return Hm
def inertia(M, tol):
    ev = np.linalg.eigvalsh((M + M.T)/2)
    return int(np.sum(ev > tol)), int(np.sum(abs(ev) <= tol)), int(np.sum(ev < -tol)), ev
def sphere_hessian(fun, v):
    v = unit(v); n = len(v)
    g = grad_fd(fun, v); Hm = hess_fd(fun, v)
    P = np.eye(n) - np.outer(v, v)
    Rh = P@Hm@P - (g@v)*P
    # restrict to tangent space basis
    Q, _ = np.linalg.qr(P)
    U, s, _ = np.linalg.svd(P); Tb = U[:, :n-1]
    return Tb.T@Rh@Tb, Tb
t_ = lambda H: np.real(np.trace(H.conj().T@H))
q_ = lambda H: np.real(np.trace(np.linalg.matrix_power(H.conj().T@H, 2)))
print("\n=== O1(d) Morse indices of the rank-one orbit (fixed norm = on the unit sphere) ===")
H0 = np.outer(wprod(e[LEP], f[UP]), wprod(e[LEP], f[UP])).astype(complex)
# reproduce paper prop:spectral-saddle: V_sp = 2 c4 q - 2 c2 t at H0 = w l l^T, w^2 = c2/(2 c4) ; full 72-dim Hessian inertia (1,15,56)
c2, c4 = 1.0, 1.0; wv = np.sqrt(c2/(2*c4))
Vsp = lambda v: 2*c4*q_(cH(v)) - 2*c2*t_(cH(v))
Hm = hess_fd(Vsp, rH(wv*H0), h=1e-4)
p, z, nneg, _ = inertia(Hm, 1e-5)
print("  REPRODUCTION paper prop:spectral-saddle (V_sp = c4 Tr D^4 - c2 Tr D^2, H part, at its rank-one saddle):"
      " inertia (pos, zero, neg) = (%d, %d, %d)   [paper: (1, 15, 56)]" % (p, z, nneg))
# sec9 V0 H part: lam (t - w^2)^2 + kappa (t^2 - q) + eta ||S||^2 at H0 w=1
lam, kap, eta_ = 1.0, 0.7, 0.5
V0 = lambda v: lam*(t_(cH(v)) - 1)**2 + kap*(t_(cH(v))**2 - q_(cH(v))) + eta_*np.linalg.norm(P6(cH(v)))**2
Hm = hess_fd(V0, rH(H0), h=1e-4)
p, z, nneg, _ = inertia(Hm, 1e-5)
print("  REPRODUCTION sec9 thm:eft-vacuum H part at H0: inertia = (%d, %d, %d)   [paper: 9 H-gauge zeros, positive on the rest: (63, 9, 0)]" % (p, z, nneg))
# fixed-norm (sphere) Morse index, linear arena, pure single trace q and sec9 shape kappa(t^2-q)+eta||S||^2
for name, fun in (("spectral single trace  q = tr(H^dag H)^2", lambda v: q_(cH(v))),
                  ("sec9 shape  kappa(t^2 - q) + eta||S||^2", lambda v: kap*(t_(cH(v))**2 - q_(cH(v))) + eta_*np.linalg.norm(P6(cH(v)))**2)):
    Rh, _ = sphere_hessian(fun, rH(H0))
    p, z, nneg, _ = inertia(Rh, 1e-5)
    print("  linear arena, sphere S^71, %-44s (pos, zero, neg) = (%d, %d, %d)" % (name, p, z, nneg))
# cone
X0 = np.outer(e[LEP], f[UP]).astype(complex)
qJ = lambda: None
for name, fun in (("spectral single trace q(H(X))", lambda v: q_(composite(cX(v)))),
                  ("double trace t(H(X))^2", lambda v: t_(composite(cX(v)))**2),
                  ("sec9 shape kappa(t^2-q)+eta||S||^2 on H(X)", lambda v: kap*(t_(composite(cX(v)))**2 - q_(composite(cX(v)))) + eta_*np.linalg.norm(P6(composite(cX(v))))**2)):
    Rh, Tb = sphere_hessian(fun, rX(X0))
    p, z, nneg, ev = inertia(Rh, 1e-5)
    print("  cone, sphere S^15,        %-44s (pos, zero, neg) = (%d, %d, %d)" % (name, p, z, nneg))
    if name.startswith("spectral"):
        w_, V_ = np.linalg.eigh(Rh)
        negv = Tb@V_[:, w_ < -1e-5]
        # which X components carry the negative directions? charge Q_J = 2 T3R - (3/2)(B-L)
        BL = np.array([1/3, 1/3, 1/3, -1.0]); T3R = np.array([0.5, -0.5])
        QJ = 2*T3R[None, :] - 1.5*BL[:, None]
        mask = np.concatenate([(QJ < 0).ravel(), (QJ < 0).ravel()]).astype(float)
        frac = np.sum((negv*mask[:, None])**2)/np.sum(negv**2)
        print("      Q_J = 2T3R - (3/2)(B-L) on X components (rows colour q1,q2,q3,lep; cols up,down):\n", QJ)
        print("      fraction of the negative (Morse) eigenspace lying in Q_J < 0 components (quark, R-down) = d_R type: %.6f" % frac)
        print("      negative eigenvalues:", np.round(w_[w_ < -1e-5], 5))
print("DONE")
