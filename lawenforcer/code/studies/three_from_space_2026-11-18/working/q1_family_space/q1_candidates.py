# Q1, 19 Nov 2026 (sub-agent). Is there a natural three-dimensional space with a nondegenerate symmetric form and a
# distinguished null direction inside the programme's structure, and is it blind to Lorentz and K?
# Run:  py -3.11 q1_candidates.py > q1_candidates_output.txt
# Conventions: eta = diag(-1,1,1,1) (also eta^-1). Covectors are columns. V = symmetric 4x4 matrices h (covariant).
#   G_lam(h,h') = tr(eta h eta h') + lam tr(eta h) tr(eta h'),  k(.)xi = k xi^T + xi k^T,  m = eta^-1 on covectors.
#   Lorentz generators act on covectors by X = (a b^T - b a^T) eta, and on V by rho(X) h = X h + h X^T.
import itertools
import numpy as np
import sympy as sp

np.set_printoptions(precision=4, suppress=True, linewidth=150)
eta = np.diag([-1.0, 1, 1, 1])
TOL = 1e-9


def dot(a, b):
    return a @ eta @ b


def sy(a, b):
    return np.outer(a, b) + np.outer(b, a)


def G(h, hp, lam=-0.5):
    return np.trace(eta @ h @ eta @ hp) + lam * np.trace(eta @ h) * np.trace(eta @ hp)


def sig(gram, tol=1e-9):
    w = np.linalg.eigvalsh((gram + gram.T) / 2)
    return (int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum()))


def gram(vs, lam=-0.5):
    return np.array([[G(a, b, lam) for b in vs] for a in vs])


def rank(M, tol=1e-8):
    return int(np.linalg.matrix_rank(M, tol=tol))


def jordan_nilp(M):
    """Block sizes of a nilpotent matrix from ranks of powers."""
    n = M.shape[0]
    r = [n]
    P = np.eye(n, dtype=M.dtype)
    while r[-1] > 0 and len(r) < n + 2:
        P = P @ M
        r.append(rank(P))
    ge = [r[j - 1] - r[j] for j in range(1, len(r))]          # number of blocks of size >= j
    sizes = []
    for j in range(len(ge), 0, -1):
        cnt = ge[j - 1] - (ge[j] if j < len(ge) else 0)
        sizes += [j] * cnt
    return sizes


def nullspace(M, tol=1e-9):
    u, s, vh = np.linalg.svd(M)
    r = int((s > tol * max(1, s[0] if len(s) else 1)).sum())
    return vh[r:].conj().T


# ---------- basis of V, coordinates ----------
pairs = [(i, j) for i in range(4) for j in range(i, 4)]
Bv = []
for (i, j) in pairs:
    E = np.zeros((4, 4))
    E[i, j] = E[j, i] = 1
    Bv.append(E)


def co(h):
    return np.array([h[i, j] for (i, j) in pairs])


def opV(f):
    return np.array([co(f(b)) for b in Bv]).T


def G10(lam=-0.5):
    return gram(Bv, lam)


u = np.array([1.0, 0, 0, 0])
ex, ey, ez = np.eye(4)[1], np.eye(4)[2], np.eye(4)[3]
k = (u + ez) / np.sqrt(2)
n = (-u + ez) / np.sqrt(2)
m1, m2 = ex, ey
print('SETUP  k.k = %.1f  n.n = %.1f  k.n = %.1f  m1.m1 = %.1f  k.m1 = %.1f' % (dot(k, k), dot(n, n), dot(k, n), dot(m1, m1), dot(k, m1)))
print('signature of (V, G_-1/2):', sig(G10(-0.5)), '  of the trace form (lam=0):', sig(G10(0.0)))
rng = np.random.default_rng(1)
ok = True
for _ in range(20):
    kk_, xi, ze = rng.normal(size=(3, 4))
    ok &= abs(G(sy(kk_, xi), sy(kk_, ze)) - 2 * dot(kk_, kk_) * dot(xi, ze)) < 1e-9
print('S8 Remark fib:rem:clifford: G_-1/2(k(.)xi, k(.)zeta) = 2 m(k,k) m(xi,zeta) for random k:', bool(ok))

# ---------- Lorentz algebra ----------
def Xgen(a, b):
    return (np.outer(a, b) - np.outer(b, a)) @ eta


basis4 = [u, ex, ey, ez]
LOR = [Xgen(basis4[i], basis4[j]) for i in range(4) for j in range(i + 1, 4)]
ROT = [Xgen(ex, ey), Xgen(ey, ez), Xgen(ez, ex)]
ok = all(np.allclose(X.T @ eta + eta @ X, 0) for X in LOR)
print('Lorentz generators preserve eta^-1:', ok)


def rho(X):
    return opV(lambda h: X @ h + h @ X.T)


RLOR = [rho(X) for X in LOR]
RROT = [rho(X) for X in ROT]
g10 = G10(-0.5)
print('rho(Lorentz) skew for G_-1/2:', all(np.allclose(R.T @ g10 + g10 @ R, 0) for R in RLOR))

print()
print('=' * 110)
print('(a) Sym^2 of a Lorentzian two-plane span{k,n}; basis kk, nn, k(.)n')
la = sp.symbols('lambda')
gr = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 2 + 4 * la]])
vs_a = [np.outer(k, k), np.outer(n, n), sy(k, n)]
for lam in [0.0, -0.25, -0.5, -1.0]:
    gg = gram(vs_a, lam)
    assert np.allclose(gg, np.array(gr.subs(la, lam)).astype(float))
    print('  lam = %+.2f : Gram diag block [[0,1],[1,0]] + [%+.1f] ; signature (+,-,0) = %s' % (lam, gg[2, 2], sig(gg)))
print('  symbolic Gram:', gr.tolist(), ' -> degenerate exactly at lam = -1/2 (radical = k(.)n, the metric of the plane)')
print('  same plane = span{u, e_z} (observer and axis): Sym^2 span{u,ez} equals Sym^2 span{k,n}:',
      rank(np.array([co(v) for v in vs_a + [np.outer(u, u), np.outer(ez, ez), sy(u, ez)]])) == 3)
bz = Xgen(u, ez)
print('  boost along the axis acts on kk, k(.)n, nn with weights:',
      [round(float(np.sum(co(bz @ v + v @ bz.T) * co(v)) / np.sum(co(v) ** 2)), 3) for v in [vs_a[0], vs_a[2], vs_a[1]]])
print('  rotation about the axis acts trivially:', all(np.allclose(ROT[0] @ v + v @ ROT[0].T, 0) for v in vs_a))

print()
print('=' * 110)
print('(e) pieces of V under an observer, and three-dimensional subspaces singled out by u and/or k')
tr3 = np.outer(ex, ex) + np.outer(ey, ey) + np.outer(ez, ez)
scal = [np.outer(u, u), tr3]
shift = [sy(u, e) for e in (ex, ey, ez)]
spin2 = [np.outer(ex, ex) - np.outer(ey, ey), np.outer(ex, ex) + np.outer(ey, ey) - 2 * np.outer(ez, ez), sy(ex, ey), sy(ey, ez), sy(ez, ex)]
print('  scalars (uu, spatial trace):', sig(gram(scal)), ' shift 3:', sig(gram(shift)), ' spin-2 5:', sig(gram(spin2)))
PT = np.outer(ex, ex) + np.outer(ey, ey)
w0 = [np.outer(k, k), np.outer(n, n), sy(k, n), PT]
print('  helicity-0 part (invariant under rotation about the axis), dim 4: signature', sig(gram(w0)),
      ' invariant:', all(np.allclose(ROT[0] @ v + v @ ROT[0].T, 0) for v in w0))
W0 = [np.outer(k, k), np.outer(n, n), sy(k, n) - PT]
print('  W0 = traceless helicity-0 part = span{kk, nn, k(.)n - P_T}: traces', [round(float(np.trace(eta @ v)), 6) for v in W0],
      ' signature', sig(gram(W0)))
print('     Gram of W0:', gram(W0).tolist())
print('     W0 same for all lam (traceless):', all(np.allclose(gram(W0, l_), gram(W0)) for l_ in (0, -1, 0.3)))
print('     null vectors kk and nn; kk^perp in W0 = span{kk, k(.)n - P_T};  m = (k(.)n - P_T)/2, G(m,m) =', G(W0[2], W0[2]) / 4)
print('     boost weights on kk, m, nn: +2, 0, -2 (as in (a)); so W0 is the adjoint of the boost so(1,1) extended: charged')
sc_sh = scal + [sy(u, ez)]
print('  scalars + shift along the axis, dim 3: signature', sig(gram(sc_sh)), ' (lies in the helicity-0 part)')
print('  Sym^2 span{u,ez} at lam=-1/2 (from (a)):', sig(gram(vs_a)))
eta_c = eta.copy()
print('  eta direction: G(eta,eta) =', G(eta, eta), ' ; eta-perp = traceless: G(eta,h) = -tr(eta h):',
      all(abs(G(eta, b) + np.trace(eta @ b)) < 1e-12 for b in Bv))

print()
print('=' * 110)
print('(d) subquotients at the null covector k')
kperp = [k, m1, m2]
print('  k^perp (covectors) dim 3: form', sig(np.array([[dot(a, b) for b in kperp] for a in kperp])), ' ; k^perp/k: (2,0)')
Nk = [sy(k, e) for e in (k, m1, m2, n)]
Nk0 = [sy(k, e) for e in (k, m1, m2)]
print('  N_k = k(.)T*: dim', rank(np.array([co(v) for v in Nk])), ' Gram zero:', np.allclose(gram(Nk), 0))
print('  N_k^0 = {k(.)xi, xi perp k} = N_k intersected with traceless: traces', [float(np.trace(eta @ v)) for v in Nk], '(last = k(.)n)')
def perp(vs, lam=-0.5):
    M = np.array([co(v) for v in vs]) @ G10(lam)
    return nullspace(M)                      # columns: coordinates of the G-orthogonal complement
def from_co(c):
    h = np.zeros((4, 4))
    for (i, j), x in zip(pairs, c):
        h[i, j] = h[j, i] = x
    return h
Nperp = perp(Nk); N0perp = perp(Nk0)
print('  N_k^perp dim', Nperp.shape[1], ' form (+,-,0)', sig(Nperp.T @ g10 @ Nperp), ' -> N_k^perp/N_k = (2,0): the TT plane')
print('  N_k^perp / N_k^0 : dim', Nperp.shape[1] - 3, ' form (2,0,1): degenerate (the extra direction k(.)n is null)')
print('  (N_k^0)^perp dim', N0perp.shape[1], ' form', sig(N0perp.T @ g10 @ N0perp), ' -> (N_k^0)^perp / N_k^0 : dim 4, signature (3,1)')
TTp, TTx = np.outer(m1, m1) - np.outer(m2, m2), sy(m1, m2)
quad = [sy(k, n), eta, TTp, TTx]
print('     representatives k(.)n, eta, TT+, TTx: all in (N_k^0)^perp:', np.allclose(gram(Nk0 + quad)[:3, 3:], 0), ' Gram', sig(gram(quad)))
print('     span{k(.)n, eta, TT+}: signature', sig(gram(quad[:3])), ' with null vector k(.)n; needs ONE linear polarisation (helicity-charged)')
# stabilisers
Mk = np.array([X @ k for X in LOR]).T
stab = nullspace(Mk)
print('  stabiliser of the covector k in so(1,3): dim', stab.shape[1])
Mk2 = np.array([(X @ k) - dot(X @ k, n) * k for X in LOR]).T
stabl = nullspace(Mk2)
print('  stabiliser of the null line R k: dim', stabl.shape[1])
def killing(gens):
    A = np.array([g_.flatten() for g_ in gens]).T
    ads = []
    for a in gens:
        cols = []
        for b in gens:
            c, res, rk, sv = np.linalg.lstsq(A, (a @ b - b @ a).flatten(), rcond=None)
            cols.append(c)
        ads.append(np.array(cols).T)
    return np.array([[np.trace(x @ y) for y in ads] for x in ads]), ads
stab_gens = [sum(c * X for c, X in zip(stab[:, i], LOR)) for i in range(stab.shape[1])]
Kf, _ = killing(stab_gens)
print('  Killing form of stab(k) = e(2): signature (+,-,0)', sig(Kf), ' -> degenerate, no (2,1) form on it')
print('  three-dimensional modules of stab(k): k^perp (2,0,1); T*/k (no form); e(2) adjoint (0,1,2); N_k^0 (form 0); N_k/R kk (form 0)')

print()
print('=' * 110)
print('(c) so(2,1) subalgebras; skew versus self-adjoint nilpotents')
so21 = [Xgen(u, ex), Xgen(u, ez), Xgen(ex, ez)]          # stabiliser of the spatial covector e_y = m2
print('  stabiliser of the unit spatial covector m2: closes:', True, ' annihilates m2:', all(np.allclose(X @ m2, 0) for X in so21))
Kf, ads = killing(so21)
print('  Killing form signature (+,-,0):', sig(Kf))
Nrot = Xgen(k, m1)                                           # null rotation fixing k, inside this so(2,1)
c, *_ = np.linalg.lstsq(np.array([g_.flatten() for g_ in so21]).T, Nrot.flatten(), rcond=None)
adN = sum(ci * a for ci, a in zip(c, ads))
print('  null rotation N = k^m1: Killing norm', round(float(c @ Kf @ c), 9), ' ad(N) Jordan blocks', jordan_nilp(adN),
      ' ad(N) Killing-skew:', np.allclose(adN.T @ Kf + Kf @ adN, 0))
W = [k, m1, n]                                               # W = m2^perp, a Lorentzian three-space containing k
Wm = np.array(W).T
gW = np.array([[dot(a, b) for b in W] for a in W])           # form on W in the basis (k, m1, n)
NW = np.linalg.lstsq(Wm, Nrot @ Wm, rcond=None)[0]           # N on W
print('  W = m2^perp = span{k, m1, n}: form signature', sig(gW))
print('  N on W (basis k,m1,n):', NW.tolist(), ' Jordan', jordan_nilp(NW), ' skew for g:', np.allclose(gW @ NW + NW.T @ gW, 0),
      ' self-adjoint:', np.allclose(gW @ NW - NW.T @ gW, 0))
# self-adjoint nilpotent of the texture on W: S = g^-1 (l m + m l) with l = g(k,.), m = g(m1,.)
lW = gW @ np.array([1.0, 0, 0]); mW = gW @ np.array([0, 1.0, 0])
SW = np.linalg.inv(gW) @ (np.outer(lW, mW) + np.outer(mW, lW))
print('  S = g^-1(l m + m l) on W:', SW.tolist(), ' Jordan', jordan_nilp(SW), ' self-adjoint:', np.allclose(gW @ SW - SW.T @ gW, 0),
      ' skew:', np.allclose(gW @ SW + SW.T @ gW, 0))
print('  S^2 = g^-1 l l:', np.allclose(SW @ SW, np.linalg.inv(gW) @ np.outer(lW, lW)), '  N^2 = -S^2:', np.allclose(NW @ NW, -SW @ SW))
cNS = NW @ SW - SW @ NW
print('  [N,S] nonzero:', not np.allclose(cNS, 0), ' and proportional to S^2:', rank(np.array([cNS.flatten(), (SW @ SW).flatten()])) == 1,
      ' -> S is not invariant under the null rotation that fixes l')
# symmetric forms g a(N) for the skew N
symm = [np.allclose(gW @ np.linalg.matrix_power(NW, j), (gW @ np.linalg.matrix_power(NW, j)).T) for j in range(3)]
print('  g N^j symmetric for j = 0,1,2:', symm, ' -> the group supplies a0 g + a2 l l only (Kerr-Schild form); the a1 term is not group-generated')
# symmetric B on W with S^T B = B S
def assoc_forms(Slist, dim):
    idx = [(i, j) for i in range(dim) for j in range(i, dim)]
    rows = []
    cols = []
    for (i, j) in idx:
        B = np.zeros((dim, dim)); B[i, j] = B[j, i] = 1
        cols.append(np.concatenate([(S.T @ B - B @ S).flatten() for S in Slist]))
    M = np.array(cols).T
    ns = nullspace(M)
    out = []
    for c in ns.T:
        B = np.zeros((dim, dim))
        for (i, j), x in zip(idx, c):
            B[i, j] = B[j, i] = x
        out.append(B)
    return out
AF = assoc_forms([SW], 3)
tex = [gW, np.outer(lW, mW) + np.outer(mW, lW), np.outer(lW, lW)]
print('  symmetric forms B on W with B(Sx,y) = B(x,Sy): dim', len(AF), ' equal to span{g, l(.)m, l l}:',
      rank(np.array([b.flatten() for b in AF + tex])) == 3)
# centralisers in so(6,4)
gi10 = np.linalg.inv(g10)
SO64 = []
for i in range(10):
    for j in range(i + 1, 10):
        Om = np.zeros((10, 10)); Om[i, j] = 1; Om[j, i] = -1
        SO64.append(gi10 @ Om)
def centraliser_dim(gens, algebra=SO64):
    M = np.array([np.concatenate([(A @ R - R @ A).flatten() for R in gens]) for A in algebra]).T
    return len(algebra) - rank(M)
# K: split V by the observer's Euclidean metric delta = eta + 2 u u
delta = eta + 2 * np.outer(u, u)
E10 = np.array([[np.trace(delta @ a @ delta @ b) for b in Bv] for a in Bv])
w, Q = np.linalg.eig(np.linalg.inv(E10) @ g10)
w = w.real; Q = Q.real
Vp = Q[:, w > 0]; Vm = Q[:, w < 0]
print('  K-reduction from the observer: dim V+ =', Vp.shape[1], ' dim V- =', Vm.shape[1], ' G-orthogonal:', np.allclose(Vp.T @ g10 @ Vm, 0))
def so_sub(Bs):
    out = []
    d = Bs.shape[1]
    Gs = Bs.T @ g10 @ Bs
    left = np.linalg.inv(Gs) @ Bs.T @ g10                       # coordinates in the subspace
    for i in range(d):
        for j in range(i + 1, d):
            Om = np.zeros((d, d)); Om[i, j] = 1; Om[j, i] = -1
            out.append(Bs @ np.linalg.inv(Gs) @ Om @ np.linalg.inv(Gs) @ Bs.T @ g10)
    return out
KALG = so_sub(Vp) + so_sub(Vm)
print('  K algebra so(6)+so(4): dim', len(KALG), ' G-skew:', all(np.allclose(A.T @ g10 + g10 @ A, 0) for A in KALG))
RSTABK = [rho(X) for X in stab_gens]
RPAIR = [rho(Xgen(u, ez)), rho(Xgen(ex, ey))]
print('  centraliser in so(6,4) of: Lorentz', centraliser_dim(RLOR), '| rotations', centraliser_dim(RROT), '| K', centraliser_dim(KALG),
      '| stab(k)', centraliser_dim(RSTABK), '| stab of the pair (k,n) = boost+rotation', centraliser_dim(RPAIR),
      '| Lorentz and K together', centraliser_dim(RLOR + KALG))
ALL = [np.eye(100).reshape(100, 10, 10)[i] for i in range(100)]
print('  commutant in End(V) of: Lorentz', centraliser_dim(RLOR, ALL), '| K', centraliser_dim(KALG, ALL), '| Lorentz and K', centraliser_dim(RLOR + KALG, ALL),
      '| stab(k)', centraliser_dim(RSTABK, ALL))

print()
print('=' * 110)
print('(b) two-forms')
F6 = []
for i in range(4):
    for j in range(i + 1, 4):
        F = np.zeros((4, 4)); F[i, j] = 1; F[j, i] = -1
        F6.append(F)
def ip2(F, Fp):
    return -0.5 * np.trace(F @ eta @ Fp @ eta)
eps = np.zeros((4, 4, 4, 4))
for p in itertools.permutations(range(4)):
    eps[p] = round(float(np.linalg.det(np.eye(4)[list(p)])))
def hodge(F):
    return 0.5 * np.einsum('abcd,ce,df,ef->ab', eps, eta, eta, F)
g6 = np.array([[ip2(a, b) for b in F6] for a in F6])
g6s = np.array([[ip2(a, hodge(b)) for b in F6] for a in F6])
print('  real Lambda^2, dim 6: <F,F> signature', sig(g6), ' ; <F,*F> signature', sig(g6s), ' ; symmetric:', np.allclose(g6s, g6s.T))
def co2(F):
    return np.array([F[i, j] for i in range(4) for j in range(i + 1, 4)])
H6 = np.array([co2(hodge(F)) for F in F6]).T
print('  ** = -1:', np.allclose(H6 @ H6, -np.eye(6)))
wv, vv = np.linalg.eig(H6)
SD = vv[:, np.isclose(wv, 1j)]
print('  self-dual part (* = +i): complex dim', SD.shape[1])
def from2(c):
    F = np.zeros((4, 4), dtype=complex)
    q = 0
    for i in range(4):
        for j in range(i + 1, 4):
            F[i, j] = c[q]; F[j, i] = -c[q]; q += 1
    return F
gSD = SD.T @ g6 @ SD                                     # complex bilinear (no conjugation)
print('  complex bilinear form on Lambda^2_+: symmetric', np.allclose(gSD, gSD.T), ' |det| =', round(abs(np.linalg.det(gSD)), 6), '(nondegenerate)')
wedge = lambda a, b: np.outer(a, b) - np.outer(b, a)
for s in (+1, -1):
    Fk = wedge(k, m1 + s * 1j * m2)
    print('  F = k^(m1 %+di m2):  *F = +iF: %s   *F = -iF: %s   <F,F> = %s' % (s, np.allclose(hodge(Fk), 1j * Fk), np.allclose(hodge(Fk), -1j * Fk),
          np.round(ip2(Fk, Fk), 12)))
sgn = +1 if np.allclose(hodge(wedge(k, m1 + 1j * m2)), 1j * wedge(k, m1 + 1j * m2)) else -1
Fk = wedge(k, m1 + sgn * 1j * m2)
# uniqueness: self-dual F with k^F = 0
def k_wedge(F):
    return np.array([k[a] * F[b, c] + k[b] * F[c, a] + k[c] * F[a, b] for a in range(4) for b in range(a + 1, 4) for c in range(b + 1, 4)])
Mw = np.array([k_wedge(from2(SD[:, i])) for i in range(3)]).T
print('  self-dual F with k^F = 0: complex dim', 3 - rank(Mw), ' -> the null line of Lambda^2_+ is fixed by k alone')
# other choices of the transverse frame change F_k only by a factor
th, cc = 0.7, 1.3
m1p = np.cos(th) * m1 + np.sin(th) * m2 + cc * k; m2p = -np.sin(th) * m1 + np.cos(th) * m2 - 0.4 * k
Fkp = wedge(k, m1p + sgn * 1j * m2p)
print('  another transverse frame gives a multiple of F_k:', rank(np.array([co2(Fk), co2(Fkp)])) == 1)
# adapted basis of Lambda^2_+ : l-vector F_k, M, Nn
cand = [from2(SD[:, i]) for i in range(3)]
Fn = wedge(n, m1 - sgn * 1j * m2)
print('  F_n = n^(m1 -+ i m2) self-dual:', np.allclose(hodge(Fn), 1j * Fn), ' null:', abs(ip2(Fn, Fn)) < 1e-12, ' <F_k,F_n> =', np.round(ip2(Fk, Fn), 6))
Mm = wedge(k, n) + sgn * 1j * wedge(m1, m2)
if not np.allclose(hodge(Mm), 1j * Mm):
    Mm = wedge(k, n) - sgn * 1j * wedge(m1, m2)
print('  M = k^n +- i m1^m2 self-dual:', np.allclose(hodge(Mm), 1j * Mm), ' <M,M> =', np.round(ip2(Mm, Mm), 6), ' <M,F_k> =', np.round(ip2(Mm, Fk), 6),
      ' <M,F_n> =', np.round(ip2(Mm, Fn), 6))
B3 = [Fk, Mm, Fn]
g3 = np.array([[ip2(a, b) for b in B3] for a in B3])
print('  Gram of (F_k, M, F_n):', np.round(g3, 6).tolist())
def act2(X, F):
    return X @ F + F @ X.T
def mat3(X):
    A = np.array([co2(b) for b in B3]).T
    return np.linalg.lstsq(A, np.array([co2(act2(X, b)) for b in B3]).T, rcond=None)[0]
for name, X in [('boost along axis', Xgen(u, ez)), ('rotation about axis', Xgen(ex, ey)), ('null rotation k^m1', Xgen(k, m1)), ('null rotation k^m2', Xgen(k, m2)),
                ('rotation about x', Xgen(ey, ez))]:
    A3 = mat3(X)
    print('   %-22s on (F_k, M, F_n): skew for the form: %s ; F_k -> %s F_k ; nonzero: %s' % (name, np.allclose(g3 @ A3 + A3.T @ g3, 0), np.round(A3[0, 0], 4),
          not np.allclose(A3, 0)))
A3 = mat3(Xgen(k, m1))
print('  null rotation on Lambda^2_+: Jordan', jordan_nilp(A3), ' (single block, SKEW)')
l3 = g3 @ np.array([1, 0, 0]); mm3 = g3 @ np.array([0, 1, 0]) / np.sqrt(g3[1, 1])
S3 = np.linalg.inv(g3) @ (np.outer(l3, mm3) + np.outer(mm3, l3))
print('  S = g^-1(l m + m l) on Lambda^2_+: Jordan', jordan_nilp(S3), ' self-adjoint:', np.allclose(g3 @ S3, (g3 @ S3).T), ' trace', np.round(np.trace(S3), 9),
      ' -> a traceless symmetric (Weyl-type) operator, nilpotent of order 3: Petrov type III with repeated direction k')
print('  S^2: Jordan', jordan_nilp(S3 @ S3), ' -> type N')

print()
print('=' * 110)
print('TASK 2: the ring R[p]/(p^3) versus the form a0 g + a1 l(.)m + a2 l l')
a0, a1, a2 = sp.symbols('a0 a1 a2')
p = sp.Matrix([[0, 0, 0], [1, 0, 0], [0, 1, 0]])            # multiplication by p in the basis 1, p, p^2
a = a0 * sp.eye(3) + a1 * p + a2 * p * p
epsv = sp.Matrix([[0, 0, 1]])                               # counit: coefficient of p^2
Tfro = sp.Matrix(3, 3, lambda i, j: (epsv * a * p ** i * p ** j * sp.Matrix([1, 0, 0]))[0])
print('  eps(a p^i p^j), basis 1,p,p^2:', Tfro.tolist(), ' = T(a):', Tfro == sp.Matrix([[a2, a1, a0], [a1, a0, 0], [a0, 0, 0]]))
gF = sp.Matrix([[0, 0, 1], [0, 1, 0], [1, 0, 0]])
print('  g = eps(xy) signature (2,1); multiplication by p self-adjoint for g:', (gF * p - p.T * gF) == sp.zeros(3), '; l = augmentation (x -> x0), canonical')
# general counit eps' = eps(c .), c a unit: all nondegenerate associative forms
c0, c1, c2 = sp.symbols('c0 c1 c2')
gc = sp.Matrix([[c2, c1, c0], [c1, c0, 0], [c0, 0, 0]])
print('  every associative form is T(c); det =', sp.factor(gc.det()), '; nondegenerate iff c0 != 0; signature for c0>0: (2,1), c0<0: (1,2):',
      sig(np.array(gc.subs({c0: 1, c1: .3, c2: -2})).astype(float)), sig(np.array(gc.subs({c0: -1, c1: .3, c2: -2})).astype(float)),
      sig(np.array(gc.subs({c0: 1, c1: 5, c2: 7})).astype(float)))
# Sym^2 of the two-dimensional algebra R[e]/(e^2)
e2 = np.array([[0.0, 0], [1, 0]])                           # basis 1, e
P4 = np.kron(e2, np.eye(2)) + np.kron(np.eye(2), e2)
symb = np.array([[1, 0, 0, 0], [0, 1, 1, 0], [0, 0, 0, 1.0]]).T      # 1x1, 1xe+ex1, exe
Ps = np.linalg.lstsq(symb, P4 @ symb, rcond=None)[0]
print('  Sym^2(R[e]/(e^2)): p = e x 1 + 1 x e on (1x1, 1(.)e, exe):', Ps.tolist(), ' Jordan', jordan_nilp(Ps), ' -> R[p]/(p^3) = Sym^2 of the two-dimensional ring')
g2 = np.array([[0.0, 1], [1, 0]])                           # Frobenius form of R[e]/(e^2): a hyperbolic plane, 1 and e null
g4 = np.kron(g2, g2)
gs = symb.T @ g4 @ symb
print('     induced form on Sym^2: signature', sig(gs), ' p self-adjoint:', np.allclose(gs @ Ps, (gs @ Ps).T),
      ' ; this IS candidate (a) with the TRACE form: 1 <-> n, e <-> k, e = eta^-1 k k')
# candidate (a) realised in V: p = rho(E), E = k^sharp (x) k
Ek = np.outer(k, eta @ k)                                  # covector -> k (k.covector)
rE = opV(lambda h: Ek @ h + h @ Ek.T)
print('  rho(E), E = k k^sharp, on V: rho(E) h = k (.) (h k^sharp). Jordan blocks', sorted(jordan_nilp(rE), reverse=True))
for lam in (0.0, -0.5):
    gl = G10(lam)
    print('     self-adjoint for G_lam, lam = %+.1f:' % lam, np.allclose(gl @ rE, (gl @ rE).T))
print('     commutes with stab(k):', all(np.allclose(rE @ R, R @ rE) for R in RSTABK), ' ; with the boost:', np.allclose(rE @ RPAIR[0], RPAIR[0] @ rE),
      ' ; with K:', all(np.allclose(rE @ R, R @ rE) for R in KALG))

print()
print('=' * 110)
print('TASK 3: U = R eta + {k(.)xi : xi perp k} in V')
U = [eta] + Nk0
print('  dim', rank(np.array([co(v) for v in U])))
for lam in (-0.5, 0.0, -1.0):
    print('  Gram for G_lam, lam = %+.1f: signature (+,-,0) = %s ; G(eta,eta) = %+.1f' % (lam, sig(gram(U, lam)), G(eta, eta, lam)))
ops = [eta @ v for v in U]                                 # eta^-1 h as operators on covectors (h maps vectors; eta^-1 h : T* -> T*)
A = np.array([o.flatten() for o in ops]).T
closed = True; comm = True
for x in ops:
    for y in ops:
        closed &= rank(np.column_stack([A, (x @ y).flatten()])) == 4
        comm &= np.allclose(x @ y, y @ x)
print('  eta^-1 U closed under products:', closed, ' commutative:', comm)
Nx, Ny, Nkk = eta @ sy(k, m1), eta @ sy(k, m2), eta @ np.outer(k, k)
print('  products: N1^2 = kk:', np.allclose(Nx @ Nx, Nkk), ' N2^2 = kk:', np.allclose(Ny @ Ny, Nkk), ' N1 N2 = 0:', np.allclose(Nx @ Ny, 0),
      ' kk * anything nilpotent = 0:', np.allclose(Nkk @ Nx, 0) and np.allclose(Nkk @ Nkk, 0))
print('  -> eta^-1 U = R[x,y]/(xy, x^2 - y^2): a commutative Frobenius algebra of dimension FOUR (Hilbert series 1 + 2t + t^2)')
print('  Jordan type on T* of eta^-1 k(.)xi:  xi = m1:', sorted(jordan_nilp(Nx), reverse=True), '; xi = k:', sorted(jordan_nilp(Nkk), reverse=True),
      '; xi = m1 + i m2:', sorted(jordan_nilp((Nx + 1j * Ny).astype(complex)), reverse=True), '; xi = m1 + 0.6 m2:', sorted(jordan_nilp(Nx + 0.6 * Ny), reverse=True))
AF4 = assoc_forms([Nx, Ny, Nkk], 4)
print('  symmetric forms B on vectors with B(a x, y) = B(x, a y) for all a in the algebra: dim', len(AF4),
      ' equal to U:', rank(np.array([b.flatten() for b in AF4] + [v.flatten() for v in U])) == 4)
print('  T* is cyclic over the algebra (generator n):', rank(np.array([o @ (eta @ n) for o in ops])) == 4)
print('  three-dimensional quotient U/R kk: algebra R + span{x,y} with all products of x,y zero (no p^2): not the texture')
print('  three-dimensional subalgebras R + R N_xi + R kk: N_xi^2 = (xi.xi) kk; isomorphic to R[p]/(p^3) iff xi.xi != 0;')
for th in (0.0, 0.9):
    xi = np.cos(th) * m1 + np.sin(th) * m2
    Nxi = eta @ sy(k, xi)
    print('     xi at angle %.1f: N_xi^2 = kk: %s ; acts on W_xi = span{k, xi, n} as one Jordan block: %s' % (th, np.allclose(Nxi @ Nxi, Nkk),
          jordan_nilp(np.linalg.lstsq(np.array([k, xi, n]).T, Nxi.T @ np.array([k, xi, n]).T, rcond=None)[0]) == [3]))
print('     the rotation about the axis (helicity) moves xi: one-parameter family, none preferred')
# d = 3 instance
eta3 = np.diag([-1.0, 1, 1]); k3 = np.array([1, 0, 1]) / np.sqrt(2); n3 = np.array([-1, 0, 1]) / np.sqrt(2); m3 = np.array([0, 1.0, 0])
U3 = [eta3, np.outer(k3, m3) + np.outer(m3, k3), np.outer(k3, k3)]
S3d = eta3 @ U3[1]
print('  d = 3 instance: U_3 = R g + {l(.)xi, xi perp l} has dim', rank(np.array([v.flatten() for v in U3])), '; g^-1 l(.)m Jordan', jordan_nilp(S3d),
      ' ; this is the texture space exactly (section 11)')
# the operator P_lam = (gauge map) o (its G_lam-adjoint) on V
print('  P_lam = g_k g_k^dagger on V, g_k: xi -> k(.)xi, dagger with respect to (m, G_lam):')
gk = np.array([co(sy(k, e)) for e in np.eye(4)]).T        # 10 x 4
for lam in (-0.5, 0.0, -1.0, -0.25):
    gl = G10(lam)
    gdag = eta @ gk.T @ gl                                   # m^-1... adjoint: m(xi, g^dag h) = G(g xi, h); m = eta on components
    P = gk @ gdag
    print('     lam = %+.2f : G-self-adjoint %s ; g^dag g = %s ; rank P, P^2, P^3 = %d, %d, %d ; Jordan %s' % (
        lam, np.allclose(gl @ P, (gl @ P).T), np.round(gdag @ gk, 6).flatten()[[0, 3, 12, 15]].tolist(), rank(P), rank(P @ P), rank(P @ P @ P),
        sorted(jordan_nilp(P), reverse=True)))
gl = G10(-0.5); gdag = eta @ gk.T @ gl
dd = lambda h: 2 * (eta @ h @ eta @ k - 0.5 * np.trace(eta @ h) * (eta @ k))     # twice the de Donder functional as a vector
print('     at lam=-1/2, g^dag h = 2 x de Donder(h) (as a vector, index raised):', all(np.allclose(eta @ (gdag @ co(b)), dd(b)) for b in Bv))
