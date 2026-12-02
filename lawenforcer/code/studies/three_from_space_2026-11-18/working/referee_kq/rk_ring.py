# rk_ring.py -- referee KQ, 20 Nov 2026.  Run: py -3.11 rk_ring.py > rk_ring_output.txt 2> rk_ring_err.txt
# REPORT_EVENFORM checks: invariant forms on m = R^2 (x) R^4 (untwisted and det(gamma)-twisted), self-duality,
# the Hodge star versus the Poincare pairing on H = span{1, p, p^2}, and the Clifford product versus the wedge
# product of the harmonic classes (does the spinor-natural coupling give the ring texture?).
# Basis of m: e_{a j} = e_a (x) f_j, stored at index 2 j + a  (a = 0,1 the plane gamma, j = 0..3 its complement).
#
# MY PREDICTIONS (before the first run):
#  G1 common fixed space of random elements, degrees 0..8:  identity component SO(2)xSO(4): 1,0,1,0,2,0,1,0,1;
#     full S(O(2)xO(4)): 1,0,0,0,1,0,0,0,1;  anti-invariant (forms valued in det gamma): 0,0,1,0,1,0,1,0,0.
#  G2 the invariant 4-form is proportional to F^F, F = sum_j e_{0j} ^ e_{1j}; p^p = 6 vol for p = F^F/2, and *p = +p
#     (orientation e_0 ^ ... ^ e_7); the twisted 4-form is also self-dual (so twisted classes split 2 + 1 too).
#  G3 Clifford: c(p) c(p) = 6 - 4 p + 6 vol  (unit-normalised: 1 - (4/sqrt 6) p + vol);  so the top-degree part of
#     u.a.v (u, a, v in {1, p, vol}) is non-zero for (p,p,p), (vol,p,p), (vol,vol,vol), ... where the wedge
#     (cup) product vanishes: the Clifford texture is not the ring texture.
#  G4 Hodge star on H in the basis 1, p, p^2 (int p^2 = 1, Vol = volume) is h^{-1} g with h = diag(Vol, 1, 1/Vol);
#     it equals antidiag(1,1,1) only in an h-orthonormal basis; the mirror class (tau = -1) is 1 - Vol p^2.
import itertools
import numpy as np
import sympy as sp

rng = np.random.default_rng(11)
n = 8
def idx(a, j): return 2 * j + a

def rand_orth(k, det):
    q, r = np.linalg.qr(rng.normal(size=(k, k)))
    q = q @ np.diag(np.sign(np.diag(r)))
    if np.linalg.det(q) * det < 0:
        q[:, 0] = -q[:, 0]
    return q
def act_m(r2, s4):
    g = np.zeros((8, 8))
    for a in range(2):
        for j in range(4):
            for b in range(2):
                for k in range(4):
                    g[idx(b, k), idx(a, j)] = r2[b, a] * s4[k, j]
    return g
def compound(g, k):
    I = list(itertools.combinations(range(n), k))
    M = np.empty((len(I), len(I)))
    for x, A in enumerate(I):
        for y, B in enumerate(I):
            M[x, y] = np.linalg.det(g[np.ix_(A, B)]) if k else 1.0
    return M, I
def null_common(mats, sign_list):
    rows = [M - s * np.eye(M.shape[0]) for M, s in zip(mats, sign_list)]
    A = np.vstack(rows)
    u, s, vt = np.linalg.svd(A)
    tol = 1e-8
    rk = np.sum(s > tol)
    return vt[rk:].T

g_id = [act_m(rand_orth(2, 1), rand_orth(4, 1)) for _ in range(4)]
g_out = [act_m(rand_orth(2, -1), rand_orth(4, -1)) for _ in range(3)]
b0, bX, bT, forms = [], [], [], {}
for k in range(9):
    Mid = [compound(g, k)[0] for g in g_id]
    Mout = [compound(g, k)[0] for g in g_out]
    N0 = null_common(Mid, [1] * len(Mid))
    NX = null_common(Mid + Mout, [1] * (len(Mid) + len(Mout)))
    NT = null_common(Mid + Mout, [1] * len(Mid) + [-1] * len(Mout))
    b0.append(N0.shape[1]); bX.append(NX.shape[1]); bT.append(NT.shape[1])
    forms[k] = (NX, NT, compound(np.eye(8), k)[1])
print('G1. fixed forms of random group elements, degrees 0..8')
print('   identity component (Q4):', b0, ' sum', sum(b0))
print('   full stabiliser (X):     ', bX, ' sum', sum(bX))
print('   anti-invariant (twisted):', bT, ' sum', sum(bT))

# Clifford algebra Cl(8), Hermitian gammas built in a different order from the reports' scripts
X2 = np.array([[0, 1], [1, 0]], complex); Y2 = np.array([[0, -1j], [1j, 0]]); Z2 = np.diag([1, -1]).astype(complex); I2 = np.eye(2)
def kr(ms):
    out = np.eye(1)
    for m in ms: out = np.kron(out, m)
    return out
gam = []
for k in range(4):
    gam.append(kr([I2] * (3 - k) + [X2] + [Z2] * k))
    gam.append(kr([I2] * (3 - k) + [Y2] + [Z2] * k))
for a in range(8):
    for b in range(8):
        assert np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * (a == b) * np.eye(16))
def cl(I):
    out = np.eye(16, dtype=complex)
    for i in I: out = out @ gam[i]
    return out
ALL = [I for k in range(9) for I in itertools.combinations(range(8), k)]
CL = {I: cl(I) for I in ALL}
def to_form(Mx):
    """decompose a Clifford element into the basis c(e_I): dict I -> coefficient"""
    out = {}
    for I in ALL:
        c = np.trace(CL[I].conj().T @ Mx) / 16
        if abs(c) > 1e-10: out[I] = c
    return out
def from_form(f):
    return sum(c * CL[I] for I, c in f.items())
def deg_parts(f):
    d = {}
    for I, c in f.items(): d.setdefault(len(I), {})[I] = c
    return d

# the invariant 4-form: F ^ F / 2
pairs = [(idx(0, j), idx(1, j)) for j in range(4)]
p = {}
for j, k in itertools.combinations(range(4), 2):
    p[tuple(sorted(pairs[j] + pairs[k]))] = 1.0
vol = {tuple(range(8)): 1.0}
NX4, NT4, I4 = forms[4]
pv = np.array([p.get(I, 0.0) for I in I4])
proj = NX4 @ (NX4.T @ pv)
print()
print('G2. p = F^F/2 lies in the invariant 4-forms:', np.allclose(proj, pv), ';  dim invariant 4-forms =', NX4.shape[1])
def star(f):
    out = {}
    for I, c in f.items():
        J = tuple(sorted(set(range(8)) - set(I)))
        perm = list(I) + list(J)
        sgn = 1
        for x in range(8):
            for y in range(x + 1, 8):
                if perm[x] > perm[y]: sgn = -sgn
        out[J] = out.get(J, 0) + sgn * c
    return out
sp_ = star(p)
print('   *p == +p:', all(abs(sp_.get(I, 0) - p.get(I, 0)) < 1e-12 for I in set(p) | set(sp_)))
ww = to_form(from_form(p) @ from_form(p))
print('   wedge part of p.p (degree 8):', {I: round(c.real, 9) for I, c in ww.items() if len(I) == 8}, ' (= p ^ p)')
t4 = NT4[:, 0]; tw = {I4[i]: t4[i] for i in range(len(I4)) if abs(t4[i]) > 1e-10}
stw = star(tw)
eta = sum(stw.get(I, 0) * tw.get(I, 0) for I in tw) / sum(c * c for c in tw.values())
print('   twisted invariant 4-form: dim', NT4.shape[1], '; *t = eta t with eta = %.6f' % eta,
      ' (exact:', all(abs(stw.get(I, 0) - eta * tw.get(I, 0)) < 1e-9 for I in set(tw) | set(stw)), ')')

print()
print('G3. Clifford products of the harmonic classes (unit-normalised phat = p/sqrt 6, vol)')
s6 = np.sqrt(6.0)
P_ = from_form(p) / s6; V_ = from_form(vol); O_ = np.eye(16)
for nm, M in [('phat.phat', P_ @ P_), ('phat.vol', P_ @ V_), ('vol.phat', V_ @ P_), ('vol.vol', V_ @ V_)]:
    dp = deg_parts(to_form(M))
    summ = []
    for d in sorted(dp):
        f = dp[d]
        if d == 4:
            coef = sum(f.get(I, 0) * p.get(I, 0) for I in p) / s6       # component along phat
            resid = {I: c for I, c in f.items() if abs(c - coef / s6 * p.get(I, 0)) > 1e-9}
            summ.append('deg4: %+.6f phat%s' % (coef.real, '' if not resid else ' + other'))
        else:
            summ.append('deg%d: %s' % (d, ', '.join('%+.6f' % c.real for c in f.values())))
    print('   %-10s = %s' % (nm, ';  '.join(summ)))
print('   expected c4 = -4/sqrt(6) = %.6f' % (-4 / s6))
basis = [('1', O_), ('phat', P_), ('vol', V_)]
def top(M):
    return (np.trace(CL[tuple(range(8))].conj().T @ M) / 16).real
wedge_basis = {'1': {(): 1.0}, 'phat': {I: c / s6 for I, c in p.items()}, 'vol': vol}
def wedge(f, g):
    out = {}
    for I, c in f.items():
        for J, d in g.items():
            if set(I) & set(J): continue
            perm = list(I) + list(J); sgn = 1
            for x in range(len(perm)):
                for y in range(x + 1, len(perm)):
                    if perm[x] > perm[y]: sgn = -sgn
            K = tuple(sorted(perm)); out[K] = out.get(K, 0) + sgn * c * d
    return out
print('   cubic forms C(u, a, v) = coefficient of vol:   [Clifford u.a.v]   vs   [wedge u^a^v]')
names = [b[0] for b in basis]
diff = []
for (nu, U), (na, A), (nv, Vm) in itertools.product(basis, repeat=3):
    c_cl = top(U @ A @ Vm)
    c_w = wedge(wedge(wedge_basis[nu], wedge_basis[na]), wedge_basis[nv]).get(tuple(range(8)), 0.0)
    if abs(c_cl) > 1e-9 or abs(c_w) > 1e-9:
        print('     (%-4s,%-4s,%-4s): Clifford %+.6f   wedge %+.6f %s' % (nu, na, nv, c_cl, c_w, '' if abs(c_cl - c_w) < 1e-9 else '  <- differs'))
    if abs(c_cl - c_w) > 1e-9: diff.append((nu, na, nv))
print('   entries where the Clifford cubic form differs from the cup product:', len(diff))
for na, A in basis:
    Ycl = np.array([[top(U @ A @ Vm) for _, Vm in basis] for _, U in basis])
    print('   texture block for Higgs class %-4s (rows/cols 1, phat, vol): Clifford %s' % (na, np.round(Ycl, 4).tolist()))

print()
print('G4. Hodge star versus Poincare pairing on H = span{1, p, p^2}  (int p^2 = 1; Vol = volume)')
Vol = sp.symbols('Vol', positive=True)
g = sp.Matrix([[0, 0, 1], [0, 1, 0], [1, 0, 0]])
hmat = sp.diag(Vol, 1, 1 / Vol)
St = hmat.inv() * g
print('   h^-1 g =', St.tolist(), ';  (h^-1 g)^2 = 1:', sp.simplify(St * St) == sp.eye(3))
print('   star in basis 1, p, p^2 (*1 = Vol p^2, *p = p, *p^2 = 1/Vol):', St == sp.Matrix([[0, 0, 1 / Vol], [0, 1, 0], [Vol, 0, 0]]))
O = sp.diag(1 / sp.sqrt(Vol), 1, sp.sqrt(Vol))
print('   in the h-orthonormal basis: star =', sp.simplify(O.inv() * St * O).tolist(), '; g =', sp.simplify(O.T * g * O).tolist())
ev = St.eigenvects()
print('   eigenvectors of the star:', [(e[0], [list(v) for v in e[2]]) for e in ev])
print('   the vector 1 - p^2 (g-norm -2) is a star eigenvector only if Vol = 1:',
      sp.simplify(St * sp.Matrix([1, 0, -1]) + sp.Matrix([1, 0, -1])).tolist())
