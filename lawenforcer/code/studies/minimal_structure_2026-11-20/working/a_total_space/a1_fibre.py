# a1_fibre.py  -- Test MAS, question A1 items 1-2 (fibre F = GL(4,R)/O(1,3), DeWitt form G_lambda)
# Run: py -3.11 a1_fibre.py   -> writes out_a1_fibre.txt
#
# DEFINITIONS (fixed before the first run)
#  eta = diag(1,-1,-1,-1). h = o(1,3) = {X : X^T eta + eta X = 0}; m = {A : eta A symmetric} (dim 10).
#  T_eta F = m via A -> -2 eta A. Isotropy acts on m by conjugation. G_lam(A,B) = tr(AB) + lam trA trB.
#  Wang: GL(4)-invariant affine connections on F <-> alpha in Hom_H(m (x) m, m); Lambda(A) = alpha(A, .).
#  canonical connection: alpha = 0. Curvature at the base point (Kobayashi-Nomizu II, X.2):
#     R(A,B) = [Lambda(A),Lambda(B)] - Lambda([A,B]_m) - ad([A,B]_h),   [A,B]_m = 0 here (symmetric space).
#  Holonomy algebra (KN II, X.4.1): smallest subalgebra of gl(m) containing all R(A,B) and stable under
#     [Lambda(A), .]; computed by iterated closure (rank tolerance 1e-8).
#  Named basis of Hom: b1 = trA trB 1, b2 = tr(AB) 1, b3 = trA B, b4 = trB A, b5 = AB+BA; alpha = sum p_i b_i.
#  "compact dimension" of a holonomy algebra = number of negative eigenvalues of its Killing form.
#
# EXPECTED OUTCOMES (written before the first run)
#  E1 dim Hom_{so(1,3)}(m(x)m,m) = 5 (Clebsch-Gordan count 5), spanned by b1..b5, all O(1,3)-equivariant.
#  E2 canonical connection: holonomy algebra = ad(o(1,3)) on m exactly: dim 6, compact dimension 3, inside so(6,4).
#  E3 Levi-Civita of G_lam in the linear chart is Gamma(h,k) = -(h g^-1 k + k g^-1 h)/2 for every lam != -1/4
#     (lam-independent), i.e. the canonical connection; signature of G_{-1/2} is (6,4).
#  E4 invariant connections metric for G_{-1/2}: a one-parameter family t*(b2 - b1/2 + b4) (= t * A wedge 1);
#     torsion-free only at t = 0. For t != 0 I EXPECT holonomy so(6,4) (dim 45, compact dim 21), i.e. LARGER
#     than the Lorentz image. (This would contradict protocol prediction X1 as written.)
#  E5 alpha = +b5 and alpha = -b5 are flat (the linear structures of Sym^2 T* and Sym^2 T); holonomy 0.
#  E6 generic member of the 5-parameter family: holonomy sl(10) or gl(10) (dim 99 or 100).
#  E7 commutant of the Lorentz image in gl(m) has dim 2 (no complex structure, only invariant subspaces of
#     dims 0,1,9,10 -> no invariant 6-plane); centraliser in so(6,4) is 0; so(6,4) has no trivial summand;
#     the half-spin module S+ (complex dim 16) of Spin(6,4) has no Lorentz-invariant vector.
import numpy as np, itertools, sys
np.set_printoptions(linewidth=150, precision=4, suppress=True)
out = open(__file__.replace('a1_fibre.py', 'out_a1_fibre.txt'), 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); out.write(s + '\n'); print(s)
rng = np.random.default_rng(20261120)
eta = np.diag([1., -1, -1, -1]); ieta = eta.copy(); I4 = np.eye(4)
def E(a, b):
    M = np.zeros((4, 4)); M[a, b] = 1; return M
symb = [E(a, a) for a in range(4)] + [E(a, b) + E(b, a) for a in range(4) for b in range(a + 1, 4)]
asyb = [E(a, b) - E(b, a) for a in range(4) for b in range(a + 1, 4)]
mb = [ieta @ S for S in symb]            # basis of m
hb = [ieta @ W for W in asyb]            # basis of h = so(1,3)
Mflat = np.array([A.flatten() for A in mb]).T     # 16 x 10
def co(A):                               # coordinates in m
    c, res, rk, sv = np.linalg.lstsq(Mflat, A.flatten(), rcond=None)
    assert np.linalg.norm(Mflat @ c - A.flatten()) < 1e-10, 'not in m'
    return c
def br(A, B): return A @ B - B @ A
def adm(X):                              # ad_X on m for X in h
    return np.array([co(br(X, A)) for A in mb]).T
D = [adm(X) for X in hb]
def rank(M, tol=1e-8):
    if M.size == 0: return 0
    s = np.linalg.svd(M, compute_uv=False); return int((s > tol * max(1, s[0])).sum())
def null(M, tol=1e-9):
    u, s, vt = np.linalg.svd(M); r = int((s > tol * s[0]).sum()); return vt[r:].T

P('=== E1: invariant bilinear maps m x m -> m ===')
I10 = np.eye(10)
rows = [np.kron(np.kron(d, I10), I10) - np.kron(np.kron(I10, d.T), I10) - np.kron(np.kron(I10, I10), d.T) for d in D]
N = null(np.vstack(rows))
P('dim Hom_{so(1,3)}(m(x)m, m) [nullspace] =', N.shape[1])
# Clebsch-Gordan count over C: so(1,3)_C = sl2+sl2, m = (0,0)+(1,1)
def cg(a, b): return [abs(a - b) + k for k in range(int(a + b - abs(a - b)) + 1)]
def tens(r1, r2):
    o = {}
    for (a, b), m1 in r1.items():
        for (c, d), m2 in r2.items():
            for x in cg(a, c):
                for y in cg(b, d): o[(x, y)] = o.get((x, y), 0) + m1 * m2
    return o
mrep = {(0, 0): 1, (1, 1): 1}; mm = tens(mrep, mrep)
P('m(x)m over C =', dict(sorted(mm.items())), ' -> dim Hom by Schur =', sum(mm.get(k, 0) * v for k, v in mrep.items()))
def bil(f):                              # tensor alpha[k,i,j]
    al = np.zeros((10, 10, 10))
    for i, A in enumerate(mb):
        for j, B in enumerate(mb): al[:, i, j] = co(f(A, B))
    return al
tr = np.trace
bas = [bil(lambda A, B: tr(A) * tr(B) * I4), bil(lambda A, B: tr(A @ B) * I4), bil(lambda A, B: tr(A) * B),
       bil(lambda A, B: tr(B) * A), bil(lambda A, B: A @ B + B @ A)]
Bm = np.array([b.flatten() for b in bas]).T
P('rank of {b1..b5} =', rank(Bm), '; residual of b1..b5 against invariant space =',
  float(np.linalg.norm(Bm - N @ (N.T @ Bm))))
refl = [np.diag([1., -1, -1, -1]), np.diag([-1., 1, 1, 1]), np.diag([1., 1, 1, -1])]
ok = True
for Rm in refl:
    c = np.array([co(Rm @ A @ np.linalg.inv(Rm)) for A in mb]).T
    for b in bas:
        ok &= np.allclose(np.einsum('kl,lij->kij', c, b), np.einsum('kab,ai,bj->kij', b, c, c))
P('b1..b5 equivariant under parity, time reversal, a spatial reflection:', ok)
P('symmetric (torsion-free) subspace dim =', rank(np.array([(b + b.transpose(0, 2, 1)).flatten() for b in bas]).T),
  '; antisymmetric dim =', rank(np.array([(b - b.transpose(0, 2, 1)).flatten() for b in bas]).T))

def gram(lam): return np.array([[tr(A @ B) + lam * tr(A) * tr(B) for B in mb] for A in mb])
G = gram(-0.5); ev = np.linalg.eigvalsh(G)
P('signature of G_{-1/2} on m: (+,-) =', (int((ev > 1e-9).sum()), int((ev < -1e-9).sum())))
rho = np.array([d.flatten() for d in D]).T          # Lorentz image in gl(10), 100 x 6
P('Lorentz image: dim =', rank(rho), '; skew for G_{-1/2}:', all(np.allclose(G @ d + d.T @ G, 0) for d in D))

def alpha(p): return sum(pi * b for pi, b in zip(p, bas))
def curv(al):
    Lam = [al[:, i, :] for i in range(10)]
    Rs = []
    for i in range(10):
        for j in range(i + 1, 10):
            Rs.append(br(Lam[i], Lam[j]) - adm(br(mb[i], mb[j])))
    return Lam, Rs
# CHOICES (recorded after run 1; run 1 output kept as out_a1_fibre_run1_superseded.txt)
#  C1 (numerical method, not a definition): run 1 normalised every candidate matrix to unit norm before the
#     rank test, which promoted rounding noise (brackets that vanish exactly) to new directions: it reported
#     dim 99 for METRIC connections, which is impossible (their holonomy lies in so(6,4), dim 45). Fixed: rows
#     are no longer normalised individually; the Lambda's and curvatures are scaled by one overall constant,
#     and the closure is run at two tolerances (1e-6 and 1e-9); a disagreement is printed as UNSTABLE.
TOL = [1e-6]
def orth(mats, tol=None):
    tol = TOL[0]
    if len(mats) == 0: return np.zeros((0, 100))
    M = np.array([x.flatten() for x in mats]); sc = np.abs(M).max()
    if sc < 1e-9: return np.zeros((0, 100))
    u, s, vt = np.linalg.svd(M / sc, full_matrices=False); r = int((s > tol * max(s[0], 1.0)).sum()); return vt[:r]
def hol(al):
    Q1, Rs = hol_(al, 1e-6); Q2, _ = hol_(al, 1e-9)
    if len(Q1) != len(Q2): P('   UNSTABLE closure: dims', len(Q1), len(Q2))
    return Q1, Rs
def hol_(al, tol):
    TOL[0] = tol
    Lam, Rs = curv(al)
    sL = max([np.abs(L).max() for L in Lam] + [1e-300]); sR = max(np.abs(r).max() for r in Rs)
    if sR < 1e-9 * max(1.0, sL * sL): return np.zeros((0, 100)), Rs
    Lam = [L / sL for L in Lam]
    Q = orth(Rs)
    while True:
        n = len(Q)
        if n == 0 or n == 100: break
        Qm = Q.reshape(n, 10, 10); new = [q for q in Qm]
        for L in Lam: new += [br(L, q) for q in Qm]
        for a in range(n):
            for b in range(a + 1, n): new.append(br(Qm[a], Qm[b]))
        Q2 = orth(new)
        if len(Q2) == n: break
        Q = Q2
    return Q, Rs
def killing(Q):
    n = len(Q)
    if n == 0: return (0, 0, 0)
    Qm = Q.reshape(n, 10, 10)
    f = np.zeros((n, n, n))
    for a in range(n):
        for b in range(n): f[a, b] = Q @ br(Qm[a], Qm[b]).flatten()
    K = np.einsum('acd,bdc->ab', f, f); e = np.linalg.eigvalsh(K); sc = max(1, abs(e).max())
    return (int((e < -1e-7 * sc).sum()), int((abs(e) <= 1e-7 * sc).sum()), int((e > 1e-7 * sc).sum()))
def describe(name, p):
    al = alpha(p); Q, Rs = hol(al); n = len(Q)
    inL = n == 0 or np.linalg.norm(Q.T - rho @ np.linalg.lstsq(rho, Q.T, rcond=None)[0]) < 1e-7
    contL = n > 0 and rank(np.vstack([Q, rho.T])) == n
    skew = all(np.allclose(G @ q + q.T @ G, 0, atol=1e-8) for q in Q.reshape(n, 10, 10))
    trl = all(abs(tr(q)) < 1e-8 for q in Q.reshape(n, 10, 10))
    metric = all(np.allclose(G @ al[:, i, :] + al[:, i, :].T @ G, 0) for i in range(10))
    tors = np.allclose(al, al.transpose(0, 2, 1))
    P('%-34s p=%s dim hol=%3d Killing(neg,0,pos)=%s inLorentz=%s containsLorentz=%s in so(6,4)=%s traceless=%s | conn: metric=%s torsionfree=%s'
      % (name, np.round(p, 3), n, killing(Q), inL, contL, skew, trl, metric, tors))
    return n

P('\n=== E2: canonical connection ===')
describe('canonical', [0, 0, 0, 0, 0])

P('\n=== E3: Levi-Civita of G_lam in the linear chart (Koszul, exact derivatives), random Lorentzian g ===')
def Gg(g, h, k, lam):
    gi = np.linalg.inv(g); return tr(gi @ h @ gi @ k) + lam * tr(gi @ h) * tr(gi @ k)
def dG(g, l, h, k, lam):
    gi = np.linalg.inv(g)
    return (-tr(gi @ l @ gi @ h @ gi @ k) - tr(gi @ h @ gi @ l @ gi @ k)
            - lam * (tr(gi @ l @ gi @ h) * tr(gi @ k) + tr(gi @ h) * tr(gi @ l @ gi @ k)))
for lam in [-0.5, 0.0, 1.0, -1 / 3, -0.3]:
    a = rng.normal(size=(4, 4)); g = a.T @ eta @ a; gi = np.linalg.inv(g); worst = 0
    Gm = np.array([[Gg(g, S, T, lam) for T in symb] for S in symb])
    for h in symb[:10:3]:
        for k in symb[1:10:3]:
            rhs = np.array([0.5 * (dG(g, h, k, l, lam) + dG(g, k, h, l, lam) - dG(g, l, h, k, lam)) for l in symb])
            c = np.linalg.solve(Gm, rhs); Gam = sum(ci * S for ci, S in zip(c, symb))
            worst = max(worst, np.abs(Gam + 0.5 * (h @ gi @ k + k @ gi @ h)).max())
    P('lam = %6.3f : max |Gamma_LC + (h g^-1 k + k g^-1 h)/2| = %.2e' % (lam, worst))
P('(so in m-coordinates the chart-flat connection is canonical - b5 up to the identification; see E5)')

P('\n=== E4: invariant connections metric for G_{-1/2} ===')
cond = np.array([np.concatenate([(G @ b[:, i, :] + b[:, i, :].T @ G).flatten() for i in range(10)]) for b in bas]).T
Nm = null(cond)
P('dim of metric invariant connections =', Nm.shape[1], '; direction (b1..b5) =', (Nm[:, 0] / Nm[1, 0]).round(6) if Nm.shape[1] else None)
pm = Nm[:, 0] / Nm[1, 0]
for lam in [0.0, 1.0]:
    Gl = gram(lam)
    c2 = np.array([np.concatenate([(Gl @ b[:, i, :] + b[:, i, :].T @ Gl).flatten() for i in range(10)]) for b in bas]).T
    n2 = null(c2); P('  (for comparison lam=%.1f: dim %d, direction %s)' % (lam, n2.shape[1], (n2[:, 0] / n2[1, 0]).round(6)))
for t in [0.05, 0.3, 0.5, 1 / np.sqrt(2), 1.0, 2.0, -1.0, 7.3]:
    describe('metric family t=%.4f' % t, t * pm)
P('scan of t in (0,5], 200 points: set of holonomy dims =',
  sorted(set(len(hol(alpha(t * pm))[0]) for t in np.linspace(0.025, 5, 200))))

P('\n=== E5: flat members ===')
describe('alpha = +b5', [0, 0, 0, 0, 1]); describe('alpha = -b5', [0, 0, 0, 0, -1])
describe('alpha = -b5 + 0.7 b3', [0, 0, 0.7, 0, -1]); describe('alpha = 0.5 b5', [0, 0, 0, 0, .5])

P('\n=== E6: strata of the 5-parameter family (zero pattern x random values, two samples each) ===')
res = {}
for pat in itertools.product([0, 1], repeat=5):
    ds = []
    for s in range(2):
        p = np.array(pat) * rng.normal(size=5); Q, _ = hol(alpha(p)); n = len(Q)
        ds.append((n, killing(Q)[0]))
    res[pat] = ds; P('pattern', pat, ' (dim hol, compact dim) =', ds)
P('patterns with e = +1 or -1 fixed and the rest random:')
for e in [1, -1]:
    for pat in itertools.product([0, 1], repeat=4):
        p = np.append(np.array(pat) * rng.normal(size=4), e); Q, _ = hol(alpha(p))
        P('  e=%+d pattern %s dim hol = %d compact dim = %d' % (e, pat, len(Q), killing(Q)[0]))
P('torsion-free random (c=d):')
for s in range(3):
    p = rng.normal(size=5); p[3] = p[2]; describe('  torsion-free random', p)
P('all distinct holonomy dims seen in E6 patterns:', sorted(set(d[0] for v in res.values() for d in v)))
P('Elliptic test: does any sampled nonzero holonomy algebra consist of generators with purely imaginary spectra?')
cnt = 0; tot = 0
for s in range(200):
    p = rng.normal(size=5) * rng.integers(0, 2, size=5); Lam, Rs = curv(alpha(p))
    if max(np.linalg.norm(r) for r in Rs) < 1e-9: continue
    tot += 1; cnt += all(np.abs(np.linalg.eigvals(r).real).max() < 1e-7 for r in Rs)
P('  samples with nonzero curvature: %d ; with all curvature operators elliptic: %d' % (tot, cnt))

P('\n=== E7: polarisations ===')
I = np.eye(10)
com = null(np.vstack([np.kron(d, I) - np.kron(I, d.T) for d in D]))
P('commutant of the Lorentz image in gl(m): dim =', com.shape[1])
C = [com[:, i].reshape(10, 10) for i in range(com.shape[1])]
allreal = all(np.abs(np.linalg.eigvals(sum(rng.normal() * c for c in C)).imag).max() < 1e-8 for _ in range(20))
P('  every element of the commutant has real spectrum (so no J with J^2=-1):', allreal)
sk = [c for c in [G @ x for x in []]]
skewcom = null(np.vstack([np.vstack([np.kron(d, I) - np.kron(I, d.T) for d in D]),
                          np.kron(G, I) @ np.eye(100) + np.kron(I, G) @ np.eye(100)[[(j * 10 + i) for i in range(10) for j in range(10)]]]))
P('  centraliser in so(m, G_{-1/2}): dim =', skewcom.shape[1])
# invariant subspaces: spectrum of a generic commutant element gives the isotypic blocks
w = np.linalg.eigvals(C[0] + 0.37 * C[1] if len(C) > 1 else C[0]).real
vals, counts = np.unique(np.round(w, 6), return_counts=True)
P('  isotypic blocks (eigenvalue multiplicities of a generic commuting element):', counts.tolist(),
  '-> invariant subspaces have dims 0, %s, 10 only; no invariant 6-plane' % ', '.join(str(c) for c in sorted(counts)))
# so(6,4) as a Lorentz module
sob = []
for i in range(10):
    for j in range(i + 1, 10):
        M = np.zeros((10, 10)); M[i, j] = 1; M[j, i] = -1; sob.append(np.linalg.inv(G) @ M)   # G^-1 * antisym is G-skew
SO = np.array([x.flatten() for x in sob]).T
def ad_on_so(d): return np.linalg.lstsq(SO, np.array([br(d, x).flatten() for x in sob]).T, rcond=None)[0]
ads = [ad_on_so(d) for d in D]
P('  so(6,4): dim', rank(SO), '; Lorentz-invariant vectors in so(6,4):', null(np.vstack(ads)).shape[1])
# Casimirs: classify hb into rotations (compact, antisymmetric) and boosts (symmetric)
J = [a for a, X in zip(ads, hb) if np.allclose(X, -X.T)]; Kb = [a for a, X in zip(ads, hb) if np.allclose(X, X.T)]
C1 = -sum(a @ a for a in J) + sum(a @ a for a in Kb)      # J^2 - K^2 with anti-Hermitian generators
w = np.linalg.eigvals(C1).real; vals, counts = np.unique(np.round(w, 5), return_counts=True)
P('  rotations/boosts found:', len(J), len(Kb), '; Casimir J^2-K^2 on so(6,4): eigenvalues', vals.tolist(), 'multiplicities', counts.tolist())
P('  (expected Lambda^2(1+9) = (1,1) + (1,0)+(0,1) + (2,1)+(1,2): dims 9, 6, 30; Casimir 2[a(a+1)+b(b+1)] = 8, 4, 16)')
Jc = [a for a, X in zip(D, hb) if np.allclose(X, -X.T)]
P('  compact part of the Lorentz image: dim', len(Jc), '; so(3) spectrum on m (J^2 eigenvalue multiplicities):',
  dict(zip(*[x.tolist() for x in np.unique(np.round(np.linalg.eigvals(-sum(a @ a for a in Jc)).real, 5), return_counts=True)])))
# half-spin module
w_, U = np.linalg.eigh(G); order = np.argsort(-w_); w_, U = w_[order], U[:, order]
Eb = U / np.sqrt(np.abs(w_))            # G-orthonormal basis (columns), first 6 positive, last 4 negative
eps = np.sign(w_)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1., -1]).astype(complex); i2 = np.eye(2)
def kr(*a):
    M = np.eye(1)
    for x in a: M = np.kron(M, x)
    return M
gam = []
for k in range(5):
    gam.append(kr(*([s3] * k + [s1] + [i2] * (4 - k)))); gam.append(kr(*([s3] * k + [s2] + [i2] * (4 - k))))
gam = [g if e > 0 else 1j * g for g, e in zip(gam, eps)]      # gamma_i^2 = eps_i
assert all(np.allclose(gam[i] @ gam[j] + gam[j] @ gam[i], 2 * (i == j) * eps[i] * np.eye(32)) for i in range(10) for j in range(10))
chi = np.eye(32, dtype=complex)
for g in gam: chi = chi @ g
chi = chi / np.sqrt((chi @ chi)[0, 0])
def spin(d):
    om = np.linalg.solve(Eb, d @ Eb)       # matrix of d in the orthonormal basis: d e_j = sum_i om_ij e_i
    s = sum(0.25 * om[i, j] * eps[j] * gam[i] @ gam[j] for i in range(10) for j in range(10))
    for k in range(10):
        assert np.allclose(br(s, gam[k]), sum(om[i, k] * gam[i] for i in range(10))), 'spin lift'
    return s
Sg = [spin(d) for d in D]
P('  spin lift is a homomorphism:', all(np.allclose(br(Sg[a], Sg[b]), spin(br(D[a], D[b]))) for a in range(6) for b in range(6)))
wc, Vc = np.linalg.eigh((chi + chi.conj().T) / 2) if np.allclose(chi, chi.conj().T) else np.linalg.eig(chi)
for sgn in [1, -1]:
    Vs = Vc[:, np.abs(wc - sgn) < 1e-8]
    if Vs.shape[1] != 16: Vs = Vc[:, np.abs(wc - sgn * wc[np.argmax(wc.real)]) < 1e-8]
    Pi = np.linalg.pinv(Vs)
    rs = [Pi @ s @ Vs for s in Sg]
    inv = null(np.vstack(rs)).shape[1]
    Jr = [r for r, X in zip(rs, hb) if np.allclose(X, -X.T)]; Kr = [r for r, X in zip(rs, hb) if np.allclose(X, X.T)]
    cas = -sum(a @ a for a in Jr) + sum(a @ a for a in Kr)
    v, c = np.unique(np.round(np.linalg.eigvals(cas).real, 5), return_counts=True)
    P('  half-spin module chirality %+d: dim %d ; Lorentz-invariant vectors: %d ; Casimir J^2-K^2 values %s mult %s'
      % (sgn, Vs.shape[1], inv, v.tolist(), c.tolist()))
P('  (expected (3/2,1/2)+(1/2,3/2): Casimir 2[15/4+3/4] = 9 with multiplicity 16; no invariant vector)')
out.close()
