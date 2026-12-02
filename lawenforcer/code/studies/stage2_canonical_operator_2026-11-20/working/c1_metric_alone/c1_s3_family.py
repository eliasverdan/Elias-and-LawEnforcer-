# c1_s3_family.py -- Test CFO / C1, script 3: properties of the 10-parameter family sigma_w = sum_e w_e E_e.
# DEFINITIONS (fixed before the first run):
#  nondegenerate : det sigma_w(xi) not identically zero. By invariance det sigma_w(xi) = c(w) g(xi,xi)^16.
#  Dirac type    : there is a symbol tau (target -> source, linear in xi) with tau(xi) sigma(xi) = g(xi,xi) 1.
#                  With sigma_0 = sigma(e^0) invertible and M_i = sigma_0^-1 sigma_i this is M_iM_j+M_jM_i = 2 delta_ij.
#  Krein-s.a.    : there is an invariant nondegenerate pairing B (conj(source) x target -> C) with B sigma^mu Hermitian
#                  for every mu (so i psi^dag B sigma^mu d_mu psi is a real Lagrangian up to a divergence).
#  equivalence   : sigma ~ h sigma g^-1 with g, h in the Lorentz commutants of source and target (two 4-tori).
# EXPECTATIONS (written before the first run, not edited afterwards):
#  F1  c(w) is not identically zero; c(gamma x 1) != 0; det sigma(xi)/g(xi,xi)^16 is constant in xi.
#      Necessary for c != 0: w_ap != 0 and w_cr != 0 (spin-5/2 block at xi = e^0 is triangular).
#  F2  The Dirac-type locus is the torus orbit of gamma x 1 and nothing else: local dimension 6 at every solution
#      found from random starts, support = the 8 edges of gamma x 1, both 4-cycle cross-ratios equal to those of
#      gamma x 1.  (Least certain expectation; another component with w_bs, w_cp != 0 would falsify it.)
#  F3  Nondegenerate members that are not of Dirac type have M(k) non-diagonalisable (Jordan blocks at omega = +-|k|),
#      i.e. the symbol is only weakly hyperbolic. Characteristic set is the light cone in every nondegenerate case.
#  F4  gamma x 1 is Krein-self-adjoint, for a 2-real-parameter set of pairings B (= Weyl pairing x invariant
#      Hermitian form on S+); a random member is not. Hermitian invariant kinetic forms: real dimension 10.
#  F5  For EVERY invariant Hermitian kinetic form K(xi) the irreps a and d are isotropic, so K(e^0) is never
#      definite; for gamma x 1 the signature of K(e^0) is (16,16). No invariant Hermitian form on the field
#      space Sigma_+ x S+ itself (dimension 0).
#  F6  Flat-space plane waves of gamma x 1 at null k: kernel of dimension 16, helicities h(Sigma_+) + h(S+) ranging
#      over five values from |h|=5/2 down (multiplicities 2,4,4,4,2), and the little-group translations act
#      NON-trivially on the kernel (a non-unitary, indecomposable finite-dimensional representation of ISO(2)).
#  F7  Symmetries of gamma x 1 on flat space (commutant of M_1,M_2,M_3 in End(32)): gl(16), dimension 256;
#      those commuting with Lorentz: dimension 2; those also preserving the Krein form: U(1) x R (one compact
#      generator = overall phase, one noncompact).
# Output: out_s3_family.txt
import numpy as np, sys, os, itertools
from scipy.optimize import least_squares
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
from c1_common import nullspace

out = open(os.path.join(here, 'out_s3_family.txt'), 'w')
def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True); out.write(s + '\n'); out.flush()

Z = np.load(os.path.join(here, 'data_s2b.npz'))
E, enames, gam1, c0, Bs = Z['E'], [str(x) for x in Z['enames']], Z['gam1'], Z['c0'], Z['Bs']
src, tgt, Lvec, Ps, Pt = Z['src'], Z['tgt'], Z['Lvec'], Z['Ps'], Z['Pt']
ne = len(enames); idx = {k: i for i, k in enumerate(enames)}
P('edges:', enames)
eta = np.diag([-1.0, 1, 1, 1])
def sym(w): return np.tensordot(w, E, axes=(0, 0))          # (4,32,32)
def sig(w, xi): return np.tensordot(xi, sym(w), axes=(0, 0))
def g2(xi): return xi @ eta @ xi
rng = np.random.default_rng(7)
def rw(): return rng.normal(size=ne) + 1j * rng.normal(size=ne)

# ---------------- F1
P('F1 determinant')
def cval(w, xi):
    sgn, la = np.linalg.slogdet(sig(w, xi))
    return sgn * np.exp(la) / g2(xi) ** 16
for name, w in [('gamma x 1', c0), ('random 1', rw()), ('random 2', rw())]:
    xis = [np.array([1.0, 0, 0, 0]), np.array([0.3, 1.1, -0.4, 0.2]), np.array([2.0, 0.5, 0.5, 1.0]), np.array([0.1, 0.7, 0.2, -0.9])]
    vals = [cval(w, xi) for xi in xis]
    P('   %-10s c = det/g^16 at four xi:' % name, np.round(vals, 8))
P('   rank of sigma(e^0) over supports (random weights on the support):')
e0 = np.array([1.0, 0, 0, 0])
full = []
for r in range(1, ne + 1):
    for sub in itertools.combinations(range(ne), r):
        w = np.zeros(ne, dtype=complex); w[list(sub)] = rw()[list(sub)]
        rk = np.linalg.matrix_rank(sig(w, e0), tol=1e-9)
        if rk == 32: full.append(sub)
P('   number of supports (of 1023) with invertible symbol: %d' % len(full))
minimal = [s for s in full if not any(set(t) < set(s) for t in full)]
P('   minimal invertible supports:', [[enames[i] for i in s] for s in minimal])
common = set(range(ne))
for s in full: common &= set(s)
P('   edges present in every invertible support:', [enames[i] for i in sorted(common)])
P('   support of gamma x 1 invertible:', tuple(i for i in range(ne) if abs(c0[i]) > 1e-9) in full)

# ---------------- F2 Dirac-type locus
P('F2 Dirac-type locus')
def Ms(w):
    s = sym(w); s0i = np.linalg.inv(s[0])
    return [s0i @ s[i] for i in (1, 2, 3)]
def dirac_res(w):
    M = Ms(w); r = []
    for i in range(3):
        for j in range(i, 3):
            r.append((M[i] @ M[j] + M[j] @ M[i] - 2 * (i == j) * np.eye(32)).reshape(-1))
    return np.concatenate(r)
def fun(x):
    w = x[:ne] + 1j * x[ne:]
    try:
        r = dirac_res(w)
    except np.linalg.LinAlgError:
        return np.full(2 * 6 * 1024, 1e3)
    return np.concatenate([r.real, r.imag])
P('   residual at gamma x 1: %.2e ; at a random member: %.2e' % (np.abs(dirac_res(c0)).max(), np.abs(dirac_res(rw())).max()))
def jac_rank(w, h=1e-6):
    cols = []
    for i in range(ne):
        d = np.zeros(ne, dtype=complex); d[i] = h
        cols.append((dirac_res(w + d) - dirac_res(w - d)) / (2 * h))
    sv = np.linalg.svd(np.array(cols).T, compute_uv=False)
    return int((sv > 1e-5 * sv[0]).sum()), sv
rk, sv = jac_rank(c0)
P('   at gamma x 1: rank of the (holomorphic) Jacobian = %d, so tangent space of the locus has dim <= %d ; singular values %s' % (rk, ne - rk, np.round(sv, 5)))
def crossratios(w):
    def cr(w): return (w[idx['ap']] * w[idx['bq']] / (w[idx['aq']] * w[idx['bp']]), w[idx['cr']] * w[idx['ds']] / (w[idx['cs']] * w[idx['dr']]))
    a, b = cr(w); a0, b0 = cr(c0)
    return a / a0, b / b0
sols = []
nstart = 300
for t in range(nstart):
    w0 = rw()
    if t % 3 == 1: w0 = c0 + 0.5 * rw()          # some starts near gamma x 1
    if t % 3 == 2: w0 = c0 * np.exp(rw()) + 0.3 * rw() # near the torus orbit, with bs, cp switched on
    x0 = np.concatenate([w0.real, w0.imag])
    try:
        res = least_squares(fun, x0, method='lm', xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=4000)
    except Exception as ex:
        continue
    w = res.x[:ne] + 1j * res.x[ne:]
    r = np.abs(dirac_res(w)).max() if np.all(np.isfinite(res.x)) else np.inf
    if r < 1e-8: sols.append(w)
P('   %d starts, %d converged to a Dirac-type member (residual < 1e-8)' % (nstart, len(sols)))
stats = {}
for w in sols:
    wn = w / np.abs(w).max()
    supp = tuple(enames[i] for i in range(ne) if abs(wn[i]) > 1e-6)
    rk, sv = jac_rank(w)
    x1, x3 = crossratios(w) if all(k in supp for k in ('ap', 'aq', 'bp', 'bq', 'cr', 'cs', 'dr', 'ds')) else (np.nan, np.nan)
    M = Ms(w); chir = np.linalg.eigvals(M[0] @ M[1] @ M[2])
    key = (supp, ne - rk, np.round(x1, 5), np.round(x3, 5), int((np.abs(chir - 1j) < 1e-5).sum()), int((np.abs(chir + 1j) < 1e-5).sum()))
    stats[key] = stats.get(key, 0) + 1
for k, v in stats.items():
    P('   count %3d : support %s ; local dim <= %d ; cross-ratios rel. gamma x 1: %s , %s ; eigenvalues of M1M2M3: +i x %d, -i x %d' % (v, k[0], k[1], k[2], k[3], k[4], k[5]))

# ---------------- F3 hyperbolicity of the non-Dirac members
P('F3 Jordan structure of M(k) = sigma_0^-1 sigma(k), k = e_z')
def jordan(w):
    M = Ms(w)[2]
    ev = np.linalg.eigvals(M)
    res = {}
    for lam in (1.0, -1.0):
        ranks = [32 - np.linalg.matrix_rank(np.linalg.matrix_power(M - lam * np.eye(32), n), tol=1e-7) for n in (1, 2, 3, 4, 5, 6)]
        res[lam] = ranks
    return np.abs(np.abs(ev) - 1).max(), np.abs(ev.imag).max(), res
for name, w in [('gamma x 1', c0), ('random 1', rw()), ('random 2', rw()), ('gamma x 1 + 0.3(bs+cp)', c0 + 0.3 * np.eye(ne)[idx['bs']] + 0.3 * np.eye(ne)[idx['cp']])]:
    a, b, res = jordan(w)
    P('   %-24s max||ev|-1| = %.1e (eigenvalue cluster spread; Jordan blocks blur it), dim ker (M-1)^n, n=1..6: %s ; (M+1)^n: %s' % (name, a, res[1.0], res[-1.0]))

# ---------------- F4 Krein self-adjointness
P('F4 Krein self-adjointness')
def krein_B(w):
    s = sym(w); rows = []
    for B in Bs:
        for ph in (1.0, 1j):
            K = np.array([ph * B @ s[m] for m in range(4)])
            A = K - np.conj(np.transpose(K, (0, 2, 1)))
            rows.append(np.concatenate([A.real.reshape(-1), A.imag.reshape(-1)]))
    Mx = np.array(rows).T
    Nn, sv = nullspace(Mx, tol=1e-9)
    out_ = []
    for i in range(Nn.shape[1]):
        c = Nn[:, i].real
        out_.append(sum((c[2 * j] + 1j * c[2 * j + 1]) * Bs[j] for j in range(len(Bs))))
    return out_
for name, w in [('gamma x 1', c0), ('random 1', rw())] + [('Dirac-type solution %d' % i, sols[i]) for i in range(min(3, len(sols)))]:
    Bl = krein_B(w)
    info = ''
    if Bl:
        sgs = set()
        for t in range(20):
            B = sum(rng.normal() * b for b in Bl)
            K0 = B @ sym(w)[0]; ev = np.linalg.eigvalsh((K0 + K0.conj().T) / 2)
            sgs.add((int((ev > 1e-9).sum()), int((ev < -1e-9).sum()), np.linalg.matrix_rank(B, tol=1e-9)))
        info = ' ; (n+, n-, rank B) of K(e^0) over random combinations: %s' % sgs
    P('   %-22s real dimension of admissible pairings B: %d%s' % (name, len(Bl), info))
# Hermitian kinetic forms: real dimension. K_e = B E_e for fixed generic B; involution K -> K^dag on the span
B = sum(rng.normal() * b for b in Bs)
Kb = np.array([[B @ E[e][m] for m in range(4)] for e in range(ne)])
A = Kb.reshape(ne, -1).T
Kd = np.conj(np.transpose(Kb, (0, 1, 3, 2))).reshape(ne, -1).T
C, res_, rk_, sv_ = np.linalg.lstsq(A, Kd, rcond=None)
P('   K -> K^dag maps the 10-dim space of invariant kinetic forms to itself: residual %.1e ; antilinear involution C conj(C) = 1 residual %.1e  => Hermitian forms: real dim 10' %
  (np.abs(A @ C - Kd).max(), np.abs(C @ C.conj() - np.eye(ne)).max()))

# ---------------- F5 isotropy
P('F5 isotropic irreps of every invariant kinetic form K = B E_e (all B, all e, all mu):')
for i, x in enumerate('abcd'):
    blocks = {}
    for e in range(ne):
        v = max(np.abs(Ps[i].conj().T @ Bj @ E[e][m] @ Ps[i]).max() for Bj in Bs for m in range(4))
        if v > 1e-9: blocks[enames[e]] = round(float(v), 4)
    P('   restriction to irrep %s: nonzero only through edges %s' % (x, blocks if blocks else 'NONE (isotropic)'))
rows = [np.kron(src[g].conj().T, np.eye(32)) + np.kron(np.eye(32), src[g].T) for g in range(6)]
Nn, s_ = nullspace(np.vstack(rows))
P('   invariant sesquilinear forms on the field space Sigma_+ x S+ itself: dim %d' % Nn.shape[1])

# ---------------- F6 plane waves
P('F6 plane waves, xi = (-1,0,0,1) (omega = 1, k = e_z)')
xi = np.array([-1.0, 0, 0, 1.0])
# stabiliser of xi in the Lorentz algebra (xi -> -L^T xi)
St = np.array([(-L.T @ xi) for L in Lvec]).T      # 4 x 6
Nst, s_ = nullspace(St.astype(complex))
P('   stabiliser of xi: dim %d ; basis (coefficients on J1,J2,J3,K1,K2,K3):' % Nst.shape[1])
# choose canonical: J3 and two translations
cands = {'J3': np.array([0, 0, 1, 0, 0, 0.0])}
for sgn in (1, -1):
    cands['K1%+dJ2' % sgn] = np.array([0, sgn, 0, 1, 0, 0.0]); cands['K2%+dJ1' % sgn] = np.array([sgn, 0, 0, 0, 1, 0.0])
stab = {k: v for k, v in cands.items() if np.abs(St @ v).max() < 1e-12}
P('   canonical stabiliser generators:', list(stab.keys()))
def plane(name, w):
    S = sig(w, xi)
    u, s_, vh = np.linalg.svd(S)
    k = int((s_ < 1e-8 * s_[0]).sum())
    Kr = vh[len(s_) - k:].conj().T
    Pk = Kr @ Kr.conj().T
    msg = '   %-22s dim ker sigma(xi) = %d' % (name, k)
    for nm, v in stab.items():
        X = sum(v[g] * src[g] for g in range(6))
        inv = np.abs((np.eye(32) - Pk) @ X @ Kr).max()
        Xr = Kr.conj().T @ X @ Kr
        if nm == 'J3':
            hel = np.sort(np.round((1j * np.linalg.eigvals(Xr)).real, 4))
            vals, cnt = np.unique(hel, return_counts=True)
            msg += ' ; kernel invariant (%.0e) ; helicities (i J3): %s' % (inv, dict(zip(vals.tolist(), cnt.tolist())))
        else:
            msg += ' ; rank of %s on kernel: %d (leak %.0e)' % (nm, np.linalg.matrix_rank(Xr, tol=1e-8), inv)
    P(msg)
    return Kr
Kr = plane('gamma x 1', c0)
for i in range(min(2, len(sols))): plane('Dirac-type solution %d' % i, sols[i])
plane('random 1', rw())
# nilpotency length of the translations on the kernel of gamma x 1, and the Krein form on the kernel
T = [sum(v[g] * src[g] for g in range(6)) for nm, v in stab.items() if nm != 'J3']
Tr = [Kr.conj().T @ t @ Kr for t in T]
n = 1; Mx = Tr[0].copy()
while np.abs(Mx).max() > 1e-9 and n < 20: Mx = Mx @ Tr[0]; n += 1
P('   gamma x 1: translation T1 on the kernel is nilpotent of order %d (T1^%d = 0, T1^%d != 0); helicity content of ker T1 and ker T2 on the kernel (translation-invariant vectors):' % (n, n, n - 1))
NT, s_ = nullspace(np.vstack(Tr))
J3r = Kr.conj().T @ sum(stab['J3'][g] * src[g] for g in range(6)) @ Kr
h = np.linalg.eigvals(np.linalg.lstsq(NT, J3r @ NT, rcond=None)[0])
P('      dim = %d, helicities %s' % (NT.shape[1], np.sort(np.round((1j * h).real, 4))))

# ---------------- F7 symmetries
P('F7 symmetries of gamma x 1')
M = Ms(c0)
rows = [np.kron(m, np.eye(32)) - np.kron(np.eye(32), m.T) for m in M]
Nn, s_ = nullspace(np.vstack(rows))
P('   commutant of M_1,M_2,M_3 in End(32) (flat-space zeroth-order symmetries): dim %d' % Nn.shape[1])
rows2 = rows + [np.kron(g, np.eye(32)) - np.kron(np.eye(32), g.T) for g in src]
N2, s_ = nullspace(np.vstack(rows2))
P('   ... that also commute with the Lorentz action on Sigma_+ x S+: dim %d' % N2.shape[1])
Bl = krein_B(c0); K0 = Bl[0] @ sym(c0)[0]; K0 = (K0 + K0.conj().T) / 2
gsym = [N2[:, i].reshape(32, 32) for i in range(N2.shape[1])]
# real Lie algebra {X = sum c_i g_i : X^dag K0 + K0 X = 0}
rows3 = []
for gmat in gsym:
    for ph in (1.0, 1j):
        A = (ph * gmat).conj().T @ K0 + K0 @ (ph * gmat)
        rows3.append(np.concatenate([A.real.reshape(-1), A.imag.reshape(-1)]))
N3, s_ = nullspace(np.array(rows3).T)
P('   ... that also preserve the Krein form K(e^0): real dim %d ; spectra of the generators:' % N3.shape[1])
for i in range(N3.shape[1]):
    c = N3[:, i].real
    X = sum((c[2 * j] + 1j * c[2 * j + 1]) * gsym[j] for j in range(len(gsym)))
    ev = np.unique(np.round(np.linalg.eigvals(X), 5))
    P('      generator %d eigenvalues: %s' % (i, ev))
# full flat-space Krein-preserving algebra: u(p,q) with (p,q) from the Krein form on the 16 internal index
gall = [Nn[:, i].reshape(32, 32) for i in range(Nn.shape[1])]
rows4 = []
for gmat in gall:
    for ph in (1.0, 1j):
        A = (ph * gmat).conj().T @ K0 + K0 @ (ph * gmat)
        rows4.append(np.concatenate([A.real.reshape(-1), A.imag.reshape(-1)]))
sv = np.linalg.svd(np.array(rows4).T, compute_uv=False)
P('   flat space, not commuting with Lorentz: Krein-preserving symmetry algebra has real dim %d (u(8,8) has 256; maximal compact u(8)+u(8) has 128)' % (len(rows4) - int((sv > 1e-9 * sv[0]).sum())))
out.close()
