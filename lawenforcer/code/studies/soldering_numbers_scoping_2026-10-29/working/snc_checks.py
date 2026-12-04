"""Cheap checks for the soldering-numbers scoping note (29 Oct 2026).

Not pre-registered; a scoping aid. Every number is either one-loop arithmetic on recorded inputs or exact/numerical
linear algebra on the soldering's objects. Nothing here edits a record file.

Parts
  A  one-loop running arithmetic from the record's two-loop couplings at m_R (fourteen_directions NOTE B2)
  B  structure numerics: (Phi, T) Jacobian rank, stabiliser of g, Lorentz-invariant k-forms on V = Sym^2
  C  SO(10) one-loop b0 for the soldered content above M_U (NC convention: b0 > 0 is asymptotically free)
"""
import sys, itertools, math
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]                       # .../spectral_route_2026-09
sys.path.insert(0, str(ROOT / 'scripts' / '_deps'))
import numpy as np

np.set_printoptions(precision=6, suppress=True)
PI = math.pi
out = []
def p(*a):
    s = ' '.join(str(x) for x in a)
    print(s); out.append(s)

# ---------------------------------------------------------------- A. running arithmetic
p('A. one-loop arithmetic from the record (B2: two-loop SM couplings at m_R; K2 content b = (4/3, 26/3, 26/3))')
mR = 4.517990e13
ai1, ai2, ai3 = 41.36, 42.97, 38.94          # 1/alpha_1,2,3 at m_R (B2)
a4, aL = ai3, ai2                             # tree matching: alpha_4 = alpha_3, alpha_L = alpha_R = alpha_2
b4, bL = 4/3, 26/3                            # convention: 1/alpha(mu) = 1/alpha(m_R) - (b/2pi) ln(mu/m_R)
d0 = aL - a4
def gap(t, b4=b4, bL=bL):                     # 1/alpha_L - 1/alpha_4 at ln(mu/m_R) = t
    return d0 - (bL - b4) * t / (2*PI)
tU = 2*PI*d0/(bL - b4)
MU = mR*math.exp(tU)
aU = a4 - b4*tU/(2*PI)
gU = math.sqrt(4*PI/aU)
p(f'  control: one-loop M_U(K2) = {MU:.3e} GeV (B2 table: 1.44e15), 1/alpha_U = {aU:.2f}, g_U = {gU:.3f}')
MbarPl, MPl = 2.435e18, 1.221e19
tP = math.log(MbarPl/mR)
p(f'  A1 Planck anchoring: (1/alpha_L - 1/alpha_4) at Mbar_Pl = {gap(tP):+.2f}; '
  f'unification at Mbar_Pl needs b_L - b_4 = {2*PI*d0/tP:.2f} (K2: {bL-b4:.2f}; K2+X6: 5.33)')
Mstar = 4.7e15
tS = math.log(Mstar/mR)
need = -gap(tS)
p(f'  C1 dim-5: at M_U = M_* = {Mstar:.2e}, the threshold needed is Delta(1/alpha_4 - 1/alpha_L) = {need:+.3f}')
for Mstar_v in (4.5e15, 4.9e15):
    p(f'      (M_* = {Mstar_v:.1e}: {-gap(math.log(Mstar_v/mR)):+.3f})')
aUs = a4 - b4*tS/(2*PI); gUs = math.sqrt(4*PI/aUs)
# kappa convention: delta(1/g_SU4^2) = +kappa a/M, delta(1/g_SU2^2) = -kappa b/M  =>  split = kappa (a+b)/M
# with M_X = sqrt(2) g (a+b)   (SOL P4(c) normalisation: X mass^2 = 2 g^2 (a+b)^2)
apb = Mstar/(math.sqrt(2)*gUs)
for M, name in ((MbarPl, 'Mbar_Pl'), (MPl, 'M_Pl')):
    kap = need/(4*PI) * M/apb
    p(f'      kappa needed with M = {name}: {kap:.1f}   (a+b = {apb:.2e} GeV, g_U = {gUs:.3f})')
apb0 = MU/(math.sqrt(2)*gU)
dshift = 4*PI*1.0*apb0/MbarPl
p(f'      kappa = 1 at Mbar_Pl on the K2 point: Delta(1/alpha) = {dshift:.4f}, M_U moves by a factor '
  f'{math.exp(dshift*2*PI/(bL-b4)):.4f}')
# C2: loop-fixed 54 remnants (Check L L3): m_20' = 0.2757 g M_X, m_(1,3,3) = 0.3376 g M_X, with M_X = M_U
r20, r133 = 0.2757, 0.3376
db20, db133 = 4/3, 1.0                          # real (20',1,1): (1/6) T = 8/6 to b_4; real (1,3,3): 1 to b_L, b_R
t = tU
for _ in range(60):
    g = math.sqrt(4*PI/(a4 - b4*t/(2*PI)))
    L1, L2 = -math.log(r20*g), -math.log(r133*g)
    t = (d0 + db20*L1/(2*PI) - db133*L2/(2*PI)) * 2*PI/(bL - b4)
MU2 = mR*math.exp(t)
p(f'  C2 loop-fixed remnants (20\' at {r20*g:.3f} M_X, (1,3,3) at {r133*g:.3f} M_X, g = {g:.3f}): '
  f'M_U = {MU2:.3e} GeV, factor {MU2/MU:.3f} over K2; tau_p factor ~ {(MU2/MU)**4:.2f}; M_U/M_* = {MU2/Mstar:.2f}')
# B: (Phi, T) scale bound
vEW = 246.22
for frac, lab in ((1.0, 'W mass alone'), (math.sqrt(0.1), 'v_T^2/v^2 <= 0.1')):
    for bval, blab in ((apb0/2, 'b = (a+b)/2 at the K2 point'),):
        mu = (frac*vEW)**2/(4*bval)
        p(f'  B (Phi,T): v_T^2 = 4 mu b; {lab}, {blab} = {bval:.2e} GeV -> mu <= {mu:.2e} GeV '
          f'(mu/b <= {mu/bval:.1e}, mu/Mbar_Pl <= {mu/MbarPl:.1e})')
for mu, lab in ((MbarPl, 'mu = Mbar_Pl'), (apb0/2, 'mu = b')):
    p(f'      natural {lab}: v_T = {math.sqrt(4*mu*apb0/2):.2e} GeV')

# ---------------------------------------------------------------- B. structure numerics
p('')
p('B. structure numerics on V = Sym^2 R^4 (basis E_ab, a <= b), lambda = -1/2')
eta = np.diag([1., -1., -1., -1.])
pairs = [(a, b) for a in range(4) for b in range(a, 4)]
def Emat(a, b):
    E = np.zeros((4, 4)); E[a, b] = 1; E[b, a] = 1
    if a == b: E[a, a] = 1
    return E
basis = [Emat(a, b) for (a, b) in pairs]
lam = -0.5
def Gform(h, k):
    return np.trace(eta@h@eta@k) + lam*np.trace(eta@h)*np.trace(eta@k)
G = np.array([[Gform(h, k) for k in basis] for h in basis])
def coords(h):
    return np.array([h[a, b] for (a, b) in pairs])
gvec = coords(eta)
p(f'  G(g,g) = {gvec@G@gvec:.6f} (expected 4(1+4 lambda) = {4*(1+4*lam):.1f}); inertia of G: '
  f'{(np.linalg.eigvalsh(G) > 0).sum()} plus, {(np.linalg.eigvalsh(G) < 0).sum()} minus')
rng = np.random.default_rng(20261029)
Gi = np.linalg.inv(G)
sig = rng.normal(size=(10, 10))
Phi = sig@Gi@sig.T; T = sig@gvec
p(f'  control: T^T Phi^-1 T = {T@np.linalg.solve(Phi, T):.10f}')
iu = np.triu_indices(10)
cols = []
for i in range(10):
    for j in range(10):
        ds = np.zeros((10, 10)); ds[i, j] = 1
        dPhi = ds@Gi@sig.T + sig@Gi@ds.T
        cols.append(np.concatenate([dPhi[iu], ds@gvec]))
J = np.array(cols).T
sv = np.linalg.svd(J, compute_uv=False)
p(f'  rank d(Phi, T)/d sigma = {(sv > 1e-9*sv[0]).sum()} of {J.shape[0]} (expected 55 + 10 - 1 = 64); '
  f'smallest kept / first dropped singular value: {sv[63]:.2e} / {sv[64]:.2e}')
# redundancy algebra o(G^-1) = {m : m Gi + Gi m^T = 0}, and its subalgebra fixing g
def nullspace(A, tol=1e-10):
    u, s, vt = np.linalg.svd(A)
    r = (s > tol*max(1, s[0])).sum()
    return vt[r:].T
rows = []
for i in range(10):
    for j in range(10):
        m = np.zeros((10, 10)); m[i, j] = 1
        rows.append(np.concatenate([(m@Gi + Gi@m.T).ravel(), m@gvec]))
A = np.array(rows).T
ns_all = nullspace(np.array([r[:100] for r in rows]).T)
ns_g = nullspace(A)
p(f'  dim o(V,G) = {ns_all.shape[1]} (expected 45); dim of its subalgebra fixing g = {ns_g.shape[1]} (expected 36 = o(6,3))')

# Lorentz generators acting on V: rho(X) h = X^T h + h X
gens = []
for (i, j) in ((1, 2), (1, 3), (2, 3)):                 # rotations
    X = np.zeros((4, 4)); X[i, j] = 1; X[j, i] = -1; gens.append(X)
for i in (1, 2, 3):                                      # boosts
    X = np.zeros((4, 4)); X[0, i] = 1; X[i, 0] = 1; gens.append(X)
for X in gens:
    assert np.allclose(X.T@eta + eta@X, 0)
def rho(X):
    M = np.zeros((10, 10))
    for c, h in enumerate(basis):
        M[:, c] = coords(X.T@h + h@X)
    return M
R = [rho(X) for X in gens]
def rho_grp(Lm):
    M = np.zeros((10, 10))
    for c, h in enumerate(basis):
        M[:, c] = coords(Lm.T@h@Lm)
    return M
Pm, Tm = rho_grp(np.diag([1., -1, -1, -1])), rho_grp(np.diag([-1., 1, 1, 1]))
def wedge_action(M, k):
    idx = list(itertools.combinations(range(10), k))
    pos = {I: n for n, I in enumerate(idx)}
    W = np.zeros((len(idx), len(idx)))
    for n, I in enumerate(idx):
        for slot in range(k):
            for r in range(10):
                c = M[r, I[slot]]
                if c == 0: continue
                J2 = list(I); J2[slot] = r
                if len(set(J2)) < k: continue
                perm = sorted(range(k), key=lambda q: J2[q])
                sgn = np.linalg.det(np.eye(k)[perm])
                W[pos[tuple(sorted(J2))], n] += sgn*c
    return W
def wedge_group(M, k):
    idx = list(itertools.combinations(range(10), k))
    W = np.zeros((len(idx), len(idx)))
    for n, I in enumerate(idx):
        for m_, Jx in enumerate(idx):
            W[m_, n] = np.linalg.det(M[np.ix_(Jx, I)])
    return W
p('  Lorentz-invariant k-forms on V (identity component), with their P and T eigenvalues:')
for k in range(0, 11):
    if k == 0:
        p('    k = 0: 1'); continue
    stack = np.vstack([wedge_action(Mx, k) for Mx in R])
    ns = nullspace(stack)
    dim = ns.shape[1]
    extra = ''
    if 0 < dim <= 3:
        WP, WT = wedge_group(Pm, k), wedge_group(Tm, k)
        ev = [(float(ns[:, q]@WP@ns[:, q]), float(ns[:, q]@WT@ns[:, q])) for q in range(dim)] if dim == 1 else \
             [tuple(np.round(np.linalg.eigvals(ns.T@W@ns).real, 6)) for W in (WP, WT)]
        extra = f'   P, T: {ev}'
    p(f'    k = {k}: {dim}{extra}')

# ---------------------------------------------------------------- C. SO(10) b0
p('')
p('C. SO(10) one-loop b0 above M_U (NC convention b0 = 11/3 C_A - 2/3 sum_Weyl T - 1/3 sum_cplx T - 1/6 sum_real T; > 0 is AF)')
Tind = {'16': 2, '10': 1, '45': 8, '54': 12, '120': 28, '126': 35, '210': 56}
def b0(weyl, cplx, real):
    return 11/3*8 - 2/3*sum(Tind[r] for r in weyl) - 1/3*sum(Tind[r] for r in cplx) - 1/6*sum(Tind[r] for r in real)
cases = [
    ('3x16 + Phi(54+1) real + 126 + 10 (complex)', ['16']*3, ['126', '10'], ['54']),
    ('  + 120 (complex)', ['16']*3, ['126', '10', '120'], ['54']),
    ('  + T (real 10)', ['16']*3, ['126', '10'], ['54', '10']),
    ('  + 210 (real)', ['16']*3, ['126', '10'], ['54', '210']),
    ('  + 120 + 210', ['16']*3, ['126', '10', '120'], ['54', '210']),
]
for lab, w, c, r in cases:
    p(f'  {lab}: b0 = {b0(w, c, r):+.3f}')
# ---------------------------------------------------------------- D. gauge kinetic forms at a PS vacuum
p('')
p('D. gauge kinetic forms at a PS vacuum Phi0 = diag(a 1_6, -b 1_4), built from sigma0 with sigma0 G^-1 sigma0^T = Phi0')
a_, b_ = 1.3, 0.7
w, U = np.linalg.eigh(Gi)
order = np.argsort(-w)                                   # positive eigenvalues of G^-1 first
w, U = w[order], U[:, order]
scal = np.array([math.sqrt(a_/w[i]) if w[i] > 0 else math.sqrt(b_/(-w[i])) for i in range(10)])
sig0 = np.diag(scal) @ U.T
Phi0 = sig0 @ Gi @ sig0.T
p(f'  Phi0 diagonal check: max off-diagonal {np.abs(Phi0 - np.diag(np.diag(Phi0))).max():.1e}; '
  f'diag = {np.round(np.diag(Phi0), 6)}')
J = np.sign(np.diag(Phi0)); Jm = np.diag(J); absPhi = np.diag(np.abs(np.diag(Phi0)))
Phi0i = np.linalg.inv(Phi0)
def gen(i, j):
    F = np.zeros((10, 10)); F[i, j] = 1; F[j, i] = -1; return F
blocks = {'so(6)': [gen(i, j) for i in range(6) for j in range(i+1, 6)],
          'so(4)': [gen(i, j) for i in range(6, 10) for j in range(i+1, 10)],
          'X (6,4)': [gen(i, j) for i in range(6) for j in range(6, 10)]}
forms = {
    'tr(F^T F)                     [SO(10)-universal]': lambda F: np.trace(F.T@F),
    'tr(F^T Phi^-1 F Phi)          [transported G^-1 A^T G B]': lambda F: np.trace(F.T@Phi0i@F@Phi0),
    'tr(F^T J F), J = sign Phi     [c\' term]': lambda F: np.trace(F.T@Jm@F),
    'tr(F^T J F J)                 [beta term]': lambda F: np.trace(F.T@Jm@F@Jm),
    'tr(F^T |Phi| F)               [majorant-weighted]': lambda F: np.trace(F.T@absPhi@F),
}
for name, fn in forms.items():
    vals = {bl: np.mean([fn(F)/np.trace(F.T@F) for F in Fs]) for bl, Fs in blocks.items()}
    p(f'  {name}: ' + ', '.join(f'{bl} {v:+.4f}' for bl, v in vals.items()))
p(f'  (a/b + b/a)/2 = {(a_/b_ + b_/a_)/2:.4f}')
# redundancy check: the transported form tr(G^-1 A^T G B) with A = sigma^-1 F sigma does not depend on sigma0 -> sigma0 M
Mg = None
for _ in range(1):
    m = ns_all @ rng.normal(size=ns_all.shape[1])          # element of o(G^-1): m Gi + Gi m^T = 0
    m = m.reshape(10, 10)
    from scipy.linalg import expm               # from scripts/_deps
    Mg = expm(0.3*m)
sig1 = sig0 @ Mg
p(f'  sigma0 M with M in O(V,G): |sigma1 G^-1 sigma1^T - Phi0| = {np.abs(sig1@Gi@sig1.T - Phi0).max():.1e}')
def transported(sg, F):
    A = np.linalg.solve(sg, F@sg)
    return np.trace(Gi@A.T@G@A)
Ft = blocks['so(6)'][0] + 0.7*blocks['X (6,4)'][3] + 0.4*blocks['so(4)'][2]
p(f'  transported tr(G^-1 A^T G A): sigma0 {transported(sig0, Ft):.10f}, sigma0 M {transported(sig1, Ft):.10f}, '
  f'tr(F^T Phi^-1 F Phi) {np.trace(Ft.T@Phi0i@Ft@Phi0):.10f}')
(HERE / 'snc_checks_output.txt').write_text('\n'.join(out) + '\n', encoding='utf-8')
