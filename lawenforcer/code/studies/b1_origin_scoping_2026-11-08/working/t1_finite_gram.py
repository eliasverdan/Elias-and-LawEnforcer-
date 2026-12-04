"""T1 numerical check, B1-origin scoping (8 Nov 2026).

Question (BRIEF T1). In the spectral action every inner-fluctuation scalar enters D_F linearly, D_F = sum_k phi_k X_k.
Its kinetic term (a4: tr_F (D_mu Phi)^2) and its mass term (a2: tr_F Phi^2) then share one Gram matrix
G_kl = tr X_k X_l. So in canonical normalisation tr D_F^2 is a universal multiple of the total canonical norm, and
(tr D_F^2)^2 is B1 with equal weights -- on whatever the inner-fluctuation content is.

What this script checks on the record's finite triple (one family, H_F = C^32), read-only:
  S1  the Hermitian odd J-real menu (Euclidean D_E) and its isotypic decomposition (expect Sym^2(16) = 272 real:
      (1,2,2) 8, (15,2,2) 120, (10b,1,3) 60, (10,3,1) 60, two (6,1,1) 12 + 12);
  S2  the inner-fluctuation content (first order a[D,b] and second order ahat[A1,bhat], as in fst_check3) for
      V0 = the record's D_F (colour-diagonal Dirac block + nu_R Majorana line), and seeds the record does not
      use: V1 = V0 + a (15,2,2) ("126-type") Dirac seed along B-L, V1r = V0 + a random (15,2,2) seed,
      V2 = V0 + a nu_L Majorana line (exact parity), V3 = V0 + the B-L seed + the nu_L line;
      (run 2: the spans are computed in two exact steps; V0 is checked against fst_check3's brute-force spans);
  S3  Schur / cross terms: tr Phi^2 = sum over isotypic parts (no cross terms), gauge invariance of each fluctuation
      space and ad-invariance of the HS form;
  S4  the spinor (x) finite traces of the heat-kernel endomorphism E with explicit 4D gammas: tr E = -4 tr_F Phi^2,
      tr E^2 = 4 tr_F Phi^4 + 4 sum_mu tr_F Phi_mu^2, no cross term;
  S5  signs of tr D^2 per multiplet for the record's three finite readings: D_E (Euclidean, Hermitian),
      D_F = gamma_F D_E (Reading A's repaired Lorentzian operator, chi_+ D_L), D_L = chi_- D_E (the literal product of
      Lorentzian Job 1, rejected as TACHYONIC-nu); and P1_ncg's chi_- sector weight;
  S6  the a4 shape: R(n) = tr Phi^4 / (tr Phi^2)^2 on the unit sphere of V0's content, of B2+Sigma's 248 and of the
      272 menu (for T2's size estimate).

Imports: spectral_route_2026-09/scripts/fst_check2.py and fst_check3.py, unchanged (fst_check2 writes its marker
fst_state.npy into the current directory, which is set to this working folder). jl_common is NOT imported (it puts
scripts/_deps on sys.path); its 12-line menu helper is re-implemented below (menu_general, real_basis).
"""
import sys, os, time, json, math
sys.dont_write_bytecode = True
WORK = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.normpath(os.path.join(WORK, '..', '..', '..', 'scripts'))
assert os.path.basename(SCRIPTS) == 'scripts' and os.path.isfile(os.path.join(SCRIPTS, 'fst_check3.py'))
sys.path.insert(0, SCRIPTS)
assert not any('_deps' in p for p in sys.path), 'scripts/_deps must not be on sys.path'
os.chdir(WORK)
import numpy as np
from scipy.optimize import minimize

T0 = time.time()
print('=== importing fst_check3 (record, unchanged; prints its own checks) ===', flush=True)
import fst_check3 as F3
print('=== fst_check3 imported in %.1f s ===' % (time.time() - T0), flush=True)
assert not any('_deps' in p for p in sys.path)

N = F3.N
Jc = F3.Jconj
chi, chi_m, chi_p = F3.chi, F3.chi_m, F3.F.chi_p
P16, P16b = F3.P16, F3.P16b
PL, PR = F3.F.PL, F3.F.PR
I = np.eye(N)
OUT = {}


def vecr(M):
    return np.concatenate([M.real.ravel(), M.imag.ravel()])


def unvecr(v):
    return v[:N * N].reshape(N, N) + 1j * v[N * N:].reshape(N, N)


def real_basis(mats, tol=1e-8):
    """orthonormal basis (vec-real inner product = Re tr A^dag B) of the real span of mats."""
    if len(mats) == 0:
        return []
    A = np.array([vecr(m) for m in mats])
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    k = int(np.sum(s > tol * max(1.0, s[0])))
    return [unvecr(b) for b in vt[:k]]


def menu_hermitian():
    """Hermitian, odd, J-real operators on H_F (re-implementation of jl_common._CLHelpers.menu_general with beta = 1)."""
    idx16 = np.where(np.abs(np.diag(P16)) > 0.5)[0]
    idx16b = np.where(np.abs(np.diag(P16b)) > 0.5)[0]
    gens = []
    for i in idx16:
        for j in idx16b:
            for (r, c) in ((i, j), (j, i)):
                Em = np.zeros((N, N), complex)
                Em[r, c] = 1.0
                for Y in (Em, 1j * Em):
                    Z = (Y + Y.conj().T) / 2
                    Z = (Z + Jc(Z)) / 2
                    gens.append(Z)
    return real_basis(gens)


def herm_res(Z):
    return float(np.max(np.abs(Z - Z.conj().T)))


def checks_menu_element(Z):
    return dict(herm=herm_res(Z), odd=float(np.max(np.abs(Z @ chi + chi @ Z))), jreal=float(np.max(np.abs(Jc(Z) - Z))))


# block type of an operator: Dirac (L<->R), Majorana_R (R<->R), Majorana_L (L<->L)
def block_split(Z):
    return dict(D=PL @ Z @ PR + PR @ Z @ PL, MR=PR @ Z @ PR, ML=PL @ Z @ PL)


GENS4, GENSL, GENSR = F3.su4_pi, F3.suL_pi, F3.suR_pi


def casimirs(W):
    C4, r1 = F3.casimir_on(W, GENS4, 0.5)
    CL, r2 = F3.casimir_on(W, GENSL, 1.0)
    CR, r3 = F3.casimir_on(W, GENSR, 1.0)
    return C4, CL, CR, max(r1, r2, r3)


LABELS = {(0.0, 0.75, 0.75): '(1,2,2)', (4.0, 0.75, 0.75): '(15,2,2)', (4.5, 0.0, 2.0): '(10,1,3)',
          (4.5, 2.0, 0.0): '(10,3,1)', (2.5, 0.0, 0.0): '(6,1,1)', (0.0, 0.0, 0.0): '(1,1,1)',
          (4.0, 0.0, 0.0): '(15,1,1)', (0.0, 2.0, 0.0): '(1,3,1)', (0.0, 0.0, 2.0): '(1,1,3)',
          (2.5, 2.0, 0.0): '(6,3,1)', (2.5, 0.0, 2.0): '(6,1,3)', (4.5, 0.0, 0.0): '(10,1,1)'}


def isotypic(W, tag):
    """split the real space W (orthonormal Hermitian matrices) into joint Casimir eigenspaces and, for the sextet,
    into its L / R block type. Returns dict label -> orthonormal basis (list of matrices), and the residual."""
    if len(W) == 0:
        return {}, 0.0
    C4, CL, CR, res = casimirs(W)
    Mx = C4 + math.pi * CL + math.e * CR
    Mx = 0.5 * (Mx + Mx.T)
    ev, V = np.linalg.eigh(Mx)
    groups = {}
    for i in range(len(ev)):
        v = V[:, i]
        key = tuple(round(float(v @ C @ v) * 4) / 4 for C in (C4, CL, CR))
        groups.setdefault(key, []).append(v)
    out = {}
    for key, vs in groups.items():
        lab = LABELS.get(key, 'C=%s' % (key,))
        mats = [sum(c * w for c, w in zip(v, W)) for v in vs]
        if lab == '(6,1,1)':      # separate the two sextets by block type (gauge-invariant)
            for bt in ('MR', 'ML', 'D'):
                part = real_basis([block_split(m)[bt] for m in mats])
                if part:
                    out['(6,1,1)_' + {'MR': 'R', 'ML': 'L', 'D': 'D'}[bt]] = part
        else:
            out[lab] = real_basis(mats)
    return out, res


def dims(dec):
    return {k: len(v) for k, v in sorted(dec.items())}


def proj_dim(W, B, tol=1e-6):
    """dimension of the projection of span(W) onto span(B) (both orthonormal real bases)."""
    if not W or not B:
        return 0
    A = np.array([vecr(w) for w in W]) @ np.array([vecr(b) for b in B]).T
    s = np.linalg.svd(A, compute_uv=False)
    return int(np.sum(s > tol))


def residual_outside(W, B):
    """max over the basis B of the norm of b's component outside span(W)."""
    if not B:
        return 0.0
    if not W:
        return 1.0
    Wm = np.array([vecr(w) for w in W])
    worst = 0.0
    for b in B:
        v = vecr(b)
        r = v - Wm.T @ (Wm @ v)
        worst = max(worst, float(np.linalg.norm(r)))
    return worst


def fluctuations(D):
    """first-order Omega^1 = span a[D,b] and second-order span ahat[X,bhat] (X in Omega^1), as in fst_check3, but
    computed in two steps, which is exact by bilinearity (run 1's brute-force 40 x dim x 40 loop was too slow):
      span{a [D,b]} = pi(A) . span{[D,b]},   span{ahat [X,bhat]} = Ahat . span{[X,bhat]}."""
    C1 = F3.span_basis(D @ b - b @ D for b in F3.piA)
    A1 = F3.span_basis(a @ Y for a in F3.piA for Y in F3.to_mats(C1))
    C2 = F3.span_basis(X @ bh - bh @ X for X in F3.to_mats(A1) for bh in F3.piAhat)
    A2 = F3.span_basis(ah @ Y for ah in F3.piAhat for Y in F3.to_mats(C2))
    P1 = F3.real_closure(A1)
    P2 = F3.real_closure(A2)
    tot = real_basis(P1 + P2)
    return dict(dimC_A1=int(A1.shape[0]), dimC_A2=int(A2.shape[0]), A1=A1, A2=A2, P1=P1, P2=P2, tot=tot)


def cspan_residual(Q, R):
    """max norm of the rows of R (orthonormal complex rows) outside the complex span of the rows of Q, both ways."""
    def one(Qa, Rb):
        if Rb.shape[0] == 0:
            return 0.0
        P = Rb - (Rb @ Qa.conj().T) @ Qa
        return float(np.max(np.linalg.norm(P, axis=1)))
    return max(one(Q, R), one(R, Q))


def ad_invariance(W):
    """closure of span(W) under ad of the gauge generators, and antisymmetry of ad on it (HS-invariance)."""
    Wm = np.array([vecr(w) for w in W])
    worst_clos, worst_asym = 0.0, 0.0
    for X in GENS4 + GENSL + GENSR:
        img = np.array([vecr(X @ w - w @ X) for w in W])
        coef = img @ Wm.T
        worst_clos = max(worst_clos, float(np.max(np.abs(img - coef @ Wm))))
        worst_asym = max(worst_asym, float(np.max(np.abs(coef + coef.T))))
    return worst_clos, worst_asym


rng = np.random.default_rng(20261108)

# ------------------------------------------------------------------------------------------------------------------
print('\n=== S1: the Hermitian odd J-real menu (Euclidean D_E) ===', flush=True)
WE = menu_hermitian()
print('real dim of the menu:', len(WE), '(expect 272 = Sym^2(16))')
decE, resE = isotypic(WE, 'menu')
print('menu isotypic dims:', dims(decE), ' Casimir closure residual %.1e' % resE)
OUT['menu_dim'] = len(WE)
OUT['menu_dims'] = dims(decE)
ok_types = {}
for lab, B in decE.items():
    bt = [max(float(np.linalg.norm(block_split(b)[t])) for b in B) for t in ('D', 'MR', 'ML')]
    ok_types[lab] = dict(D=round(bt[0], 6), MR=round(bt[1], 6), ML=round(bt[2], 6))
print('block content of each component (max norm of D / M_R / M_L part):')
for lab in sorted(ok_types):
    print('   %-12s %s' % (lab, ok_types[lab]))
OUT['menu_block_types'] = ok_types

# ------------------------------------------------------------------------------------------------------------------
print('\n=== S2: inner-fluctuation content of four seeds ===', flush=True)
e2L = [F3.basis_vec((np.eye(4) + F3.chi4) / 2, k) for k in range(2)]
l_nuL = np.kron(F3.e4[3], e2L[0])
D_majL = F3.majorana_on(l_nuL)
print('nu_L Majorana line:', checks_menu_element(D_majL), ' block M_L norm %.3f' % np.linalg.norm(block_split(D_majL)['ML']))
B15 = decE['(15,2,2)']


def proj_norm(Z, B):
    v = vecr(Z)
    return float(np.linalg.norm(np.array([vecr(b) for b in B]) @ v) / np.linalg.norm(v))


# (a) the physical 126-type seed: colour structure diag(1,1,1,-3) (B-L) on both doublet components, i.e. the
#     (15,2,2) entries that split m_b from m_tau; built on psi_L -> psi_R in the "4" sector and completed into the
#     Hermitian J-real menu (dt_fin's construction with beta = 1).
E2L = np.eye(4)[:, np.where(np.abs(np.diag((np.eye(4) + F3.chi4) / 2)) > 0.5)[0]]
E2R = np.array(F3.e2R).T
TBL = np.diag([1.0, 1.0, 1.0, -3.0])
Y = np.zeros((N, N), complex)
for I_ in range(4):
    for s_ in range(2):
        Y += TBL[I_, I_] * np.outer(np.kron(F3.e4[I_], E2L[:, s_]), np.kron(F3.e4[I_], E2R[:, s_]).conj())
Z = (Y + Y.conj().T) / 2
D_126 = (Z + Jc(Z)) / 2
D_126 = D_126 * (np.linalg.norm(F3.D_dir) / np.linalg.norm(D_126))
print('126-type Dirac seed along B-L:', checks_menu_element(D_126),
      ' fraction in the menu (15,2,2): %.6f' % proj_norm(D_126, B15), flush=True)
# (b) a generic 126-type seed: a random element of the menu (15,2,2)
c15 = rng.normal(size=len(B15))
D_126r = sum(c * b for c, b in zip(c15, B15))
D_126r = D_126r * (np.linalg.norm(F3.D_dir) / np.linalg.norm(D_126r))
print('generic 126-type seed (random element of the menu (15,2,2)):', checks_menu_element(D_126r), flush=True)
SEEDS = dict(V0=F3.D_F, V1=F3.D_F + D_126, V1r=F3.D_F + D_126r, V2=F3.D_F + D_majL, V3=F3.D_F + D_126 + D_majL)
OUT['seeds'] = {}
FLUCT = {}
for name, D in SEEDS.items():
    t = time.time()
    fl = fluctuations(D)
    if name == 'V0':        # control: the two-step spans equal fst_check3's brute-force spans
        r1, r2 = cspan_residual(F3.A1, fl['A1']), cspan_residual(F3.A2, fl['A2'])
        print('control V0: dim_C A1 %d (fst_check3 %d), dim_C A2 %d (fst_check3 %d); span residuals %.1e, %.1e'
              % (fl['dimC_A1'], F3.A1.shape[0], fl['dimC_A2'], F3.A2.shape[0], r1, r2), flush=True)
        OUT['control_V0'] = dict(r1=r1, r2=r2)
    dec, res = isotypic(fl['tot'], name)
    clos, asym = ad_invariance(fl['tot'])
    d1 = dims(isotypic(fl['P1'], name + '_1')[0])
    d2 = dims(isotypic(fl['P2'], name + '_2')[0])
    inmenu = residual_outside(WE, fl['tot'])
    FLUCT[name] = dict(fl=fl, dec=dec)
    full = {lab: (proj_dim(fl['tot'], B), len(B)) for lab, B in decE.items()}
    print('%s: dim_C A1 = %d, dim_C A2 = %d; real dims: first order %d, second order %d, total %d (%.0f s)'
          % (name, fl['dimC_A1'], fl['dimC_A2'], len(fl['P1']), len(fl['P2']), len(fl['tot']), time.time() - t))
    print('   first order :', d1)
    print('   second order:', d2)
    print('   total       :', dims(dec))
    print('   projection onto each menu component (dim, of):', {k: v for k, v in sorted(full.items())})
    print('   inside the menu: residual %.1e; gauge closure %.1e; HS ad-antisymmetry %.1e' % (inmenu, clos, asym),
          flush=True)
    OUT['seeds'][name] = dict(dimC_A1=fl['dimC_A1'], dimC_A2=fl['dimC_A2'], first=d1, second=d2, total=dims(dec),
                              proj=full, in_menu_res=inmenu, gauge_closure=clos, hs_asym=asym)

# ------------------------------------------------------------------------------------------------------------------
VBIG = max(FLUCT, key=lambda k: len(FLUCT[k]['fl']['tot']))
print('\n=== S3: no cross terms in tr Phi^2 between multiplets (%s content, the largest; 20 random fields) ===' % VBIG,
      flush=True)
dec3 = FLUCT[VBIG]['dec']
worst = 0.0
worst_rel_comp = 0.0
for _ in range(20):
    parts = {lab: sum(rng.normal() * b for b in B) for lab, B in dec3.items()}
    Phi = sum(parts.values())
    lhs = float(np.real(np.trace(Phi @ Phi)))
    rhs = sum(float(np.real(np.trace(P @ P))) for P in parts.values())
    worst = max(worst, abs(lhs - rhs) / lhs)
    # HS norm = sum of squared real coefficients in an orthonormal basis (G = identity)
for la, Ba in dec3.items():
    for lb, Bb in dec3.items():
        if la < lb:
            G = np.array([[np.real(np.trace(x @ y)) for y in Bb] for x in Ba])
            worst_rel_comp = max(worst_rel_comp, float(np.max(np.abs(G))))
print('max relative |tr Phi^2 - sum_I tr Phi_I^2| = %.1e;  max |tr X_I X_J| between components = %.1e' % (worst, worst_rel_comp))
OUT['S3'] = dict(cross_rel=worst, cross_gram=worst_rel_comp)

# ------------------------------------------------------------------------------------------------------------------
print('\n=== S4: spinor (x) finite traces of the heat-kernel endomorphism (4D Euclidean gammas) ===', flush=True)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2)
gam = [np.kron(s1, s1), np.kron(s1, s2), np.kron(s1, s3), np.kron(s2, I2)]
for a in range(4):
    for b in range(4):
        assert np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * (a == b) * np.eye(4))
g5 = gam[0] @ gam[1] @ gam[2] @ gam[3]
assert np.allclose(g5 @ g5, np.eye(4)) and all(np.allclose(g5 @ g + g @ g5, 0) for g in gam)
tot3 = FLUCT[VBIG]['fl']['tot']
w4 = 0.0
for _ in range(5):
    Phi = sum(rng.normal() * b for b in tot3)
    Phm = [sum(rng.normal() * b for b in tot3) for _ in range(4)]
    E = -np.kron(np.eye(4), Phi @ Phi) + 1j * sum(np.kron(gam[m] @ g5, Phm[m]) for m in range(4))
    trE = np.trace(E)
    trE2 = np.trace(E @ E)
    want1 = -4 * np.trace(Phi @ Phi)
    want2 = 4 * np.trace(Phi @ Phi @ Phi @ Phi) + 4 * sum(np.trace(P @ P) for P in Phm)
    w4 = max(w4, abs(trE - want1) / abs(want1), abs(trE2 - want2) / abs(want2))
print('max relative deviation of tr E = -4 tr Phi^2 and tr E^2 = 4 tr Phi^4 + 4 sum tr Phi_mu^2: %.1e' % w4)
print('(so a2 ~ -tr_F Phi^2 and a4 ~ tr_F Phi^4 + tr_F (d Phi)^2 use the same trace on H_F: one Gram matrix)')
OUT['S4'] = w4

# ------------------------------------------------------------------------------------------------------------------
print('\n=== S5: signs of tr D^2 per multiplet in the three finite readings (all six menu components) ===', flush=True)
gF = chi
rows = {}
for lab, B in sorted(decE.items()):
    vals = dict(E=[], F=[], L=[], w=[])
    for _ in range(3):
        X = sum(rng.normal() * b for b in B)
        n2 = float(np.real(np.trace(X @ X)))
        DF = gF @ X
        DL = chi_m @ X
        vals['E'].append(1.0)
        vals['F'].append(float(np.real(np.trace(DF @ DF))) / n2)
        vals['L'].append(float(np.real(np.trace(DL @ DL))) / n2)
        vals['w'].append(float(np.real(np.trace(chi_m @ X @ X))) / n2)
    rows[lab] = {k: (round(min(v), 6), round(max(v), 6)) for k, v in vals.items()}
    print('   %-12s tr D_E^2 / |X|^2 = 1;  tr (gamma_F X)^2: %s;  tr (chi_- X)^2: %s;  tr chi_- X^2: %s'
          % (lab, rows[lab]['F'], rows[lab]['L'], rows[lab]['w']))
OUT['S5'] = rows

# ------------------------------------------------------------------------------------------------------------------
print('\n=== S6: the a4 shape R(n) = tr Phi^4 / (tr Phi^2)^2 on unit spheres ===', flush=True)


def R_stats(B, name, nstart=12):
    X = np.array(B)                           # k x N x N
    k = len(B)

    def f(c, sgn):
        Phi = np.tensordot(c, X, axes=1)
        P2 = Phi @ Phi
        t = float(np.real(np.trace(P2)))
        q = float(np.real(np.trace(P2 @ P2)))
        P3 = P2 @ Phi
        gq = 4 * np.real(np.einsum('ij,kji->k', P3, X))
        gt = 2 * c
        R = q / t ** 2
        g = gq / t ** 2 - 2 * q * gt / t ** 3
        return sgn * R, sgn * g
    best = {}
    for sgn, tag in ((1, 'min'), (-1, 'max')):
        vals = []
        for s in range(nstart):
            c0 = rng.normal(size=k)
            r = minimize(f, c0, args=(sgn,), jac=True, method='L-BFGS-B', options=dict(maxiter=3000, gtol=1e-10))
            vals.append(sgn * r.fun)
        best[tag] = (min(vals) if sgn == 1 else max(vals))
        best[tag + '_spread_over_starts'] = float(np.ptp(vals))
    rand = []
    for _ in range(200):
        c = rng.normal(size=k)
        rand.append(-f(c, -1)[0])
    best['random_mean'] = float(np.mean(rand))
    print('   %-34s dim %3d: R min %.5f, max %.5f (random-point mean %.5f)' % (name, k, best['min'], best['max'], best['random_mean']))
    return best


dec0 = FLUCT['V0']['dec']
S6 = {}
Hpart = [b for lab, B in dec0.items() if lab != '(1,2,2)' for b in B]
S6['V0 H = (10,1,3)+(6,1,1)_R'] = R_stats(Hpart, 'V0: H = (10,1,3)+(6,1,1)_R')
S6['V0 bidoublet (1,2,2)'] = R_stats(dec0['(1,2,2)'], 'V0: bidoublet (1,2,2)')
S6['V0 all 80'] = R_stats(FLUCT['V0']['fl']['tot'], 'V0: all of the record content')
gl = [b for lab in ('(1,2,2)', '(15,2,2)', '(10,1,3)', '(10,3,1)') for b in decE[lab]]
S6['menu B2+Sigma 248'] = R_stats(gl, 'menu: B2 + Sigma (248)')
S6['menu 272'] = R_stats(WE, 'menu: all 272')
Dm = F3.D_maj / math.sqrt(float(np.real(np.trace(F3.D_maj @ F3.D_maj))))
R_nuR = float(np.real(np.trace(np.linalg.matrix_power(Dm, 4))))
print('   R at the nu_R line: %.5f (record: 1/2)' % R_nuR)
S6['R_nuR_line'] = R_nuR
OUT['S6'] = S6

with open(os.path.join(WORK, 't1_finite_gram_output.json'), 'w') as fh:
    json.dump(OUT, fh, indent=1, default=str)
print('\nwrote t1_finite_gram_output.json; total time %.0f s' % (time.time() - T0))
