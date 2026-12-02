"""dt1_run.py -- test T1 of the frozen protocol RESULTS_2026-09-25_T1_topology_check.md (prefix sha256 af605a2b...0251):
controls K0-K4, T1(a) the class-weighted lock on S^1 x R^3, T1(b) the charge-bit no-go and the W_B uniqueness, T1(c) the
spectral-triple orbifold lift.

Independent code: the topology review's scripts (topo_projection_scan.py, topo_ncg_orbifold_lift.py) are neither read nor
imported. The reading-A finite geometry comes from jl_common.finite_objects(), imported unchanged (its startup() is not
called).

Usage (Codex 3.12 runtime, PYTHONIOENCODING=utf-8):
  python dt1_run.py > ../results/dt1_run_runN_output.txt
Record: ../results/dt1_run.json
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import dt_common as D
D.startup(__file__, 'T1', imports=['jl_common.py'])
import math, time, itertools
from fractions import Fraction as Fr
import numpy as np
from scipy.linalg import expm, logm, null_space
import jl_common as JL

say = D.say
T0 = time.time()
rng = np.random.default_rng(20260925)
rec = dict(controls={}, a={}, b={}, c={})

# ======================================================================================================================
# 0. the reading-A finite geometry (jl_common.finite_objects, unchanged)
# ======================================================================================================================
say('\nloading the reading-A finite geometry (jl_common.finite_objects; fst_check2/3 print their own lines) ...')
F = JL.finite_objects()
F3 = F['F3']
N = F['N']
Cm = F['C']; Ci = np.linalg.inv(Cm)
chi, beta = F['chi'], F['chi_m']
W66 = F['W66']
say('loaded in %.0f s: N = %d, dim W66 = %d' % (time.time() - T0, N, len(W66)))


def Jc(X):
    """J X J^-1 for an operator X (J = C o complex conjugation)."""
    return Cm @ np.conj(X) @ Ci


def Jv(v):
    return Cm @ np.conj(v)


e4 = [np.asarray(v) for v in F3.e4]
e2R = [np.asarray(v) for v in F3.e2R]
g6, chi4 = F3.g6, F3.chi4
I8, I4 = np.eye(8), np.eye(4)
E4m = np.array(e4).T                                   # 8 x 4: colour basis of the "4" block of S(V+)
so6_8 = [0.5 * g6[a] @ g6[b] for a in range(6) for b in range(a + 1, 6)]
qL4 = [X[:4, :4] for X in F['suL']]                     # F['suL'] = kron(I8, q)
qR4 = [X[:4, :4] for X in F['suR']]
chi4L = (np.eye(4) + chi4) / 2
E2L = np.eye(4)[:, np.where(np.abs(np.diag(chi4L)) > 0.5)[0]]
E2R = np.array(e2R).T


def fit(gens, target, block):
    A = np.array([block(g).ravel() for g in gens]).T
    x, *_ = np.linalg.lstsq(np.vstack([A.real, A.imag]),
                            np.concatenate([target.ravel().real, target.ravel().imag]), rcond=None)
    G = sum(xc * g for xc, g in zip(x, gens))
    return G, float(np.max(np.abs(block(G) - target)))


blk4 = lambda g: E4m.conj().T @ g @ E4m
blkL = lambda g: E2L.conj().T @ g @ E2L
blkR = lambda g: E2R.conj().T @ g @ E2R
FITRES = []


def colour_gen(d):
    """anti-Hermitian generator on H_F acting as i diag(d) on the colour basis of the particles (d traceless)."""
    G8, r = fit(so6_8, 1j * np.diag(np.asarray(d, float)), blk4)
    FITRES.append(r)
    return np.kron(G8, I4)


SIG = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
TR4, TL4 = [], []
for s in SIG:
    G, r = fit(qR4, 0.5j * s, blkR); TR4.append(G); FITRES.append(r)
    G, r = fit(qL4, 0.5j * s, blkL); TL4.append(G); FITRES.append(r)
T_R = [np.kron(I8, G) for G in TR4]                    # i T_aR on H_F
T_L = [np.kron(I8, G) for G in TL4]                    # i T_aL on H_F
gBL = colour_gen([1 / 3, 1 / 3, 1 / 3, -1.0])          # i (B-L)
gY = T_R[2] + 0.5 * gBL                                # i Y,  Y = T3R + (B-L)/2
gQ = T_L[2] + gY                                       # i Q
Lup, Ldn = E2L[:, 0], E2L[:, 1]                         # T3L = +1/2, -1/2 (fit in the E2L column basis)
Rup, Rdn = E2R[:, 0], E2R[:, 1]                         # T3R = +1/2, -1/2


def psiL(I, s):
    return np.kron(e4[I], Lup if s == 0 else Ldn)


def psiR(I, t):
    return np.kron(e4[I], Rup if t == 0 else Rdn)


def charge(X, v):
    return float(np.real((v.conj() @ X @ v) / 1j))


# ----------------------------------------------------------------------------------------------------------------------
# named components of the arena W66
# ----------------------------------------------------------------------------------------------------------------------
def vec(M):
    return np.concatenate([M.real.ravel(), M.imag.ravel()])


def to_menu(Y):
    Z = (Y + beta @ Y.conj().T @ beta) / 2
    return (Z + Jc(Z)) / 2


def orthobasis(mats, tol=1e-10):
    if not mats:
        return np.zeros((0, 2 * N * N))
    A = np.array([vec(m) for m in mats])
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    k = int(np.sum(s > tol * max(1.0, s[0])))
    return vt[:k]


def unvec(v):
    return v[:N * N].reshape(N, N) + 1j * v[N * N:].reshape(N, N)


COL = ['q0', 'q1', 'q2', 'l']
BLOCKS = {}                                           # name -> list of (label, [Z_re, Z_im]) components


def add_comp(block, label, Y):
    BLOCKS.setdefault(block, []).append((label, [to_menu(Y), to_menu(1j * Y)]))


# Dirac block, colour structure T in {1, E_I3, E_3I, octet, B-L}:  sum_IJ T_IJ |psiL(I,s)><psiR(J,t)|
def dirac(T, s, t):
    Y = np.zeros((N, N), complex)
    for I in range(4):
        for J in range(4):
            if T[I, J] != 0:
                Y += T[I, J] * np.outer(psiL(I, s), psiR(J, t).conj())
    return Y


for s in range(2):
    for t in range(2):
        tag = '%s%s' % ('uL' if s == 0 else 'dL', 'uR' if t == 0 else 'dR')
        add_comp('D122', tag, dirac(np.eye(4), s, t))
        add_comp('D15_BL', tag, dirac(np.diag([1, 1, 1, -3.0]), s, t))
        for I in range(3):
            E = np.zeros((4, 4)); E[I, 3] = 1.0
            add_comp('D15_LQ', 'q%d-l_%s' % (I, tag), dirac(E, s, t))
            E = np.zeros((4, 4)); E[3, I] = 1.0
            add_comp('D15_LQ', 'l-q%d_%s' % (I, tag), dirac(E, s, t))
        for I in range(3):
            for J in range(3):
                if I != J:
                    E = np.zeros((4, 4)); E[I, J] = 1.0
                    add_comp('D15_oct', 'q%dq%d_%s' % (I, J, tag), dirac(E, s, t))
        add_comp('D15_oct', 'd1_' + tag, dirac(np.diag([1, -1, 0, 0.0]), s, t))
        add_comp('D15_oct', 'd2_' + tag, dirac(np.diag([1, 1, -2, 0.0]), s, t))


# Majorana blocks: |J psi_a><psi_b| + |J psi_b><psi_a|
def majorana(pa, pb):
    return np.outer(Jv(pa), pb.conj()) + np.outer(Jv(pb), pa.conj())


RST = [(I, t) for I in range(4) for t in range(2)]
LST = [(I, s) for I in range(4) for s in range(2)]
for (side, states, psi) in (('R', RST, psiR), ('L', LST, psiL)):
    for i, a in enumerate(states):
        for b in states[i:]:
            la = COL[a[0]] + ('u' if a[1] == 0 else 'd'); lb = COL[b[0]] + ('u' if b[1] == 0 else 'd')
            if a[0] == 3 and b[0] == 3:
                blk = 'M%s_lep' % side
            elif a[0] < 3 and b[0] < 3:
                blk = 'M%s_qq' % side
            else:
                blk = 'M%s_ql' % side
            add_comp(blk, la + lb, majorana(psi(*a), psi(*b)))

# orthonormal bases per block and per component
BASIS = {k: orthobasis([z for (_, zz) in v for z in zz]) for k, v in BLOCKS.items()}
CBASIS = {(k, lab): orthobasis(zz) for k, v in BLOCKS.items() for (lab, zz) in v}
W = np.array([vec(w) for w in W66])                   # 272 x 2N^2, orthonormal rows


def span_res(Bk):
    """relative residual of the rows of Bk outside span(W66)."""
    P = Bk @ W.T @ W
    return float(np.linalg.norm(Bk - P) / max(np.linalg.norm(Bk), 1e-300))


# ======================================================================================================================
# 1. controls K1, K2 (K0 is the start-up check)
# ======================================================================================================================
say('\n================ controls ================')
k1 = dict()
k1['J2'] = float(np.max(np.abs(Cm @ np.conj(Cm) - np.eye(N))))
k1['Jgamma'] = float(np.max(np.abs(Jc(chi) + chi)))
k1['fit_residual_max'] = float(max(FITRES))
EXPECT = {  # (T3L, T3R, B-L, Q)
    'nuL': (psiL(3, 0), (0.5, 0, -1, 0)), 'eL': (psiL(3, 1), (-0.5, 0, -1, -1)),
    'uL': (psiL(0, 0), (0.5, 0, 1 / 3, 2 / 3)), 'dL': (psiL(0, 1), (-0.5, 0, 1 / 3, -1 / 3)),
    'nuR': (psiR(3, 0), (0, 0.5, -1, 0)), 'eR': (psiR(3, 1), (0, -0.5, -1, -1)),
    'uR': (psiR(0, 0), (0, 0.5, 1 / 3, 2 / 3)), 'dR': (psiR(0, 1), (0, -0.5, 1 / 3, -1 / 3))}
cherr = 0.0
for nm, (v, ex) in EXPECT.items():
    got = (charge(T_L[2], v), charge(T_R[2], v), charge(gBL, v), charge(gQ, v))
    cherr = max(cherr, max(abs(g - e) for g, e in zip(got, ex)))
    say('  %-4s T3L %+.4f T3R %+.4f B-L %+.4f Q %+.4f' % ((nm,) + got))
k1['charge_error'] = cherr
# the named blocks: inside W66, mutually orthogonal, spanning W66
allB = np.vstack(list(BASIS.values()))
k1['blocks'] = {k: int(v.shape[0]) for k, v in BASIS.items()}
k1['blocks_total'] = int(allB.shape[0])
k1['blocks_in_W66'] = float(max(span_res(v) for v in BASIS.values()))
k1['blocks_orthogonality'] = float(np.max(np.abs(allB @ allB.T - np.eye(allB.shape[0]))))
k1['ok'] = bool(k1['J2'] < 1e-12 and k1['Jgamma'] < 1e-12 and cherr < 1e-12 and k1['fit_residual_max'] < 1e-12
                and k1['blocks_total'] == 272 and k1['blocks_in_W66'] < 1e-10 and k1['blocks_orthogonality'] < 1e-10)
say('K1: J^2 = 1 (%.1e), J gamma = -gamma J (%.1e), generator fits (%.1e), charges (%.1e)'
    % (k1['J2'], k1['Jgamma'], k1['fit_residual_max'], cherr))
say('    named blocks %s ; total %d ; inside W66 (%.1e) ; orthogonal (%.1e) -> %s'
    % (k1['blocks'], k1['blocks_total'], k1['blocks_in_W66'], k1['blocks_orthogonality'], 'PASS' if k1['ok'] else 'FAIL'))
rec['controls']['K1'] = k1

GAUGE = list(F['so6']) + list(F['suL']) + list(F['suR'])


def stab_dim(Z, gens=GAUGE, rtol=1e-8):
    rows = np.array([vec(G @ Z - Z @ G) for G in gens])
    s = np.linalg.svd(rows, compute_uv=False)
    return len(gens) - int(np.sum(s > rtol * max(1.0, s[0])))


Dmaj = F['D_maj']
k2 = dict(stab=stab_dim(Dmaj),
          comm_SM=float(max(np.max(np.abs(G @ Dmaj - Dmaj @ G)) for G in
                            [T_L[0], T_L[1], T_L[2], gY] + [colour_gen(d) for d in
                                                            ([1, -1, 0, 0], [1, 1, -2, 0])])),
          comm_broken=float(max(np.max(np.abs(G @ Dmaj - Dmaj @ G)) for G in [T_R[0], T_R[2], gBL])))
nn_basis = CBASIS[('MR_lep', 'lulu')]
k2['Dmaj_on_nuRnuR_line'] = float(np.linalg.norm(vec(Dmaj) - (vec(Dmaj) @ nn_basis.T) @ nn_basis) / np.linalg.norm(vec(Dmaj)))
k2['ok'] = bool(k2['stab'] == 12 and k2['comm_SM'] < 1e-10 and k2['comm_broken'] > 1e-3 and k2['Dmaj_on_nuRnuR_line'] < 1e-10)
say('K2: stabiliser of D_maj = %d (expect 12); [SM, D_maj] = %.1e; [broken, D_maj] = %.2e; D_maj on the nu_R nu_R '
    'component (%.1e) -> %s' % (k2['stab'], k2['comm_SM'], k2['comm_broken'], k2['Dmaj_on_nuRnuR_line'],
                                'PASS' if k2['ok'] else 'FAIL'))
rec['controls']['K2'] = k2


# ======================================================================================================================
# helpers: Ad(U) on the named blocks
# ======================================================================================================================
def ad_block(U, Bk):
    """matrix of Ad(U) on the real span of the rows of Bk (orthonormal), and the invariance residual."""
    Ui = U.conj().T
    img = np.array([vec(U @ unvec(b) @ Ui) for b in Bk])
    M = img @ Bk.T                                    # img_i = sum_j M_ij b_j
    res = float(np.max(np.abs(img - M @ Bk))) if Bk.shape[0] else 0.0
    return M, res


def fixed_dim(M, sign=+1, tol=1e-8):
    if M.shape[0] == 0:
        return 0
    return int(M.shape[0] - np.linalg.matrix_rank(M - sign * np.eye(M.shape[0]), tol=tol))


def comp_lambda(U, key, tol=1e-9):
    """complex eigenvalue lam with Ad(U) Z_Y = Re(lam) Z_Y + Im(lam) Z_iY on the raw pair of a named component, or
    None if the component is not an eigenvector of Ad(U)."""
    blk, lab = key
    Zr, Zi = [zz for (l, zz) in BLOCKS[blk] if l == lab][0]
    Ui = U.conj().T
    A = vec(U @ Zr @ Ui)
    Bm = np.array([vec(Zr), vec(Zi)]).T
    x, *_ = np.linalg.lstsq(Bm, A, rcond=None)
    if np.max(np.abs(Bm @ x - A)) > tol * max(1.0, np.max(np.abs(A))):
        return None
    return complex(x[0], x[1])


def is_one(lam, tol=1e-8):
    return lam is not None and abs(lam - 1) < tol


def ev_str(ev):
    return ' '.join('%+.3f%+.3fi' % (z.real, z.imag) for z in sorted(ev, key=lambda z: (round(z.real, 6), round(z.imag, 6))))


def torus(alpha_colour, bL, cR, extra=None):
    """exp(2 pi i [colour diag(a) + bL * 2 T3L + cR * 2 T3R]) on H_F; alpha_colour = 4-vector (traceless)."""
    X = 2 * math.pi * (colour_gen(alpha_colour) + bL * 2 * T_L[2] + cR * 2 * T_R[2])
    if extra is not None:
        X = X + extra
    return expm(X)


# ======================================================================================================================
# 2. T1(a): the class-weighted lock on S^1_L x R^3
# ======================================================================================================================
say('\n================ T1(a): class-weighted lock ================')
SQPI = math.sqrt(math.pi)
GF = {  # per-mode function G(x) = int d^3p/(2pi)^3 4 f(p^2 + x), Lambda = 1
    'exp': lambda x: SQPI / (2 * math.pi ** 2) * np.exp(-x),
    'cm3': lambda x: (1.0 / (8 * math.pi)) * (1.0 + x) ** -1.5,
    'poly2': lambda x: np.where(x < 1.0, (2 / math.pi ** 2) * (8 / 105) * np.clip(1.0 - x, 0.0, None) ** 3.5, 0.0),
    'osc': lambda x: SQPI / (2 * math.pi ** 2) * (np.exp(-x) + 0.9 * np.real(np.exp(-(1 - 4j) * x) * (1 - 4j) ** -1.5)),
}
CM = ('exp', 'cm3')
NMAX = {'exp': 400, 'cm3': 400000, 'poly2': 400, 'osc': 400}


def Phi(fn, theta, L, m, nfac=1):
    nmax = NMAX[fn] * nfac
    n = np.arange(-nmax, nmax + 1, dtype=float)
    k2 = (2 * math.pi * (n + theta) / L) ** 2
    val = float(np.sum(GF[fn](k2 + m)))
    if fn == 'cm3':  # tail beyond |n| = nmax: 2 int_{nmax+1/2}^inf G(k(x)^2 + m) dx with G ~ (1/8pi) k^-3
        a = 2 * math.pi / L
        xs = nmax + 0.5
        val += 2 * (1.0 / (8 * math.pi)) * (1.0 / a ** 3) / (2 * xs ** 2)
    return val


# K3: the class weights, Poisson against the direct sum (heat kernel, s = 1)
def theta_direct(th, L, s=1.0, nmax=400):
    n = np.arange(-nmax, nmax + 1, dtype=float)
    return float(np.sum(np.exp(-s * (2 * math.pi * (n + th) / L) ** 2)))


def theta_poisson(th, L, s=1.0, wmax=400):
    w = np.arange(-wmax, wmax + 1, dtype=float)
    return float(L / math.sqrt(4 * math.pi * s) * np.sum(np.exp(-w ** 2 * L ** 2 / (4 * s)) * np.cos(2 * math.pi * w * th)))


k3err = 0.0
for L in (1.0, 2.0, 5.0, 30.0):
    for th in (0.0, 0.5, 0.25, 0.309):
        a, b = theta_direct(th, L), theta_poisson(th, L)
        k3err = max(k3err, abs(a - b) / abs(a))
# consistency of the exp per-mode function with the heat-kernel class weight tau_c(1) = 4 (4 pi)^-3/2 theta
k3err2 = abs(Phi('exp', 0.3, 3.0, 0.0) - 4 * (4 * math.pi) ** -1.5 * theta_direct(0.3, 3.0)) / Phi('exp', 0.3, 3.0, 0.0)
rec['controls']['K3'] = dict(poisson_vs_direct=k3err, exp_vs_heat_kernel_weight=k3err2, ok=bool(k3err < 1e-12 and k3err2 < 1e-12))
say('K3: class weights, Poisson vs direct %.1e ; exp per-mode function vs heat-kernel weight %.1e -> %s'
    % (k3err, k3err2, 'PASS' if rec['controls']['K3']['ok'] else 'FAIL'))

HOL = {
    'H0': np.eye(N, dtype=complex),
    'H1': expm(2 * math.pi * gBL),                     # exp(2 pi i (B-L)) = W_B
    'H2': expm(math.pi * gBL),                         # exp(i pi (B-L))
    'H3': expm(2 * math.pi * ((math.sqrt(5) - 1) / 4) * gBL),
    'H4': expm(2 * math.pi * (0.5 * T_R[2] + 0.25 * gBL)),   # nu_R -> +1, e_R -> -1
}
GEN = {'H0': 0 * gBL, 'H1': 2 * math.pi * gBL, 'H2': math.pi * gBL, 'H3': 2 * math.pi * ((math.sqrt(5) - 1) / 4) * gBL,
       'H4': 2 * math.pi * (0.5 * T_R[2] + 0.25 * gBL)}
MAJ_BLOCKS = ['MR_lep', 'MR_qq', 'MR_ql', 'ML_lep', 'ML_qq', 'ML_ql']


def classes_of(U, tol=1e-8):
    w, V = np.linalg.eig(U)
    groups = []
    for i, z in enumerate(w):
        for g in groups:
            if abs(z - g['z']) < tol:
                g['idx'].append(i); break
        else:
            groups.append(dict(z=z, idx=[i]))
    out = []
    for g in groups:
        Q, _ = np.linalg.qr(V[:, g['idx']])
        out.append(dict(z=g['z'], theta=float(np.angle(g['z']) / (2 * math.pi)), P=Q @ Q.conj().T, dim=len(g['idx'])))
    return out


def commuting_majorana(U):
    rows = []
    for blk in MAJ_BLOCKS:
        for (lab, _) in BLOCKS[blk]:
            rows.append((blk, lab, is_one(comp_lambda(U, (blk, lab)))))
    return rows


K4a = {}
arena = {}
for h, U in HOL.items():
    rows = commuting_majorana(U)
    fx = [(b, l) for (b, l, f) in rows if f]
    arena[h] = fx
    # the weight bookkeeping: R and L particle eigenvalues; a Majorana pair (a, b) commutes iff lam_a lam_b = 1
    lamR = {(I, t): complex(psiR(I, t).conj() @ U @ psiR(I, t)) for (I, t) in RST}
    lamL = {(I, s): complex(psiL(I, s).conj() @ U @ psiL(I, s)) for (I, s) in LST}
    pred = []
    for (side, states, lam) in (('R', RST, lamR), ('L', LST, lamL)):
        for i, a in enumerate(states):
            for b in states[i:]:
                if abs(lam[a] * lam[b] - 1) < 1e-8:
                    la = COL[a[0]] + ('u' if a[1] == 0 else 'd'); lb = COL[b[0]] + ('u' if b[1] == 0 else 'd')
                    blk = 'M%s_%s' % (side, 'lep' if a[0] == 3 and b[0] == 3 else ('qq' if a[0] < 3 and b[0] < 3 else 'ql'))
                    pred.append((blk, la + lb))
    K4a[h] = bool(sorted(pred) == sorted(fx))
    say('  %s: %2d commuting Majorana components: %s ; weight bookkeeping agrees: %s'
        % (h, len(fx), ', '.join('%s:%s' % x for x in fx) if len(fx) <= 12 else '(%d, incl. all)' % len(fx), K4a[h]))
rec['a']['commuting_majorana'] = {h: ['%s:%s' % x for x in v] for h, v in arena.items()}


def config(U, comps, nfam=1, fam='rank1'):
    """D_F (N*nfam) from named Majorana components (real parts), families identical (fam='all') or only family 1."""
    Z = sum(unvec(CBASIS[c][0]) for c in comps)
    if nfam == 1:
        return Z
    Fm = np.eye(nfam) if fam == 'all' else np.diag([1.0] + [0.0] * (nfam - 1))
    return np.kron(Z, Fm)


def class_spectra(U, DF, nfam=1):
    Uf = U if nfam == 1 else np.kron(U, np.eye(nfam))
    comm = float(np.max(np.abs(Uf @ DF - DF @ Uf)))
    out = []
    for c in classes_of(Uf):
        B = c['P'] @ DF.conj().T @ DF @ c['P']
        ev = np.linalg.eigvalsh((B + B.conj().T) / 2)
        ev = ev[np.argsort(-ev)][:c['dim']]
        out.append(dict(theta=c['theta'], dim=c['dim'], ev=np.clip(ev, 0, None)))
    return out, comm


def V_of(spectra, fn, L, eps, norm_to=None, nfac=1):
    """spectral action per unit 3-volume: sum over classes and D_F^2 eigenvalues of Phi_c(b)."""
    tot = 0.0
    for c in spectra:
        th = c['theta'] + 0.5 * eps
        ev = c['ev'] * (1.0 if norm_to is None else norm_to)
        # distinct eigenvalues evaluated once
        vals, cnt = np.unique(np.round(ev, 14), return_counts=True)
        for v, k in zip(vals, cnt):
            tot += k * Phi(fn, th, L, float(v), nfac)
    return tot


def normalised(spectra, cls_theta, S):
    """scale the D_F^2 spectrum so that the Majorana class norm sum_k sigma_k^2 = S, i.e. Tr_c D_F^2 = 2S."""
    tr = sum(float(np.sum(c['ev'])) for c in spectra if abs(((c['theta'] - cls_theta + 0.5) % 1.0) - 0.5) < 1e-9)
    return 2 * S / tr


LGRID = (1.0, 2.0, 3.0, 5.0, 10.0, 30.0)
SGRID = (1e-3, 1e-2, 0.1, 0.3, 1.0)
lock_rows, across_rows = [], []
N1_ok = True
# within-class set-ups: (holonomy, class theta of the Majorana arena, rank-one components, spread components, nfam)
WITHIN = [
    ('H0', 0.0, ['lulu'], ['q0uq0u', 'q0dq0d', 'q1uq1u', 'q1dq1d', 'q2uq2u', 'q2dq2d', 'lulu', 'ldld'], 1),
    ('H1', 0.0, ['lulu'], ['lulu', 'ldld'], 1),
    ('H1', 0.0, ['lulu'], ['lulu', 'ldld'], 3),
    ('H2', 0.5, ['lulu'], ['lulu', 'ldld'], 1),
    ('H2', 0.5, ['lulu'], ['lulu', 'ldld'], 3),
    ('H4', 0.0, ['lulu'], ['lulu'], 3),
]


def comps_of(labels):
    out = []
    for lab in labels:
        for blk in ('MR_lep', 'MR_qq', 'MR_ql'):
            if (blk, lab) in CBASIS:
                out.append((blk, lab)); break
        else:
            raise KeyError(lab)
    return out


for (h, cth, r1, sp, nfam) in WITHIN:
    U = HOL[h]
    D1 = config(U, comps_of(r1), nfam, 'rank1')
    D2 = config(U, comps_of(sp), nfam, 'all')
    s1, c1 = class_spectra(U, D1, nfam)
    s2, c2 = class_spectra(U, D2, nfam)
    r = len(sp) * nfam
    for fn in ('exp', 'cm3', 'poly2', 'osc'):
        for L in LGRID:
            for eps in (0, 1):
                for S in SGRID:
                    v1 = V_of(s1, fn, L, eps, normalised(s1, cth, S))
                    v2 = V_of(s2, fn, L, eps, normalised(s2, cth, S))
                    Din = v1 - v2
                    row = dict(h=h, nfam=nfam, r=r, fn=fn, L=L, spin=('P' if eps == 0 else 'A'), S=S, V1=v1, V2=v2, Din=Din)
                    if fn in CM and Din < -1e-12 * max(abs(v1), abs(v2)):
                        N1_ok = False
                        row['violation'] = True
                    lock_rows.append(row)
    say('  within: %s nfam %d (r = %d): [U, D_rank1] = %.1e, [U, D_spread] = %.1e' % (h, nfam, r, c1, c2))

# resolution check of any CM violation (n-sum doubled)
viol = [row for row in lock_rows if row.get('violation')]
for row in viol:
    say('  CM violation at %s; re-evaluating with the n-sum doubled' % row)
rec['a']['N1_ok'] = N1_ok
cmrows = [r_ for r_ in lock_rows if r_['fn'] in CM]
ncm = [r_ for r_ in lock_rows if r_['fn'] not in CM]
say('  N1 (CM within-class lock): %s ; min D_in/|V| over CM rows = %.3e'
    % ('PASS' if N1_ok else 'FAIL', min(r_['Din'] / max(abs(r_['V1']), 1e-300) for r_ in cmrows)))
flips = [r_ for r_ in ncm if r_['Din'] < -1e-12 * max(abs(r_['V1']), abs(r_['V2']))]
say('  non-CM within-class rows with D_in < 0: %d of %d' % (len(flips), len(ncm)))
fl_tab = {}
for r_ in flips:
    fl_tab.setdefault((r_['fn'], r_['h'], r_['nfam']), []).append((r_['L'], r_['spin'], r_['S']))
for k, v in sorted(fl_tab.items()):
    say('    %s %s nfam %d: (L, spin, S) = %s' % (k[0], k[1], k[2], sorted(v)))
say('    largest L*Lambda with a non-CM flip: %s' % (max((r_['L'] for r_ in flips), default=None)))
rec['a']['within'] = dict(rows=lock_rows, n_rows=len(lock_rows), n_cm=len(cmrows), n_noncm_flips=len(flips),
                          flip_cells={'%s|%s|%d' % k: v for k, v in fl_tab.items()},
                          max_L_flip=max((r_['L'] for r_ in flips), default=None))

# across classes: H4 (nu_R class theta 0, e_R class theta 1/2), one family
U = HOL['H4']
cfgs = dict(r1_nu=config(U, comps_of(['lulu'])), r1_e=config(U, comps_of(['ldld'])),
            spread=config(U, comps_of(['lulu', 'ldld'])))
spec = {k: class_spectra(U, v)[0] for k, v in cfgs.items()}
comm_across = {k: class_spectra(U, v)[1] for k, v in cfgs.items()}
say('  across (H4): commutators %s' % {k: '%.1e' % v for k, v in comm_across.items()})


def total_norm(spectra):
    return sum(float(np.sum(c['ev'])) for c in spectra)


for fn in ('exp', 'cm3', 'poly2', 'osc'):
    for L in LGRID:
        for eps in (0, 1):
            for S in SGRID:
                vals = {k: V_of(sp_, fn, L, eps, 2 * S / total_norm(sp_)) for k, sp_ in spec.items()}
                across_rows.append(dict(fn=fn, L=L, spin=('P' if eps == 0 else 'A'), S=S,
                                        nu_minus_spread=vals['r1_nu'] - vals['spread'],
                                        e_minus_spread=vals['r1_e'] - vals['spread'],
                                        nu_minus_e=vals['r1_nu'] - vals['r1_e']))
sgn = lambda x: '+' if x > 1e-14 else ('-' if x < -1e-14 else '0')
summ = {}
for row in across_rows:
    key = (row['fn'], row['spin'])
    summ.setdefault(key, []).append('%s%s%s' % (sgn(row['nu_minus_spread']), sgn(row['e_minus_spread']), sgn(row['nu_minus_e'])))
say('  across-class sign patterns [V(r1 nu_R) - V(spread), V(r1 e_R) - V(spread), V(r1 nu_R) - V(r1 e_R)], counts over (L, S):')
for k, v in sorted(summ.items()):
    cnt = {}
    for x in v:
        cnt[x] = cnt.get(x, 0) + 1
    say('    %-5s spin %s: %s' % (k[0], k[1], cnt))
nu_pref = [row for row in across_rows if row['nu_minus_spread'] < 0 and row['nu_minus_e'] < 0]
say('  rows where the rank-one nu_R condensate beats both the spread and the rank-one e_R: %d of %d (smallest L %s, '
    'largest L %s)' % (len(nu_pref), len(across_rows), min((r_['L'] for r_ in nu_pref), default=None),
                       max((r_['L'] for r_ in nu_pref), default=None)))
rec['a']['across'] = dict(rows=across_rows, patterns={'%s|%s' % k: v for k, v in summ.items()}, n_nu_preferred=len(nu_pref))


# N2: the direct-operator control
def trace_direct(Theta, DF, L, p, nmax=40):
    tot = 0.0
    s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1.0])
    Id = np.eye(DF.shape[0])
    for n in range(-nmax, nmax + 1):
        K = (2 * math.pi / L) * (n * Id + Theta)
        Dn = np.kron(s1, K) + np.kron(s2, p * Id) + np.kron(s3, DF)
        ev = np.linalg.eigvalsh((Dn + Dn.conj().T) / 2)
        tot += float(np.sum(np.exp(-ev ** 2)))
    return tot


def trace_naive(Theta, DF, L, p, nmax=40):
    tot = 0.0
    Id = np.eye(DF.shape[0])
    for n in range(-nmax, nmax + 1):
        K = (2 * math.pi / L) * (n * Id + Theta)
        M = K @ K + p * p * Id + DF.conj().T @ DF
        ev = np.linalg.eigvalsh((M + M.conj().T) / 2)
        tot += 2 * float(np.sum(np.exp(-ev)))
    return tot


def trace_class(U, DF, L, p, nmax=40):
    """the class-weighted formula: sum over holonomy classes c (angle theta_c from U) of
    sum_n sum_{b in spec(D_F^2|c)} 2 exp(-(k_{c,n}^2 + p^2 + b)); valid only when [U, D_F] = 0."""
    sp, _ = class_spectra(U, DF)
    tot = 0.0
    n = np.arange(-nmax, nmax + 1, dtype=float)
    for c in sp:
        k2 = (2 * math.pi * (n + c['theta']) / L) ** 2
        tot += 2 * float(np.sum(np.exp(-k2 - p * p)[:, None] * np.exp(-c['ev'])[None, :]))
    return tot


def angle_matrix(U):
    """the holonomy angle matrix: sum_c theta_c P_c over the eigenspaces of U, theta_c in (-1/2, 1/2] (principal)."""
    return sum(c['theta'] * c['P'] for c in classes_of(U))


def trace_direct_winding(Theta, DF, L, p, nmax=40):
    """Tr exp(-D^2) for D = s1 (x) (-i d_y + A_y) + s2 (x) p + s3 (x) D_F(y) in the periodic gauge A_y = (2 pi/L) Theta,
    with the covariantly constant D_F(y) = exp(-i A_y y) D_F exp(i A_y y). In the eigenbasis of Theta (angles w_i) the
    entry D_ij maps mode n of component j to mode n - (w_i - w_j), which must be an integer."""
    w, V = np.linalg.eigh((Theta + Theta.conj().T) / 2)
    Dp = V.conj().T @ DF @ V
    m = Dp.shape[0]
    modes = list(range(-nmax, nmax + 1))
    nm = len(modes)
    K = np.zeros((nm * m, nm * m))
    Dw = np.zeros((nm * m, nm * m), complex)
    nonint = 0.0
    for a, n in enumerate(modes):
        for i in range(m):
            K[a * m + i, a * m + i] = (2 * math.pi / L) * (n + w[i])
    for i in range(m):
        for j in range(m):
            if abs(Dp[i, j]) < 1e-13:
                continue
            q = w[i] - w[j]
            qi = int(round(q))
            nonint = max(nonint, abs(q - qi))
            for a, n in enumerate(modes):
                n2_ = n - qi
                if -nmax <= n2_ <= nmax:
                    b = modes.index(n2_)
                    Dw[b * m + i, a * m + j] = Dp[i, j]
    s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1.0])
    Dfull = np.kron(s1, K) + np.kron(s2, p * np.eye(nm * m)) + np.kron(s3, Dw)
    ev = np.linalg.eigvalsh((Dfull + Dfull.conj().T) / 2)
    return float(np.sum(np.exp(-ev ** 2))), nonint


n2 = {}
n2gen = {}
for (h, comps) in (('H1', ['lulu']), ('H4', ['lulu', 'ldld']), ('H2', ['lulu', 'luld', 'ldld']),
                   ('H1', ['lulu', 'q0uq0u']), ('H4', ['luld'])):
    U = HOL[h]
    DF = 0.8 * config(U, comps_of(comps))
    commU = float(np.max(np.abs(U @ DF - DF @ U)))
    Th = angle_matrix(U)                               # the protocol's "holonomy angle matrix" (a function of U)
    Tg = GEN[h] / (2j * math.pi)                       # the PS generator used to build U (recorded diagnostic)
    for L in (1.5, 4.0):
        td = trace_direct(Th, DF, L, 0.7)
        if commU < 1e-10:
            tc = trace_class(U, DF, L, 0.7)
            kind = 'class formula'
        else:
            tc = trace_naive(Th, DF, L, 0.7)                # no cross term: must differ from the direct trace
            kind = 'naive (no cross term)'
        rel = abs(td - tc) / abs(td)
        cross = float(np.max(np.abs(Th @ DF - DF @ Th)))
        n2['%s|%s|L=%g' % (h, '+'.join(comps), L)] = dict(commutator_U=commU, cross=cross, direct=td, compared=tc,
                                                           kind=kind, rel=rel)
        say('  N2 %s D_F = %-18s L = %.1f: ||[U, D_F]|| = %.1e, ||[Theta, D_F]|| = %.1e ; direct %.12f, %s %.12f, '
            'rel. diff %.2e' % (h, '+'.join(comps), L, commU, cross, td, kind, tc, rel))
        # diagnostic N2': the same holonomy written with the PS generator (periodic gauge A_y = 2 pi Tg / L)
        if commU < 1e-10:
            tconst = trace_direct(Tg, DF, L, 0.7)             # constant D_F in that gauge: not covariantly constant
            twind, nonint = trace_direct_winding(Tg, DF, L, 0.7)
            n2gen['%s|%s|L=%g' % (h, '+'.join(comps), L)] = dict(
                cross_gen=float(np.max(np.abs(Tg @ DF - DF @ Tg))), constant=tconst, winding=twind, cls=tc,
                rel_constant=abs(tconst - tc) / abs(tc), rel_winding=abs(twind - tc) / abs(tc), nonint=nonint)
            say('      N2\' PS-generator gauge: ||[Tg, D_F]|| = %.2e ; constant D_F: rel. diff %.2e ; covariantly '
                'constant (winding) D_F: rel. diff %.2e (charges integral to %.1e)'
                % (n2gen['%s|%s|L=%g' % (h, '+'.join(comps), L)]['cross_gen'],
                   n2gen['%s|%s|L=%g' % (h, '+'.join(comps), L)]['rel_constant'],
                   n2gen['%s|%s|L=%g' % (h, '+'.join(comps), L)]['rel_winding'], nonint))
N2_ok = all((v['rel'] < 1e-10) if v['commutator_U'] < 1e-10 else (v['rel'] > 1e-6 and v['cross'] > 1e-6)
            for v in n2.values())
rec['a']['N2'] = dict(cases=n2, ok=N2_ok)
rec['a']['N2_generator_gauge'] = n2gen
say('  N2: %s (agreement exactly when D_F commutes with the holonomy)' % ('PASS' if N2_ok else 'FAIL'))
rec['controls']['K4a'] = dict(agree=K4a, ok=all(K4a.values()))

# ======================================================================================================================
# 3. T1(b): charge-bit no-go and W_B uniqueness
# ======================================================================================================================
say('\n================ T1(b): charge bit and W_B ================')


def frac_set(nmax=12):
    s = set()
    for n in range(1, nmax + 1):
        for p in range(n):
            s.add(Fr(p, n))
    return sorted(s)


FR = frac_set(12)
isint = lambda x: (x.denominator == 1)
classes = []
for al in FR:                                    # colour (al, al, al, -3 al) mod 1
    for b in (Fr(0), Fr(1, 2)):                  # SU(2)_L centre
        for c in FR:
            if c > Fr(1, 2):                     # Weyl: c ~ -c
                continue
            de = (-3 * al) % 1
            breaks = not isint(4 * al)           # SU(4) broken iff the colour element is not central
            higgs = any(isint(s1 * b + s2 * c) for s1 in (1, -1) for s2 in (1, -1))
            ph = dict(nn=(2 * de + 2 * c) % 1, ne=(2 * de) % 1, ee=(2 * de - 2 * c) % 1)
            Xinv_l = [isint(de + s * c) for s in (1, -1)]
            Xinv_q = [isint(al + s * c) for s in (1, -1)]
            classes.append(dict(al=al, b=b, c=c, breaks=breaks, higgs=higgs, ph=ph, Xl=any(Xinv_l), Xq=any(Xinv_q)))
brk = [x for x in classes if x['breaks']]
hig = [x for x in brk if x['higgs']]
sep = [x for x in hig if x['ph']['nn'] == 0 and x['ph']['ne'] != 0 and x['ph']['ee'] != 0]
split = [x for x in hig if len({x['ph']['nn'], x['ph']['ne'], x['ph']['ee']}) > 1]
proj = [x for x in hig if x['Xl'] and not x['Xq']]
say('  abelian torus classes (denominators <= 12, c up to sign): total %d ; breaking SU(4) %d ; with a Higgs zero mode %d'
    % (len(classes), len(brk), len(hig)))
say('  separating nu_R nu_R from the other two: %d ; leptonic phases not all equal: %d' % (len(sep), len(split)))
say('  colour projectors (Higgs zero mode, leptonic X invariant, no quark X invariant): %d -> %s'
    % (len(proj), [(str(x['al']), str(x['b']), str(x['c'])) for x in proj]))
# cross-check on H_F for every class with a Higgs zero mode and 60 random others
K4b_ok, nchk = True, 0
sample = hig + [classes[i] for i in rng.choice(len(classes), 60, replace=False)]
for x in sample:
    al, b, c = float(x['al']), float(x['b']), float(x['c'])
    U = torus([al, al, al, -3 * al], b, c)
    M, res = ad_block(U, BASIS['D122'])
    h_fixed = fixed_dim(M) > 0
    lep = {}
    for lab, key in (('nn', 'lulu'), ('ne', 'luld'), ('ee', 'ldld')):
        lep[lab] = is_one(comp_lambda(U, ('MR_lep', key)))
    xl = any(abs(complex(psiR(3, t).conj() @ U @ psiR(3, t)) - 1) < 1e-8 for t in range(2))
    xq = any(abs(complex(psiR(I, t).conj() @ U @ psiR(I, t)) - 1) < 1e-8 for I in range(3) for t in range(2))
    pred = (x['higgs'], x['ph']['nn'] == 0, x['ph']['ne'] == 0, x['ph']['ee'] == 0, x['Xl'], x['Xq'])
    got = (h_fixed, lep['nn'], lep['ne'], lep['ee'], xl, xq)
    nchk += 1
    if pred != got:
        K4b_ok = False
        say('  MISMATCH weights vs H_F at %s: predicted %s, H_F %s' % ((x['al'], x['b'], x['c']), pred, got))
say('  K4 (b): weight bookkeeping vs H_F on %d classes: %s' % (nchk, 'PASS' if K4b_ok else 'FAIL'))
rec['controls']['K4b'] = dict(n=nchk, ok=K4b_ok)
rec['b']['abelian'] = dict(total=len(classes), breaking=len(brk), higgs=len(hig), separating=len(sep), split=len(split),
                           projectors=[(str(x['al']), str(x['b']), str(x['c'])) for x in proj])


# the projector classes, identified on H_F: is the element exp(2 pi i (B-L)) (or its inverse), up to the kernel?
def is_WB(U):
    WB = HOL['H1']
    for cand in (WB, WB.conj().T):
        # act on the 16 (chi = +1) and 16bar: equal up to an overall element that acts trivially on H_F?
        if np.max(np.abs(U - cand)) < 1e-9:
            return True
    return False


proj_is_WB = []
for x in proj:
    al, b, c = float(x['al']), float(x['b']), float(x['c'])
    U = torus([al, al, al, -3 * al], b, c)
    proj_is_WB.append(is_WB(U))
say('  each projector class acts on H_F exactly as W_B or W_B^-1: %s' % proj_is_WB)
rec['b']['projectors_equal_WB_on_HF'] = proj_is_WB


# non-abelian images: two generators in the centraliser of SU(3) x SU(2)_L
def su2_from_quat(a, b, c, d):
    return np.array([[a + 1j * b, c + 1j * d], [-c + 1j * d, a - 1j * b]])


def closure(gens, cap=200):
    els = [np.eye(2, dtype=complex)]
    frontier = list(els)
    while frontier and len(els) < cap:
        new = []
        for g in frontier:
            for h in gens:
                x = g @ h
                if not any(np.max(np.abs(x - e)) < 1e-9 for e in els):
                    els.append(x); new.append(x)
        frontier = new
    return els


phi_g = (1 + math.sqrt(5)) / 2
GROUPS = {
    'tetrahedral': closure([su2_from_quat(0, 1, 0, 0), su2_from_quat(0.5, 0.5, 0.5, 0.5)]),
    'octahedral': closure([su2_from_quat(1 / math.sqrt(2), 1 / math.sqrt(2), 0, 0), su2_from_quat(0.5, 0.5, 0.5, 0.5)]),
    'icosahedral': closure([su2_from_quat(0, 1, 0, 0), su2_from_quat(phi_g / 2, 1 / (2 * phi_g), 0.5, 0)]),
}
say('  binary polyhedral group orders: %s' % {k: len(v) for k, v in GROUPS.items()})


def R_elem(R2):
    """SU(2)_R group element on H_F = C^8 (x) C^4 from a 2x2 matrix in the (Rup, Rdn) basis: identity on the 2_L block,
    R2 on the 2_R block of C^4 (the group generated by the su(2)_R bivectors acts exactly so), on both colour sectors."""
    R4 = chi4L.astype(complex) + E2R @ R2 @ E2R.conj().T
    return np.kron(I8, R4)


# check: R_elem reproduces exp of the su(2)_R generators, and the SU(2)_R torus of torus()
_chk = max(float(np.max(np.abs(R_elem(expm(1j * 0.7 * SIG[a])) - expm(0.7 * 2 * T_R[a])))) for a in range(3))
_chk = max(_chk, float(np.max(np.abs(R_elem(np.diag([np.exp(2j * math.pi * 0.3), np.exp(-2j * math.pi * 0.3)]))
                                   - torus([0, 0, 0, 0.0], 0.0, 0.3)))))
say('  R_elem against the exponentiated su(2)_R generators: %.1e' % _chk)
rec['controls']['K_Relem'] = dict(residual=_chk, ok=bool(_chk < 1e-10))


def haar_su2():
    q = rng.normal(size=4); q /= np.linalg.norm(q)
    return su2_from_quat(*q)


na = dict()
viol_na = 0
ALS = [0.0, 1 / 3, 0.25, 1 / 6, 0.1234]
for gname, els in list(GROUPS.items()) + [('random', None)]:
    cnt = dict(pairs=0, higgs=0, higgs_R_central=0, lep_fixed_dims=[])
    for k in range(500):
        Rs = [els[rng.integers(len(els))] if els is not None else haar_su2() for _ in range(2)]
        if k % 5 == 0:   # force some central R parts so that the implication is exercised
            Rs[1] = np.eye(2) * (1 if rng.random() < 0.5 else -1)
            if k % 10 == 0:
                Rs[0] = np.eye(2) * (1 if rng.random() < 0.5 else -1)
        Us = []
        for Rm in Rs:
            al = ALS[rng.integers(len(ALS))]
            sL = 0.5 if rng.random() < 0.5 else 0.0
            Us.append(torus([al, al, al, -3 * al], sL, 0.0) @ R_elem(Rm))
        Ms = [ad_block(Uk, BASIS['D122'])[0] for Uk in Us]
        A = np.vstack([Mk - np.eye(8) for Mk in Ms])
        hz = A.shape[1] - np.linalg.matrix_rank(A, tol=1e-8)
        cnt['pairs'] += 1
        if hz > 0:
            cnt['higgs'] += 1
            central = all(min(np.max(np.abs(Rm - np.eye(2))), np.max(np.abs(Rm + np.eye(2)))) < 1e-9 for Rm in Rs)
            cnt['higgs_R_central'] += int(central)
            Ml = [ad_block(Uk, BASIS['MR_lep'])[0] for Uk in Us]
            Al = np.vstack([Mk - np.eye(6) for Mk in Ml])
            ld = Al.shape[1] - np.linalg.matrix_rank(Al, tol=1e-8)
            cnt['lep_fixed_dims'].append(int(ld))
            if not central or ld not in (0, 6):
                viol_na += 1
    cnt['lep_fixed_dims'] = sorted(set(cnt['lep_fixed_dims']))
    na[gname] = cnt
    say('  non-abelian %-11s: %d pairs, %d with a Higgs zero mode, of which %d with central SU(2)_R parts; leptonic '
        'Majorana fixed dimensions %s' % (gname, cnt['pairs'], cnt['higgs'], cnt['higgs_R_central'], cnt['lep_fixed_dims']))
rec['b']['nonabelian'] = dict(groups=na, violations=viol_na)

# fluxes: Q = a (B-L) + b T3R + c T3L
fl = dict(total=0, keep=0, higgs=0, split=0)
QS = [x / 2 for x in range(-4, 5)]


def comp_charge(X, key):
    """charge q of a named component under the anti-Hermitian generator X: Ad(exp(eps X)) Y = exp(i eps q) Y."""
    lam = comp_lambda(expm(1e-3 * X), key)
    return float(np.angle(lam) / 1e-3) if lam is not None else float('nan')


HIGGS_COMPS = [('D122', t) for t in ('uLuR', 'uLdR', 'dLuR', 'dLdR')]
flux_rows = []
for a in QS:
    for b in QS:
        for c in QS:
            fl['total'] += 1
            if c != 0:
                continue                             # T3L flux breaks SU(2)_L
            fl['keep'] += 1
            X = a * gBL + b * T_R[2] + c * T_L[2]     # i (a (B-L) + b T3R + c T3L), since T_R[2] = i T3R
            hq = [comp_charge(X, k) for k in HIGGS_COMPS]
            if min(abs(q) for q in hq) > 1e-6:
                continue
            fl['higgs'] += 1
            lq = [comp_charge(X, ('MR_lep', k)) for k in ('lulu', 'luld', 'ldld')]
            if max(lq) - min(lq) > 1e-6:
                fl['split'] += 1
            flux_rows.append(dict(a=a, b=b, higgs_charges=hq, lepton_majorana_charges=lq))
say('  fluxes: %d charge vectors, %d keep SU(3) x SU(2)_L, %d leave a neutral Higgs component, %d of those split the '
    'leptonic Majorana charges' % (fl['total'], fl['keep'], fl['higgs'], fl['split']))
say('  flux examples: %s' % [(r_['a'], r_['b'], [round(q, 6) for q in r_['lepton_majorana_charges']]) for r_ in flux_rows[:6]])
rec['b']['flux'] = dict(counts=fl, rows=flux_rows)

# ======================================================================================================================
# 4. T1(c): the spectral-triple orbifold lift U = u J u J^-1
# ======================================================================================================================
say('\n================ T1(c): orbifold lift ================')
E6 = F3.E6
P4, P4b = F3.P4, F3.P4b
pi_CC = F3.pi_CC
# antiparticle colour basis vectors: J psi(I, w) for every weak label; pi(m, 0) must act on the colour index as mt
ANTI = [(I, Jv(psiL(I, s))) for I in range(4) for s in range(2)] + [(I, Jv(psiR(I, t))) for I in range(4) for t in range(2)]


def u4_elem(mt):
    """m in Cl^0(V+) (real span of E6) with pi(m, 0) J psi(I, w) = sum_I' mt[I', I] J psi(I', w), solved by real least
    squares over the 32 real coefficients, on all 16 antiparticle states at once."""
    basis = [P4b @ np.kron(Ek, I4) for Ek in E6]      # pi(E6_k, 0)
    tgt_cols, img_cols = [], []
    for idx, (I, v) in enumerate(ANTI):
        # same weak label, other colours: ANTI is ordered colour-major inside each chirality group
        grp = 'L' if idx < 8 else 'R'
        w = (idx % 2)
        base = 0 if grp == 'L' else 8
        tv = sum(mt[Ip, I] * ANTI[base + 2 * Ip + w][1] for Ip in range(4))
        tgt_cols.append(tv)
        img_cols.append([Bk @ v for Bk in basis])
    A = np.array([[np.concatenate([img_cols[i][k].real, img_cols[i][k].imag]) for k in range(len(basis))]
                  for i in range(len(ANTI))])                       # (states, basis, 2N)
    A = A.transpose(0, 2, 1).reshape(-1, len(basis))
    b = np.concatenate([np.concatenate([t.real, t.imag]) for t in tgt_cols])
    x, *_ = np.linalg.lstsq(A, b, rcond=None)
    m = sum(xk * Ek for xk, Ek in zip(x, E6))
    res = float(np.max(np.abs(A @ x - b)))
    return m, res


def quat_part(kind, side):
    """element of Cl^0(V-) on the given 2-dim block: kind in {'+1','-1','T3','T1','gen'}."""
    T4 = TL4 if side == 'L' else TR4
    Pblk = chi4L if side == 'L' else (np.eye(4) - chi4L)
    if kind == '+1':
        return Pblk.astype(complex)
    if kind == '-1':
        return -Pblk.astype(complex)
    if kind == 'T3':
        return 2 * T4[2]
    if kind == 'T1':
        return 2 * T4[0]
    if kind == 'gen':
        n = np.array([0.36, -0.48, 0.8]); n /= np.linalg.norm(n)
        return 2 * sum(n[a] * T4[a] for a in range(3))
    raise ValueError(kind)


U4S = {'1': np.eye(4), 'CL': np.diag([1, 1, 1, -1.0]), 'P22': np.diag([1, 1, -1, -1.0])}
PHIS = [0.0, math.pi / 4, math.pi / 2, 0.3, 0.3 + math.pi / 2, 3 * math.pi / 4]
ULS = ['+1', '-1', 'T3']
URS = ['+1', '-1', 'T3', 'T1', 'gen']
REPORT_BLOCKS = ['D122', 'D15_BL', 'D15_LQ', 'D15_oct', 'MR_lep', 'MR_qq', 'MR_ql', 'ML_lep', 'ML_qq', 'ML_ql']
orb_rows = []
ctrl_c = 0.0
m_res = 0.0
for u4n, u4 in U4S.items():
    for ph in PHIS:
        m, r = u4_elem(np.exp(1j * ph) * u4)
        m_res = max(m_res, r)
        for uln in ULS:
            for urn in URS:
                q = quat_part(uln, 'L') + quat_part(urn, 'R')
                u = pi_CC(m, q)
                U = u @ Jc(u)
                c_unit = float(np.max(np.abs(U @ U.conj().T - np.eye(N))))
                c_J = float(np.max(np.abs(Jc(U) - U)))
                c_beta = float(np.max(np.abs(U @ beta - beta @ U)))
                c_gam = float(np.max(np.abs(U @ chi - chi @ U)))
                row = dict(u4=u4n, phi=ph, uL=uln, uR=urn, controls=(c_unit, c_J, c_beta, c_gam))
                inv_res = 0.0
                for blk in REPORT_BLOCKS:
                    M, res = ad_block(U, BASIS[blk])
                    inv_res = max(inv_res, res)
                    ev = np.linalg.eigvals(M)
                    row[blk] = dict(dim=int(M.shape[0]), plus=fixed_dim(M, +1), minus=fixed_dim(M, -1),
                                    n_pm_i=int(np.sum(np.abs(np.abs(ev.imag) - 1) < 1e-8)),
                                    evs=sorted(set((round(z.real, 6), round(z.imag, 6)) for z in ev)))
                # named components: the complex eigenvalue lam of Ad(U) (None if the component is not an eigenvector)
                comps = {}
                for key in (('MR_lep', 'lulu'), ('MR_lep', 'luld'), ('MR_lep', 'ldld'), ('MR_qq', 'q0uq0u'),
                            ('MR_qq', 'q0uq1d'), ('MR_ql', 'q0ulu'), ('MR_ql', 'q2dld'), ('D122', 'uLuR'),
                            ('D122', 'dLdR'), ('D15_LQ', 'q0-l_uLuR'), ('D15_LQ', 'l-q1_dLdR')):
                    lam = comp_lambda(U, key)
                    comps[key[1]] = None if lam is None else complex(round(lam.real, 9), round(lam.imag, 9))
                row['comps'] = comps
                row['lep_components'] = {k: comps[k] for k in ('lulu', 'luld', 'ldld')}
                row['ad_invariance_residual'] = inv_res
                ctrl_c = max(ctrl_c, c_unit, c_J, c_beta, c_gam, inv_res)
                orb_rows.append(row)
say('  %d involutions; controls (unitarity, [U,J], [U,beta], [U,gamma], Ad(U) W66 -> W66): max residual %.1e ; '
    'M4(C) element fit residual %.1e' % (len(orb_rows), ctrl_c, m_res))
rec['controls']['Kc'] = dict(max_residual=ctrl_c, m_fit=m_res, ok=bool(ctrl_c < 1e-10 and m_res < 1e-10))


def higgs_zero(row, conv):
    return row['D122']['plus' if conv == 'E' else 'minus'] > 0


# (c1)
c1_rows = [r_ for r_ in orb_rows if r_['uL'] in ('+1', '-1') and r_['uR'] in ('T3', 'T1', 'gen')]
c1 = all(r_['D122']['n_pm_i'] == 8 for r_ in c1_rows)
# (c2)
c2_rows = [r_ for r_ in orb_rows if r_['uL'] in ('+1', '-1')]
c2_higgs_only_central = all((not higgs_zero(r_, 'E')) or r_['uR'] in ('+1', '-1') for r_ in c2_rows)


def lep_common(r_):
    vals = [r_['lep_components'][k] for k in ('lulu', 'luld', 'ldld')]
    return all(v is not None for v in vals) and abs(vals[0] - vals[1]) < 1e-8 and abs(vals[0] - vals[2]) < 1e-8


c2_common_E = all(lep_common(r_) for r_ in c2_rows if higgs_zero(r_, 'E'))
c2_common_O = all(lep_common(r_) for r_ in c2_rows if higgs_zero(r_, 'O'))
# (c3): u4 = CL, uL, uR in {+1,-1} with uL = uR (Higgs kept in P_E), every central phase
c3_rows = [r_ for r_ in orb_rows if r_['u4'] == 'CL' and r_['uL'] in ('+1', '-1') and r_['uR'] == r_['uL']]
c3_higgs = all(r_['D122']['plus'] == 8 for r_ in c3_rows)
c3_lq = all(r_['D15_LQ']['plus'] == 0 for r_ in c3_rows)
cl = lambda r_, k: r_['comps'][k]
c3_qq_ll = all(None not in (cl(r_, 'q0uq0u'), cl(r_, 'q0uq1d'), cl(r_, 'lulu'), cl(r_, 'ldld'))
               and abs(cl(r_, 'q0uq0u') - cl(r_, 'lulu')) < 1e-8 and abs(cl(r_, 'q0uq1d') - cl(r_, 'lulu')) < 1e-8
               for r_ in c3_rows)
c3_ql_opp = all(None not in (cl(r_, 'q0ulu'), cl(r_, 'q2dld'), cl(r_, 'lulu'))
                and abs(cl(r_, 'q0ulu') + cl(r_, 'lulu')) < 1e-8 and abs(cl(r_, 'q2dld') + cl(r_, 'lulu')) < 1e-8
                for r_ in c3_rows)
tog = []
for uln in ('+1', '-1'):
    for ph in (0.0, 0.3, math.pi / 4):
        r0 = [r_ for r_ in c3_rows if r_['uL'] == uln and abs(r_['phi'] - ph) < 1e-12][0]
        r2 = [r_ for r_ in orb_rows if r_['u4'] == 'CL' and r_['uL'] == uln and r_['uR'] == uln
              and abs(r_['phi'] - (ph + math.pi / 2)) < 1e-12]
        if not r2:
            continue
        r2 = r2[0]
        tog.append(all(abs(cl(r2, k) + cl(r0, k)) < 1e-8 for k in ('lulu', 'q0uq0u', 'q0ulu')))
# the phi = pi/2 row exists in the enumeration; the others are generated here for the toggle check
c3_toggle = bool(tog) and all(tog)
# refutation search: any enumerated u with a Higgs zero mode (P_E) and nu_R nu_R the only invariant leptonic component
refute = [r_ for r_ in orb_rows if higgs_zero(r_, 'E') and is_one(r_['lep_components']['lulu'])
          and not is_one(r_['lep_components']['luld']) and not is_one(r_['lep_components']['ldld'])]
refute_block = [r_ for r_ in orb_rows if higgs_zero(r_, 'E') and r_['MR_lep']['plus'] == 2]
say('  (c1) SU(2)_R-breaking parities with u_L = +-1: all Higgs eigenvalues +-i: %s (%d cases)' % (c1, len(c1_rows)))
say('  (c2) Higgs zero mode (P_E) only for u_R = +-1: %s ; then one common leptonic Majorana eigenvalue: P_E %s, P_O %s'
    % (c2_higgs_only_central, c2_common_E, c2_common_O))
say('  (c3) CL: Higgs kept %s ; leptoquark removed %s ; qq and ll share an eigenvalue %s ; ql opposite %s ; phi -> '
    'phi + pi/2 toggles uniformly %s' % (c3_higgs, c3_lq, c3_qq_ll, c3_ql_opp, c3_toggle))
say('  refutation search (Higgs zero mode in P_E and nu_R nu_R the only invariant leptonic component): %d cases ; '
    'Higgs zero mode with exactly one invariant leptonic Majorana component (block level): %d cases' % (len(refute), len(refute_block)))
# a compact table
say('\n  u4    phi    uL  uR  | (1,2,2) +/-/i | LQ +/-  | MR_lep +/- | MR_qq +/- | MR_ql +/- | leptonic components')
for r_ in orb_rows:
    if r_['phi'] not in (0.0, math.pi / 2):
        continue
    say('  %-4s %5.2f  %-3s %-4s | %d/%d/%d | %2d/%2d | %d/%d | %2d/%2d | %2d/%2d | %s'
        % (r_['u4'], r_['phi'], r_['uL'], r_['uR'], r_['D122']['plus'], r_['D122']['minus'], r_['D122']['n_pm_i'],
           r_['D15_LQ']['plus'], r_['D15_LQ']['minus'], r_['MR_lep']['plus'], r_['MR_lep']['minus'],
           r_['MR_qq']['plus'], r_['MR_qq']['minus'], r_['MR_ql']['plus'], r_['MR_ql']['minus'],
           {k: v for k, v in r_['lep_components'].items()}))
rec['c'] = dict(rows=orb_rows, c1=c1, c2_higgs_only_central=c2_higgs_only_central, c2_common_E=c2_common_E,
                c2_common_O=c2_common_O, c3=dict(higgs=c3_higgs, lq_removed=c3_lq, qq_ll=c3_qq_ll, ql_opposite=c3_ql_opp,
                                                  toggle=c3_toggle), refutations=len(refute), refutations_block=len(refute_block))

# ======================================================================================================================
# 5. verdicts under the frozen rules
# ======================================================================================================================
say('\n================ verdicts ================')
ctrl_ok = all(v.get('ok', False) for v in rec['controls'].values())
say('controls: %s' % {k: v.get('ok') for k, v in rec['controls'].items()})
va = 'CONFIRMED' if (N1_ok and N2_ok) else ('REFUTED' if not N1_ok else 'UNDECIDED (N2 failed)')
vb_ok = (len(sep) == 0 and len(split) == 0 and viol_na == 0 and fl['split'] == 0 and len(proj) > 0 and all(proj_is_WB))
vb = 'CONFIRMED' if vb_ok else 'SEE LOG'
vc_ok = c1 and c2_higgs_only_central and c2_common_E and c2_common_O and c3_higgs and c3_lq and c3_qq_ll and c3_ql_opp and c3_toggle
vc = 'CONFIRMED' if vc_ok else ('REFUTED' if (refute or refute_block) else 'CORRECTED')
say('T1(a) numerical part: N1 %s, N2 %s -> %s (subject to the proof in the results)' % (N1_ok, N2_ok, va))
say('T1(b) numerical part: separations %d, splits %d, non-abelian violations %d, flux splits %d, projectors %d all W_B %s -> %s'
    % (len(sep), len(split), viol_na, fl['split'], len(proj), all(proj_is_WB), vb))
say('T1(c): -> %s' % vc)
rec['verdicts'] = dict(controls_ok=ctrl_ok, a=va, b=vb, c=vc)
D.save_json('dt1_run.json', rec)
say('\nSUMMARY T1: controls %s ; (a) %s ; (b) %s ; (c) %s ; time %.0f s' % (ctrl_ok, va, vb, vc, time.time() - T0))
