"""deriv_checks.py -- Test M-J, the builder's derivation checks of the two-doublet matching (pre-freeze; synthetic
couplings and reproductions of recorded numbers only; no Sigma; no fit, no Q solve, no M_t or M_h at theta > 0).

Run (Codex CPython 3.12, PYTHONIOENCODING=utf-8):
  python deriv_checks.py > deriv_checks_runN_output.txt
It writes nothing else.

A  the 22 invariants along the light direction h = cos(theta) phi_u + sin(theta) chi (chi = X_L[3,:]^dag):
   c^4, S^4 (t_L^2 and q_L), c^2 S^2 (pi1L and pi2L), zero for the rest; the opposite (epsilon) orientation gives
   pi2L = 0 and an identically vanishing mixing trilinear (so gauge invariance fixes the orientation).
B  the generalised Schur complement against DIRECT MINIMISATION of the full tree potential on the 16 real fields
   that can carry tadpoles (Phi, the lepton row of X_R, the lepton row of X_L): all 22 invariants with random
   couplings, the mass terms of the declared vacuum, and the mixing term with b(r) ~ r^k (k = 1: the trilinear
   mu_Phi tr(Phi^dag X_L^dag X_R); k = 3: a synthetic quintic, to test the general-k formula).  The light amplitude h
   is held fixed along n_h and the other 15 real fields are minimised (Newton with exact derivatives); lambda_eff =
   4 x the h^4 coefficient of a polynomial fit of V(h) - V(0).
C  the mass matrix: eigenvalues (0, M_H^2) and the light eigenvector (c, S) of the (phi_u^0, chi^0) block.
D  reproductions at Test M's recorded LRT point (results/mp_run.json central, through Test M's own code path as T2's
   testM_point): T2's 22 couplings at m_R (central f_L = f and recorded f_L = 0; results/dt2_run.json) with the cached
   tables of results/dt4_beta_tables_fcc2e27f7d6a.npz and with dt2_quartics.Beta.beta; K-T4-1's -0.0162287582.
E  the fixed-coupling illustration: lambda_light(theta) at Test M's point (T2's recorded couplings) on the brief's
   sin^2 grid for f_L in {f, 0} and kappa_H in {1/3, 1, 3}.  A matching ingredient at a recorded LRT point, not a
   fit; no M_h or M_t.
"""
import sys, os, math, json, time, pathlib, hashlib, itertools
SR = pathlib.Path(__file__).resolve().parents[2]
SCR = SR / 'scripts'
sys.path.insert(0, str(SCR / '_deps'))
sys.path.insert(0, str(SCR))
for _k in ('MSIG_DRY', 'MSIG_NO_SIGMA', 'MSIG_GRID'):
    if os.environ.get(_k):
        raise SystemExit('refusing: %s is set' % _k)
import numpy as np
import msig_common as S                     # M-Sigma's machinery (R1-R7); used here only for Test M's point (part D)
import dt2_quartics as QT
from scipy.integrate import solve_ivp

P, M, E, C, J = S.P, S.M, S.E, S.C, S.J
IDX = QT.IDX
NF = QT.NF
RES = SR / 'results'
T00 = time.time()


def say(*a):
    print(*a, flush=True)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


say('deriv_checks.py -- Test M-J derivation checks -- %s' % time.strftime('%Y-%m-%d %H:%M:%S'))
say('python %s numpy %s' % (sys.version.split()[0], np.__version__))
for f in ('pt_engine.py', 'pl_common.py', 'mp_common.py', 'msig_common.py', 'dt2_quartics.py'):
    say('  %-16s %s' % (f, sha(SCR / f)))
say('  %-16s %s' % ('this script', sha(__file__)))
say('  dt4_beta_tables  %s' % sha(RES / 'dt4_beta_tables_fcc2e27f7d6a.npz'))
say('  dt2_run.json     %s' % sha(RES / 'dt2_run.json'))
say('  mp_run.json      %s' % sha(RES / 'mp_run.json'))

# ----------------------------------------------------------------------------------------------------------------------
# field embedding (dt2_quartics conventions: complex entries z = (x + i y)/sqrt2; each complex block stores x's then y's)
#   Phi (2x2, index 2i + alpha), offset 0, 4 complex; X_R (4x2, index 2I + alpha), offset 8; X_L (4x2, index 2I + i), 24
# ----------------------------------------------------------------------------------------------------------------------
def put(phi, blk, k, z):
    o, n = QT.BLK[blk]
    phi[o + k] += math.sqrt(2.0) * z.real
    phi[o + n + k] += math.sqrt(2.0) * z.imag


def config(h, theta, XR30=0.0, orient='doublet'):
    """46-vector with Phi[:,0] = cos(theta) h, X_L lepton row: X_L[3,i] = sin(theta) conj(h_i) (chi = X_L[3,:]^dag =
    sin(theta) h; orient='doublet'), or X_L[3,i] = sin(theta) (eps h)_i (orient='eps'); X_R[3,0] = XR30."""
    c, s = math.cos(theta), math.sin(theta)
    phi = np.zeros(NF)
    for i in range(2):
        put(phi, 'Phi', 2 * i + 0, c * h[i])
    eh = np.array([h[1], -h[0]])
    for i in range(2):
        z = s * np.conj(h[i]) if orient == 'doublet' else s * eh[i]
        put(phi, 'XL', 2 * 3 + i, z)
    put(phi, 'XR', 2 * 3 + 0, complex(XR30))
    return phi


def mix_term(phi):
    """tr(Phi^dag X_L^dag X_R) for a 46-vector."""
    Phi, XR, XL, _, _ = QT.fields(phi)
    return complex(np.trace(Phi.conj().T @ XL.conj().T @ XR))


# ======================================================================================================================
say('\n================ A: the invariants along the light direction ================')
rng = np.random.default_rng(20261001)
worstA = 0.0
expect_names = {'Phi1': 'c4', 'tL': 's4', 'qL': 's4', 'pi1L': 'c2s2', 'pi2L': 'c2s2'}
for trial in range(6):
    h = rng.normal(size=2) + 1j * rng.normal(size=2)
    th = rng.uniform(0.05, 1.4)
    c, s = math.cos(th), math.sin(th)
    h2 = float(np.vdot(h, h).real)
    inv = QT.invariants_direct(config(h, th))
    want = np.zeros(22)
    vals = dict(c4=c ** 4, s4=s ** 4, c2s2=c * c * s * s)
    for n, key in expect_names.items():
        want[IDX[n]] = vals[key] * h2 * h2
    dev = float(np.max(np.abs(inv - want)) / (h2 * h2))
    worstA = max(worstA, dev)
    inv_e = QT.invariants_direct(config(h, th, orient='eps'))
    mt_d = mix_term(config(h, th, XR30=1.0))
    mt_e = mix_term(config(h, th, XR30=1.0, orient='eps'))
    worstA = max(worstA, abs(abs(mt_d) - c * s * h2) / h2)
    if trial < 3:
        say('  theta %.3f: max |I - expected|/|h|^4 = %.1e ; eps orientation: pi2L/|h|^4 = %.1e (doublet: %.4f), '
            'mixing term |tr(Phi^+ X_L^+ X_R)| at X_R[3,0] = 1 = %.1e (doublet: %.4f, expected c s |h|^2 = %.4f)'
            % (th, dev, inv_e[IDX['pi2L']] / h2 ** 2, inv[IDX['pi2L']] / h2 ** 2, abs(mt_e), abs(mt_d), c * s * h2))
say('A: worst deviation %.1e -> %s' % (worstA, 'PASS' if worstA < 1e-12 else 'FAIL'))
say('   lambda_tree(theta) = c^4 c_Phi1 + s^4 (c_tL + c_qL) + c^2 s^2 (c_pi1L + c_pi2L)')

# ======================================================================================================================
say('\n================ B, C: generalised Schur complement against direct minimisation ================')
t0 = time.time()
TT = QT.invariant_tensors()
say('  invariant tensors built (%.0f s)' % (time.time() - t0))
o_P, n_P = QT.BLK['Phi']; o_R, n_R = QT.BLK['XR']; o_L, n_L = QT.BLK['XL']
ACT = list(range(o_P, o_P + 2 * n_P)) + [o_R + 6, o_R + 7, o_R + n_R + 6, o_R + n_R + 7] + \
      [o_L + 6, o_L + 7, o_L + n_L + 6, o_L + n_L + 7]
NA = len(ACT)
pos = {g: i for i, g in enumerate(ACT)}
TS = [T[np.ix_(ACT, ACT, ACT, ACT)] for T in TT]
I_PHI00 = pos[o_P + 0]            # Re Phi[0,0] (neutral component of phi_u)
I_XL30 = pos[o_L + 6]             # Re X_L[3,0] (= Re chi^0)
I_XR30 = pos[o_R + 6]             # Re X_R[3,0] (the radial nu_R-line field r)


def embed(x):
    phi = np.zeros(NF)
    phi[ACT] = x
    return phi


def cubic_tensor(f3):
    """Exact symmetric 3-tensor of a homogeneous cubic f3 on R^NA (polarisation)."""
    E3 = np.zeros((NA, NA, NA))
    e = np.eye(NA)
    for p in range(NA):
        for q in range(p, NA):
            for r in range(q, NA):
                x, y, z = e[p], e[q], e[r]
                v = (f3(x + y + z) - f3(x + y) - f3(x + z) - f3(y + z) + f3(x) + f3(y) + f3(z))
                for (a, b, cc) in set(itertools.permutations((p, q, r))):
                    E3[a, b, cc] = v
    return E3


C3 = cubic_tensor(lambda x: 2.0 * mix_term(embed(x)).real)       # 2 Re tr(Phi^dag X_L^dag X_R)


def quad_matrix(f2):
    Bm = np.zeros((NA, NA))
    e = np.eye(NA)
    for p in range(NA):
        for q in range(p, NA):
            v = 0.5 * (f2(e[p] + e[q]) - f2(e[p]) - f2(e[q]))
            Bm[p, q] = Bm[q, p] = v
        Bm[p, p] = f2(e[p])
    return Bm                                                         # f2(x) = x.Bm.x


def tr_of(blk_rows):
    pass


Bcol0 = quad_matrix(lambda x: float(np.sum(np.abs(QT.fields(embed(x))[0][:, 0]) ** 2)))    # |Phi[:,0]|^2
Bcol1 = quad_matrix(lambda x: float(np.sum(np.abs(QT.fields(embed(x))[0][:, 1]) ** 2)))    # |Phi[:,1]|^2
BtR = quad_matrix(lambda x: float(np.sum(np.abs(QT.fields(embed(x))[1]) ** 2)))           # t_R (lepton row)
BtL = quad_matrix(lambda x: float(np.sum(np.abs(QT.fields(embed(x))[2]) ** 2)))           # t_L (lepton row)


class Pot:
    def __init__(self, cc, m2u, m2d, m2L, m2R, mu, k):
        self.T = sum(ck * Tk for ck, Tk in zip(cc, TS))
        self.M2 = 2.0 * (m2u * Bcol0 + m2d * Bcol1 + m2L * BtL + m2R * BtR)      # V2 = x.M2.x/2
        self.mu, self.k = mu, k

    def all(self, x):
        T = self.T
        Tx = np.tensordot(T, x, axes=([3], [0]))
        Txx = np.tensordot(Tx, x, axes=([2], [0]))
        Txxx = Txx @ x
        V = float(Txxx @ x) / 24.0
        g = Txxx / 6.0
        H = Txx / 2.0
        V += 0.5 * float(x @ self.M2 @ x)
        g = g + self.M2 @ x
        H = H + self.M2
        C3x = np.tensordot(C3, x, axes=([2], [0]))
        A = float((C3x @ x) @ x) / 6.0
        gA = (C3x @ x) / 2.0
        HA = C3x
        if self.k == 1:
            V += self.mu * A; g = g + self.mu * gA; H = H + self.mu * HA
        else:                      # b(r) ~ r^3: mu (cubic) x t_R
            B = float(x @ BtR @ x); gB = 2.0 * BtR @ x; HB = 2.0 * BtR
            V += self.mu * A * B
            g = g + self.mu * (gA * B + A * gB)
            H = H + self.mu * (HA * B + np.outer(gA, gB) + np.outer(gB, gA) + A * HB)
        return V, g, 0.5 * (H + H.T)


def minimise(pot, h, nh, x0, iters=60):
    """Minimise V over the complement of n_h at fixed light amplitude h (Newton, pseudo-inverse for flat directions)."""
    Pc = np.eye(NA) - np.outer(nh, nh)
    x = x0.copy()
    x = x - nh * (nh @ x) + h * nh
    for it in range(iters):
        V, g, H = pot.all(x)
        gp = Pc @ g
        Hp = Pc @ H @ Pc
        w_, U = np.linalg.eigh(Hp)
        keep = w_ > 1e-9 * max(1.0, abs(w_).max())
        step = -U[:, keep] @ ((U[:, keep].T @ gp) / w_[keep])
        x = x + step
        if np.max(np.abs(step)) < 1e-15:
            break
    V, g, H = pot.all(x)
    return V, x, float(np.max(np.abs(Pc @ g)))


def formula(cc, s2, MH2, w, k):
    c2 = 1.0 - s2
    lt = c2 * c2 * cc[IDX['Phi1']] + s2 * s2 * (cc[IDX['tL']] + cc[IDX['qL']]) + c2 * s2 * (cc[IDX['pi1L']] + cc[IDX['pi2L']])
    lhs = 0.5 * (c2 * (cc[IDX['pi1R']] + cc[IDX['pi2R']]) + s2 * (cc[IDX['rho']] + cc[IDX['rhop']])) - k * c2 * s2 * MH2 / w ** 2
    ls = cc[IDX['tR']] + cc[IDX['qR']]
    return lt - lhs * lhs / ls, lt, lhs, ls


D2 = json.loads((RES / 'dt2_run.json').read_text(encoding='utf-8'))
cases = []
for trial in range(8):
    cc = rng.uniform(-0.08, 0.08, size=22)
    cc[IDX['tR']] = rng.uniform(-0.05, 0.02); cc[IDX['qR']] = rng.uniform(0.10, 0.25)
    cc[IDX['pi2R']] = rng.uniform(0.05, 0.15)
    cases.append(('random %d' % trial, cc, float(rng.uniform(0.02, 0.6)), float(rng.uniform(0.45, 0.65)),
                  float(rng.uniform(0.6, 1.6)), 1 if trial % 2 == 0 else 3))
cT2 = np.array([D2['central']['c_mR'][n] for n in QT.NAMES])
cT20 = np.array([D2['fL0']['c_mR'][n] for n in QT.NAMES])
cases.append(('T2 central couplings, s2 = 0.1317', cT2, 0.13169759452656368, 0.5408599175097826, 1.0, 1))
cases.append(('T2 f_L = 0 couplings, s2 = 0.1317', cT20, 0.13169759452656368, 0.5408599175097826, 1.0, 1))
cases.append(('T2 central couplings, s2 = 0.51', cT2, 0.51, 0.5408599175097826, 1.0, 3))
cases.append(('T2 central couplings, s2 = 0 (Test M)', cT2, 0.0, 0.5408599175097826, 1.0, 1))
worstB = 0.0
worstC = 0.0
w = 1.0
for (lab, cc, s2, gR, MHr, k) in cases:
    c, s = math.sqrt(1.0 - s2), math.sqrt(s2)
    mR = gR * w / 2.0
    MH2 = (MHr * mR) ** 2
    lam_s = cc[IDX['tR']] + cc[IDX['qR']]
    piR = cc[IDX['pi1R']] + cc[IDX['pi2R']]
    rhot = cc[IDX['rho']] + cc[IDX['rhop']]
    b = -c * s * MH2
    m2u = s * s * MH2 - piR * w * w / 2.0
    m2L = c * c * MH2 - rhot * w * w / 2.0
    m2d = 0.7 * mR ** 2 - cc[IDX['pi1R']] * w * w / 2.0          # phi_d heavy (the declared doublet ordering)
    m2R = -lam_s * w * w
    # mixing: b(r) = coefficient x r^k / ...: V_mix = mu x 2 Re tr(...) [x t_R for k = 3]; at the vacuum the
    # (Re Phi00, Re XL30) off-diagonal mass is mu w/sqrt2 (k = 1) or mu w^3/(2 sqrt2) (k = 3): solve for mu
    mu = b * math.sqrt(2.0) / w if k == 1 else b * 2.0 * math.sqrt(2.0) / w ** 3
    # orientation sign: Re Phi00 * Re XL30 enters 2 Re tr(Phi^+ X_L^+ X_R) with + sign (check numerically)
    pot = Pot(cc, m2u, m2d, m2L, m2R, mu, k)
    x0 = np.zeros(NA); x0[I_XR30] = w
    V0, g0, H0 = pot.all(x0)
    blk = H0[np.ix_([I_PHI00, I_XL30], [I_PHI00, I_XL30])]
    ev, evec = np.linalg.eigh(blk)
    vl = evec[:, 0] * np.sign(evec[0, 0])
    errC = max(abs(ev[0]) / MH2, abs(ev[1] - MH2) / MH2, abs(vl[0] - c), abs(vl[1] - s))
    worstC = max(worstC, errC)
    nh = np.zeros(NA); nh[I_PHI00] = c; nh[I_XL30] = s
    hs = np.array([0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14, 0.16])
    Vs, x = [], x0.copy()
    Vref, xref, _ = minimise(pot, 0.0, nh, x0)
    gmax = 0.0
    for hh in hs:
        Vh, x, gres = minimise(pot, hh, nh, x)
        Vs.append(Vh - Vref)
        gmax = max(gmax, gres)
    A = np.array([[hh ** (2 * j) for j in range(1, 6)] for hh in hs])
    coef = np.linalg.lstsq(A, np.array(Vs), rcond=None)[0]
    lam_num = 4.0 * coef[1]
    lam_f, lt, lhs, ls = formula(cc, s2, MH2, w, k)
    lam_portal_only = lt - (lhs + k * (1 - s2) * s2 * MH2 / w ** 2) ** 2 / ls
    rel = abs(lam_num - lam_f) / max(abs(lam_f), 1e-3)
    worstB = max(worstB, rel)
    say('  %-36s s2 %.4f k %d M_H/m_R %.3f g_R %.3f : lambda direct %+.10f  formula %+.10f  (rel %.1e ; mass term '
        'h^2 coef %.1e ; grad %.0e)  [lambda_tree %+.6f, lambda_hs^eff %+.6f, lambda_s %.6f ; without the mixing term\'s '
        'sigma vertex %+.6f]' % (lab, s2, k, MHr, gR, lam_num, lam_f, rel, coef[0], gmax, lt, lhs, ls, lam_portal_only))
say('C: the (phi_u^0, chi^0) block at the vacuum: eigenvalues (0, M_H^2) and light eigenvector (c, s): worst %.1e -> %s'
    % (worstC, 'PASS' if worstC < 1e-10 else 'FAIL'))
say('B: worst relative deviation direct minimisation vs formula %.1e -> %s' % (worstB, 'PASS' if worstB < 1e-6 else 'FAIL'))

# ======================================================================================================================
say('\n================ D: reproductions at Test M\'s recorded point (LRT, no Sigma) ================')
z = np.load(RES / 'dt4_beta_tables_fcc2e27f7d6a.npz')


class BT:
    pass


bt = BT()
bt.box = {k[4:]: z[k] for k in z.files if k.startswith('box_')}
bt.S = {k[2:]: z[k] for k in z.files if k.startswith('S_')}
bt.Y = {k[2:]: z[k] for k in z.files if k.startswith('Y_')}
bt.Q = z['Q']
MP = json.loads((RES / 'mp_run.json').read_text(encoding='utf-8'))
CEN = MP['central']
with J.swap_content(M.CONTENTS['LRT']):
    u0, Mt0 = M.content_guess('LRT', log=say)
    state = dict(u=np.array(u0, float), Mt=CEN['Mt'], s=None)
    sM = M.q_at(CEN['n'], {}, state, (np.array(u0, float), Mt0))
trM = sM['point']['tr']
say('  Test M point recomputed (T2\'s testM_point): M_h %.6f M_t %.6f (record %.6f, %.6f)'
    % (sM['point']['Mh'], sM['point']['Mt'], CEN['Mh'], CEN['Mt']))


def run22(tr, fl):
    def rhs(t, c):
        y = E.ps_state(tr, t)[0]
        f = y[5]
        return QT.K1 * QT.Beta.beta(bt, c, y[0], y[1], y[2], y[3], y[4], f, f if fl == 'f' else 0.0)
    return solve_ivp(rhs, (tr.t_start, tr.tm), np.zeros(22), method='DOP853', rtol=1e-10, atol=1e-13, dense_output=True)


okD = True
cm = {}
for fl, key in (('f', 'central'), ('0', 'fL0')):
    sol = run22(trM, fl)
    cm[fl] = sol.y[:, -1]
    ref = D2[key]['c_mR']
    dev = max(abs(cm[fl][IDX[n]] - ref[n]) for n in QT.NAMES)
    okD &= dev < 1e-12
    say('  f_L = %s: max |c_k(m_R) - T2 record (%s)| = %.1e' % (fl, key, dev))
lamT4 = formula(cm['f'], 0.0, 0.0, 1.0, 1)[0]
okD &= abs(lamT4 - (-0.0162287582)) < 1e-9
say('  full-running Schur complement (f_L = f) %.10f against K-T4-1\'s -0.0162287582 ; with f_L = 0: %.10f'
    % (lamT4, formula(cm['0'], 0.0, 0.0, 1.0, 1)[0]))
say('D: %s' % ('PASS' if okD else 'FAIL'))

# ======================================================================================================================
say('\n================ E: lambda_light(theta) at Test M\'s point (recorded couplings; fixed couplings; no fit) ================')
gR = float(trM.yps_m[2])
say('  g_R(m_R) = %.10f ; M_H = sqrt(kappa_H) m_R, w = 2 m_R/g_R: the mixing term\'s sigma vertex = -kappa_H c^2 s^2 g_R^2/4'
    % gR)
grid = (0.0, 0.05, 0.10, 0.13169759452656368, 0.20, 0.30, 0.40, 0.51)
for fl in ('f', '0'):
    for kH in (1.0 / 3.0, 1.0, 3.0):
        row = []
        for s2 in grid:
            lam = formula(cm[fl], s2, kH * (gR / 2.0) ** 2, 1.0, 1)[0]
            row.append(lam)
        say('  f_L = %s kappa_H = %.3f : %s' % (fl, kH, ' '.join('%+.5f' % v for v in row)))
    pieces = []
    for s2 in grid:
        lam, lt, lhs, ls = formula(cm[fl], s2, (gR / 2.0) ** 2, 1.0, 1)
        pieces.append('s2 %.4f: tree %+.5f hs_eff %+.5f' % (s2, lt, lhs))
    say('    pieces (kappa_H = 1): ' + ' ; '.join(pieces))
say('  sin^2 grid: %s' % [round(v, 4) for v in grid])
say('  engine (truncated) Schur complement at this point: %.10f' % (trM.yps_m[6] - trM.yps_m[7] ** 2 / trM.yps_m[8]))

# ======================================================================================================================
say('\n================ F: the multiple-point condition at k_tr -- the two readings (issue I-4; recorded couplings) ======')
yk = sM['point']['y_ktr']
boxh = C.box_h(yk[1], yk[2])
nk = yk[4] ** 2 / yk[3] ** 2
say('  Test M\'s k_tr couplings: g4 %.6f gL %.6f gR %.6f y_t %.6f y_nu %.6f f %.6f ; box_h %.6f ; n_k %.6f'
    % (yk[0], yk[1], yk[2], yk[3], yk[4], yk[5], boxh, nk))
say('  brief\'s reading (Test M unchanged): beta(c_Phi1)(k_tr) = 0, i.e. (6 + 2 n_k^2) y_t^4 = box_h')
say('  alternative: the beta of the light-direction quartic at k_tr vanishes, beta_n = c^4 beta_Phi1 + s^4 beta_(tL+qL)'
    ' + c^2 s^2 beta_(pi1L+pi2L) = 0 => (6 + 2 n_k^2) y_t^4 = box_h + [s^4 beta_(tL+qL) + c^2 s^2 beta_(pi1L+pi2L)]/c^4')
for fl in ('f', '0'):
    b0 = QT.Beta.beta(bt, np.zeros(22), yk[0], yk[1], yk[2], yk[3], yk[4], yk[5], yk[5] if fl == 'f' else 0.0)
    row = []
    for s2 in grid:
        c2 = 1.0 - s2
        rest = s2 * s2 * (b0[IDX['tL']] + b0[IDX['qL']]) + c2 * s2 * (b0[IDX['pi1L']] + b0[IDX['pi2L']])
        need = boxh + rest / (c2 * c2)
        row.append(('%.4f' % ((need / boxh) ** 0.25)) if need > 0 else 'none')
    say('  f_L = %s: 16 pi^2 beta at zero quartics: tL+qL %+.4f, pi1L+pi2L %+.4f ; y_t(k_tr) ratio alternative/brief '
        'at fixed n_k on the grid: %s' % (fl, b0[IDX['tL']] + b0[IDX['qL']], b0[IDX['pi1L']] + b0[IDX['pi2L']], row))
say('  (the cos(theta) factor alone costs y_t^SM by 1 - cos(theta): %s)'
    % ['%.4f' % (1.0 - math.sqrt(1.0 - s2)) for s2 in grid])
say('\ndone in %.0f s' % (time.time() - T00))
