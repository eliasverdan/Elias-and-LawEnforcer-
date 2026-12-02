"""a_m5.py -- Test II-3F, M5 (BRIEF sec. 3.3) and the structural checks behind it.
On the box-null space N0 of the colour-singlet doublets (F-independent for full-rank F):
  S1  exact decoupling: rho(D_M + D_X) - rho(D_M) = rho(D_X) - rho(0) for X in N0 (any size), so on N0 the tree-level
      density does not see the D5 vacuum at all (all orders in X, both cutoffs);
  S2  N0 is invariant under SU(2)_R (K -> (1 (x) q_R (x) 1) K); the SU(2)_R image of the max-top neutral direction
      under q_R = i sigma_2 has zero top coupling and a top-sized bottom coupling: the up-type and down-type doublets
      of N0 are related by a symmetry of the full tree-level density restricted to N0 (exact degeneracy);
  M5  minimise the EW quartic Tr D_X^4 at fixed K-norm (Tr D_X^2) over N0 (multi-start projected gradient), check for
      charge breaking, report m_t/m_b (and m_tau) of the minimiser; the same with the full heat-kernel density at
      three fixed norms; the quartic at the max-top (SM-like) neutral direction for comparison.
"""
import sys
sys.dont_write_bytecode = True
import pathlib, json, time, math
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import a_lib as L
import importlib.util

# reuse the data definitions of a_run.py without running it: copy of its data block
NF = 3
VH = 246.22 / math.sqrt(2.0)
M = dict(u=5.174857e-04, c=2.608468e-01, t=7.903453e+01, d=1.152690e-03, s=2.294566e-02, b=1.099884e+00,
         e=4.751287e-04, mu=1.000930e-01, tau=1.700188e+00)
CKM = dict(s12=2.250410e-01, s23=4.661964e-02, s13=4.159359e-03, delta=1.146958e+00)
G_R = 0.540761


def ckm(s12, s23, s13, d):
    c12, c23, c13 = math.sqrt(1 - s12 ** 2), math.sqrt(1 - s23 ** 2), math.sqrt(1 - s13 ** 2)
    e = np.exp(1j * d)
    return np.array([[c12 * c13, s12 * c13, s13 / e],
                     [-s12 * c23 - c12 * s23 * s13 * e, c12 * c23 - s12 * s23 * s13 * e, s23 * c13],
                     [s12 * s23 - c12 * c23 * s13 * e, -c12 * s23 - s12 * c23 * s13 * e, c23 * c13]])


VCKM = ckm(CKM['s12'], CKM['s23'], CKM['s13'], CKM['delta'])


def haar(rng, n=3):
    Z = (rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))) / math.sqrt(2)
    Q, R = np.linalg.qr(Z)
    return Q * (np.diag(R) / np.abs(np.diag(R)))


def yukawas(Ue):
    Yu = np.diag([M['u'], M['c'], M['t']]).astype(complex) / VH
    Yd = VCKM @ np.diag([M['d'], M['s'], M['b']]) @ VCKM.conj().T / VH
    Ye = Ue @ np.diag([M['e'], M['mu'], M['tau']]) @ Ue.conj().T / VH
    return Yu, Yd, Ye


def rand_herm(rng, norm):
    A = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
    H = 0.5 * (A + A.conj().T)
    return H * norm / np.linalg.norm(H)


def textures(Yu, Ye, rng):
    T = [('T0 (Y_nu = Y_u)', Yu.copy()), ('r = 0.3', 0.3 * Yu), ('r = 0.1', 0.1 * Yu), ('r = 0.01', 0.01 * Yu)]
    for i in range(3):
        T.append(('Y_nu random ~ Y_e #%d' % (i + 1), rand_herm(rng, np.linalg.norm(Ye))))
    T.append(('Y_nu = 0', np.zeros((3, 3), complex)))
    return T


OUT = {}
def show(k, v):
    OUT[k] = v
    print(k, '=', v, flush=True)


def orth_basis_K(Kmats):
    Kmats = np.asarray(Kmats)
    if len(Kmats) == 0:
        return np.zeros((0, 24, 24), complex)
    Q, s, r = L.orth_rows(L.rvec(Kmats))
    return np.array([(Q[:576, i] + 1j * Q[576:, i]).reshape(24, 24) for i in range(r)])


MASK = np.zeros((24, 24), dtype=bool)
for c in range(4):
    for c2 in range(4):
        for f in range(NF):
            for f2 in range(NF):
                MASK[L.kidx(c, 0, f, NF), L.kidx(c2, 1, f2, NF)] = True
                MASK[L.kidx(c, 1, f, NF), L.kidx(c2, 0, f2, NF)] = True
NU_ROWS = [L.kidx(L.LEP, 0, f, NF) for f in range(NF)]
ext_charged = lambda k: np.concatenate([k[MASK].real, k[MASK].imag])
ext_nu = lambda k: np.concatenate([k[NU_ROWS, :].real.ravel(), k[NU_ROWS, :].imag.ravel()])


def kernel_combos(Bs, extract, tol=1e-9):
    A = np.array([extract(k) for k in Bs]).T
    U, s, Vt = np.linalg.svd(A, full_matrices=True)
    r = int(np.sum(s > tol * s[0])) if (len(s) and s[0] > 0) else 0
    return np.tensordot(Vt[r:], Bs, axes=1)


def null_space(Yu, Yd, Ynu, Ye, F):
    """Exact box-null space of the colour-singlet doublets: the kernel of the nu_R-row map (any full-rank F); the
    eigenproblem is solved as a cross-check of its dimension."""
    Ka, _ = L.analytic_V(Yu, Yd, Ynu, Ye)
    VB = orth_basis_K(Ka)
    Vcs = orth_basis_K(np.array([L.project_colour_singlet(k, NF) for k in VB]))
    N0 = kernel_combos(Vcs, ext_nu)
    G, B, beta = L.quad_form_closed(Vcs, NF, F, 0.1, 'heat', 'exact')
    lam, Z = L.gen_eig(B, G)
    assert int(np.sum(lam <= 1e-10 * lam.max())) == len(N0), 'kernel and eigenproblem disagree'
    return N0, VB, Vcs


def neutral_subspace(Bs):
    return kernel_combos(Bs, ext_charged)


def rows_of(K, colour, a):
    """Rows (colour, R-weak a, f) of K restricted to the same colour's L columns: nf x 2nf."""
    rows = [L.kidx(colour, a, f, NF) for f in range(NF)]
    cols = [L.kidx(colour, al, f, NF) for al in range(2) for f in range(NF)]
    return K[np.ix_(rows, cols)]


def masses(K):
    sv = lambda A: np.linalg.svd(A, compute_uv=False)
    return dict(up=sv(rows_of(K, 0, 0)), down=sv(rows_of(K, 0, 1)), nu=sv(rows_of(K, 3, 0)), e=sv(rows_of(K, 3, 1)))


def charge_breaking(K):
    """0 iff some SU(2)_L rotation makes K weak-diagonal (R-up rows along one L-direction n, R-dn rows along n^perp)."""
    Ru = np.vstack([K[[L.kidx(c, 0, f, NF) for f in range(NF)], :].reshape(-1, 4, 2, NF).transpose(0, 1, 3, 2).reshape(-1, 2)
                    for c in range(4)])
    Rd = np.vstack([K[[L.kidx(c, 1, f, NF) for f in range(NF)], :].reshape(-1, 4, 2, NF).transpose(0, 1, 3, 2).reshape(-1, 2)
                    for c in range(4)])
    Ou, Od = Ru.conj().T @ Ru, Rd.conj().T @ Rd
    eu, ed = np.linalg.eigvalsh(Ou), np.linalg.eigvalsh(Od)
    tot = eu[1] + ed[1]
    # robust: the minor eigenvalues and the overlap of the two sectors, both relative to the total (an empty sector
    # contributes nothing instead of a ratio of rounding errors)
    return float((max(eu[0], 0) + max(ed[0], 0)) / tot + np.linalg.norm(Ou @ Od) / tot ** 2)


def quartic_ratio(K):
    A = K.conj().T @ K
    return float(np.real(np.trace(A @ A)) / np.real(np.trace(A)) ** 2)


def minimise_ratio(Ns, rng, nstart=40, iters=3000):
    """Minimise Tr((K^dag K)^2)/Tr(K^dag K)^2 = Tr D^4 / (4 (Tr D^2/4)^2) ... over K = sum c_i N_i, |c| = 1."""
    n = len(Ns)
    best = (np.inf, None)
    vals = []
    for s in range(nstart):
        c = rng.standard_normal(n)
        c /= np.linalg.norm(c)
        step = 0.1
        K = np.tensordot(c, Ns, axes=1)
        A = K.conj().T @ K
        h = float(np.real(np.trace(A @ A)))
        for it in range(iters):
            g = np.array([4 * np.real(np.trace(A @ K.conj().T @ N)) for N in Ns])
            gs = g - (g @ c) * c
            if np.linalg.norm(gs) < 1e-12:
                break
            while True:
                c2 = c - step * gs
                c2 /= np.linalg.norm(c2)
                K2 = np.tensordot(c2, Ns, axes=1)
                A2 = K2.conj().T @ K2
                h2 = float(np.real(np.trace(A2 @ A2)))
                if h2 < h or step < 1e-14:
                    break
                step *= 0.5
            if h - h2 < 1e-13 * h:                          # relative convergence
                if h2 < h:
                    c, K, A, h = c2, K2, A2, h2
                break
            c, K, A, h = c2, K2, A2, h2
            step *= 1.5
        vals.append(h)
        if h < best[0]:
            best = (h, c.copy())
    return best, np.array(vals)


def minimise_density(Ns, rng, t, nstart=60, iters=1500):
    """Minimise the full heat-kernel Dirac density sum_mu exp(-mu) over spec(D_X^2) at fixed Tr(K^dag K) = t."""
    n = len(Ns)
    def dens(c):
        K = math.sqrt(t) * np.tensordot(c, Ns, axes=1)
        ev = np.linalg.eigvalsh(K.conj().T @ K)
        return float(4 * np.sum(np.exp(-ev)))                 # each singular value^2 appears 4 times in D_X^2
    best = (np.inf, None)
    for s in range(nstart):
        c = rng.standard_normal(n); c /= np.linalg.norm(c)
        step = 0.05
        v = dens(c)
        for it in range(iters):
            g = np.zeros(n)
            for i in range(n):
                e = np.zeros(n); e[i] = 1e-6
                g[i] = (dens((c + e) / np.linalg.norm(c + e)) - dens((c - e) / np.linalg.norm(c - e))) / 2e-6
            gs = g - (g @ c) * c
            if np.linalg.norm(gs) < 1e-10:
                break
            while True:
                c2 = c - step * gs; c2 /= np.linalg.norm(c2)
                v2 = dens(c2)
                if v2 < v or step < 1e-12:
                    break
                step *= 0.5
            if v - v2 < 1e-15:
                break
            c, v = c2, v2
            step *= 1.5
        if v < best[0]:
            best = (v, c.copy())
    return best


t00 = time.time()
rng = np.random.default_rng(555)
Yu0, Yd0, Ye0 = yukawas(np.eye(3))
TEX = textures(Yu0, Ye0, np.random.default_rng(20261113))      # same draws as a_run.py
Fs = np.diag([0.01, 0.1, 1.0]).astype(complex)
g3 = L.Geom(NF)
z = np.kron(np.eye(4)[3], np.eye(2)[0])
res = {}
for tname, Ynu in TEX:
    N0, VB, Vcs = null_space(Yu0, Yd0, Ynu, Ye0, Fs)
    r = dict(null_real_dim=len(N0))
    # S1 decoupling
    worst = 0.0
    for cut in ('heat', 'cm3'):
        f, Fc, Fp, f2 = L.cutoff(cut)
        for wL in (0.1, 1.0):
            MRw = wL * np.kron(np.outer(z, z), Fs)
            D0 = g3.operator(K=None, MR=MRw)
            for scale in (0.05, 1.0, 3.0):
                c = rng.standard_normal(len(N0)); c *= scale / np.linalg.norm(c)
                X = np.tensordot(c, N0, axes=1)
                lhs = L.density(g3.operator(K=X, MR=MRw), Fc) - L.density(D0, Fc)
                rhs = L.density(g3.operator(K=X), Fc) - L.density(g3.operator(K=None), Fc)
                worst = max(worst, abs(lhs - rhs) / max(abs(rhs), 1e-300))
    r['S1 decoupling max rel diff'] = worst
    # S2 SU(2)_R invariance of the quark-only bidoublet P_q (x) W' (inside N0) and of N0 itself
    QN, _, _ = L.orth_rows(L.rvec(N0))
    Ypp = 0.5 * ((Yu0 - Ynu) + (Yd0 - Ye0)); Ypm = 0.5 * ((Yu0 - Ynu) - (Yd0 - Ye0))
    PqW = orth_basis_K(np.array([np.kron(L.P_Q, np.kron(q, Ypp)) for q in L.QB]
                                + [np.kron(L.P_Q, np.kron(1j * q, Ypm)) for q in L.QB]))
    QP, _, _ = L.orth_rows(L.rvec(PqW))
    r['S2 P_q (x) W\' real dim, and max residual outside N0'] = [len(PqW), max(L.outside(QN, L.rvec(k)) for k in PqW)]
    invP = invN = 0.0
    for _ in range(5):
        v = rng.standard_normal(4); q = L.quat(v / np.linalg.norm(v))
        R = np.kron(L.I4, np.kron(q, np.eye(NF)))
        for k in PqW:
            invP = max(invP, L.outside(QP, L.rvec(R @ k)))
        for k in N0:
            invN = max(invN, L.outside(QN, L.rvec(R @ k)))
    r['S2 SU(2)_R: P_q (x) W\' invariant (max outside residual); N0 invariant (max outside residual)'] = [invP, invN]
    # S2b: is the full colour-singlet V (with the box) SU(2)_R invariant? (expected: V yes, box no)
    N0n = neutral_subspace(N0)
    T = np.array([2 * G_R * rows_of(k, 0, 0)[2, 2] for k in N0n])     # (R-up row f=2, L col (al=0, f=2))
    A = np.vstack([T.real, T.imag])
    U_, s_, Vt_ = np.linalg.svd(A)
    kmax = np.tensordot(Vt_[0], N0n, axes=1)
    q2 = L.quat([0, 0, 1, 0])                                   # i sigma_2
    k2 = np.kron(L.I4, np.kron(q2, np.eye(NF))) @ kmax
    def tb(k):
        up = 2 * G_R * rows_of(k, 0, 0)
        dn = 2 * G_R * rows_of(k, 0, 1)
        # top: (R-up f=2, L-up f=2) entry; bottom: largest singular value of the down rows
        return dict(y_tt=float(abs(up[2, 2])), up_sv=[float('%.5g' % x) for x in np.linalg.svd(up, compute_uv=False)],
                    down_sv=[float('%.5g' % x) for x in np.linalg.svd(dn, compute_uv=False)],
                    quartic_ratio=quartic_ratio(k), charge_breaking=charge_breaking(k))
    r['S2 max-top neutral direction'] = tb(kmax)
    r['S2 its i sigma_2 (SU(2)_R) image'] = tb(k2)
    r['S2 image in N0 (outside residual)'] = L.outside(QN, L.rvec(k2))
    # M5: quartic over N0 and over the neutral part
    for lab, Ns in (('N0', N0), ('N0 neutral', N0n), ('P_q (x) W\' neutral', neutral_subspace(PqW))):
        (hmin, cmin), vals = minimise_ratio(Ns, rng, nstart=40 if len(Ns) > 6 else 30)
        Kmin = np.tensordot(cmin, Ns, axes=1)
        ms = masses(Kmin)
        r['M5 ' + lab] = dict(min_quartic_ratio=hmin, spread_of_local_minima=[float(vals.min()), float(np.quantile(vals, 0.5)),
                                                                           float(vals.max())],
                              charge_breaking=charge_breaking(Kmin),
                              m_up=[float('%.5g' % x) for x in ms['up']], m_down=[float('%.5g' % x) for x in ms['down']],
                              m_e=[float('%.5g' % x) for x in ms['e']], m_nu=[float('%.3g' % x) for x in ms['nu']],
                              mt_over_mb=float(ms['up'][0] / ms['down'][0]) if ms['down'][0] > 0 else float('inf'))
    r['M5 quartic ratio at the max-top direction (SM-like)'] = quartic_ratio(kmax)
    # full heat-kernel density at fixed norms (neutral part)
    full = {}
    for tnorm in (0.1, 1.0, 5.0):
        v, c = minimise_density(N0n, rng, tnorm, nstart=30, iters=600)
        Km = math.sqrt(tnorm) * np.tensordot(c, N0n, axes=1)
        ms = masses(Km)
        full['t=%g' % tnorm] = dict(mt_over_mb=float(ms['up'][0] / ms['down'][0]) if ms['down'][0] > 0 else float('inf'),
                                    m_up0=float(ms['up'][0]), m_down0=float(ms['down'][0]))
    r['M5 full heat-kernel density, neutral N0, fixed Tr K^dag K = t'] = full
    res[tname] = r
    print(tname, 'done (%.0f s)' % (time.time() - t00), flush=True)
    show('M5/S ' + tname, r)

show('seconds', round(time.time() - t00, 1))
(HERE / 'a_m5.json').write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')
print('DONE')
