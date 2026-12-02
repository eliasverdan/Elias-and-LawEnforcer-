"""a_m5b.py -- Test II-3F, M5 for all eight textures (same quantities as a_m5.py, faster optimiser).
a_m5.py's projected-gradient multistart was too slow on this machine beyond T0 (run 3 stopped after T0; its T0 block is
kept and agrees with this script). Here: quasi-Newton (BFGS, scipy from the record's SR/scripts/_deps, imported read-only)
on the scale-invariant ratio R(c) = Tr((K^dag K)^2) / Tr(K^dag K)^2, K = sum c_i N_i, from 24 random starts, with
single-threaded BLAS. Same structural checks S1, S2.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS', '1')
import sys
sys.dont_write_bytecode = True
import pathlib
DEPS = pathlib.Path(str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(DEPS))                      # numpy 2.5.3 + scipy 1.18.1 of the record, consistently
import json, time, math
import numpy as np
from scipy.optimize import minimize
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import a_lib as L

src = (HERE / 'a_m5.py').read_text(encoding='utf-8')
defs = src.split('t00 = time.time()')[0]                       # definitions of a_m5.py (data, kernels, read-outs)
ns = {'__file__': str(HERE / 'a_m5.py'), '__name__': 'a_m5_defs'}
exec(compile(defs, 'a_m5_defs', 'exec'), ns)
NF, G_R = 3, ns['G_R']
OUT = {}


def show(k, v):
    OUT[k] = v
    print(k, '=', v, flush=True)


def ratio_and_grad(c, Ns):
    K = np.tensordot(c, Ns, axes=1)
    A = K.conj().T @ K
    t2 = float(np.real(np.trace(A)))
    t4 = float(np.real(np.trace(A @ A)))
    g4 = np.array([4 * np.real(np.trace(A @ K.conj().T @ N)) for N in Ns])
    g2 = np.array([2 * np.real(np.trace(K.conj().T @ N)) for N in Ns])
    R = t4 / t2 ** 2
    return R, g4 / t2 ** 2 - 2 * t4 * g2 / t2 ** 3


def min_ratio(Ns, rng, nstart=24):
    best, vals = (np.inf, None), []
    for _ in range(nstart):
        c0 = rng.standard_normal(len(Ns))
        res = minimize(lambda c: ratio_and_grad(c, Ns), c0, jac=True, method='BFGS',
                       options=dict(gtol=1e-12, maxiter=5000))
        c = res.x / np.linalg.norm(res.x)
        v = ratio_and_grad(c, Ns)[0]
        vals.append(v)
        if v < best[0]:
            best = (v, c)
    return best, np.array(vals)


def min_density(Ns, rng, t, nstart=12):
    def f(c):
        K = math.sqrt(t) * np.tensordot(c / np.linalg.norm(c), Ns, axes=1)
        ev = np.linalg.eigvalsh(K.conj().T @ K)
        return float(4 * np.sum(np.exp(-ev)))
    best = (np.inf, None)
    for _ in range(nstart):
        res = minimize(f, rng.standard_normal(len(Ns)), method='BFGS', options=dict(gtol=1e-11, maxiter=3000))
        if res.fun < best[0]:
            best = (res.fun, res.x / np.linalg.norm(res.x))
    return best


t00 = time.time()
rng = np.random.default_rng(777)
Yu0, Yd0, Ye0 = ns['yukawas'](np.eye(3))
TEX = ns['textures'](Yu0, Ye0, np.random.default_rng(20261113))        # same draws as a_run.py
Fs = np.diag([0.01, 0.1, 1.0]).astype(complex)
g3 = L.Geom(NF)
z = np.kron(np.eye(4)[3], np.eye(2)[0])
for tname, Ynu in TEX:
    N0, VB, Vcs = ns['null_space'](Yu0, Yd0, Ynu, Ye0, Fs)
    N0n = ns['neutral_subspace'](N0)
    Ypp = 0.5 * ((Yu0 - Ynu) + (Yd0 - Ye0)); Ypm = 0.5 * ((Yu0 - Ynu) - (Yd0 - Ye0))
    PqW = ns['orth_basis_K'](np.array([np.kron(L.P_Q, np.kron(q, Ypp)) for q in L.QB]
                                      + [np.kron(L.P_Q, np.kron(1j * q, Ypm)) for q in L.QB]))
    PqWn = ns['neutral_subspace'](PqW)
    r = dict(null_real_dim=len(N0), neutral_null_real_dim=len(N0n), PqW_real_dim=len(PqW))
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
    # S2 SU(2)_R
    QN, _, _ = L.orth_rows(L.rvec(N0))
    QP, _, _ = L.orth_rows(L.rvec(PqW))
    invP = 0.0
    for _ in range(5):
        v = rng.standard_normal(4); q = L.quat(v / np.linalg.norm(v))
        R = np.kron(L.I4, np.kron(q, np.eye(NF)))
        invP = max(invP, max(L.outside(QP, L.rvec(R @ k)) for k in PqW))
    r['S2 PqW in N0 (max outside)'] = max(L.outside(QN, L.rvec(k)) for k in PqW)
    r['S2 PqW SU(2)_R-invariant (max outside)'] = invP
    T = np.array([2 * G_R * ns['rows_of'](k, 0, 0)[2, 2] for k in N0n])
    U_, s_, Vt_ = np.linalg.svd(np.vstack([T.real, T.imag]))
    kmax = np.tensordot(Vt_[0], N0n, axes=1)
    k2 = np.kron(L.I4, np.kron(L.quat([0, 0, 1, 0]), np.eye(NF))) @ kmax
    def tb(k):
        up, dn = 2 * G_R * ns['rows_of'](k, 0, 0), 2 * G_R * ns['rows_of'](k, 0, 1)
        return dict(y_tt=float('%.6g' % abs(up[2, 2])),
                    up_sv=[float('%.5g' % x) for x in np.linalg.svd(up, compute_uv=False)],
                    down_sv=[float('%.5g' % x) for x in np.linalg.svd(dn, compute_uv=False)],
                    R=float('%.8g' % ratio_and_grad(np.array([1.0]), np.array([k]))[0]))
    r['S2 max-top direction'] = tb(kmax)
    r['S2 its i sigma_2 image'] = tb(k2)
    r['S2 image in N0 (outside)'] = L.outside(QN, L.rvec(k2))
    # M5
    for lab, Ns in (('N0', N0), ('N0 neutral', N0n), ('PqW neutral', PqWn)):
        (v, c), vals = min_ratio(Ns, rng)
        Km = np.tensordot(c, Ns, axes=1)
        ms = ns['masses'](Km)
        r['M5 ' + lab] = dict(min_R=float('%.10g' % v), spread=[float('%.10g' % vals.min()), float('%.10g' % vals.max())],
                              charge_breaking=float('%.3g' % ns['charge_breaking'](Km)),
                              m_up=[float('%.5g' % x) for x in ms['up']], m_down=[float('%.5g' % x) for x in ms['down']],
                              m_e=[float('%.5g' % x) for x in ms['e']],
                              mt_over_mb=float('%.9g' % (ms['up'][0] / ms['down'][0])) if ms['down'][0] > 0 else None)
    full = {}
    for t in (0.1, 1.0, 5.0):
        v, c = min_density(N0n, rng, t)
        ms = ns['masses'](math.sqrt(t) * np.tensordot(c, N0n, axes=1))
        full['t=%g' % t] = float('%.9g' % (ms['up'][0] / ms['down'][0])) if ms['down'][0] > 0 else None
    r['M5 full heat-kernel density (neutral N0): m_t/m_b at Tr K^dag K = t'] = full
    r['seconds'] = round(time.time() - t00, 1)
    show('M5b ' + tname, r)
(HERE / 'a_m5b.json').write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')
print('numpy', np.__version__, '; total seconds', round(time.time() - t00, 1))
print('DONE')
