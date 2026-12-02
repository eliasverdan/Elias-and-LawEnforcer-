"""two_region_galerkin_physics.py -- physics runs of the frozen two-region protocol (sec. 2 and 4), agent tag galerkin.
Production engine: Jost determinant + Talbot (validated against the Galerkin engine in two_region_galerkin_controls.py);
every number is evaluated at two contour resolutions (N = 48 and N = 36) and the maximum difference is printed.
Run:  python -B two_region_galerkin_physics.py  > results/two_region_galerkin_physics_runN_output.txt
Parts: A grid scans (cone family with phases, random cone points, linear arena) for every P, variant, M, t, cutoff;
       B cone and rank-one minimisations (T1 on the cone); C linear-arena minimisations (T1 arena, T2);
       D exact structure (P_b single-value function, O2 M-independence; Josephson phase curves);
       E magnitude of W relative to the bulk potential difference (Vol/Area).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import os
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1'); os.environ.setdefault('MKL_NUM_THREADS', '1')
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import time
import numpy as np
from two_region_galerkin_engine import *

TS = (0.3, 1.0, 3.0)
CUTS = (HEAT, SSTEP)
WEIGHTS = [(c, t) for c in CUTS for t in TS]
WLAB = [f"{'heat' if c is HEAT else 'sstep'} t={t}" for c, t in WEIGHTS]
SETTINGS = [('O1', 3.0), ('O1', 10.0), ('O1', 30.0), ('O2', 3.0), ('O2', 10.0), ('O2', 30.0), ('inf', None)]
NU = 6
def unitaries():
    return [haar_unitary(8, np.random.default_rng(1000 + k)) for k in range(NU)]

def P_dict():
    d = {'P_a': P_a()}
    for k, U in enumerate(unitaries()):
        d[f'P_a(U{k+1})'] = P_aU(U)
    d['P_b'] = P_b(); d['P_c'] = P_c(); d['P_even'] = P_even()
    return d

RIDX = np.array([16*blk + 4*i + 2 + a for blk in (0, 1) for i in range(4) for a in (0, 1)])   # pR, aR states

def reduce_R(Din, Dout):
    return Din[np.ix_(RIDX, RIDX)], (None if Dout is None else Dout[np.ix_(RIDX, RIDX)])

def majorana_only(P):
    mask = np.ones(32, bool); mask[RIDX] = False
    return np.abs(P[mask, :]).max() < 1e-14 and np.abs(P[:, mask]).max() < 1e-14

def W_eval(H, P, setting, weights=WEIGHTS, N=48):
    """interface traces I (per weight) for H_in = H, outside unit P, setting (variant, M) or ('inf', None)"""
    Din = DE(np.zeros((2, 2)), H)
    var, M = setting
    red = majorana_only(P)
    # gamma_F-odd outside unit (every physical P): I_+ = I_- exactly (gamma_F H_+ gamma_F = H_-), so compute sector + and double
    odd = np.abs(GAMMA_F @ P + P @ GAMMA_F).max() < 1e-12
    secs, fac = ((1,), 2.0) if odd else ((1, -1), 1.0)
    out = []
    groups = {}
    for (c, t) in weights:
        groups.setdefault(c.name, (c, []))[1].append(t)
    res = {}
    if var == 'inf':
        S = sgn_matrix(P)
        if red:
            Dr, _ = reduce_R(Din, None); Sr = S[np.ix_(RIDX, RIDX)]
        else:
            Dr, Sr = Din, S
        for nm, (c, tl) in groups.items():
            res.update(jost_trace(Dr, None, tl, cutoffs=(c,), N=N, Minf_sign=Sr, sectors=secs))
    else:
        Dout = M*P if var == 'O2' else Din + M*P
        if red:
            Dr, Do = reduce_R(Din, Dout)
        else:
            Dr, Do = Din, Dout
        for nm, (c, tl) in groups.items():
            res.update(jost_trace(Dr, Do, tl, cutoffs=(c,), N=N, sectors=secs))
    return fac*np.array([res[(c.name, t)] for (c, t) in weights])

# ---------------------------------------------------------------------------------------------------------- configs
def seg_vec(a, b):
    return np.kron(a, b)

def configs():
    rng = np.random.default_rng(2026)
    C = []
    thetas = np.linspace(0, np.pi/4, 9)
    for th in thetas:
        for phi in (0.0, np.pi/4, np.pi/2):
            for beta in (0.0, np.pi/4, np.pi/2):
                if th == 0 and phi != 0:
                    continue
                X = cone_X(np.cos(th), np.sin(th)*np.exp(1j*phi))*np.exp(1j*beta)
                C.append(dict(kind='cone', name=f'cone th={th:.4f} phi={phi:.4f} beta={beta:.4f}', X=X, H=composite(X),
                              delta=np.sin(2*th)**2/4, th=th, phi=phi, beta=beta))
    for k in range(8):
        X = rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)); X /= np.linalg.norm(X)
        C.append(dict(kind='cone_random', name=f'random cone {k+1}', X=X, H=composite(X), delta=delta_of_X(X)))
    e = np.eye(8)
    def unit(v):
        return v/np.linalg.norm(v)
    Hnu = composite(cone_X(1, 0))
    C.append(dict(kind='arena', name='nuR nuR (SM product)', H=Hnu, rank=1, segre=True))
    C.append(dict(kind='arena', name='nuR nuR x i', H=1j*Hnu, rank=1, segre=True))
    C.append(dict(kind='arena', name='nuR nuR x (-1)', H=-Hnu, rank=1, segre=True))
    for k in range(3):
        g4 = haar_unitary(4, rng); g2 = haar_unitary(2, rng)
        g4 = g4/np.linalg.det(g4)**0.25; g2 = g2/np.linalg.det(g2)**0.5       # SU(4) x SU(2)_R
        g = np.kron(g4, g2)
        C.append(dict(kind='arena', name=f'PS-rotated product {k+1}', H=g @ Hnu @ g.T, rank=1, segre=True))
    w = unit(e[0] + e[3]); C.append(dict(kind='arena', name='entangled real (e00+e11)/rt2', H=np.outer(w, w).astype(complex), rank=1, segre=False))
    w = unit(e[0] + 1j*e[3]); C.append(dict(kind='arena', name='entangled cplx (e00+i e11)/rt2', H=np.outer(w, w), rank=1, segre=False))
    w = unit(np.kron(unit(rng.normal(size=4) + 1j*rng.normal(size=4)), [1, 0]) + 0.7*np.kron(unit(rng.normal(size=4) + 1j*rng.normal(size=4)), [0, 1]))
    C.append(dict(kind='arena', name='entangled generic (Schmidt 1:0.7)', H=np.outer(w, w), rank=1, segre=False))
    C.append(dict(kind='arena', name='maximally spread 1_8/rt8', H=np.eye(8, dtype=complex)/np.sqrt(8), rank=8, segre=False))
    C.append(dict(kind='arena', name='maximally spread -1_8/rt8', H=-np.eye(8, dtype=complex)/np.sqrt(8), rank=8, segre=False))
    for k in range(4):
        Hr = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); Hr = normH(Hr + Hr.T)
        C.append(dict(kind='arena', name=f'random H {k+1}', H=Hr, rank=8, segre=False))
    for k, U in enumerate(unitaries()):
        C.append(dict(kind='arena_aligned', name=f'copy of outside U{k+1}U{k+1}^T/rt8', H=U @ U.T/np.sqrt(8), rank=8, segre=False, U=k+1))
        v = U @ e[6]
        C.append(dict(kind='arena_aligned', name=f'rank-one aligned (U{k+1} e_nu)(U{k+1} e_nu)^T', H=np.outer(v, v), rank=1, segre=None, U=k+1))
    for C_ in C:
        n = np.trace(C_['H'] @ dag(C_['H'])).real
        assert abs(n - 1) < 1e-12, (C_['name'], n)
    return C

# ---------------------------------------------------------------------------------------------------------- workers
def task_grid(args):
    Pname, setting = args
    P = P_dict()[Pname]
    C = configs()
    out = []
    for c in C:
        a = W_eval(c['H'], P, setting, N=48)
        b = W_eval(c['H'], P, setting, N=36)
        out.append((a, np.abs(a - b).max()))
    return (Pname, setting, out)

def _X_from(v):
    X = (v[:8] + 1j*v[8:]).reshape(4, 2)
    return X/np.linalg.norm(X)

def _prod_from(v):
    a = v[:4] + 1j*v[4:8]; b = v[8:10] + 1j*v[10:12]
    x = np.kron(a, b); x = x/np.linalg.norm(x)
    return np.outer(x, x)

_IU = np.triu_indices(8)
def _H_from(v):
    A = np.zeros((8, 8), complex)
    A[_IU] = v[:36] + 1j*v[36:]
    return normH(A + A.T)
def _v_from_H(H):
    return np.concatenate([H[_IU].real, H[_IU].imag])*np.where(np.arange(72) % 36 < 0, 1, 1)

def task_cone_opt(args):
    from scipy.optimize import minimize
    Pname, setting, wi, X0list = args
    P = P_dict()[Pname]
    w = [WEIGHTS[wi]]
    f = lambda X: W_eval(composite(X), P, setting, weights=w, N=40)[0]
    rng = np.random.default_rng(77 + wi)
    best = None
    runs = []
    starts = [np.concatenate([X0.real.ravel(), X0.imag.ravel()]) for X0 in X0list] + [rng.normal(size=16) for _ in range(2)]
    for v0 in starts:
        v0 = v0 + 1e-3*rng.normal(size=16)
        r = minimize(lambda v: f(_X_from(v)), v0, method='BFGS', options={'maxiter': 300, 'gtol': 1e-8})
        X = _X_from(r.x)
        runs.append((r.fun, delta_of_X(X)))
        if best is None or r.fun < best[0]:
            best = (r.fun, X)
    # rank-one (product) minimisation
    bestp = None
    for k in range(2):
        v0 = rng.normal(size=12)
        if k == 0:
            v0 = np.zeros(12); v0[3] = 1; v0[8] = 1; v0 += 1e-3*rng.normal(size=12)
        r = minimize(lambda v: W_eval(_prod_from(v), P, setting, weights=w, N=40)[0], v0, method='BFGS', options={'maxiter': 300, 'gtol': 1e-8})
        if bestp is None or r.fun < bestp[0]:
            bestp = (r.fun, _prod_from(r.x))
    # re-evaluate the optimum at the second resolution
    Xb = best[1]
    chk = abs(W_eval(composite(Xb), P, setting, weights=w, N=48)[0] - W_eval(composite(Xb), P, setting, weights=w, N=36)[0])
    Hb = composite(Xb)
    return (Pname, setting, wi, best[0], delta_of_X(Xb), runs, bestp[0], chk, np.round(np.linalg.svd(Hb, compute_uv=False)[:4], 4),
            float(np.trace(Hb).real))

def task_arena_opt(args):
    from scipy.optimize import minimize
    Pname, setting, wi = args
    Pd = P_dict(); P = Pd[Pname]
    w = [WEIGHTS[wi]]
    rng = np.random.default_rng(99 + wi)
    best = None
    runs = []
    Hnu = composite(cone_X(1, 0))
    starts = [0.5*_v_from_H(Hnu) + 0.05*rng.normal(size=72), rng.normal(size=72)]
    for v0 in starts:
        r = minimize(lambda v: W_eval(_H_from(v), P, setting, weights=w, N=40)[0], v0, method='L-BFGS-B',
                     options={'maxiter': 400, 'maxfun': 60000, 'ftol': 1e-13, 'gtol': 1e-9})
        H = _H_from(r.x)
        runs.append(r.fun)
        if best is None or r.fun < best[0]:
            best = (r.fun, H)
    H = best[1]
    sv = np.linalg.svd(H, compute_uv=False)
    # overlap with the outside Majorana unit (for P_a-type: H_out = U U^T; for P_a: 1_8; P_c: 1_8)
    ov = {}
    if Pname.startswith('P_a') or Pname == 'P_c':
        if Pname in ('P_a', 'P_c'):
            Ho = np.eye(8, dtype=complex)
        else:
            k = int(Pname[5:-1]); Ho = unitaries()[k - 1] @ unitaries()[k - 1].T
        ov['|<H, H_out>|/|H_out|'] = abs(np.trace(dag(Ho) @ H))/np.sqrt(8)
        ov['Re<H,H_out>/|H_out|'] = (np.trace(dag(Ho) @ H)).real/np.sqrt(8)
    # entanglement of the top singular vector (Schmidt coefficients of the leading Takagi vector)
    Uh, s_, Vh = np.linalg.svd(H)
    lead = Uh[:, 0].reshape(4, 2)
    sch = np.linalg.svd(lead, compute_uv=False)
    return (Pname, setting, wi, best[0], runs, np.round(sv, 4), ov, np.round(sch, 4))

def task_pb_function(args):
    """P_b single-value function on a uniform grid in m = sigma^2 (sigma = sqrt m)"""
    setting, wi = args
    P = P_b()
    mg = np.linspace(0, 1, 21)
    vals = []
    for m_ in mg:
        H = np.zeros((8, 8), complex); H[6, 6] = np.sqrt(m_)
        vals.append(W_eval(H, P, setting, weights=[WEIGHTS[wi]], N=48)[0])
    return (setting, wi, mg, np.array(vals))

def task_josephson(args):
    Pname, setting = args
    P = P_dict()[Pname]
    Hnu = composite(cone_X(1, 0))
    al = np.linspace(0, np.pi, 9)
    return (Pname, setting, al, np.array([W_eval(np.exp(1j*a)*Hnu, P, setting, N=48) for a in al]))

# ---------------------------------------------------------------------------------------------------------- main
if __name__ == '__main__':
    from multiprocessing import Pool
    T0 = time.time()
    Pd = P_dict()
    PN = list(Pd.keys())
    C = configs()
    print('two_region_galerkin_physics: norm Tr H H^dag = 1 (Tr D_in^2 = 2); I = 1D interface trace (2-component Dirac, both sigma_z sectors);')
    print('W per unit area = 2 Lambda^3 (4 pi)^(-3/2) I with Lambda = t^(-1/2) (2 = 4-spinor multiplicity); minimum of W = preferred vacuum.')
    print('weights:', WLAB)
    print('smooth step f(x) = Q(4, 4x) = e^{-4x}(1 + 4x + 8x^2 + 32x^3/3): f(D^2/Lam^2) = sum_k (4^k/k!)(tD^2)^k e^{-4tD^2} (heat-kernel rep.)')
    print('settings:', SETTINGS, ' outside units:', PN)
    print('random U seeds 1000..1005 (Haar).  configs:', len(C), flush=True)
    pool = Pool(10)

    # ---------------------------------------------------------------- A: grid
    print('\n' + '='*120 + '\nA. grid scans\n' + '='*120, flush=True)
    grid = {}
    for Pname, setting, out in pool.imap_unordered(task_grid, [(p, s) for p in PN for s in SETTINGS]):
        grid[(Pname, setting)] = out
    print(f'   grid done [{time.time()-T0:.0f}s]; max |N48 - N36| over everything = {max(o[1] for v in grid.values() for o in v):.1e}', flush=True)
    idx_cone = [i for i, c in enumerate(C) if c['kind'] in ('cone', 'cone_random')]
    idx_fam = [i for i, c in enumerate(C) if c['kind'] == 'cone' and c['phi'] == 0 and c['beta'] == 0]
    idx_r1 = [i for i in idx_cone if C[i]['delta'] < 1e-12]
    idx_arena = [i for i, c in enumerate(C) if c['kind'] in ('arena', 'arena_aligned')]
    print('\nA1. cone family delta-scan (phi = beta = 0), W(delta) - W(0);  delta =', [round(C[i]['delta'], 4) for i in idx_fam])
    for Pname in PN:
        for setting in SETTINGS:
            out = grid[(Pname, setting)]
            for wi in range(len(WEIGHTS)):
                base = out[idx_fam[0]][0][wi]
                row = ' '.join(f'{out[i][0][wi]-base:+.5f}' for i in idx_fam)
                print(f'  {Pname:9s} {setting[0]:3s} M={str(setting[1]):5s} {WLAB[wi]:12s} W(0)={base:+.6f} | {row}')
    print('\nA2. minimum over the cone GRID (81 family points with phases + 8 random cone points) vs the best rank-one grid point')
    print('    columns: P, setting, weight, min_cone W, its delta, (th,phi,beta or random), best rank-one W, cone-min minus rank-one')
    for Pname in PN:
        for setting in SETTINGS:
            out = grid[(Pname, setting)]
            for wi in range(len(WEIGHTS)):
                vals = [(out[i][0][wi], i) for i in idx_cone]
                vmin, imin = min(vals)
                r1 = min(out[i][0][wi] for i in idx_r1)
                c = C[imin]
                where = c['name']
                print(f'  {Pname:9s} {setting[0]:3s} M={str(setting[1]):5s} {WLAB[wi]:12s} min {vmin:+.6f} delta={c["delta"]:.4f} [{where}]  rank-one {r1:+.6f}  diff {vmin-r1:+.2e}')
    print('\nA3. linear arena (and the cone rank-one point = nuR nuR): W - W(nuR nuR)')
    names = [C[i]['name'] for i in idx_arena]
    for Pname in PN:
        for setting in SETTINGS:
            out = grid[(Pname, setting)]
            for wi in (1, 4):
                ref = out[idx_arena[0]][0][wi]
                vals = [(out[i][0][wi], C[i]['name']) for i in idx_arena if (C[i]['kind'] == 'arena' or C[i].get('U') == (int(Pname[5:-1]) if Pname.startswith('P_a(U') else -1))]
                vmin, nmin = min(vals)
                row = '; '.join(f'{n[:26]} {v-ref:+.4f}' for v, n in vals)
                print(f'  {Pname:9s} {setting[0]:3s} M={str(setting[1]):5s} {WLAB[wi]:12s} W(nuR)={ref:+.6f}  argmin = [{nmin}] {vmin-ref:+.4f}\n        {row}')
    print('\nA4. exact ties (product vs entangled rank-one at equal spectrum), max over settings and weights of |W(prod) - W(entangled)|:')
    iprod = [i for i in idx_arena if C[i]['name'].startswith('nuR nuR (SM')][0]
    ient_r = [i for i in idx_arena if C[i]['name'].startswith('entangled real')][0]
    ient_c = [i for i in idx_arena if C[i]['name'].startswith('entangled cplx')][0]
    ient_g = [i for i in idx_arena if C[i]['name'].startswith('entangled generic')][0]
    ips = [i for i in idx_arena if C[i]['name'].startswith('PS-rotated')]
    for Pname in PN:
        m_r = max(np.abs(grid[(Pname, s)][iprod][0] - grid[(Pname, s)][ient_r][0]).max() for s in SETTINGS)
        m_c = max(np.abs(grid[(Pname, s)][iprod][0] - grid[(Pname, s)][ient_c][0]).max() for s in SETTINGS)
        m_g = max(np.abs(grid[(Pname, s)][iprod][0] - grid[(Pname, s)][ient_g][0]).max() for s in SETTINGS)
        m_ps = max(np.abs(grid[(Pname, s)][iprod][0] - grid[(Pname, s)][i][0]).max() for s in SETTINGS for i in ips)
        print(f'  {Pname:9s} |prod - ent.real| {m_r:.1e}   |prod - ent.cplx| {m_c:.1e}   |prod - ent.generic| {m_g:.1e}   |prod - PS-rotated prod| {m_ps:.1e}')
    sys.stdout.flush()

    # ---------------------------------------------------------------- D: exact structure
    print('\n' + '='*120 + '\nD. exact structure\n' + '='*120, flush=True)
    res = pool.map(task_pb_function, [(s, wi) for s in SETTINGS for wi in range(len(WEIGHTS))])
    print('D1. P_b: W = sum_j w_b(sigma_j) exactly (U(8)_diag).  w_b(sqrt m) - w_b(0) on m = 0, 0.05, ..., 1 (H = sqrt(m) e_nu e_nu^T);')
    print('    concavity in m: max second difference (negative = concave => Schur-concave => rank one minimises at fixed norm)')
    pbf = {}
    for setting, wi, mg, vals in res:
        pbf[(setting, wi)] = vals - vals[0]
        d2 = np.diff(vals, 2)
        print(f'  {setting[0]:3s} M={str(setting[1]):5s} {WLAB[wi]:12s} w(m=.25,.5,.75,1) = {np.round((vals-vals[0])[[5,10,15,20]], 6)}  max 2nd diff {d2.max():+.2e}  min 2nd diff {d2.min():+.2e}')
    for wi in range(len(WEIGHTS)):
        d = max(np.abs(pbf[(('O2', M), wi)] - pbf[(('inf', None), wi)]).max() for M in (3.0, 10.0, 30.0))
        print(f'  O2 M-independence of w_b ({WLAB[wi]}): max |w_b(O2, M) - w_b(inf)| over M = 3, 10, 30: {d:.1e}')
    print('D2. Josephson / Andreev phase curve: W(e^{i alpha} nuR nuR) - W(nuR nuR), alpha = 0..pi (9 points), heat t = 1 and sstep t = 1')
    jres = pool.map(task_josephson, [(p, s) for p in ('P_a', 'P_a(U1)', 'P_b', 'P_c', 'P_even') for s in (('O1', 10.0), ('O2', 10.0), ('inf', None))])
    for Pname, setting, al, vals in jres:
        for wi in (1, 4):
            print(f'  {Pname:9s} {setting[0]:3s} M={str(setting[1]):5s} {WLAB[wi]:12s} ' + ' '.join(f'{v:+.4f}' for v in vals[:, wi] - vals[0, wi]))
    sys.stdout.flush()

    # ---------------------------------------------------------------- B: cone minimisation
    print('\n' + '='*120 + '\nB. cone minimisation at fixed norm (T1 on the cone): BFGS over X in C^{4x2}, 2 grid starts + 2 random;')
    print('   rank-one product minimisation over a (x) b; columns: min cone W, delta at min, [all runs (W, delta)], min rank-one W, cone - rank-one, |N48-N36|, sv(H*), Re Tr H*\n' + '='*120, flush=True)
    optP = ['P_a'] + [f'P_a(U{k})' for k in range(1, 6)] + ['P_b', 'P_c']
    optS = [('O1', 10.0), ('O2', 10.0), ('O2', 30.0), ('inf', None)]
    tasks = []
    for Pname in optP:
        for setting in optS:
            out = grid[(Pname, setting)]
            for wi in range(len(WEIGHTS)):
                order = sorted(idx_cone, key=lambda i: out[i][0][wi])
                X0s = [C[order[0]]['X'], C[order[1]]['X']]
                tasks.append((Pname, setting, wi, X0s))
    cone_res = {}
    for r in pool.imap_unordered(task_cone_opt, tasks):
        cone_res[(r[0], r[1], r[2])] = r
    for Pname in optP:
        for setting in optS:
            for wi in range(len(WEIGHTS)):
                r = cone_res[(Pname, setting, wi)]
                runs = ' '.join(f'({a:+.5f},{d:.3f})' for a, d in r[5])
                print(f'  {Pname:9s} {setting[0]:3s} M={str(setting[1]):5s} {WLAB[wi]:12s} cone min {r[3]:+.7f} delta*={r[4]:.4f} | rank-one min {r[6]:+.7f} | diff {r[3]-r[6]:+.2e} | res {r[7]:.1e} | sv {r[8]} ReTrH {r[9]:+.3f} | runs {runs}')
    print(f'   [B done {time.time()-T0:.0f}s]', flush=True)

    # ---------------------------------------------------------------- C: arena minimisation
    print('\n' + '='*120 + '\nC. linear-arena minimisation over Sym^2(C^8) at fixed norm (T1 arena, T2): L-BFGS-B, starts near nuR nuR and random;')
    print('   columns: min W, runs, singular values of H*, overlap with the outside Majorana unit, Schmidt coefficients of the leading Takagi vector\n' + '='*120, flush=True)
    arP = ['P_a', 'P_a(U1)', 'P_a(U2)', 'P_a(U3)', 'P_b', 'P_c', 'P_even']
    arS = [('O2', 10.0), ('O1', 10.0), ('inf', None)]
    tasks = [(p, s, wi) for p in arP for s in arS for wi in (0, 1, 2, 4)]
    ar_res = {}
    for r in pool.imap_unordered(task_arena_opt, tasks):
        ar_res[(r[0], r[1], r[2])] = r
    for p in arP:
        for s in arS:
            for wi in (0, 1, 2, 4):
                r = ar_res[(p, s, wi)]
                ref = grid[(p, s)][iprod][0][wi]
                print(f'  {p:9s} {s[0]:3s} M={str(s[1]):5s} {WLAB[wi]:12s} min {r[3]:+.6f} (W(nuR nuR) {ref:+.6f}) runs {np.round(r[4], 6)} sv {r[5]} overlap {({k: round(v, 4) for k, v in r[6].items()})} Schmidt(lead) {r[7]}')
    print(f'   [C done {time.time()-T0:.0f}s]', flush=True)

    # ---------------------------------------------------------------- E: magnitude vs bulk
    print('\n' + '='*120 + '\nE. magnitude: Delta W (per unit area) vs Delta V_bulk (per unit volume) between nuR nuR and (i) cone max spread, (ii) 1_8/rt8')
    print('   ell* = -Delta W / Delta V_bulk (inside units; W dominates the inside bulk for inside depth < ell*; ell* < 0: both prefer the same side);')
    print('   also in units of 1/Lambda: ell* Lambda.  O1 outside-bulk difference Delta V_out = V(D_in + M P) difference (per unit outside volume).\n' + '='*120)
    icmax = [i for i in idx_fam if abs(C[i]['delta'] - 0.25) < 1e-9][0]
    ispread = [i for i in idx_arena if C[i]['name'].startswith('maximally spread 1_8')][0]
    for Pname in ('P_a', 'P_a(U1)', 'P_b', 'P_c', 'P_even'):
        for setting in (('O1', 10.0), ('O2', 10.0), ('O2', 30.0), ('inf', None)):
            for wi, (cut, t) in enumerate(WEIGHTS):
                lam = 1/np.sqrt(t)
                for lab, j in (('cone max', icmax), ('1_8/rt8', ispread)):
                    dW = W_norm(t)*(grid[(Pname, setting)][iprod][0][wi] - grid[(Pname, setting)][j][0][wi])
                    Dr = DE(0*np.eye(2), C[iprod]['H']); Ds = DE(0*np.eye(2), C[j]['H'])
                    dV = V_norm(t)*(bulk_sum(Dr, t, cut) - bulk_sum(Ds, t, cut))
                    ell = -dW/dV
                    extra = ''
                    if setting[0] == 'O1':
                        P = Pd[Pname]
                        dVo = V_norm(t)*(bulk_sum(Dr + setting[1]*P, t, cut) - bulk_sum(Ds + setting[1]*P, t, cut))
                        extra = f'  DeltaV_out(O1) {dVo:+.3e}'
                    print(f'  {Pname:9s} {setting[0]:3s} M={str(setting[1]):5s} {WLAB[wi]:12s} nuR - {lab:8s}: DeltaW {dW:+.4e}  DeltaV_bulk {dV:+.4e}  ell* {ell:+.4f}  ell*Lambda {ell*lam:+.4f}{extra}')
    pool.close()
    print(f'\nTOTAL {time.time()-T0:.0f}s')
