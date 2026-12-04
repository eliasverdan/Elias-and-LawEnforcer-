"""Scoping SQO, computation 2 (record engine, read-only): how fast does the benchmark's perfect square deform under
the record's own one-loop beta functions at H_b's start?

Engine: Test WR's wr_lib (imports Test BS's extended engine 'bsx'); nothing outside this folder is written.
Beta (glw_lib.FastBeta): 16 pi^2 dc/dt = 1/2 Gm(c,c) + 3/2 g^2 g^2 T - prod(y) F + (deg . gamma) c.
Each piece is evaluated at H_b's boundary c0 (square + the PQ-charged part a b) and projected on the norm-only
quartics by a least-squares fit over field points with independent random directions in A (= R + L + sextet), F, S
(the L2 projection on functions of the three norms = the average over the three spheres).  What the fit leaves is the
direction-dependent ("shape") part.  Then the same for the integrated flow from Lambda_b by dt e-folds.
py -3.11 working/sqo_beta.py > working/sqo_beta_output.txt"""
import sys, os, math, json, time, pathlib
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
sys.path.insert(0, str(NOTES / 'weight_region_wr_2026-11-27' / 'working'))
import numpy as np                                   # noqa: E402
from scipy.integrate import solve_ivp                # noqa: E402
import wr_lib as W                                   # noqa: E402 (read-only)

K16 = 16 * math.pi ** 2
t0 = time.time()


def log(*a):
    print(f'[{time.time() - t0:7.1f}s]', *a, flush=True)


R = W.load_engine(); W.setting()
S = R.S; C = S.C; B = S.M.B; FB = R.hs.FB; K = S.K
log(f'engine loaded: K = {K} quartics, field dimension {C.n}, load {R.load_sec:.0f} s')
fb = W.boundary(W.BASE, W.X_HB)
c0 = np.array(W.E4.c0_of(R, fb), float)
su = R.ev.up(W.HE.ST, fb['y'], fb['s'])
tb = math.log(W.LB_B)
v = su.sol(tb)
log('Lambda_b', W.LB_B, ' up-run admissible to ln mu =', su.t_ok, ' (ln Lambda_b =', tb, ')')
log('couplings at Lambda_b: g4, gL, gR =', [float(x) for x in v[:3]], ' Yukawas (f, y, s) x 3 families =',
    [float(x) for x in v[3:]])

mA = C.mask('R') | C.mask('L') | C.mask('X'); mF = C.mask('P'); mS = C.mask('S')
dims = (int(mA.sum()), int(mF.sum()), int(mS.sum()))
log('real dimensions A, F, S =', dims, ' sub-blocks R, L, X =', int(C.mask('R').sum()), int(C.mask('L').sum()),
    int(C.mask('X').sum()))

# ---------------------------------------------------------------- field points and the invariants at them
rng = np.random.default_rng(20261130)
tv = time.time(); B.val(rng.normal(size=C.n)); dtv = time.time() - tv
M = int(min(6000, max(1500, 240.0 / max(dtv, 1e-4))))
log(f'one Basis.val call {dtv * 1e3:.1f} ms; using M = {M} points')
pts = np.zeros((M, C.n)); nrm = np.zeros((M, 3))
for i in range(M):
    p = np.zeros(C.n)
    for j, m in enumerate((mA, mF, mS)):
        x = rng.normal(size=int(m.sum())); x /= np.linalg.norm(x)
        r2 = rng.uniform(0.2, 1.8)                    # squared norm of the block
        p[m] = math.sqrt(r2) * x; nrm[i, j] = r2
    pts[i] = p
CACHE = HERE / 'sqo_val_cache.npz'
VAL = None
if CACHE.exists():
    _z = np.load(CACHE)
    if _z['pts'].shape == pts.shape and np.allclose(_z['pts'], pts) and _z['VAL'].shape == (M, K):
        VAL = _z['VAL']; log('invariants loaded from the cache')
if VAL is None:
    VAL = np.array([B.val(p) for p in pts])          # (M, K)
    np.savez_compressed(CACHE, pts=pts, VAL=VAL); log('invariants evaluated')
CHG = np.zeros(K, bool); CHG[W.NN:W.HE.KTOT] = True  # the record's PQ-charged block (83..190)
if W.BE.IXQ:
    CHG[np.asarray(W.BE.IXQ, int)] = True            # the PQ-charged sextet entries of the extended basis
log(f'PQ-charged entries: {int(CHG.sum())} of {K} (record block {W.HE.KTOT - W.NN}, sextet {len(W.BE.IXQ)})')
nA, nF, nS = nrm.T
X6 = np.stack([nA * nA, nF * nF, nS * nS, 2 * nA * nF, 2 * nA * nS, 2 * nF * nS], axis=1) / 4.0
NAMES6 = ('lA', 'pF', 'pS', 'kAF', 'kAS', 'kFS')
# sub-block norms inside A, for the split of the shape part
nR = (pts[:, C.mask('R')] ** 2).sum(1); nL = (pts[:, C.mask('L')] ** 2).sum(1); nX = (pts[:, C.mask('X')] ** 2).sum(1)


def project(cvec):
    """norm-only part (6 numbers, in the units of lambda_N, pF, pS, k's) and the shape remainder of a quartic."""
    y = VAL @ cvec
    co, *_ = np.linalg.lstsq(X6, y, rcond=None)
    res = y - X6 @ co
    # bootstrap error of the six numbers
    bs = []
    for _ in range(40):
        idx = rng.integers(0, M, M)
        cb, *_ = np.linalg.lstsq(X6[idx], y[idx], rcond=None); bs.append(cb)
    return co, np.std(bs, axis=0), res


ysq = VAL @ c0
co0, er0, res0 = project(c0)
log('control: the boundary itself projected on the norms:', dict(zip(NAMES6, [float(f'{x:.6f}') for x in co0])),
    ' rms remainder / rms V =', float(np.sqrt((res0 ** 2).mean()) / np.sqrt((ysq ** 2).mean())),
    '(the remainder is the PQ-charged part a b)')
csq = np.array(R.c0_L1(1.0, 0.3, 0.9, 1.0, 1.0, 1.0), float)       # the square alone (neutral expansions)
csq_clean = c0.copy(); csq_clean[CHG] = 0.0
cosq, _, ressq = project(csq_clean)
log('control: neutral part of c0 projected:', dict(zip(NAMES6, [float(f'{x:.8f}') for x in cosq])),
    ' rms remainder / rms V =', float(np.sqrt((ressq ** 2).mean()) / np.sqrt((ysq ** 2).mean())))
charged = c0 - csq_clean
log('PQ-charged part of the boundary: nonzero entries', {int(i): float(charged[i]) for i in np.nonzero(charged)[0]},
    ' rms over the points / rms V =', float(np.sqrt(((VAL @ charged) ** 2).mean()) / np.sqrt((ysq ** 2).mean())))


def rates(co_beta, g6):
    lA, pF, pS, kAF, kAS, kFS = g6
    bA, bF, bS, bAF, bAS, bFS = co_beta
    return dict(sAF=(kAF / math.sqrt(lA * pF)) * (bAF / kAF - 0.5 * bA / lA - 0.5 * bF / pF),
                sAS=(kAS / math.sqrt(lA * pS)) * (bAS / kAS - 0.5 * bA / lA - 0.5 * bS / pS),
                sFS=(kFS / math.sqrt(pF * pS)) * (bFS / kFS - 0.5 * bF / pF - 0.5 * bS / pS),
                dln_lN=bA / lA, dln_pF_over_lN=bF / pF - bA / lA, dln_pS_over_lN=bS / pS - bA / lA)


def pieces(c, vv):
    g2 = vv[:3] ** 2
    Y = vv[3:3 + 3 * FB.ns].reshape(3, FB.ns)
    sc = 0.5 * ((FB.G2 @ c).reshape(K, K) @ c) / K16
    ga = ((1.5 * g2[FB.Ti1] * g2[FB.Ti2]) @ FB.Tarr) / K16
    wF = np.prod(Y[:, FB.Fidx], axis=2).sum(axis=0)
    yu = -(wF @ FB.Farr) / K16
    gam = FB.Y2m @ (Y ** 2).sum(axis=0) - 3.0 * (FB.C2m @ g2)
    wf_g = ((FB.deg @ (-3.0 * (FB.C2m @ g2))) * c) / K16
    wf_y = ((FB.deg @ (FB.Y2m @ (Y ** 2).sum(axis=0))) * c) / K16
    tot = FB.beta(c, vv)
    assert np.abs(sc + ga + yu + wf_g + wf_y - tot).max() < 1e-10 * max(1.0, np.abs(tot).max())
    return dict(scalar=sc, gauge_g4=ga, yukawa_y4=yu, wavefn_gauge=wf_g, wavefn_yukawa=wf_y, total=tot)


g6 = (1.0, 0.3, 0.9, math.sqrt(0.3), math.sqrt(0.9), math.sqrt(0.27))
rmsV = float(np.sqrt((ysq ** 2).mean()))
out = dict(M=M, dims=dims, couplings=[float(x) for x in v], pieces={})
print('\n=== one-loop beta at H_b\'s boundary, per e-fold towards the ultraviolet (t = ln mu) ===')
print('piece            d sAF/dt     d sAS/dt     d sFS/dt     dln lN     dln(pF/lN)  dln(pS/lN)  shape rms/rms V   (R,L,X split share)')
for nm, bvec in pieces(c0, v).items():
    co, er, res = project(bvec)
    r = rates(co, g6)
    # error on the portal rates from the bootstrap spread of the six numbers (linear, uncorrelated estimate)
    shape = float(np.sqrt((res ** 2).mean()) / rmsV)
    # how much of the shape part is a mere R / L / X imbalance inside A (quadratic in the sub-norms)?
    Xs = np.stack([nR * nR, nL * nL, nX * nX, nR * nL, nR * nX, nL * nX, nR * nF, nL * nF, nX * nF, nR * nS, nL * nS, nX * nS,
                   nF * nF, nS * nS, nF * nS], axis=1)
    cs, *_ = np.linalg.lstsq(Xs, VAL @ bvec, rcond=None)
    res2 = VAL @ bvec - Xs @ cs
    split = 1.0 - float((res2 ** 2).mean() / max((res ** 2).mean(), 1e-300))
    print(f'{nm:15s} {r["sAF"]:+.4e}  {r["sAS"]:+.4e}  {r["sFS"]:+.4e}  {r["dln_lN"]:+.4f}   {r["dln_pF_over_lN"]:+.4f}     '
          f'{r["dln_pS_over_lN"]:+.4f}     {shape:.4e}        {split:.2f}')
    out['pieces'][nm] = dict(coeffs=dict(zip(NAMES6, map(float, co))), coeff_err=dict(zip(NAMES6, map(float, er))),
                             rates={k: float(x) for k, x in r.items()}, shape_rms_over_rmsV=shape, sublock_share=split)
print('(shape rms/rms V: rms over the sampled points of the part of the beta function that is NOT a function of the three')
print(' norms, in units of the rms of the boundary quartic itself; the PQ-charged part of the beta function is included.')
print(' bootstrap errors of the fitted coefficients are in sqo_beta.json.)')
# the same with the PQ-charged part of the boundary removed (the pure square), for comparison with the toy
print('\n=== the same for the pure square (PQ-charged part set to zero) ===')
for nm, bvec in pieces(csq_clean, v).items():
    co, er, res = project(bvec); r = rates(co, g6)
    shape = float(np.sqrt((res ** 2).mean()) / rmsV)
    print(f'{nm:15s} {r["sAF"]:+.4e}  {r["sAS"]:+.4e}  {r["sFS"]:+.4e}  {r["dln_lN"]:+.4f}   {r["dln_pF_over_lN"]:+.4f}     '
          f'{r["dln_pS_over_lN"]:+.4f}     {shape:.4e}')
    out['pieces']['sq_' + nm] = dict(rates={k: float(x) for k, x in r.items()}, shape_rms_over_rmsV=shape)

# ---------------------------------------------------------------- integrated flow from the exact boundary
print('\n=== integrated one-loop flow from H_b\'s boundary at Lambda_b (dt in e-folds; + is towards the ultraviolet) ===')
print('   dt      lambda_N    pF/lN     pS/lN     sAF       sAS       sFS      shape rms / rms V(t)   neutral shape only')
out['flow'] = []
t_top = min(su.t_ok, float(su.sol.t_max) if hasattr(su.sol, 't_max') else su.t_ok)
for dt in (-1.0, -0.5, -0.3, -0.2, -0.1, -0.05, 0.05, 0.1, 0.2):
    if tb + dt > t_top - 1e-6:
        print(f'  {dt:+.2f}   (above the up-run\'s range, ln mu max {t_top:.3f})'); continue
    sol = solve_ivp(lambda t, c: FB.beta(c, su.sol(t)), (tb, tb + dt), c0, method='RK45', rtol=1e-9, atol=1e-13)
    if sol.status != 0 or not np.isfinite(sol.y[:, -1]).all():
        print(f'  {dt:+.2f}   integration failed (pole)'); continue
    ct = sol.y[:, -1]
    co, er, res = project(ct)
    lA, pF, pS, kAF, kAS, kFS = co
    yv = VAL @ ct
    cn = ct.copy(); cn[CHG] = 0.0                    # neutral-only remainder (PQ-charged components dropped)
    con, _, resn = project(cn)
    row = dict(dt=dt, lN=float(lA), pF_over_lN=float(pF / lA), pS_over_lN=float(pS / lA),
               sAF=float(kAF / math.sqrt(lA * pF)), sAS=float(kAS / math.sqrt(lA * pS)), sFS=float(kFS / math.sqrt(pF * pS)),
               shape=float(np.sqrt((res ** 2).mean()) / np.sqrt((yv ** 2).mean())),
               shape_neutral=float(np.sqrt((resn ** 2).mean()) / np.sqrt((yv ** 2).mean())))
    out['flow'].append(row)
    print(f'  {dt:+.2f}   {row["lN"]:8.4f}   {row["pF_over_lN"]:.5f}   {row["pS_over_lN"]:.5f}   {row["sAF"]:.5f}   {row["sAS"]:.5f}   '
          f'{row["sFS"]:.5f}        {row["shape"]:.4e}            {row["shape_neutral"]:.4e}')
print('(at dt = 0: sAF = sAS = sFS = 1, shape = the PQ-charged part only, neutral shape = 0)')
print('(neutral shape only: the PQ-charged entries dropped)')
(HERE / 'sqo_beta.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
log('done')
