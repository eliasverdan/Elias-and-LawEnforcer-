"""Scoping SQO, computation 5 (record engine, read-only): candidate W run for real.
A FEATURELESS square lambda_0 (n_A + n_F + n_S)^2 / 4 (weights 1, 1, 1; sextet inside A; no PQ-charged part) is placed
T e-folds above H_b's Lambda_b and run down with the record's full one-loop beta functions (H_b's gauge and Yukawa
up-run).  What arrives at Lambda_b: lambda_N, the weights, the portals, the sextet's weight, the shape remainder.
Uses the invariants cached by sqo_beta.py (working/sqo_val_cache.npz).
py -3.11 -B working/sqo_w.py > working/sqo_w_output.txt"""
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

t00 = time.time()
R = W.load_engine(); W.setting()
S = R.S; C = S.C; FB = R.hs.FB; K = S.K
fb = W.boundary(W.BASE, W.X_HB)
su = R.ev.up(W.HE.ST, fb['y'], fb['s'])
tb = math.log(W.LB_B)
print(f'engine loaded ({time.time() - t00:.0f} s); up-run admissible to {su.t_ok - tb:.3f} e-folds above Lambda_b')
z = np.load(HERE / 'sqo_val_cache.npz'); pts = z['pts']; VAL = z['VAL']
assert VAL.shape[1] == K
mD = C.mask('R') | C.mask('L'); mX = C.mask('X'); mF = C.mask('P'); mS = C.mask('S')
nD = (pts[:, mD] ** 2).sum(1); nX = (pts[:, mX] ** 2).sum(1); nF = (pts[:, mF] ** 2).sum(1); nS = (pts[:, mS] ** 2).sum(1)
# four norms: D = Delta_R + Delta_L, X = sextet, F, S  ->  10 quadratic monomials, units of lambda_N (V = p n n / 4)
X10 = np.stack([nD * nD, nX * nX, nF * nF, nS * nS, 2 * nD * nX, 2 * nD * nF, 2 * nD * nS, 2 * nX * nF, 2 * nX * nS,
                2 * nF * nS], axis=1) / 4.0
CHG = np.zeros(K, bool); CHG[W.NN:W.HE.KTOT] = True
if W.BE.IXQ:
    CHG[np.asarray(W.BE.IXQ, int)] = True


def read(c):
    y = VAL @ c
    co, *_ = np.linalg.lstsq(X10, y, rcond=None)
    res = y - X10 @ co
    pD, pX, pF, pS, kDX, kDF, kDS, kXF, kXS, kFS = co
    return dict(lN=pD, x2=pX / pD, pF=pF / pD, pS=pS / pD, sDX=kDX / math.sqrt(pD * pX), sDF=kDF / math.sqrt(pD * pF),
                sDS=kDS / math.sqrt(pD * pS), sXF=kXF / math.sqrt(pX * pF), sXS=kXS / math.sqrt(pX * pS),
                sFS=kFS / math.sqrt(pF * pS), shape=float(np.sqrt((res ** 2).mean()) / np.sqrt((y ** 2).mean())))


print('\ncouplings along the up-run (which one limits it?):')
print('   T      g4^2     gL^2     f3       y3       s3')
for T in (0.0, 0.5, 1.0, 2.0, 2.5, 2.9, 3.05):
    if tb + T >= su.t_ok:
        continue
    v = su.sol(tb + T)
    print(f'  {T:4.2f}   {v[0] ** 2:.4f}   {v[1] ** 2:.4f}   {v[9]:.4f}   {v[10]:.4f}   {v[11]:.5f}')

print('\nfeatureless square lambda_0 at Lambda_b e^T, run down to Lambda_b (D = Delta_R + Delta_L, X = sextet):')
print('   T    lambda_0 | lambda_N   pF/lN    pS/lN    x^2=pX/lN |  sDF      sDS      sFS      sDX      sXF      sXS   | shape rms/rms V')
out = []
for T in (0.3, 1.0, 2.0, 2.9, 3.05):
    if tb + T >= su.t_ok:
        print(f'  {T:4.2f}  above the up-run\'s range'); continue
    for l0 in (1.0, 5.0, 30.0):
        c_top = np.array(R.c0_L1(l0, l0, l0, 1.0, 1.0, 1.0), float); c_top[CHG] = 0.0
        sol = solve_ivp(lambda t, c: FB.beta(c, su.sol(t)), (tb + T, tb), c_top, method='LSODA', rtol=1e-9, atol=1e-13)
        if sol.status != 0 or not np.isfinite(sol.y[:, -1]).all():
            print(f'  {T:4.2f}  {l0:6.1f}  integration failed'); continue
        r = read(sol.y[:, -1]); r.update(T=T, l0=l0); out.append(r)
        print(f'  {T:4.2f}  {l0:6.1f}  | {r["lN"]:7.4f}   {r["pF"]:.4f}   {r["pS"]:.4f}   {r["x2"]:.4f}    | {r["sDF"]:.4f}   {r["sDS"]:.4f}   '
              f'{r["sFS"]:.4f}   {r["sDX"]:.4f}   {r["sXF"]:.4f}   {r["sXS"]:.4f} | {r["shape"]:.3e}')
ctl = read(np.array(W.E4.c0_of(R, fb), float))
print('control, H_b\'s own boundary read the same way:', {k: round(float(v), 6) for k, v in ctl.items()})
(HERE / 'sqo_w.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
print(f'done ({time.time() - t00:.0f} s)')
