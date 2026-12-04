"""Referee A, step 1 (the only engine load): dump what the offline referee scripts need.
Loads the record engine through Test WR's wr_lib exactly as sqo_beta.py does (read-only), then writes ONE npz to the
path given on the command line (kept OUTSIDE the repository: about 80 MB with the scalar structure constants):
  - FastBeta's arrays (G2, Tarr, Ti1, Ti2, Farr, Fidx, Y2m, C2m, deg), names, groups;
  - H_b's boundary c0, the norm expansions A2, F2, S2, AF, AS, FS, the PQ-charged mask;
  - the gauge + Yukawa up-run on a fine grid from m_R to the evaluator's top scale;
  - the block masks;
  - the invariants at the REFEREE's OWN field points (the author's cache is not read):
      design 5: independent norms and directions for R, L, X, P, S (five blocks)      -> exact treatment of the split
      design 3: the author's design (A = R + L + X one sphere; F; S) with another seed -> shows the sampling noise
  - a text description of the PQ-charged entries that are non-zero at H_b (which contraction b84, b86 are).
py -3.11 -B ref_dump.py <out.npz> [M5] [M3]"""
import sys, os, math, time, pathlib, json
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
sys.path.insert(0, str(NOTES / 'weight_region_wr_2026-11-27' / 'working'))
import numpy as np                                   # noqa: E402
import wr_lib as W                                   # noqa: E402 (read-only)

OUTF = pathlib.Path(sys.argv[1])
M5 = int(sys.argv[2]) if len(sys.argv) > 2 else 1300
M3 = int(sys.argv[3]) if len(sys.argv) > 3 else 700
t0 = time.time()


def log(*a):
    print(f'[{time.time() - t0:7.1f}s]', *a, flush=True)


R = W.load_engine(); W.setting()
S = R.S; C = S.C; B = S.M.B; FB = R.hs.FB; K = S.K
log(f'engine loaded: K = {K}, field dimension {C.n}')
fb = W.boundary(W.BASE, W.X_HB)
c0 = np.array(W.E4.c0_of(R, fb), float)
su = R.ev.up(W.HE.ST, fb['y'], fb['s'])
tb = math.log(W.LB_B)
t_lo = float(su.sol.t_min) if hasattr(su.sol, 't_min') else float(su.t[0])
t_hi = float(su.t_ok)
tg = np.linspace(t_lo, t_hi, 6001)
vg = np.array([su.sol(t) for t in tg])
log('up-run range ln mu', t_lo, t_hi, ' ln Lambda_b', tb, ' Ltop of the evaluator', getattr(R.ev, 'Ltop', None),
    ' blew', getattr(su, 'blew', None), ' max coupling', getattr(su, 'maxcoupling', None))
log('v(Lambda_b) =', [float(x) for x in su.sol(tb)])
masks = {nm: C.mask(nm) for nm in ('R', 'L', 'X', 'P', 'S')}
log('block dimensions', {k: int(m.sum()) for k, m in masks.items()})
CHG = np.zeros(K, bool); CHG[W.NN:W.HE.KTOT] = True
if W.BE.IXQ:
    CHG[np.asarray(W.BE.IXQ, int)] = True
log('NN, KTOT, len IXQ, len IXX =', W.NN, W.HE.KTOT, len(W.BE.IXQ), len(W.BE.IXX) if W.BE.IXX is not None else None)

# which contractions are the non-zero PQ-charged entries of H_b's boundary?
terms = B.terms
desc = {}
for i in np.nonzero(c0 * CHG)[0]:
    try:
        desc[int(i)] = repr(terms[int(i)])[:600]
    except Exception as e:                           # noqa: BLE001
        desc[int(i)] = 'no repr: %r' % (e,)
    log('charged entry', int(i), 'c0 =', float(c0[i]), '|', desc[int(i)][:300])
for nm in ('names', 'groups'):
    log(nm, getattr(S, nm, None))
log('C2 keys', sorted(S.C2.items(), key=str)[:40])
log('Y2 keys', sorted(S.Y2.items(), key=str)[:40])

rng = np.random.default_rng(909091)
# design 5
order5 = ('R', 'L', 'X', 'P', 'S')
pts5 = np.zeros((M5, C.n)); n5 = np.zeros((M5, 5))
for i in range(M5):
    for j, nm in enumerate(order5):
        m = masks[nm]; x = rng.normal(size=int(m.sum())); x /= np.linalg.norm(x)
        r2 = rng.uniform(0.2, 1.8); pts5[i, m] = math.sqrt(r2) * x; n5[i, j] = r2
# design 3 (the author's, another seed)
mA = masks['R'] | masks['L'] | masks['X']
pts3 = np.zeros((M3, C.n)); n3 = np.zeros((M3, 3))
for i in range(M3):
    for j, m in enumerate((mA, masks['P'], masks['S'])):
        x = rng.normal(size=int(m.sum())); x /= np.linalg.norm(x)
        r2 = rng.uniform(0.2, 1.8); pts3[i, m] = math.sqrt(r2) * x; n3[i, j] = r2
tv = time.time()
VAL5 = np.array([B.val(p) for p in pts5]); log(f'design 5: {M5} points evaluated ({time.time() - tv:.0f} s)')
tv = time.time()
VAL3 = np.array([B.val(p) for p in pts3]); log(f'design 3: {M3} points evaluated ({time.time() - tv:.0f} s)')

np.savez_compressed(
    OUTF, K=K, n=C.n, G2=FB.G2, Tarr=FB.Tarr, Ti1=FB.Ti1, Ti2=FB.Ti2, Farr=FB.Farr, Fidx=FB.Fidx, Y2m=FB.Y2m, C2m=FB.C2m,
    deg=FB.deg, ns=FB.ns, c0=c0, A2=np.asarray(R.A2), F2=np.asarray(R.F2), S2=np.asarray(R.S2), AF=np.asarray(R.AF),
    AS=np.asarray(R.AS), FS=np.asarray(R.FS), CHG=CHG, tb=tb, t_lo=t_lo, t_hi=t_hi, tg=tg, vg=vg,
    mR=masks['R'], mL=masks['L'], mX=masks['X'], mP=masks['P'], mS=masks['S'],
    pts5=pts5, n5=n5, VAL5=VAL5, pts3=pts3, n3=n3, VAL3=VAL3,
    meta=json.dumps(dict(names=[str(x) for x in FB.names], groups=[str(x) for x in S.groups], desc=desc,
                         LB_B=W.LB_B, MR=float(W.BE.MR) if hasattr(W.BE, 'MR') else None, M5=M5, M3=M3,
                         v_Lb=[float(x) for x in su.sol(tb)], Ltop=float(getattr(R.ev, 'Ltop', float('nan'))))))
log('written', str(OUTF), f'{OUTF.stat().st_size / 1e6:.1f} MB')
