"""Check VC: feasibility only, before the protocol is frozen. Computes no label quantity (no bounce, no envelope, no
depth of any point); it times the engine calls a full-subspace potential would need and lists the objects involved.

 - the field dimension, the doublet block (the 16 real components that carry the tuned mass m_t^2), the D5 direction
   and its mirror, K1's light direction r and its doublet weight;
 - the wall time of one quartic Hessian B.hess(phi), one vector mass matrix and the fermion blocks at a random point;
 - Check BV's tuned one-loop values (s0, m_t^2) at x = 0.5, 1, 2 (out/bv_run_K1.json), for the later runs.

Usage: py -3.11 vc_feasibility.py    Output: stdout only.
"""
import json
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
RIW = HERE.parents[1] / 'rg_improved_matching_ri_2026-11-23' / 'working'
sys.path.insert(0, str(RIW))
import numpy as np   # noqa: E402

t0 = time.time()
import ri_common as RC   # noqa: E402  (Check RI's set-up, read-only: the engine, K1, couplings at any scale)

print(f'set-up {time.time() - t0:.0f} s', flush=True)
S, C, hs = RC.S, RC.C, RC.hs
N = C.n
DOUB = list(hs.H.DOUB)
print(f'field dimension N = {N}; blocks (offsets) {getattr(C, "off", None)}; doublet block {len(DOUB)} components: '
      f'{DOUB}', flush=True)
n = np.array(S.nD5, float); n /= np.linalg.norm(n)
r = RC.RDIR
print(f'|n| 1; n in the doublet block {np.sum(n[DOUB] ** 2):.3e}; r doublet weight {np.sum(r[DOUB] ** 2):.12f}; '
      f'n.r {n @ r:.2e}', flush=True)
names = [a for a in dir(S) if 'D5' in a or a in ('sp', 'special', 'starts')]
print('S attributes with D5 or starts:', names, flush=True)
for a in names:
    v = getattr(S, a)
    if isinstance(v, dict):
        print(f'  S.{a} keys: {list(v.keys())[:20]}', flush=True)
B = S.M.B
rng = np.random.default_rng(1)
phi = np.zeros(N); phi[DOUB] = rng.normal(size=len(DOUB)); phi += 2.0 * n
t1 = time.time(); Hb = np.array(B.hess(phi)); t2 = time.time()
print(f'B.hess(phi): shape {Hb.shape}, {t2 - t1:.2f} s', flush=True)
t1 = time.time(); vb = B.val(phi); t2 = time.time()
print(f'B.val(phi): length {len(vb)}, {t2 - t1:.3f} s', flush=True)
c0, g0, fam0 = RC.couplings(0.0)
gg = {0: g0['4'], 1: g0['L'], 2: g0['R']}
t1 = time.time(); Mv = C.mass2(phi, gg); t2 = time.time()
print(f'C.mass2(phi): shape {Mv.shape}, {t2 - t1:.4f} s', flush=True)
t1 = time.time()
MF = [sum(cpf[k] * S.M.ys[k](phi) for k in S.names) for cpf in fam0]
t2 = time.time()
print(f'fermion blocks: {len(MF)} of shape {MF[0].shape}, {t2 - t1:.4f} s', flush=True)
t1 = time.time(); Ms = np.tensordot(c0, Hb, axes=1); w = np.linalg.eigvalsh(Ms); t2 = time.time()
print(f'contract + eigvalsh ({N} x {N}): {t2 - t1:.4f} s', flush=True)
bv = json.loads((RC.BVW / 'out' / 'bv_run_K1.json').read_text(encoding='utf-8'))
for row in bv['scales']:
    o = row.get('one', {})
    print(f"BV x = {row['x']}: one loop s0 {o.get('s0')}, mt2 {o.get('mt2')}; keys {sorted(o.keys())[:12]}", flush=True)
RC.EN.restore_setting()
print(f'done {time.time() - t0:.0f} s', flush=True)
