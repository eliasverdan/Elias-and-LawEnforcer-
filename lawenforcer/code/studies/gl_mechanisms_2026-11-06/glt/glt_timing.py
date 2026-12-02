"""GL-T pre-freeze timing (machinery only). Point NE = (Lambda_b 3e15 GeV, case (0.2, H)): outside every GL-T scan
point (the scan lies below 1.75e15 GeV) and outside the case list. Prints timings only; nothing decisive."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
t0 = time.time()
import glt_lib as T
G, L, gr = T.G, T.L, T.gr
print(f'import {time.time() - t0:.1f} s; glh_lib from {pathlib.Path(L.__file__).name}', flush=True)
t0 = time.time(); hs = G.HS(); print(f'HS() {time.time() - t0:.1f} s', flush=True)
ev = G.Evaluator(hs)
st = G.Setting(0.2, 'H', label='m_R')
Lb = 3e15; B1 = (1.0, 1.0)
for (y, s) in ((0.6, 0.3), (0.65, 0.31), (1.0, 0.05)):
    t0 = time.time(); r = ev.at(st, Lb, B1, y, s, want_gw=False); t1 = time.time() - t0
    t0 = time.time(); r = ev.at(st, Lb * 0.9, B1, y, s, want_gw=False); t2 = time.time() - t0
    print(f'at (y {y}, s {s}): first (up+down) {t1:.2f} s; second Lb (down only) {t2:.2f} s; adm {r["adm"]}', flush=True)
S = hs.S
c = r['c_m']
t0 = time.time(); Hm = np.array(S.M.B.hess(S.nD5)); print(f'B.hess {time.time() - t0:.2f} s shape {Hm.shape}', flush=True)
t0 = time.time(); ff, fv = gr.flat_first(S, c, nrand=6); print(f'flat_first (nrand 6) {time.time() - t0:.1f} s; minV {ff["minV"]:.4e} isD5 {ff["isD5"]}', flush=True)
del fv
t0 = time.time(); bl = hs.blocks(c); print(f'blocks {time.time() - t0:.3f} s', flush=True)
t0 = time.time(); A, B, parts = S.cw_AB(c, *hs.unpack(r['su'].sol(math.log(st.mend)))); print(f'cw_AB {time.time() - t0:.3f} s', flush=True)
print('done', flush=True)
