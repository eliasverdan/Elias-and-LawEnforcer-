_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, time, math, pathlib, pickle
sys.dont_write_bytecode = True
GLM = pathlib.Path(str(_REPO / "code/studies/gl_mechanisms_2026-11-06"))
sys.path.insert(0, str(GLM / 'glhs'))
import numpy as np
import glhs_lib as G
hs = G.HS(); ev = G.Evaluator(hs); st = G.Setting(0.2, 'H')
LB = 3e15; cfg = (1.0, 1.0)
t0 = time.time()
mp = G.build_map(ev, st, [(LB, cfg)])
print('map', time.time() - t0, flush=True)
pickle.dump(mp, open('ne_map_B1.pkl', 'wb'))
# imaginary parts of the blocks themselves vs eigenvectors
im_blocks = 0.0; im_vec = 0.0
for (y, s) in ((0.5, 0.003), (1.4, 0.006), (0.2, 1.6), (1.85, 0.05), (0.8, 0.9)):
    r = ev.at(st, LB, cfg, y, s, want_gw=False)
    if not r['adm']: continue
    bl = r['bl']
    im_blocks = max(im_blocks, float(np.abs(bl['Mu'].imag).max()), float(np.abs(bl['Md'].imag).max()))
    im_vec = max(im_vec, float(np.abs(bl['u0'].imag).max()), float(np.abs(bl['d0'].imag).max()))
print('imag of blocks', im_blocks, 'imag of GL-H eigenvectors', im_vec, flush=True)
