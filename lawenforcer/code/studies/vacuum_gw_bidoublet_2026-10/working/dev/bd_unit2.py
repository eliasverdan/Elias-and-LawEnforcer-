"""Code test after the batch speed-up: batch vs single, gradients, L symmetry, timing (t = 0 tensors, random points)."""
import os, sys, time, pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '6')
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import bd_common as BC
import numpy as np
import gw_common as GC
E = BC.setup()
lam0 = E['lam_spec'] + 1.07*E['lam_X']
L = BC.Lmat(lam0)
print('L asymmetry max|L - L^T|/max|L|', float(np.max(np.abs(L - L.T))/np.max(np.abs(L))), flush=True)
rng = np.random.default_rng(5)
for M2 in (None, BC.M2_of(np.array([-3e-3, 2e-3, 1e-2]))):
    pot = BC.Pot80(lam0, E['Y0'], E['g0'], np.log(0.3), E['Y0'], M2=M2)
    X = rng.normal(size=(80, 20))*0.15
    X[:, -1] *= 6.0
    Vb, Gb = pot.batch(X)
    ev = eg = 0.0
    for i in range(20):
        a, ga = pot(X[:, i])
        ev = max(ev, abs(a - Vb[i])/max(abs(a), 1e-300))
        eg = max(eg, float(np.max(np.abs(ga - Gb[:, i]))/np.max(np.abs(ga))))
    w_ = 0.0
    for i in (0, 1, 2, 19):
        x = X[:, i]; g = pot(x)[1]
        for _ in range(6):
            d = rng.normal(size=80); d /= np.linalg.norm(d); hh = 1e-6*np.linalg.norm(x)
            fd = (pot(x + hh*d)[0] - pot(x - hh*d)[0])/(2*hh); an = float(g @ d)
            w_ = max(w_, abs(fd - an)/max(abs(an), abs(fd), 1e-300))
    p2 = GC.PotT2(GC.Hblock(lam0), GC.Pblock(lam0), np.log(0.3), E['g0'], GC.yM_of(E['Y0']))
    e1 = 0.0
    if M2 is None:
        for _ in range(5):
            q = rng.normal(size=72)*0.1
            a, ga = pot(np.concatenate([q, np.zeros(8)])); b, gb = p2(q)
            e1 = max(e1, abs(a - b)/abs(b), float(np.max(np.abs(ga[:72] - gb))/np.max(np.abs(gb))))
    print(f'M2 {"none" if M2 is None else "set"}: batch vs single value {ev:.1e} grad {eg:.1e}; FD grad {w_:.1e}; vs PotT2 {e1:.1e}', flush=True)
    for n in (10, 32, 120, 174):
        Xn = rng.normal(size=(80, n))*0.1
        t = time.time(); pot.batch(Xn); print(f'  batch n={n}: {time.time() - t:.3f} s', flush=True)
    t = time.time()
    for _ in range(10): pot(X[:, 0])
    print(f'  single: {(time.time() - t)/10*1e3:.1f} ms', flush=True)
Xs = rng.normal(size=(80, 174))
t = time.time(); BC.quartic_batch(L, Xs); print(f'quartic_batch n=174: {time.time() - t:.3f} s', flush=True)
