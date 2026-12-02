"""Dev unit test (not a DIP run): is the S1(i) span V2 a G_PS module (needed to define its PS decomposition)?
Writes nothing outside this folder."""
import sys, pathlib, time
SCRIPTS = pathlib.Path(__file__).resolve().parents[3] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import dip_common as C  # noqa: E402
import numpy as np  # noqa: E402

t00 = time.time()
g3 = C.make_geometry('abstract', 3, log=print)
res = C.s1i_main(g3, kinds=('P',), log=print)
for key in ('V1', 'V2'):
    Q = res['P'][key]['Q']
    X = g3.from_coords(Q.T)
    worst = 0.0
    for grp in ('su4', 'suL', 'suR'):
        for G in g3.gens[grp]:
            Y = 1j * (G @ X - X @ G)
            herm = np.max(np.abs(Y - np.conj(np.swapaxes(Y, 1, 2))))
            mres = float(np.max(g3.menu_residual(Y)))
            z = g3.coords(Y).T                       # (dim x r)
            out = z - Q @ (Q.T @ z)
            rel = np.linalg.norm(out) / max(np.linalg.norm(z), 1e-300)
            worst = max(worst, rel)
    print('%s (dim %d): max relative residual of i[G, V] outside V over the 21 generators: %.3e (herm %.1e, menu %.1e)'
          % (key, Q.shape[1], worst, herm, mres))
    t0 = time.time()
    Ms = [g3.casimir_compression(g3.gens[k], Q) for k in ('su4', 'suL', 'suR')]
    lam, V = np.linalg.eigh(Ms[0] + np.sqrt(2) * Ms[1] + np.sqrt(3) * Ms[2])
    print('  combined Casimir eigenvalues (distinct, rounded):', sorted(set(np.round(lam, 6)))[:20], '[%.1f s]' % (time.time() - t0))
print('done in %.0f s' % (time.time() - t00))
