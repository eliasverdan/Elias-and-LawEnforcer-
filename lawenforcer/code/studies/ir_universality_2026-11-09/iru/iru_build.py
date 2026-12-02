"""Test IRU: the rms scales s_k (protocol s.2) and the library of candidate directions (protocol B3).
Writes iru_cache.npz. Usage: python iru_build.py [nproc]"""
import sys, time
import numpy as np
from multiprocessing import Pool

def _init():
    global _w
    from iru_lib import IRU
    _w = IRU(need_cache=False)

def _vals(X):
    return np.array([_w.w.M.B.val(x) for x in X])

if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    npr = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    from iru_lib import IRU, CACHE
    t0 = time.time(); u = IRU(need_cache=False)
    rng = np.random.default_rng(11)
    Xs = rng.normal(size=(2000, u.n)); Xs /= np.linalg.norm(Xs, axis=1, keepdims=True)
    rngL = np.random.default_rng(20261109)
    Xl = rngL.normal(size=(20000, u.n)); Xl /= np.linalg.norm(Xl, axis=1, keepdims=True)
    LibX = np.vstack([u.spS, Xl])
    with Pool(npr, initializer=_init) as pool:
        Bs = np.vstack(pool.map(_vals, np.array_split(Xs, npr * 4)))
        LibI = np.vstack(pool.map(_vals, np.array_split(LibX, npr * 8)))
    s = np.sqrt((Bs**2).mean(axis=0))
    np.savez(CACHE, s=s, LibX=LibX, LibI=LibI)
    print('rms scales s_k:', np.array2string(s, precision=5))
    print('library', LibX.shape, LibI.shape, 'sec', round(time.time() - t0, 1))
    # control: library values against the fast evaluator
    from fastv2 import FastV2
    c = np.random.default_rng(5).normal(size=u.K); fv = FastV2(u.w, c)
    V, _ = fv.val_grad(LibX[:50]); print('FastV2 vs basis on 50 library points:', float(np.abs(V - LibI[:50] @ c).max()))
