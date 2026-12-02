"""two_region_galerkin_spotcheck.py -- the load-bearing T1/T2 comparisons re-evaluated with the Galerkin engine
(eigenvalues of the discretised D^2 on [-L, L], two p-resolutions), next to the Jost/Talbot production engine.
Agent tag galerkin.  Run with python -B.  Log: results/two_region_galerkin_spotcheck_runN_output.txt
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import time
import numpy as np
from two_region_galerkin_engine import *

TS = (0.3, 1.0, 3.0)

def unitaries():
    return [haar_unitary(8, np.random.default_rng(1000 + k)) for k in range(6)]

def jost_I(H, P, variant, M, cuts=(HEAT, SSTEP)):
    Din = DE(np.zeros((2, 2)), H)
    Dout = M*P if variant == 'O2' else Din + M*P
    return jost_trace(Din, Dout, TS, cutoffs=cuts, N=48)

def galk_I(H, P, variant, M, fine=1.0, L=8.0, cuts=(HEAT, SSTEP)):
    Din = DE(np.zeros((2, 2)), H)
    Dout = M*P if variant == 'O2' else Din + M*P
    return galerkin_interface_blocked(Din, Dout, L, TS, cutoffs=cuts, fine=fine)

def cone_minimiser(P, variant, M, cut, t, seed=0):
    from scipy.optimize import minimize
    rng = np.random.default_rng(seed)
    def f(v):
        X = (v[:8] + 1j*v[8:]).reshape(4, 2); X = X/np.linalg.norm(X)
        Din = DE(np.zeros((2, 2)), composite(X))
        Dout = M*P if variant == 'O2' else Din + M*P
        return jost_trace(Din, Dout, (t,), cutoffs=(cut,), N=40)[(cut.name, t)]
    best = None
    for k in range(3):
        r = minimize(f, rng.normal(size=16), method='BFGS', options={'maxiter': 300, 'gtol': 1e-8})
        if best is None or r.fun < best.fun:
            best = r
    X = (best.x[:8] + 1j*best.x[8:]).reshape(4, 2); X = X/np.linalg.norm(X)
    return X, best.fun

if __name__ == '__main__':
    T0 = time.time()
    e = np.eye(8)
    Hnu = composite(cone_X(1, 0))
    wr = (e[0] + e[3])/np.sqrt(2)
    Hent = np.outer(wr, wr).astype(complex)
    Hcmax = cone_point(np.pi/4)
    Hspread = np.eye(8, dtype=complex)/np.sqrt(8)
    U1 = unitaries()[0]
    print('Galerkin re-evaluation of the T1/T2 comparisons (I = 1D interface trace; minimum preferred).  L = 8 unless stated;')
    print('Galerkin columns: fine = 1.0 and 1.25; smooth step at t = 3 needs L = 16 (e^{-L^2/(4 a t)} leakage), so it is shown at L = 16.')
    Xmin, fmin = cone_minimiser(P_a(), 'O2', 10.0, HEAT, 1.0)
    Hmin = composite(Xmin)
    print(f'  P_a O2 M=10 heat t=1 cone minimiser (Jost BFGS): W = {fmin:.8f}, delta = {delta_of_X(Xmin):.5f}, sv(H) = {np.round(np.linalg.svd(Hmin, compute_uv=False)[:4], 5)}', flush=True)
    cases = [
        ('P_a', P_a(), 'O2', 10.0, [('nuR nuR', Hnu), ('cone max spread', Hcmax), ('cone minimiser(heat t=1)', Hmin), ('1_8/rt8', Hspread), ('entangled real', Hent)]),
        ('P_b', P_b(), 'O2', 10.0, [('nuR nuR', Hnu), ('entangled real', Hent), ('cone max spread', Hcmax), ('1_8/rt8', Hspread)]),
        ('P_b', P_b(), 'O1', 10.0, [('nuR nuR', Hnu), ('entangled real', Hent), ('cone max spread', Hcmax)]),
        ('P_a(U1)', P_aU(U1), 'O1', 10.0, [('nuR nuR', Hnu), ('copy U1U1^T/rt8', U1 @ U1.T/np.sqrt(8))]),
        ('P_c', P_c(), 'O2', 10.0, [('nuR nuR', Hnu), ('entangled real', Hent), ('cone max spread', Hcmax), ('1_8/rt8', Hspread)]),
        ('P_a', P_a(), 'O1', 30.0, [('nuR nuR', Hnu), ('cone max spread', Hcmax), ('1_8/rt8', Hspread)]),
    ]
    for pname, P, var, M, lst in cases:
        print(f'\n{pname} {var} M={M}')
        for lab, H in lst:
            t0 = time.time()
            rj = jost_I(H, P, var, M)
            g1 = galk_I(H, P, var, M, fine=1.0)
            g2 = galk_I(H, P, var, M, fine=1.25)
            g16 = galk_I(H, P, var, M, fine=1.0, L=16.0, cuts=(SSTEP,))
            for cut in (HEAT, SSTEP):
                J = [rj[(cut.name, t)] for t in TS]
                G1 = [g1[(cut.name, t)] for t in TS]; G2 = [g2[(cut.name, t)] for t in TS]
                if cut is SSTEP:
                    G1[2] = g16[(cut.name, 3.0)]; G2[2] = np.nan
                print(f'  {lab:26s} {cut.name[:11]:11s} Jost {" ".join(f"{v:+.8f}" for v in J)} | Galerkin {" ".join(f"{v:+.8f}" for v in G1)}'
                      f' | fine1.25 {" ".join(f"{v:+.8f}" for v in G2)} | max|G-J| {np.nanmax(np.abs(np.array(G1)-np.array(J))):.1e}  [{time.time()-t0:.0f}s]', flush=True)
    print(f'\nTOTAL {time.time()-T0:.0f}s')
