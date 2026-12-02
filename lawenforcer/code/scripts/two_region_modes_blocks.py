"""Two-region (tag modes): exact separable reduction of T1 on the linear arena for P_b (all H) and P_c (real H).

[P] By the symmetry of two_region_modes_symmetry.py:
  * P_b: W(H) = W(U H U^T) for all U in U(8)  ->  WLOG H = diag(sigma_1..sigma_8), sigma_k >= 0 (Takagi values).
  * P_c, P_a: W(H) = W(O H O^T) for O in O(8) ->  for REAL symmetric H, WLOG H = diag(h_1..h_8), h_k signed.
For diagonal H the 32 states split into eight closed 4-state blocks k = (pL_k, pR_k, aL_k, aR_k):
  D_in block: Majorana h_k on pR_k <-> aR_k;  P_b block: pL_k <-> pR_k, aL_k <-> aR_k;  P_a block: pR_k <-> aR_k.
Hence W(H) = sum_k w(h_k) EXACTLY (any M, O1/O2, any cutoff), with w the 4x4 block interface moment.
T1 on the arena then reduces to minimising sum_k w(h_k) at fixed sum_k h_k^2 = N/2.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import time, warnings
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
import two_region_modes_lib as ml

warnings.filterwarnings('ignore')
TS = (0.3, 1.0, 3.0)
NORM = 2.0
# block order (pL, pR, aL, aR)
PB4 = np.array([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], complex)
PA4 = np.array([[0, 0, 0, 0], [0, 0, 0, 1], [0, 0, 0, 0], [0, 1, 0, 0]], complex)
PC4 = PB4 + PA4

def Din4(h):
    D = np.zeros((4, 4), complex); D[1, 3] = h; D[3, 1] = np.conj(h); return D

def w_block(h, P4, M, var, t, cut):
    D1 = Din4(h)
    if np.isinf(M):
        if np.min(np.abs(np.linalg.eigvalsh(P4))) < 1e-9:     # P_a: restrict to the R pair
            idx = [1, 3]
            return np.trace(ml.interface_moments(D1[np.ix_(idx, idx)], None, t, cut, bag_P=P4[np.ix_(idx, idx)])[0]).real
        return np.trace(ml.interface_moments(D1, None, t, cut, bag_P=P4)[0]).real
    D2 = D1 + M*P4 if var == 'O1' else M*P4
    return np.trace(ml.interface_moments(D1, D2, t, cut)[0]).real

def minimise(wfun_grid, hs, signed):
    r = np.sqrt(NORM/2)
    sp = CubicSpline(hs, wfun_grid)
    def F(u):
        v = r*u/np.linalg.norm(u)
        if not signed:
            v = np.abs(v)
        return float(np.sum(sp(v)))
    rng = np.random.default_rng(1)
    best = None
    for k in range(30):
        res = minimize(F, rng.normal(size=8), method='Nelder-Mead', options={'maxiter': 8000, 'xatol': 1e-10, 'fatol': 1e-13})
        if best is None or res.fun < best.fun:
            best = res
    v = r*best.x/np.linalg.norm(best.x)
    if not signed:
        v = np.abs(v)
    return np.sort(v)[::-1], best.fun

if __name__ == "__main__":
    t0 = time.time()
    print(ml.provenance(__file__))
    np.set_printoptions(linewidth=220, suppress=True)
    print("=== 1. block reduction check: 32-dim exact engine on diagonal H vs sum of 4x4 blocks ===")
    hdiag = np.array([0.6, -0.4, 0.3, 0.0, 0.5, -0.2, 0.25, 0.1]); hdiag = hdiag*np.sqrt((NORM/2)/np.sum(hdiag**2))
    H = np.diag(hdiag).astype(complex)
    for nmP, P, P4 in (('P_b', ml.P_b, PB4), ('P_c', ml.P_c, PC4)):
        for (M, var, cut) in ((10.0, 'O1', 'heat'), (30.0, 'O2', 'step'), (np.inf, '-', 'heat')):
            D1 = ml.D_in_of(H)
            if np.isinf(M):
                full = np.trace(ml.interface_moments(D1, None, 1.0, cut, bag_P=P)[0]).real
            else:
                full = np.trace(ml.interface_moments(D1, D1 + M*P if var == 'O1' else M*P, 1.0, cut)[0]).real
            blocks = sum(w_block(h, P4, M, var, 1.0, cut) for h in hdiag)
            print(f"  {nmP} M={M} {var} {cut}: 32-dim {full:+.10f}  sum of blocks {blocks:+.10f}  diff {full - blocks:+.1e}")

    print("\n=== 2. P_b: block function w(sigma) (sigma >= 0) and the arena minimiser at fixed sum sigma^2 = 1 ===")
    sig = np.linspace(0.0, 1.0, 41)
    for cut in ('heat', 'step'):
        for M, var in ((10.0, 'O1'), (30.0, 'O1'), (10.0, 'O2'), (np.inf, '-')):
            for t in TS:
                wv = np.array([w_block(s, PB4, M, var, t, cut) for s in sig])
                # concavity in sigma^2: second differences of w against x = sigma^2 on a uniform x grid
                xs = np.linspace(0, 1, 21); wx = np.array([w_block(np.sqrt(x), PB4, M, var, t, cut) for x in xs])
                d2 = np.diff(wx, 2)
                vmin, Fmin = minimise(wv, sig, signed=False)
                r1 = wv[-1] + 7*wv[0]; sp8 = 8*np.interp(np.sqrt(1/8), sig, wv)
                print(f"  {cut:4s} M={M:5} {var:2s} t={t}: w(x=sigma^2) second differences in [{d2.min():+.2e},{d2.max():+.2e}] "
                      f"({'concave' if d2.max() < 0 else ('convex' if d2.min() > 0 else 'mixed')});  minimiser sigma = {np.round(vmin, 3)} W = {Fmin:+.6f};  rank-one {r1:+.6f}  spread {sp8:+.6f}")

    print("\n=== 3. P_c, real H: block function w(h) (signed) and the real-arena minimiser at fixed sum h^2 = 1 ===")
    hs = np.linspace(-1.0, 1.0, 81)
    for cut in ('heat', 'step'):
        for M, var in ((10.0, 'O1'), (30.0, 'O1'), (10.0, 'O2'), (np.inf, '-')):
            for t in TS:
                wv = np.array([w_block(h, PC4, M, var, t, cut) for h in hs])
                vmin, Fmin = minimise(wv, hs, signed=True)
                r1p = np.interp(1.0, hs, wv) + 7*np.interp(0.0, hs, wv); r1m = np.interp(-1.0, hs, wv) + 7*np.interp(0.0, hs, wv)
                spp = 8*np.interp(np.sqrt(1/8), hs, wv)
                print(f"  {cut:4s} M={M:5} {var:2s} t={t}: minimiser h = {np.round(vmin, 3)} W = {Fmin:+.6f};  rank-one (+) {r1p:+.6f} (-) {r1m:+.6f};  spread (+1_8) {spp:+.6f}")
    print(f"\ntotal time {time.time() - t0:.1f} s")
