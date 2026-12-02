"""Two-region (tag modes): the cone family for P_b and P_c at finite M and M = inf (exact, via the O(8) block
reduction of two_region_modes_blocks.py: H0(theta) is real symmetric with eigenvalues r^2 (c^2, s^2, cs, -cs, 0^4)),
plus the wall-vs-bulk magnitude: the length l such that the wall's shape preference beats the bulk's iff Vol/Area < l.
    bulk per volume  : Lambda^4 (4 pi)^-2 * 4 * sum_j G_f(lambda_j^2/Lambda^2),  G_f(m) = int_0^inf u f(u+m) du  (stage3/b3)
    wall per area    : Lambda^3 (4 pi)^-3/2 * 2 * W_1D
    l * Lambda       = -sqrt(4 pi) * Delta W_1D / (2 * Delta sum_j G_f)    (Delta = rank one minus max spread)
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import time, warnings
import numpy as np
from math import pi
from scipy.integrate import quad
import two_region_modes_lib as ml
from two_region_modes_blocks import w_block, PB4, PC4, PA4

warnings.filterwarnings('ignore')
TS = (0.3, 1.0, 3.0)
thetas = np.linspace(0, pi/4, 9)

def cone_eigs(th):
    c, s = np.cos(th), np.sin(th)
    return np.array([c*c, s*s, c*s, -c*s])          # r = 1 <=> N = Tr D_in^2 = 2 (plus four zeros)

def W_cone(th, sign, P4, M, var, t, cut, cache):
    tot = 0.0
    for h in list(sign*cone_eigs(th)) + [0.0]*4:
        key = (round(float(h), 12), M, var, t, cut)
        if key not in cache:
            cache[key] = w_block(float(h), P4, M, var, t, cut)
        tot += cache[key]
    return tot

def Gbulk(cut, m):
    if cut == 'heat':
        return np.exp(-m)
    return quad(lambda u: u*ml.f_step(u + m), 0, 40, limit=400, points=[max(1 - m, 0) + 1e-9])[0]

def bulk_sum(th, t, cut):
    # D_in eigenvalues: +-h for each of the 8 eigenvalues h of H (16 R states), 16 L zeros
    hs = np.concatenate([cone_eigs(th), np.zeros(4)])
    return 2*sum(Gbulk(cut, t*h*h) for h in hs) + 16*Gbulk(cut, 0.0)

if __name__ == "__main__":
    t0 = time.time()
    print(ml.provenance(__file__))
    np.set_printoptions(linewidth=220, suppress=True)
    cache = {}
    print("=== cone scans W_1D(theta), theta = 0 (rank one, SM) ... pi/4 (max spread); N = 2 ===")
    res = {}
    for nmP, P4, signs in (('P_a', PA4, (+1, -1)), ('P_b', PB4, (+1,)), ('P_c', PC4, (+1, -1))):
        for cut in ('heat', 'step'):
            for M, var in ((10.0, 'O1'), (30.0, 'O1'), (10.0, 'O2'), (np.inf, '-')):
                for t in TS:
                    best = None
                    for sg in signs:
                        Ws = np.array([W_cone(th, sg, P4, M, var, t, cut, cache) for th in thetas])
                        res[(nmP, cut, M, var, t, sg)] = Ws
                        im = int(np.argmin(Ws))
                        print(f"  {nmP} {'+' if sg > 0 else '-'}H0 {cut:4s} M={M:5} {var:2s} t={t}: W = {np.round(Ws, 6)}  argmin theta = {thetas[im]:.3f}")
                        if best is None or Ws.min() < best[0]:
                            best = (Ws.min(), sg, thetas[im])
                    print(f"      -> overall minimum on {'+' if best[1] > 0 else '-'}H0 at theta = {best[2]:.3f}  [T1(cone, commuting/real) {'PASS' if best[2] == 0 else 'FAIL'}]")
    print("\n=== wall vs bulk: l*Lambda = -sqrt(4pi) dW_1D / (2 d sum G), d = rank one - max spread (aligned branch) ===")
    for cut in ('heat', 'step'):
        for t in TS:
            dB = bulk_sum(0.0, t, cut) - bulk_sum(pi/4, t, cut)
            row = []
            for nmP in ('P_a', 'P_b', 'P_c'):
                for M, var in ((10.0, 'O1'), (np.inf, '-')):
                    Ws = res[(nmP, cut, M, var, t, +1)]
                    dW = Ws[0] - Ws[-1]
                    ell = -np.sqrt(4*pi)*dW/(2*dB)
                    row.append(f"{nmP} M={M}: dW={dW:+.4f} l={ell:+.3f}")
            print(f"  {cut:4s} t={t}: d(bulk sum G) = {dB:+.4f} (bulk prefers {'spread' if dB > 0 else 'rank one'}) | " + " | ".join(row))
    print("  (l < 0: the wall agrees with the bulk (both prefer spread); l > 0: the wall prefers rank one and wins iff Vol/Area < l/Lambda)")
    print(f"\ntotal time {time.time() - t0:.1f} s")
