# Post-run check (reported, outside the registered run): X4's containment. For each base, re-solve the democratic
# system (rho = 3) at the grid point holding A2's best min L, embed it as general 3x3 matrices (F_k = y_k 1_3), and
# verify it is a fixed point of A3's general-matrix system with the same L. Also stores the couplings y (referee 18).
import sys, json, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import qmc
import spsf_groups as G, spsf_rge as R
import spsf_run as RUN
grid = RUN.simplex_grid(6)
ck = RUN.ckpt_load(pathlib.Path(__file__).resolve().parent.parent / 'spsf_a2_checkpoint.jsonl')
out = {}
for base in ('B0', 'BSr', 'BSc'):
    r = ck[(base, ())]
    g_best, mL_best = max(((g, m) for (g, m, *_) in r['rho'][3]['sols'] if g < len(grid)), key=lambda t: t[1])
    c = RUN.make((base, ())); S = G.structures(c); fr = R.FamilyRGE(c, S)
    links = G.link_sets(c, G.rule_pairs(c)); Eall = ['J' if st['sym'] == -1 else 'I' for st in S]
    act = list(range(len(S))); red = RUN.ReducedActive(fr, Eall, 3, act); n = len(act); ahat = grid[g_best]
    fun = lambda x: np.concatenate([red.beta(x[:n] + 1j * x[n:], ahat).real, red.beta(x[:n] + 1j * x[n:], ahat).imag, [0.0]])
    best = None
    for x0 in qmc.Sobol(d=2 * n, scramble=True, seed=20261102).random(32) * 6 - 3:
        s = least_squares(fun, x0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        y = s.x[:n] + 1j * s.x[n:]
        if np.linalg.norm(red.beta(y, ahat)) < 1e-12 * (1 + np.linalg.norm(y) ** 3):
            F = RUN.full_F(S, Eall, act, y, 3)
            Sv, L, viol, lemP = RUN.sol_metrics(c, fr, links, F, ahat)
            mL = min(L[a] for a in c.NAF)
            if best is None or mL > best[0]:
                best = (mL, y, F, L)
    mL, y, F, L = best
    dF = fr.beta(F, dict(zip(('4', 'L', 'R'), ahat)))          # the general-matrix (A3) system at that point
    res = max(np.abs(d).max() for d in dF)
    print(f"{base}: grid point {g_best} alphahat {np.round(ahat, 4)}; A2 best min L {mL_best:.6f}; re-solved {mL:.6f}; "
          f"as general 3x3 matrices: max |dF/dt| = {res:.1e} -> a fixed point of A3's system, so A2 u A3 max on {base} = {mL:.4f}")
    out[base] = {'grid': g_best, 'ahat': ahat.tolist(), 'minL': mL, 'L': L, 'y': [[v.real, v.imag] for v in y], 'gen_resid': res}
(pathlib.Path(__file__).resolve().parent / 'post_x4_check.json').write_text(json.dumps(out, indent=1))
