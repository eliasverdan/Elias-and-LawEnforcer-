"""Test GL-HS supplementary controls (run before the freeze; machinery only). Protocol s.5 (K1b, K6b, K11, K12).
K1b: PolyYukawa against W1's routine with exact parity (gL = gR, the model's configuration): the original's projection
     residual (closure of the structures f, y, s) at random couplings.
K6b: the pure one-loop quartic flow restricted to O(120) x O(128) (A = |Delta_R|^2 + |Delta_L|^2, P = |Phi|^2 +
     |Sigma|^2): u, v, w of V = u A^2/4 + v P^2/4 + w A P/2 (u = lambda_N, v = lambda_P, w = kappa), from the four
     boundaries at lambda_N = 1e4, 1e3, 30, 3, 1 (independent of the 83-element code).
K11: RUNAWAY detection with the full 83-element flow (glhs_lib run_down event, Evaluator.at) at the non-evaluation
     point NE (Lambda_b 3e15, (0.2, H)): which boundaries run away at lambda_N = 1e4, 1e3, 1e2, 30.
K12: the run_down event leaves ordinary runs unchanged (FastBeta with the event vs GLS.run_down at NE, B1).
Usage: python glhs_controls2.py -> glhs_controls2_run<N>_output.txt, glhs_controls2_output.json"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.integrate import solve_ivp
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glhs_lib as G
gr, gm = G.gr, G.gm
out = {}
T0 = time.time()
hs = G.HS(); S = hs.S; PY = hs.PY

# K1b
rng = np.random.default_rng(31); worst = 0.0; resmax = 0.0
for _ in range(30):
    fams = rng.normal(size=(3, 3)) * rng.uniform(0.1, 2.0); fams[:2, 1:] = 0.0
    gLR = rng.uniform(0.3, 1.2); g = {'4': rng.uniform(0.3, 1.2), 'L': gLR, 'R': gLR}
    b0, r = PY._beta_orig(list(fams), gm.fermion_C2(S.M, g))
    b1 = PY.beta16(fams, (g['4'] ** 2, gLR ** 2, gLR ** 2))
    worst = max(worst, float(np.abs(b1 - b0).max() / np.abs(b0).max())); resmax = max(resmax, r)
out['K1b'] = dict(max_rel_diff=worst, proj_res_max=resmax)
print(f'K1b PolyYukawa with gL = gR (f on 3 families, y and s on family 3): max rel diff {worst:.2e}; projection residual '
      f'of the original {resmax:.2e} (the structures close under exact parity)', flush=True)

# K6b
n, m = 120, 128
def beta3(t, c):
    u, v, w = c
    return np.array([2 * (n + 8) * u * u + 2 * m * w * w, 2 * (m + 8) * v * v + 2 * n * w * w,
                     2 * (n + 2) * u * w + 2 * (m + 2) * v * w + 8 * w * w]) / G.K16
K6b = []
for lN in (1e4, 1e3, 30.0, 3.0, 1.0):
    for rho, sb in ((1, 1), (0.3, 0.5), (1, 0.5), (0.3, 1)):
        c0 = [lN, rho * lN, sb * math.sqrt(rho) * lN]
        evn = lambda t, c: 1e6 - np.abs(c).max(); evn.terminal = True
        sol = solve_ivp(beta3, (0, -3.5), c0, method='LSODA', rtol=1e-10, atol=1e-12, events=evn)
        u, v, w = sol.y[:, -1]
        K6b.append(dict(lN=lN, cfg=[rho, sb], t_end=float(sol.t[-1]), u=float(u), v=float(v), w=float(w),
                        runaway=bool(sol.t[-1] > -3.5 + 1e-9)))
        print(f"K6b bi-O(n) flow lN {lN:7.0f} (rho {rho}, s_b {sb}): {'RUNAWAY at ' + format(sol.t[-1], '+.3f') + ' e-folds' if K6b[-1]['runaway'] else 'reaches -3.5 e-folds'}; "
              f"u {u:+.4g} v {v:+.4g} w {w:+.4g}", flush=True)
# check of the bi-O(n) betas against the 83-element pure quartic term at a boundary point
H = hs.H
Mproj = np.array([H.A2, H.P2, H.AP]).T
for cfg in ((1, 1), (0.3, 0.5), (0.3, 1)):
    c0 = hs.c0(1.0, *cfg)
    bt = 0.5 * np.einsum('mkl,k,l->m', S.Gm, c0, c0) / G.K16
    co, res, *_ = np.linalg.lstsq(Mproj, bt, rcond=None)
    u0, v0, w0 = 1.0, cfg[0], cfg[1] * math.sqrt(cfg[0])
    b3 = beta3(0, [u0, v0, w0])
    # the 83-element vector c = u A2 + v P2 + 2 w AP: compare (u, v, 2w) components
    rel = float(np.abs(co - np.array([b3[0], b3[1], 2 * b3[2]])).max() / np.abs(b3).max())
    out.setdefault('K6b_check', []).append(dict(cfg=list(cfg), rel=rel, proj_res=float(np.linalg.norm(Mproj @ co - bt) / np.linalg.norm(bt))))
    print(f'K6b check: the 83-element pure quartic beta at ({cfg}) projects onto (A^2, P^2, AP) with residual '
          f'{out["K6b_check"][-1]["proj_res"]:.1e} and equals the bi-O(n) betas to {rel:.1e}', flush=True)
out['K6b'] = K6b

# K11
ev = G.Evaluator(hs); st = G.Setting(0.2, 'H')
K11 = []
for lN in (1e4, 1e3, 1e2, 30.0):
    for cfg in ((1.0, 1.0), (0.3, 0.5), (1.0, 0.5), (0.3, 1.0)):
        t0 = time.time()
        r = ev.at(st, 3e15, cfg, 0.9, 0.3, want_gw=False, lN=lN)
        K11.append(dict(lN=lN, cfg=list(cfg), runaway=bool(r.get('runaway', False)), adm=bool(r['adm']),
                        sec=round(time.time() - t0, 2)))
        print(f"K11 full flow at NE, lN {lN:6.0f}, cfg {cfg}: runaway {K11[-1]['runaway']} ({K11[-1]['sec']} s)", flush=True)
out['K11'] = K11

# K12
su = hs.run_up(0.2, 'H', 0.9, 0.3, 3e16)
c0 = hs.c0(1e4, 1.0, 1.0)
sdA = hs.run_down(su, c0, 3e15, gr.MR); sdB = S.run_down(su, c0, 3e15)
tt = np.linspace(math.log(3e15) - 0.05, math.log(gr.MR), 40)
d = max(float(np.abs(sdA.sol(t) - sdB.sol(t)).max() / np.abs(sdB.sol(t)).max()) for t in tt)
out['K12'] = dict(max_rel=d, status=int(sdA.status))
print(f'K12 run_down with the RUNAWAY event vs GLS.run_down at NE, B1: max rel diff {d:.2e}, status {sdA.status}', flush=True)
F8 = gr.fit_F(0.8)
out['F08'] = dict(y=F8['y'], s=F8['s'], tanb=F8['tanb'])
print(f"reference fit F(0.8) at m_R: y {F8['y']:.6f} s {F8['s']:.6f} tan b {F8['tanb']:.6f}", flush=True)
json.dump(G.clean(out), open(HERE / 'glhs_controls2_output.json', 'w'), indent=1)
print(f'done {time.time() - T0:.0f} s', flush=True)
