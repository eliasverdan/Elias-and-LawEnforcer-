"""Test MP, POST-HOC (not in the frozen protocol): the distinct local minima of V_4 on the unit sphere at the meeting
point, to give the margin between D5 and the nearest direction that is not D5 or its parity image. The frozen run's
'second' value turned out to be D5's degenerate parity image, so it carries no margin.
Same starts and minimiser as glw_lib.flat_first. Usage: py -3.11 -u mp_margin_posthoc.py > mp_margin_posthoc_output.txt"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'gl_mechanisms_2026-11-06' / 'glw'))
import numpy as np
import glw_lib as L
GR = L.GR

rows = [json.loads(l) for l in open(HERE / 'mp_points.jsonl', encoding='utf-8')]
W = L.GLW('sigma')
S = W.S; C = W.C
for (fm, pat) in [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]:
    flab = 'F:0.8'
    r0 = next(r for r in rows if r['case'] == [fm, pat] and r['fit'] == flab and r['which'] == 'meet_1L')
    t0 = time.time()
    su, info = W.up(fm, pat, L.fit_by_label(flab), 3e16)
    p, r = L.scan_point(W, su, r0['Lb'], 1e4)
    fv = GR.FastVS(S, r['c'])
    rng = np.random.default_rng(77)
    starts = list(S.sp.values()) + list(GR.sigma_starts(S).values()) + [rng.normal(size=C.n) for _ in range(16)]
    pol = GR.sphere_min_lbfgs(fv, np.array(starts), gtol=1e-10, ftol=1e-14)
    vals = []
    for v, x in pol:
        inf = GR.orbit_info_S(S, x)
        big = max(inf['normR'], inf['normL']); small = min(inf['normR'], inf['normL'])
        rank = inf['rankR'] if inf['normR'] >= inf['normL'] else inf['rankL']
        ncol = float(np.linalg.norm(x[W.SCOL]))
        d5 = bool(big > 0 and rank == 1 and small < 1e-5 * big and ncol < 1e-5 * big)
        vals.append((float(v), d5, float(inf['normR']), float(inf['normL']), int(inf['rankR']), int(inf['rankL']), ncol,
                     bool(GR.is_D5_S(inf))))
    vals.sort()
    v5 = min(v for v, d5, *_ in vals if d5)
    others = [t for t in vals if not t[1]]
    print(f"({fm}, {pat}) {flab} Lb {r0['Lb']:.4e}: {len(vals)} minimiser results; V4(D5) = {v5:.6f} ({time.time()-t0:.0f} s)")
    seen = []
    for v, d5, nR, nL, rR, rL, ncol, strict in vals:
        key = (round(v, 6), d5)
        if key in seen:
            continue
        seen.append(key)
        print(f"   V4 = {v:.6f}  D5-up-to-doublets {d5}  strict {strict}  normR {nR:.3f} normL {nL:.3f} "
              f"rankR {rR} rankL {rL}  coloured-Sigma norm {ncol:.2e}  margin (V - V_D5)/V_D5 = {(v - v5) / v5:+.3%}")
    if others:
        print(f"   nearest non-D5 local minimum lies {(others[0][0] - v5) / v5:+.3%} above D5")
    else:
        print("   every start converged to D5 or its parity image")
