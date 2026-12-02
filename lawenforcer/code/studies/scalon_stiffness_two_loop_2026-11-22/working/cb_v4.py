"""Computation CB, control V4 (PROTOCOL_CB.txt s.1.7): audit HA's one-loop numbers reproduced with V2 off.
cb_run.one_loop (the vacuum, tuning and formula (b) used by the main run, with V2 off) against
 - audit HA's own heavy-only outputs, ../../higgs_matching_audit_2026-11-22/working/out/ha_heavy_{1,3,5}.json
   (ha_heavy.py: lam_b = formula (b) + dl_mf, B_eff, K_eff, Lam_eff, v_GeV), at the three scales;
 - for point 0, which ha_heavy.py did not run, the referee's ref_ha_scale.json (a cross-check only: the referee's script
   is not the audit's, and its Lam_eff at point 1 differs from ha_heavy's by 1.5e-3 relative).

EXPECTED OUTCOME (written before the first run): points 1, 3, 5 agree with ha_heavy to 1e-6 at every scale (lam_b
absolute; B_eff, K_eff, Lam_eff, v relative). Point 0 agrees with the referee to ~1e-3 relative.

Usage: py -3.11 cb_v4.py    Output: cb_v4_run<N>_output.txt (stdout), out/cb_v4.json.
"""
import json
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cb_run as RUN   # noqa: E402

L = RUN.L; G = RUN.G
HA = HERE.parents[1] / 'higgs_matching_audit_2026-11-22' / 'working'
t0 = time.time()
rows = []
worst = 0.0
for k in (1, 3, 5, 0):
    if k == 0:
        refs = [r_ for r_ in json.loads((HA / 'referee_ha' / 'ref_ha_scale.json').read_text(encoding='utf-8')) if r_['k'] == 0][0]
        ref_rows = [dict(fac=s['fac'], **s['heavy']) for s in refs['scales']]
    else:
        ref_rows = json.loads((HA / 'out' / f'ha_heavy_{k}.json').read_text(encoding='utf-8'))['scales']
    sol = RUN.pick(k); rec = sol['rec']; st, lN = RUN.setting_of(sol)
    rr = RUN.ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
    for ref in ref_rows:
        fac = ref['fac']
        mu, c, g, fam, r, E, v_ext, dl_mf = RUN.scale_setup(rr, rec, st, fac)
        P = L.PlanePotential(RUN.cp, c, g, fam, r, E, 0.0, two_loop=False)
        P.state = 0
        one = RUN.one_loop(P, v_ext / mu, mu, dl_mf)
        RUN._CACHE.clear()
        d = dict(lam_b=abs(one['lam'] - ref['lam_b']),
                 B_eff=abs(one['B_eff'] / ref['B_eff'] - 1), K_eff=abs(one['K_eff'] / ref['K_eff'] - 1),
                 Lam_eff=abs(one['Lam_eff'] / ref['Lam_eff'] - 1), v=abs(one['v_GeV'] / ref['v_GeV'] - 1))
        dmax = max(d.values())
        if k != 0:
            worst = max(worst, dmax)
        rows.append(dict(k=k, fac=fac, cb=one, ref={kk: ref[kk] for kk in ('lam_b', 'B_eff', 'K_eff', 'Lam_eff', 'v_GeV')},
                         dev=d, dl_mf=dl_mf))
        print(f'point {k} mu {fac:g} mend: lam_b {one["lam"]:+.8f} vs {ref["lam_b"]:+.8f}; B {one["B_eff"]:.8f} vs {ref["B_eff"]:.8f};'
              f' K {one["K_eff"]:.8f} vs {ref["K_eff"]:.8f}; Lam {one["Lam_eff"]:.8f} vs {ref["Lam_eff"]:.8f};'
              f' v {one["v_GeV"]:.6e} vs {ref["v_GeV"]:.6e}; max dev {dmax:.1e}'
              f'{" (referee cross-check)" if k == 0 else ""}  ({time.time() - t0:.0f} s)', flush=True)
print(f'V4: worst deviation at points 1, 3, 5: {worst:.2e} -> {"PASS" if worst <= 1e-6 else "FAIL"} (tolerance 1e-6)', flush=True)
(HERE / 'out' / 'cb_v4.json').write_text(json.dumps(G.clean(dict(rows=rows, worst_135=worst)), indent=1), encoding='utf-8')
