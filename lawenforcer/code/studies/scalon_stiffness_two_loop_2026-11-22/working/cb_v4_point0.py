"""Computation CB, control V4 at point 0 (REFEREE_CB F8). Audit HA ran its heavy-only script (ha_heavy.py) at points 1,
3 and 5 only, so V4 at point 0 was compared with HA's referee's script, which fits Lam differently (1.7e-3 apart).
Here ha_heavy.run's own steps are repeated for point 0 with the audit's code imported read-only:
HA.formula_a, ha_heavy.PlaneH, HA.vacuum_and_tuning (full V1, then six heavy-only rounds), HA.valley and HA.formula_b.
Nothing is written to the audit's folder. The result is compared with cb_run's one-loop numbers at point 0
(out/cb_0.json, 'one').

EXPECTED OUTCOME (written before the first run): agreement to 1e-6 at the three scales (lam_b absolute; B_eff, K_eff,
Lam_eff, v relative), as at points 1, 3, 5 (cb_v4_run1_output.txt).

Usage: py -3.11 cb_v4_point0.py    Output: out/cb_v4_point0.json; stdout to cb_v4_point0_run<N>_output.txt.
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
HA_DIR = HERE.parents[1] / 'higgs_matching_audit_2026-11-22' / 'working'
sys.path.insert(0, str(HA_DIR))
import ha_heavy as HH   # noqa: E402  (imports ha_run, which asserts PROTOCOL_HA's and GL-HS's frozen prefixes)

HA = HH.HA; G = HH.G; hs = HH.hs
t0 = time.time()
cb = json.loads((HERE / 'out' / 'cb_0.json').read_text(encoding='utf-8'))
sols = HA.all_solutions()
sol = HA.pick(sols, *HA.HA1_PTS[0])
rec = sol['rec']; st, lN = HH.setting_of(sol)
rr = HA.ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
gw = rr['gw']
print(f'point 0 by the audit\'s code: {sol["src"]} tb {rec["tanb"]} sig {rec["sig"]} mend {st.mend:.6e} conv {gw["conv"]}',
      flush=True)
rows = []; worst = 0.0
for i, fac in enumerate((1.0, 2.0, 4.0)):
    mu = st.mend * fac; tt = math.log(mu)
    c = np.array(rr['sd'].sol(tt), float); g, fam = hs.unpack(rr['su'].sol(tt))
    if fac == 1.0:
        fa, (r, E, LS, dl_mf) = HA.formula_a(c, g, fam, rec, mu, B_rec=gw['B'], v_rec=gw['v'])
    else:
        fa, (r, E, LS, dl_mf) = HA.formula_a(c, g, fam, rec, mu)
    P = HH.PlaneH(c, g, fam, r, E)
    s0, _ = HA.vacuum_and_tuning(P, fa['v'] / mu, lambda s: None)
    for it in range(6):
        nh = P.set_heavy(s0)
        s0, _ = HA.vacuum_and_tuning(P, s0, lambda s: None)
    fb = HA.formula_b(P, s0)
    ref = dict(lam_b=fb['two_field_b'] + dl_mf, B_eff=fb['B_eff'], K_eff=fb['K_eff'], Lam_eff=fb['Lam_eff'], v_GeV=s0 * mu)
    one = cb['scales'][i]['one']
    assert cb['scales'][i]['fac'] == fac
    d = dict(lam_b=abs(one['lam'] - ref['lam_b']), B_eff=abs(one['B_eff'] / ref['B_eff'] - 1),
             K_eff=abs(one['K_eff'] / ref['K_eff'] - 1), Lam_eff=abs(one['Lam_eff'] / ref['Lam_eff'] - 1),
             v=abs(one['v_GeV'] / ref['v_GeV'] - 1))
    worst = max(worst, max(d.values()))
    rows.append(dict(fac=fac, audit_code=ref, cb=dict(lam_b=one['lam'], B_eff=one['B_eff'], K_eff=one['K_eff'],
                                                      Lam_eff=one['Lam_eff'], v_GeV=one['v_GeV']), dev=d, heavy_dims=nh))
    print(f'  mu {fac:g} mend: lam_b CB {one["lam"]:+.8f} vs audit code {ref["lam_b"]:+.8f}; B {one["B_eff"]:.8f} vs'
          f' {ref["B_eff"]:.8f}; K {one["K_eff"]:.8f} vs {ref["K_eff"]:.8f}; Lam {one["Lam_eff"]:.8f} vs {ref["Lam_eff"]:.8f};'
          f' v {one["v_GeV"]:.6e} vs {ref["v_GeV"]:.6e}; max dev {max(d.values()):.1e}; heavy dims {nh}'
          f'  ({time.time() - t0:.0f} s)', flush=True)
print(f'V4 at point 0: worst deviation {worst:.2e} -> {"PASS" if worst <= 1e-6 else "FAIL"} (tolerance 1e-6)', flush=True)
(HERE / 'out' / 'cb_v4_point0.json').write_text(json.dumps(G.clean(dict(rows=rows, worst=worst)), indent=1),
                                                encoding='utf-8')
