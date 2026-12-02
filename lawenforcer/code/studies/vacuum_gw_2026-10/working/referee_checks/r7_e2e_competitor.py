"""Referee r7: what beat D5 in the end-to-end test at kappa_ref (the NOTE's comparison sentence, sec. 0 and sec. 6).

Reads the end-to-end run 1 JSON (fixed order, R) and the e2e referee's r6/r7 JSON (NLL), and prints at kappa_ref:
  - the tuned m0^2 (sign), V_D5, the lowest non-D5 minimiser's V and its Majorana masses;
  - the symmetric-point value V(0) at fixed order: the H loop with all 72 masses equal to m0^2 (the bidoublet with a = 0,
    the vectors and the fermions are massless there), V(0) = 72 m0^4 (ln m0^2 - 3/2)/64pi^2.
Usage: python r7_e2e_competitor.py
"""
import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
E2E = HERE.parents[2]/'vacuum_e2e_2026-10'/'working'
P64 = 64*math.pi**2

d = json.loads((E2E/'e2e_run1.json').read_text(encoding='utf-8'))
for k in ('1.03', '1.05', '1.07', '1.09'):
    x = d['scan']['R|main'][k]
    tu = x['tune']
    m = tu['m0sq']
    V0 = 72*m*m*(math.log(abs(m)) - 1.5)/P64
    b = x.get('best_nonD5') or x['best']
    print(f'FO R kappa {k}: tuned m0^2 {m:+.4e} (tree {tu["m_tree"]:+.4e}); V_D5 {tu["V_D5"]:+.4e}; D7 {x["D7"]}; lowest non-D5 '
          f'V {b["V"]:+.5e} ({b["start"]}), its Majorana masses {b["cls"]["majorana_masses"]}, sigma {b["cls"]["sigma_ratios"][:4]}; '
          f'symmetric point V(0) = 72 f_s(m0^2) = {V0:+.5e}')
for name in ('r6_nll_multistart_run1.json', 'r7_resummed_nll_run1.json'):
    p = E2E/'referee_checks'/name
    j = json.loads(p.read_text(encoding='utf-8'))
    for k, v in sorted(j.items()):
        if not isinstance(v, dict):
            continue
        m0 = v.get('m0_NLL', v.get('m0sq', v.get('m0')))
        print(f'{name} kappa {k}: m0^2(NLL) {m0}; V_D5 {v.get("V_D5")}; ' + ', '.join(f'{kk} {vv}' for kk, vv in v.items()
                                                                                  if kk in ('NLL_vacuum', 'D7', 'V_C4', 'r_C4')))
