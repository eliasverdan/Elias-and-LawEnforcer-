"""Referee check R6 (CB): scale dependence of physical (mu-independent) quantities, from out/cb_<k>.json only.
For each point and scale: the vacuum v in GeV (s0 mu) and the scalon mass sqrt(8 B_eff) v (from V = x^2 (A + B ln x):
m_s^2 = d^2V/ds^2 = 8 B_eff s0^2 at the minimum), at one and at two loops; and the two-scale spreads (mu_m, 2 mu_m) of
lambda under (a), to show what the label rests on without 4 mu_m.

EXPECTED OUTCOME (written before the first run): none; bookkeeping.
"""
import json
import math
import pathlib

OUT = pathlib.Path(__file__).resolve().parent.parent / 'out'
for k in (0, 1, 3, 5):
    a = json.loads((OUT / f'cb_{k}.json').read_text(encoding='utf-8'))
    parts = []
    for r in a['scales']:
        o = r['one']; t = r['two']
        v1 = o['v_GeV']; ms1 = math.sqrt(8 * o['B_eff']) * v1
        if t.get('vacuum'):
            v2 = t['v_GeV']; ms2 = math.sqrt(8 * t['B_eff']) * v2
            parts.append(f"{r['fac']:g}mu_m: v {v1:.3e} -> {v2:.3e} GeV; m_scalon {ms1:.3e} -> {ms2:.3e} GeV")
        else:
            parts.append(f"{r['fac']:g}mu_m: v {v1:.3e} GeV (one loop), no two-loop vacuum; m_scalon (one loop) {ms1:.3e}")
    l2 = [r['two'].get('lam') for r in a['scales']]
    sp2 = abs(l2[1] - l2[0]) if l2[1] is not None else None
    print(f'point {k}: ' + ' | '.join(parts))
    v1s = [r['one']['v_GeV'] for r in a['scales'][:2]]
    v2s = [r['two']['v_GeV'] for r in a['scales'][:2] if r['two'].get('vacuum')]
    if len(v2s) == 2:
        print(f'   mu_m -> 2 mu_m: v one loop x{v1s[1] / v1s[0]:.3f}, two loops x{v2s[1] / v2s[0]:.3f};'
              f' lambda (a) two-scale spread {sp2:.4f}')
