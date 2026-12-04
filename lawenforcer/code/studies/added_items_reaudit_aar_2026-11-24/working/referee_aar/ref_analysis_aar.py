"""Referee of Audit AA-R: analysis of stored numbers only (no engine). Post hoc.
 (1) Is D3 (the rule's setting) the PQ lever under another name? M_h over Check IC's eight settings against b84/b86
     and against ln E_ud(m_R).
 (2) Slopes and tolerances per item from the stored variants (flags; K1's standing), for ruling B4.
 (3) How rigidly the margin rows follow the central value (supports the estimates).
Usage: py -3.11 ref_analysis_aar.py"""
import json, math, pathlib
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
ST = NOTES / 'sigma_tie_st_2026-11-24' / 'working' / 'out'
AO = NOTES / 'added_items_reaudit_aar_2026-11-24' / 'working' / 'out'
IC = NOTES / 'inertness_checks_ic_2026-11-23' / 'working' / 'out'
J4 = NOTES / 'gl_joint_nt4_2026-11-11' / 'gljn4' / 'out'
WIN = (122.2, 128.2)


def J(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


K1 = J(J4 / 'S2_c1_it1.json'); KF = K1['final']; KB = K1['final_boundary']
MK = J(J4 / 'M_c1_it1.json')
bs = KB['bhat_src']; NN = 83
k1 = dict(Mh=KF['Mh_dK1'], k=KF['MWR_over_mR'], E=KF['lowE']['E'], r=bs[84 - NN] / bs[86 - NN], a=KB['a'],
          tb=KF['lowE']['tb'], M=KF['majorana']['M'], iv=KF['iv_full']['CW'], dk=KF['dk1']['dK1_over_K'])
print(f"K1: M_h {k1['Mh']:.6f} k {k1['k']:.6f} a {k1['a']:.8f} b84/b86 {k1['r']:.8f} E_ud {k1['E'][0][1]:.10f} E_00 "
      f"{k1['E'][0][0]:+.4e} tb {k1['tb']:.5f} (iv) {k1['iv']:+.5f} dK1/K {k1['dk']:.4f} M_i {k1['M']}")
krow = [q['Mh_B_mu'] for q in MK['scale']]
print('K1 scale row', [round(x, 4) for x in krow], 'V', {k: round(v['Mh'], 4) for k, v in MK['V'].items()})

print('\n(1) Check IC: the eight settings of D3, the other sign O1, and Z85, Z93')
rows = []
for t in ('T1', 'T1b', 'T2', 'T2b', 'T2c', 'T3', 'T4', 'T4b', 'O1', 'Z85', 'Z93'):
    d = J(IC / f'IC_{t}.json'); b = d['boundary']['bhat_src4']; lo = d['record']['lowE']
    r = b[0] / b[2]
    rows.append(dict(t=t, r=r, r85=b[1] / b[2], r93=b[3] / b[2], a=d['boundary']['a'], Mh=d['Mh_dK1'], k=d['k'],
                     E=lo['E'][0][1], E00=lo['E'][0][0], tb=lo['tb'], iv=d['iv'],
                     M3=d['record']['majorana']['M'][2], sign=d['boundary']['sign']))
    q = rows[-1]
    print(f"  {t:4s} b84/b86 {r:.8f} ({100 * (r / k1['r'] - 1):+.3f} %) b85/b86 {q['r85']:+.5f} "
          f"b93/b86 {q['r93']:+.2e} a "
          f"{q['a']:.6f} E_ud {q['E']:.8f} ({100 * (q['E'] / k1['E'][0][1] - 1):+.3f} %) M_h {q['Mh']:.4f} "
          f"({q['Mh'] - k1['Mh']:+.4f}) k {q['k']:.5f} tb {q['tb']:.5f} M_3 {q['M3'] / k1['M'][2] - 1:+.2e}")
T = [q for q in rows if q['t'].startswith('T')]
x = np.array([q['r'] / k1['r'] - 1 for q in T] + [0.0]); y = np.array([q['Mh'] for q in T] + [k1['Mh']])
for deg in (1, 2):
    c = np.polyfit(x, y, deg); res = y - np.polyval(c, x)
    print(f"  M_h against b84/b86 over the eight settings and K1, degree {deg}: slope at K1 {c[-2]:.3f} GeV per unit "
          f"(relative), largest residual {np.abs(res).max():.5f} GeV")
xe = np.array([math.log(q['E'] / k1['E'][0][1]) for q in T] + [0.0])
for deg in (1, 2):
    c = np.polyfit(xe, y, deg); res = y - np.polyval(c, xe)
    print(f"  M_h against ln E_ud(m_R), degree {deg}: slope at K1 {c[-2]:.3f} GeV per unit, largest residual "
          f"{np.abs(res).max():.5f} GeV")
print(f"  range of the settings: b84/b86 {100 * x.min():+.2f} % to {100 * x.max():+.2f} %; E_ud "
      f"{100 * (math.exp(xe.min()) - 1):+.2f} % to {100 * (math.exp(xe.max()) - 1):+.2f} %; M_h {y.min():.3f} to "
      f"{y.max():.3f}")
sl_b = np.polyfit(x, y, 2)[-2]; sl_E = np.polyfit(xe, y, 2)[-2]

print('\n(2) rows against the central value (how rigid is the shift?)')


def mrow(p):
    d = J(p); m = d['margin']
    return [q['Mh_B_mu'] for q in m['scale']], {k: v.get('Mh') for k, v in m['V'].items()}, m['V']['V0']['Mh']


pts = [('T2c', AO / 'AAR_T2c.json'), ('T1b', AO / 'AAR_T1b.json'), ('O1', AO / 'AAR_O1.json'),
       ('L03', ST / 'STL_M03.json'), ('L055', ST / 'STL_M055.json'), ('L17', ST / 'STL_M17.json'),
       ('L3', ST / 'STL_M3.json'), ('E070', AO / 'AAR_E070.json'), ('E080', AO / 'AAR_E080.json'),
       ('E100', AO / 'AAR_E100.json'), ('E110', AO / 'AAR_E110.json'), ('E125', AO / 'AAR_E125.json'),
       ('E140', AO / 'AAR_E140.json'), ('KE03', AO / 'AAR_KE03.json'), ('KE3', AO / 'AAR_KE3.json')]
ROW = {}
for t, p in pts:
    r, V, v0 = mrow(p); ROW[t] = (r, V, v0)
    print(f"  {t:5s} dV0 {v0 - k1['Mh']:+.3f} | row(0.5) {r[0]:.3f} ({r[0] - krow[0]:+.3f}) row(2) {r[-1]:.3f} "
          f"({r[-1] - krow[-1]:+.3f}) | spread of the row {r[-1] - r[0]:.2f} (K1 {krow[-1] - krow[0]:.2f}) | "
          f"V1 - V0 {(V['V1'] - v0) if V.get('V1') is not None else float('nan'):+.3f}")

print('\n(3) tolerances from the stored variants')
print(f"  K1's slack: window {k1['Mh'] - WIN[0]:.3f} below, {WIN[1] - k1['Mh']:.3f} above; scale row "
      f"{krow[0] - WIN[0]:.3f} below (0.5 m_R), {WIN[1] - krow[-1]:.3f} above (2 m_R)")
# the PQ lever at K1's boundary
r2c = ROW['T2c'][0]
d_r = [q for q in rows if q['t'] == 'T2c'][0]
per_b = (r2c[0] - krow[0]) / (100 * (d_r['r'] / k1['r'] - 1))
per_bu = (r2c[-1] - krow[-1]) / (100 * (d_r['r'] / k1['r'] - 1))
per_E0 = (r2c[0] - krow[0]) / (100 * (d_r['E'] / k1['E'][0][1] - 1))
per_E2 = (r2c[-1] - krow[-1]) / (100 * (d_r['E'] / k1['E'][0][1] - 1))
print(f"  PQ lever: central {sl_b / 100:.4f} GeV per 1 % of b84/b86, {sl_E / 100:.4f} GeV per 1 % of E_ud(m_R); "
      f"T2c's "
      f"row moves {per_b:.4f} (0.5 m_R) and {per_bu:.4f} (2 m_R) GeV per 1 % of b84/b86; {per_E0:.4f} and "
      f"{per_E2:.4f} "
      f"per 1 % of E_ud")
print(f"    flags (window, central value): b84/b86 {-(k1['Mh'] - WIN[0]) / (sl_b / 100):+.1f} % / "
      f"{(WIN[1] - k1['Mh']) / (sl_b / 100):+.1f} %; E_ud {-(k1['Mh'] - WIN[0]) / (sl_E / 100):+.1f} % / "
      f"{(WIN[1] - k1['Mh']) / (sl_E / 100):+.1f} % [linear]")
print(f"    standing (scale row): b84/b86 {-(krow[0] - WIN[0]) / per_b:+.2f} % / "
      f"{(WIN[1] - krow[-1]) / per_bu:+.2f} %; "
      f"E_ud {-(krow[0] - WIN[0]) / per_E0:+.2f} % / {(WIN[1] - krow[-1]) / per_E2:+.2f} % [linear, from T2c]")


def logint(x0, y0, x1, y1, yt):
    """x at which y = yt, linear in ln x between two points."""
    return math.exp(math.log(x0) + (yt - y0) / (y1 - y0) * (math.log(x1) - math.log(x0)))


# lambda_N on AA's list
L = {t: J(ST / f'STL_{t}.json') for t in ('L03', 'L055', 'L17', 'L3')}
lam = [(0.3, 'L03'), (0.55, 'L055'), (1.7, 'L17'), (3.0, 'L3')]
print('  lambda_N, AA list (direction held):')
for v, t in lam:
    d = L[t]; r = ROW[t][0]
    print(f"    {v:5.2f}: M_h {d['Mh_dK1']:.3f} ({d['Mh_dK1'] - k1['Mh']:+.3f}) k {d['k']:.4f} E_ud {d['E_ud']:.6f} "
          f"({100 * (d['E_ud'] / k1['E'][0][1] - 1):+.2f} %) a {d['boundary']['a']:.5f} tb {d['tb']:.4f} M_3 "
          f"{d['M_i'][2] / k1['M'][2] - 1:+.3f} dK1/K {d['record']['dk1']['dK1_over_K']:+.3f} row {r[0]:.3f} - "
          f"{r[-1]:.3f} {d['conv']}")
print(f"    slope per decade: 0.3-0.55 {(L['L055']['Mh_dK1'] - L['L03']['Mh_dK1']) / math.log10(0.55 / 0.3):+.2f}; "
      f"0.55-1 {(k1['Mh'] - L['L055']['Mh_dK1']) / math.log10(1 / 0.55):+.2f}; 1-1.7 "
      f"{(L['L17']['Mh_dK1'] - k1['Mh']) / math.log10(1.7):+.2f}; 1.7-3 "
      f"{(L['L3']['Mh_dK1'] - L['L17']['Mh_dK1']) / math.log10(3 / 1.7):+.2f} GeV")
print(f"    row(0.5 m_R) = 122.2 at lambda_N = {logint(1.7, ROW['L17'][0][0], 3.0, ROW['L3'][0][0], 122.2):.3f} "
      f"(between L17 and L3); between K1 and L17 the row falls by {krow[0] - ROW['L17'][0][0]:.3f}")
print(f"    central value = 122.2 at lambda_N = {logint(1.7, L['L17']['Mh_dK1'], 3.0, L['L3']['Mh_dK1'], 122.2):.1f} "
      f"[extrapolated from 1.7-3]; = 128.2 at {logint(0.55, L['L055']['Mh_dK1'], 0.3, L['L03']['Mh_dK1'], 128.2):.3f}"
      f" [extrapolated from 0.55-0.3]; k = 1.7 at {logint(0.55, L['L055']['k'], 0.3, L['L03']['k'], 1.7):.3f} "
      f"[extrapolated]; row(2 m_R) = 128.2 at "
      f"{logint(0.55, ROW['L055'][0][-1], 0.3, ROW['L03'][0][-1], 128.2):.3f}")
print(f"    row(2 m_R): L03 {ROW['L03'][0][-1]:.3f} L055 {ROW['L055'][0][-1]:.3f} K1 {krow[-1]:.3f} (not monotone)")
# lambda_N restated
E = {t: J(ST / f'STE_{t}.json') for t in ('E070', 'E080', 'E100', 'E110', 'E125', 'E140', 'KE03', 'KE3', 'FE020',
                                           'FE045')}
print('  lambda_N, restated list (mixing held):')
for v, t in ((0.3, 'KE03'), (3.0, 'KE3')):
    d = E[t]; r = ROW[t][0]
    print(f"    {v:4.1f}: M_h {d['Mh_dK1']:.3f} ({d['Mh_dK1'] - k1['Mh']:+.3f}) k {d['k']:.4f} t84 "
          f"{d['boundary']['t84']:.4f} row {r[0]:.3f} - {r[-1]:.3f}")
print(f"    row(2 m_R) = 128.2 at lambda_N = {logint(1.0, krow[-1], 0.3, ROW['KE03'][0][-1], 128.2):.3f}; "
      f"row(0.5 m_R) "
      f"= 122.2 at {logint(1.0, krow[0], 3.0, ROW['KE3'][0][0], 122.2):.3f}; V0 = 127.2 at "
      f"{logint(1.0, k1['Mh'], 0.3, E['KE03']['Mh_dK1'], 127.2):.3f} [linear in ln, two points each]")
# pS restated
print('  pS, restated list (mixing held):')
ps = [(0.7, 'E070'), (0.8, 'E080'), (1.0, 'E100'), (1.1, 'E110'), (1.25, 'E125'), (1.4, 'E140')]
for v, t in ps:
    d = E[t]; r, V, v0 = ROW[t]
    print(f"    {v:5.2f}: M_h {d['Mh_dK1']:.3f} k {d['k']:.4f} t84 {d['boundary']['t84']:.4f} row {r[0]:.3f} - "
          f"{r[-1]:.3f} V1 {V.get('V1')} V3 {V.get('V3')} M_3 {d['M_i'][2] / k1['M'][2] - 1:+.3f}")
x0 = 0.8 + 0.1 * (ROW['E080'][0][-1] - 128.2) / (ROW['E080'][0][-1] - krow[-1])
print(f"    row(2 m_R) = 128.2 at pS = {x0:.3f} [linear between 0.8 and K1's 0.9]")
k125, k140 = E['E125']['k'], E['E140']['k']
print(f"    k = 1.7 at pS = {1.4 + (1.7 - k140) * 0.15 / (k140 - k125):.3f} [linear from 1.25-1.4]; V3 at 1.4 is "
      f"{ROW['E140'][1]['V3'] - 123.2:+.3f} above the inner edge 123.2, falling "
      f"{(ROW['E140'][1]['V3'] - ROW['E125'][1]['V3']) / 0.15:+.3f} GeV per unit pS")
# pS on AA's list
W = {t: J(ST / f'ST_{t}.json') for t in ('W070', 'W080', 'W110', 'W125', 'W140', 'T1')}
print('  pS, AA list (direction held): M_h', {t: round(W[t]['Mh_dK1'], 3) for t in W})
s_lo = (k1['Mh'] - W['W080']['Mh_dK1']) / (100 * math.log(0.9 / 0.8)); s_hi = (W['T1']['Mh_dK1'] - k1['Mh']) / (
    100 * math.log(1.0 / 0.9))
print(f"    slope {s_lo:.3f} (0.8-0.9) and {s_hi:.3f} (0.9-1.0) GeV per 1 % of pS; standing by a rigid shift of the "
      f"row: {-(krow[0] - WIN[0]) / s_lo:+.1f} % / {(WIN[1] - krow[-1]) / s_hi:+.1f} % [ESTIMATE]")
# pF restated
print('  pF, restated list (mixing held, pS 0.9, lambda_N 1): ',
      {t: (E[t]['spec']['pF'], round(E[t]['Mh_dK1'], 3), round(E[t]['k'], 4), E[t]['flags']) for t in
       ('FE020', 'FE045')})
sF_lo = (E['FE020']['Mh_dK1'] - k1['Mh']) / math.log(0.2 / 0.3); sF_hi = (E['FE045']['Mh_dK1'] - k1['Mh']) / math.log(
    0.45 / 0.3)
print(f"    slope {sF_lo:.3f} (0.2-0.3) and {sF_hi:.3f} (0.3-0.45) GeV per unit ln pF; window: pF = "
      f"{0.3 * math.exp((WIN[1] - k1['Mh']) / sF_lo):.3f} [extrapolated below 0.2] to "
      f"{0.3 * math.exp((WIN[0] - k1['Mh']) / sF_hi):.3f}; standing by a rigid shift of the row: pF = "
      f"{0.3 * math.exp((WIN[1] - krow[-1]) / sF_lo):.3f} to {0.3 * math.exp(-(krow[0] - WIN[0]) / sF_hi):.3f} "
      f"[ESTIMATE]")
