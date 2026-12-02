"""Check LD: controls, labels and predictions (PROTOCOL_LD s.3-s.5), scored as written from out/*.json.

EXPECTED OUTCOME (written before the first run; PROTOCOL_LD Q1-Q8): the controls pass; label LD-HOLDS; label
LD-RI-HOLDS.

Usage: py -3.11 ld_score.py    Output: out/ld_score.json; stdout to ld_score_run<N>_output.txt.
"""
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ld_common as LC   # noqa: E402

O = LC.OUT
D = LC.load(O / 'ld_dir.json')
T = LC.load(O / 'ld_bv_tree.json')
Bm = LC.load(O / 'ld_bv_r1.json')
Bt = LC.load(O / 'ld_btreat.json')
Rk = {k: LC.load(O / f'ld_ri_k{k:g}.json') for k in LC.RI_K}
C5 = LC.load(O / 'ld_ri_c5.json')
bvr = LC.bv_rows()
bvb = {round(float(r['x']), 6): r for r in LC.bv_btreat()['rows']}
res = dict(controls={}, readings={}, labels={}, predictions={})

# ------------------------------------------------------------------ controls
t = T['scales'][0]
ref1 = bvr[1.0]
d_lam = abs(t['one']['lam'] - ref1['one']['lam'])
d_dl = abs(t['dl_mf'] - ref1['dl_mf'])
res['controls']['C1'] = dict(lam=t['one']['lam'], lam_bv=ref1['one']['lam'], d_lam=d_lam, dl_mf=t['dl_mf'],
                             dl_mf_bv=ref1['dl_mf'], d_dl=d_dl, ok=bool(d_lam < 1e-7 and d_dl < 1e-12))
c2 = {}
for x in LC.BV_X:
    e = D['bv'][LC.key(x)]['C2']
    ok = (abs(e['level'] - e['target_level']) <= 5e-5 * abs(e['target_level'])
          and abs(e['weight'] - e['target_weight']) <= 1e-4)
    c2[LC.key(x)] = dict(e, ok=bool(ok))
res['controls']['C2'] = dict(points=c2, ok=all(v['ok'] for v in c2.values()))


def c3_of(d):
    return bool(d['converged'] and d['spread'] < 1e-8 * d['gap'] and abs(d['norm_doublet'] - 1) < 1e-12
                and d['resid'] < 1e-8)


c3 = {}
for x in LC.BV_X:
    d = D['bv'][LC.key(x)]['direction']
    c3[f'bv x={LC.key(x)}'] = dict(last_change=d['last_change'], spread=d['spread'], gap=d['gap'], resid=d['resid'],
                                   norm=d['norm_doublet'], ok=c3_of(d))
for k in LC.RI_K:
    d = D['ri'][LC.key(k)]['direction']
    c3[f'ri k={LC.key(k)}'] = dict(last_change=d['last_change'], spread=d['spread'], gap=d['gap'], resid=d['resid'],
                                   norm=d['norm_doublet'], ok=c3_of(d))
res['controls']['C3'] = dict(points=c3, ok=all(v['ok'] for v in c3.values()))
rowx = {round(float(r['x']), 6): r for r in Bm['scales']}
c4 = {}
for x in LC.BV_X:
    r = rowx[round(x, 6)]
    j = D['bv'][LC.key(x)]['joint']
    ds = abs(r['one_mR_units']['s0'] - j['s']) / j['s']
    dm = abs(r['one_mR_units']['mt2'] - j['mt2'])
    c4[LC.key(x)] = dict(s0_plane=r['one_mR_units']['s0'], s0_X=j['s'], rel=ds, mt2_plane=r['one_mR_units']['mt2'],
                         mt2_X=j['mt2'], diff=dm, ok=bool(ds < 1e-7 and dm < 1e-7))
res['controls']['C4'] = dict(points=c4, ok=all(v['ok'] for v in c4.values()))
d5 = abs(C5['F']['lam'] - C5['referee_F']['lam'])
res['controls']['C5'] = dict(lam=C5['F']['lam'], lam_referee=C5['referee_F']['lam'], Mh=C5['F']['Mh'],
                             Mh_referee=C5['referee_F']['Mh'], d_lam=d5, ok=bool(d5 < 1e-6))
controls_ok = all(res['controls'][c]['ok'] for c in ('C1', 'C2', 'C3', 'C4', 'C5'))

# ------------------------------------------------------------------ readings
rd = res['readings']
bt = {round(float(r['x']), 6): r for r in Bt.get('rows', [])}
for x in LC.BV_X:
    r = rowx[round(x, 6)]
    b = bvr[round(x, 6)]
    ent = dict(angle_r1_rdir=r['angle_to_rdir'], dl_mf=r['dl_mf'], dl_mf_bv=r['dl_mf_bv'], dl_mf_alt=r['dl_mf_alt_lam'],
               one_lam=r['one']['lam'], one_lam_bv=b['one']['lam'], one_Mh=r['one']['Mh'], one_Mh_bv=b['one']['Mh'],
               one_dMh=r['one']['Mh'] - b['one']['Mh'], B=r['one']['B_eff'], B_bv=b['one']['B_eff'])
    tw = r.get('two', {})
    ent.update(two_vacuum=tw.get('vacuum'), two_lam=tw.get('lam'), two_Mh=tw.get('Mh'), two_Mh_bv=b['two'].get('Mh'),
               two_dMh=None if tw.get('Mh') is None or b['two'].get('Mh') is None else tw['Mh'] - b['two']['Mh'])
    if x == 1.0:
        ent.update(b_Mh=tw.get('Mh'), b_Mh_bv=bvb[1.0].get('Mh_b'))
    else:
        q = bt.get(round(x, 6), {})
        ent.update(b_vacuum=q.get('vacuum'), b_lam=q.get('lam_b'), b_Mh=q.get('Mh_b'), b_Mh_bv=bvb[round(x, 6)].get('Mh_b'))
    ent['b_dMh'] = None if ent.get('b_Mh') is None or ent.get('b_Mh_bv') is None else ent['b_Mh'] - ent['b_Mh_bv']
    ent['at_joint_angle'] = D['bv'][LC.key(x)]['at_joint']['angle_to_r1']
    ent['angle_first'] = D['bv'][LC.key(x)]['direction']['angle_first']
    rd[f'x={LC.key(x)}'] = ent
for k in LC.RI_K:
    f = Rk[k]['F']
    ent = dict(angle_to_aligned=Rk[k]['angle_to_aligned'], vacuum=f.get('vacuum'), lam=f.get('lam'), Mh=f.get('Mh'),
               Mh_aligned=Rk[k]['referee_F']['Mh'], Mh_stored=Rk[k]['stored_two']['Mh'],
               dMh_vs_aligned=None if f.get('Mh') is None else f['Mh'] - Rk[k]['referee_F']['Mh'],
               kappa=D['ri'][LC.key(k)]['kappa']['kappa'], angle_first=D['ri'][LC.key(k)]['direction']['angle_first'],
               dl_mf=f.get('dl_mf'), dl_mf_alt=f.get('dl_mf_alt_lam'))
    rd[f'k={LC.key(k)}'] = ent


def spread(vals):
    v = [q for q in vals if q is not None]
    return (max(v) - min(v)) if len(v) == len(vals) else None


rd['spread_one'] = spread([rd[f'x={LC.key(x)}']['one_Mh'] for x in LC.BV_X])
rd['spread_one_bv'] = spread([rd[f'x={LC.key(x)}']['one_Mh_bv'] for x in LC.BV_X])
rd['spread_two_a'] = spread([rd[f'x={LC.key(x)}']['two_Mh'] for x in LC.BV_X])
rd['spread_two_a_bv'] = spread([rd[f'x={LC.key(x)}']['two_Mh_bv'] for x in LC.BV_X])
rd['spread_b'] = spread([rd[f'x={LC.key(x)}']['b_Mh'] for x in LC.BV_X])
rd['spread_b_bv'] = spread([rd[f'x={LC.key(x)}']['b_Mh_bv'] for x in LC.BV_X])
rd['spread_ri'] = spread([rd[f'k={LC.key(k)}']['Mh'] for k in LC.RI_K])
rd['spread_ri_aligned'] = spread([rd[f'k={LC.key(k)}']['Mh_aligned'] for k in LC.RI_K])

# ------------------------------------------------------------------ labels
x1 = rd['x=1']
one_in = LC.in_window(x1['one_Mh'])
two_in = bool(x1['two_vacuum']) and LC.in_window(x1['two_Mh'])
b_in = all(bool(rd[f'x={LC.key(x)}'].get('b_vacuum')) and LC.in_window(rd[f'x={LC.key(x)}']['b_Mh']) for x in (0.5, 2.0))
if not (one_in and two_in):
    lab = 'LD-FAILS'
elif b_in:
    lab = 'LD-HOLDS'
else:
    lab = 'LD-SHIFTS'
ok_k = {k: bool(rd[f'k={LC.key(k)}']['vacuum']) and LC.in_window(rd[f'k={LC.key(k)}']['Mh']) for k in LC.RI_K}
if not ok_k[1.0]:
    lab_ri = 'LD-RI-FAILS'
elif ok_k[0.5] and ok_k[2.0]:
    lab_ri = 'LD-RI-HOLDS'
else:
    lab_ri = 'LD-RI-MARGINAL'
res['labels'] = dict(LD=lab, LD_RI=lab_ri, controls_ok=controls_ok,
                     note=None if controls_ok else 'controls failed: labels not valid until the deviations are resolved')

# ------------------------------------------------------------------ predictions
P = res['predictions']
P['Q1'] = dict(text='controls pass (85 %)', result=controls_ok)
P['Q2'] = dict(text='x = 1 one-loop lambda within 1e-4 of -0.009788 (70 %)', value=x1['one_lam'],
               result=bool(abs(x1['one_lam'] - LC.VC_VALLEY_X1) <= 1e-4))
dM1 = x1['one_dMh']
dM2 = rd['x=2']['one_dMh']
P['Q3'] = dict(text='one-loop M_h up by 0.1-0.5 GeV at x = 1 and 0.7-2.8 GeV at x = 2 (60 %)', dM_x1=dM1, dM_x2=dM2,
               result=bool(0.1 <= dM1 <= 0.5 and 0.7 <= dM2 <= 2.8))
P['Q4'] = dict(text='two-loop (a) M_h at x = 2 above BV\'s 124.670 GeV (75 %)', value=rd['x=2']['two_Mh'],
               bv=rd['x=2']['two_Mh_bv'],
               result=bool(rd['x=2']['two_Mh'] is not None and rd['x=2']['two_Mh'] > rd['x=2']['two_Mh_bv']))
P['Q5'] = dict(text='(b) spread over 0.5-2 below BV\'s 1.75 GeV (60 %)', value=rd['spread_b'], bv=rd['spread_b_bv'],
               result=bool(rd['spread_b'] is not None and rd['spread_b'] < rd['spread_b_bv']))
P['Q6'] = dict(text='label: LD-HOLDS 85 %, LD-SHIFTS 10 %, LD-FAILS 5 %', result=lab)
P['Q7'] = dict(text='label LD-RI: HOLDS 85 %, MARGINAL 10 %, FAILS 5 %', result=lab_ri)
af = [rd[f'x={LC.key(x)}']['angle_first'] for x in LC.BV_X] + [rd[f'k={LC.key(k)}']['angle_first'] for k in LC.RI_K]
P['Q8'] = dict(text='self-consistency moves r1 by < 1e-3 rad from the first round (85 %)', max_angle=max(af),
               result=bool(max(af) < 1e-3))
P['Q9'] = dict(text='nothing lowers the input count (99 %)', result=True)
LC.save(O / 'ld_score.json', res)

print('controls:', {c: res['controls'][c]['ok'] for c in ('C1', 'C2', 'C3', 'C4', 'C5')})
print(f'C1: lambda {t["one"]["lam"]:+.10f} vs BV {ref1["one"]["lam"]:+.10f} (d {d_lam:.1e}); dl_mf d {d_dl:.1e}')
for kk, v in c2.items():
    print(f'C2 x={kk}: level {v["level"]:+.6e} (target {v["target_level"]:+.4e}), weight {v["weight"]:.6f} '
          f'(target {v["target_weight"]}) -> {v["ok"]}')
for kk, v in c3.items():
    print(f'C3 {kk}: last change {v["last_change"]:.1e}, spread/gap {v["spread"] / v["gap"]:.1e}, resid {v["resid"]:.1e} '
          f'-> {v["ok"]}')
for kk, v in c4.items():
    print(f'C4 x={kk}: s0 {v["s0_plane"]:.10f} vs X {v["s0_X"]:.10f} (rel {v["rel"]:.1e}); m_t^2 {v["mt2_plane"]:+.10f} vs X '
          f'{v["mt2_X"]:+.10f} (d {v["diff"]:.1e}) -> {v["ok"]}')
print(f'C5: lambda {C5["F"]["lam"]:+.8f} vs referee {C5["referee_F"]["lam"]:+.8f} (d {d5:.1e}) -> {res["controls"]["C5"]["ok"]}')
for x in LC.BV_X:
    e = rd[f'x={LC.key(x)}']
    print(f'x={LC.key(x)}: angle {e["angle_r1_rdir"]:.4f} rad; one loop lambda {e["one_lam"]:+.6f} (BV {e["one_lam_bv"]:+.6f}) '
          f'M_h {e["one_Mh"]:.3f} (BV {e["one_Mh_bv"]:.3f}, {e["one_dMh"]:+.3f}); two (a) {e["two_Mh"]} (BV {e["two_Mh_bv"]}); '
          f'(b) {e.get("b_Mh")} (BV {e.get("b_Mh_bv")})')
for k in LC.RI_K:
    e = rd[f'k={LC.key(k)}']
    print(f'k={LC.key(k)}: angle to aligned {e["angle_to_aligned"]:.4f} rad; M_h {e["Mh"]} (aligned {e["Mh_aligned"]}; '
          f'stored {e["Mh_stored"]}); kappa {e["kappa"]:+.3e}')
print('spreads:', {k_: rd[k_] for k_ in rd if k_.startswith('spread')})
print('labels:', res['labels'])
for q, v in P.items():
    print(q, v['text'], '->', v['result'])
