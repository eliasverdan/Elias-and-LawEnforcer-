"""Referee LD, step 3e: re-score the controls, labels and predictions from the JSONs with the referee's own code (no engine
import; ld_score.py is not imported), and print the numbers NOTE.md quotes. Also: the r1 vectors' support and the angles
between them (from out/ld_dir.json).
Writes out_ref/ref_ld_json.json.
"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
O = W / 'out'
NOTES = W.parents[1]
BVO = NOTES / 'benchmark_check_bv_2026-11-22' / 'working' / 'out'
RIO = NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working' / 'out'
RRO = NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working' / 'referee_ri' / 'out'
(HERE / 'out_ref').mkdir(exist_ok=True)
WIN = (122.2, 128.2)


def L(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def inwin(m):
    return (m is not None) and (WIN[0] <= m <= WIN[1])


D = L(O / 'ld_dir.json'); T = L(O / 'ld_bv_tree.json'); Bm = L(O / 'ld_bv_r1.json'); Bt = L(O / 'ld_btreat.json')
C5 = L(O / 'ld_ri_c5.json'); Rk = {k: L(O / f'ld_ri_k{k}.json') for k in ('0.5', '1', '2')}
S = L(O / 'ld_score.json')
bv = {round(r['x'], 6): r for r in L(BVO / 'bv_run_K1.json')['scales']}
bvb = L(BVO / 'bv_btreat_K1.json')
bvbr = {round(r['x'], 6): r for r in bvb['rows']}
ri = {k: L(RIO / f'ri_run_k{k}.json') for k in ('0.5', '1', '2')}
rr = {k: L(RRO / f'ref_ri_dir_k{k}.json') for k in ('0.5', '1', '2')}
res = {}

print('== controls (referee re-score)')
t = T['scales'][0]
c1 = (abs(t['one']['lam'] - bv[1.0]['one']['lam']), abs(t['dl_mf'] - bv[1.0]['dl_mf']))
print(f"C1: |dlam| {c1[0]:.2e} (<1e-7: {c1[0] < 1e-7}); |d dl_mf| {c1[1]:.2e} (<1e-12: {c1[1] < 1e-12}); "
      f"also M_h {t['one']['Mh']:.6f} vs {bv[1.0]['one']['Mh']:.6f}, s0 {t['one']['s0']:.10f} vs {bv[1.0]['one']['s0']:.10f}")
# the C2 targets come from vc_c3_diag_run1_output.txt; read them from that file, not from ld_common
txt = (NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working' / 'vc_c3_diag_run1_output.txt').read_text(encoding='utf-8')
print('vc_c3_diag_run1_output.txt (lines with "lowest" or "weight"):')
for ln in txt.splitlines():
    if 'H' in ln and ('lowest' in ln or 'weight' in ln or 'level' in ln):
        print('   |', ln[:200])
for x in ('0.5', '1', '2'):
    e = D['bv'][x]['C2']
    rl = abs(e['level'] - e['target_level']) / abs(e['target_level'])
    print(f"C2 x={x}: level {e['level']:+.7e} target {e['target_level']:+.4e} rel {rl:.1e} (<5e-5 {rl < 5e-5}); weight "
          f"{e['weight']:.6f} target {e['target_weight']} |d| {abs(e['weight'] - e['target_weight']):.1e}")
for grp in ('bv', 'ri'):
    for kk, e in D[grp].items():
        d = e['direction']
        ok = d['converged'] and d['last_change'] < 1e-9 and d['spread'] < 1e-8 * d['gap'] and abs(d['norm_doublet'] - 1) < 1e-12 \
            and abs(d['norm_in_X'] - 1) < 1e-12 and d['resid'] < 1e-8
        print(f"C3 {grp} {kk}: rounds {d['n_rounds']}, last change {d['last_change']:.1e}, spread/gap {d['spread'] / d['gap']:.1e}, "
              f"|norm-1| doublet {abs(d['norm_doublet'] - 1):.1e} X {abs(d['norm_in_X'] - 1):.1e}, resid {d['resid']:.1e}, "
              f"rayleigh {d['rayleigh']:+.6e} -> {ok}")
for r in Bm['scales']:
    x = r['x']; j = D['bv'][f'{x:g}']['joint']
    ds = abs(r['one_mR_units']['s0'] - j['s']) / j['s']; dm = abs(r['one_mR_units']['mt2'] - j['mt2'])
    print(f"C4 x={x:g}: s0 rel {ds:.1e}, m_t^2 diff {dm:.1e} -> {ds < 1e-7 and dm < 1e-7}; joint iterations "
          f"{j['n_iterations']}, residual {j['residual']:+.1e}, grad {j['grad']:.1e}")
d5 = abs(C5['F']['lam'] - C5['referee_F']['lam'])
print(f"C5: lam {C5['F']['lam']:+.10f} vs referee {C5['referee_F']['lam']:+.10f}: {d5:.2e} (<1e-6 {d5 < 1e-6}); M_h "
      f"{C5['F']['Mh']:.5f} vs {C5['referee_F']['Mh']:.5f}; referee JSON lam {rr['1']['F']['lam']:+.10f}")

print('\n== Part B numbers')
rows = {round(r['x'], 6): r for r in Bm['scales']}
btr = {round(r['x'], 6): r for r in Bt['rows']}
tab = {}
for x in (0.5, 1.0, 2.0):
    r = rows[x]; b = bv[x]
    one, two = r['one'], r['two']
    bb = btr.get(x)
    Mb = two['Mh'] if x == 1.0 else (bb['Mh_b'] if bb and bb['vacuum'] else None)
    Mb_bv = b['two']['Mh'] if x == 1.0 else bvbr[x]['Mh_b']
    tab[x] = dict(one=one['Mh'], one_bv=b['one']['Mh'], two=two.get('Mh'), two_bv=b['two'].get('Mh'), b=Mb, b_bv=Mb_bv,
                  lam1=one['lam'], lam1_bv=b['one']['lam'], tfb=one['two_field_b'], dl=r['dl_mf'], dl_alt=r['dl_mf_alt_lam'],
                  dl_bv=b['dl_mf'], s0=one['s0'], s0_bv=b['one']['s0'], B=one['B_eff'], B_bv=b['one']['B_eff'],
                  K=one['K_eff'], K_bv=b['one']['K_eff'], Lam=one['Lam_eff'], Lam_bv=b['one']['Lam_eff'],
                  V2V1=r['size_at_one_loop_vacuum']['V2_over_V1'], s2_over_s1=two.get('s0_over_s1'),
                  mt2_mR=r['one_mR_units']['mt2'], mt2_bv_mR=b['one']['mt2'] * x * x, lam2=two.get('lam'),
                  lam2_bv=b['two'].get('lam'))
    e = tab[x]
    print(f"x={x:g}: one {e['one']:.4f} ({e['one_bv']:.4f}, {e['one'] - e['one_bv']:+.4f}); two(a) {e['two']:.4f} "
          f"({e['two_bv']:.4f}, {e['two'] - e['two_bv']:+.4f}); (b) {e['b']:.4f} ({e['b_bv']:.4f}, {e['b'] - e['b_bv']:+.4f})")
    print(f"   lam1 {e['lam1']:+.7f} ({e['lam1_bv']:+.7f}, d {e['lam1'] - e['lam1_bv']:+.6f}); two_field_b {e['tfb']:+.7f}; dl_mf "
          f"{e['dl']:+.6e} (alt {e['dl_alt']:+.6e}, BV {e['dl_bv']:+.6e}); s0 rel {e['s0'] / e['s0_bv'] - 1:+.2e}; B "
          f"{e['B'] / e['B_bv'] - 1:+.2e}; K {e['K'] / e['K_bv'] - 1:+.4f}; Lam {e['Lam'] / e['Lam_bv'] - 1:+.4f}; V2/V1 {e['V2V1']:+.3e}; "
          f"s2/s1 {e['s2_over_s1']:.4f} (BV {b['two'].get('s0_over_s1')}); m_t^2 shift {e['mt2_mR'] - e['mt2_bv_mR']:+.4e} m_R^2; "
          f"lam2 {e['lam2']:+.7f} (BV {e['lam2_bv']:+.7f})")


def spr(v):
    return max(v) - min(v)


sp = dict(one=spr([tab[x]['one'] for x in tab]), one_bv=spr([tab[x]['one_bv'] for x in tab]),
          two=spr([tab[x]['two'] for x in tab]), two_bv=spr([tab[x]['two_bv'] for x in tab]),
          b=spr([tab[x]['b'] for x in tab]), b_bv=spr([tab[x]['b_bv'] for x in tab]))
print('spreads:', {k: round(v, 4) for k, v in sp.items()})
print(f"(a)-(b) at x=2: LD {tab[2.0]['two'] - tab[2.0]['b']:.4f}  BV {tab[2.0]['two_bv'] - tab[2.0]['b_bv']:.4f}")
print(f"lowest (b) margin to 122.2: LD {min(tab[x]['b'] for x in tab) - 122.2:.3f}, BV {min(tab[x]['b_bv'] for x in tab) - 122.2:.3f}")
print(f"one-loop at x=0.5 below window by {122.2 - tab[0.5]['one']:.3f}; x=2 one loop below upper edge by {128.2 - tab[2.0]['one']:.3f}")
st1 = Bt['stage1']; bst1 = bvb['stage1']
print(f"stage 1: LD (a,b,c) {st1['beta2_plane']['s4']:+.4e} {st1['beta2_plane']['s2h2']:+.4e} {st1['beta2_plane']['h4']:+.4e}; "
      f"BV {bst1['beta2_plane']['s4']:+.4e} {bst1['beta2_plane']['s2h2']:+.4e} {bst1['beta2_plane']['h4']:+.4e}; "
      f"residual {st1['fit_resid_rel']:.1e}; n_used {st1['n_used']}; tachyon-free {st1['tachyon_free']}; c6 {st1['c6']}")
print(f"   ratios b {st1['beta2_plane']['s2h2'] / bst1['beta2_plane']['s2h2']:.4f}, c {st1['beta2_plane']['h4'] / bst1['beta2_plane']['h4']:.4f}")
for x in (0.5, 2.0):
    q = btr[x]
    print(f"(b) x={x:g}: lam_b {q['lam_b']:+.7f} (BV {bvbr[x]['lam_b']:+.7f}); s0/s1 {q['s0_over_s1']:.4f}; d2 {q['d2_resid']:.1e}; "
          f"v4 before {q['v4_before']}; after {q['v4_after']}")

print('\n== Part R numbers')
for k in ('0.5', '1', '2'):
    f = Rk[k]['F']
    print(f"k={k}: M_h {f['Mh']:.4f} (aligned {Rk[k]['referee_F']['Mh']:.4f}, d {f['Mh'] - Rk[k]['referee_F']['Mh']:+.4f}; stored "
          f"{ri[k]['two']['Mh']:.4f}); lam {f['lam']:+.7f}; tau {f['tau']:+.6f} (x {math.exp(f['tau']):.4f}); s0 {f['s0']:.6f} "
          f"(stored {ri[k]['two']['s0']:.6f}); clamped {f['clamped']}; dl_mf {f['dl_mf']:+.4e} alt {f['dl_mf_alt_lam']:+.4e}; "
          f"angle {Rk[k]['angle_to_aligned']:.4f}; kappa {D['ri'][k]['kappa']['kappa']:+.4f} tau* {D['ri'][k]['kappa']['tau_star']:+.4f} "
          f"(x* {math.exp(D['ri'][k]['kappa']['tau_star']):.4f})")
spR = spr([Rk[k]['F']['Mh'] for k in Rk]); spA = spr([Rk[k]['referee_F']['Mh'] for k in Rk]); spS = spr([ri[k]['two']['Mh'] for k in ri])
print(f"spreads: LD {spR:.4f}, aligned {spA:.4f}, stored {spS:.4f}")

print('\n== labels (referee logic)')
one_in = inwin(tab[1.0]['one']); two_in = rows[1.0]['two']['vacuum'] and inwin(tab[1.0]['two'])
b_in = all(btr[x]['vacuum'] and inwin(btr[x]['Mh_b']) for x in (0.5, 2.0))
lab = 'LD-FAILS' if not (one_in and two_in) else ('LD-HOLDS' if b_in else 'LD-SHIFTS')
okk = {k: bool(Rk[k]['F']['vacuum']) and inwin(Rk[k]['F']['Mh']) for k in Rk}
lab_ri = 'LD-RI-FAILS' if not okk['1'] else ('LD-RI-HOLDS' if okk['0.5'] and okk['2'] else 'LD-RI-MARGINAL')
print('LD label:', lab, '| LD-RI label:', lab_ri, '| ld_score.json:', S['labels'])

print('\n== predictions (referee)')
VALLEY = -0.009788
dM1 = tab[1.0]['one'] - tab[1.0]['one_bv']; dM2 = tab[2.0]['one'] - tab[2.0]['one_bv']
angs = [D['bv'][x]['direction']['angle_first'] for x in ('0.5', '1', '2')] + [D['ri'][k]['direction']['angle_first'] for k in ('0.5', '1', '2')]
pred = dict(Q2=(tab[1.0]['lam1'], abs(tab[1.0]['lam1'] - VALLEY) <= 1e-4, abs(tab[1.0]['tfb'] - VALLEY)),
            Q3=(dM1, dM2, 0.1 <= dM1 <= 0.5 and 0.7 <= dM2 <= 2.8),
            Q4=(tab[2.0]['two'], tab[2.0]['two'] > 124.670),
            Q5=(sp['b'], sp['b'] < 1.75),
            Q8=(max(angs), max(angs) < 1e-3))
for k_, v in pred.items():
    print(k_, v)

print('\n== r1 vectors: support and angles between points')
vecs = {}
for x in ('0.5', '1', '2'):
    vecs[f'bv{x}'] = np.array(D['bv'][x]['r1'], float)
for k in ('0.5', '1', '2'):
    vecs[f'ri{k}'] = np.array(D['ri'][k]['r1'], float)
sup = {k: np.flatnonzero(np.abs(v) > 1e-14).tolist() for k, v in vecs.items()}
for k, s in sup.items():
    print(f'  {k}: |r1| {np.linalg.norm(vecs[k]):.15f}; nonzero components {len(s)}: {s}')
keys = list(vecs)
print('  angles (rad) between r1 vectors:')
for i, a in enumerate(keys):
    print('   ', a, ' '.join(f'{b}:{math.acos(min(1.0, abs(float(vecs[a] @ vecs[b])))):.4f}' for b in keys[i + 1:]))
out = dict(tab=tab, spreads=sp, labels=dict(LD=lab, LD_RI=lab_ri), predictions={k: list(v) for k, v in pred.items()},
           angles={a: {b: math.acos(min(1.0, abs(float(vecs[a] @ vecs[b])))) for b in keys} for a in keys}, support=sup)
(HERE / 'out_ref' / 'ref_ld_json.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
