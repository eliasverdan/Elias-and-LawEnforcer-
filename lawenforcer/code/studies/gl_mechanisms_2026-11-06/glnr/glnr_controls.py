"""glnr_controls.py -- Test GL-NR controls (run BEFORE the freeze; no decisive quantity is computed: every point
evaluated here is either at k = 1 (the record's own setting) or has M_3 above the window's largest M_3 at every k).

C1  the record reproduced at k = 1 with the record's code (chart route, the record's job overrides):
    (a) Test BAU run 1, T0-P(real)|H1, its best strict pass;
    (b) Test BAU-S, card S|H2 (P_F rule), its best strict pass, with the P_F record;
    (c) Test BAU-D, stage-1 job D2 M6 H2 (P_F rule, cell overrides), its best strict pass, with the P_F record;
    (d) the 'fixed vt' route (recorded physical parameters) at k = 1 for the same three points.
C2  GL-N's admitted-pass counts: (a) working/main_checks/check_gln_admitted.py rerun (read-only, output kept here) and
    compared line by line with its recorded output; (b) this library's reader: the 12 light admitted passes, the
    floors, and Test BAU-D's per-job strict counts.
C3  the H2 scaling of GL-N referee item 5 at one pass and one k: Test BAU-S S|H2's best strict pass (M_3 above every
    m3max(k)) at k = 1.5 with the absolute band and tail rule, against k = 1; then the moving band and tail as
    information; and the chart image (record's chart route with the shifted vt chart) against the fixed route.
C4  machinery: k = 1 limit bit for bit; restore; the override values at k = 1.4; the window cap; kappa tables.
C5  timing: exact evaluations; one reduced search job at k = 1 with the record's cap (T0, best fit, H2).
Output: glnr_controls_run<N>_output.txt and glnr_controls_run<N>.json.
"""
import sys
import json
import time
import math
import subprocess
sys.dont_write_bytecode = True
import glnr_lib as L

run = int(sys.argv[1]) if len(sys.argv) > 1 else 1
OUTP = L.GLNR / ('glnr_controls_run%d_output.txt' % run)
if OUTP.exists():
    raise SystemExit('ABORT: %s exists' % OUTP)
sys.stdout = L.Tee(OUTP)
B, S, D, R, np = L.B, L.S, L.D, L.R, L.np
print('GL-NR controls run %d, start %s' % (run, L.utc()))
env = L.environment()
for k, v in env.items():
    print('  env %-24s %s' % (k, v))
REC = dict(env=env)
FIELDS = ('R_lo', 'R_hi', 'R_core_lo', 'R_core_hi', 'R_seq_lo', 'R_seq_hi', 'R_c', 'Delta', 'DL2_max')


def rel(a, b):
    a, b = float(a), float(b)
    return abs(a - b) / max(abs(b), 1e-300)


def compare(e, r, tag, tol=1e-9, with_pf=False):
    worst = 0.0
    for f in FIELDS:
        worst = max(worst, rel(e[f], r[f]))
    worst = max(worst, max(rel(a, b) for a, b in zip(e['M'], r['M'])))
    flags = all(bool(e[f]) == bool(r[f]) for f in ('hierarchical', 'DL2', 'accepted'))
    line = '%s: worst rel dev %.2e over %s and M ; flags equal %s' % (tag, worst, ','.join(FIELDS), flags)
    ok = worst <= tol and flags
    if with_pf:
        pe, pr = e.get('pf') or {}, r.get('pf') or {}
        dw = max(rel(pe['window_abs_vt'][1], pr['window_abs_vt'][1]), rel(pe['window_abs_vt'][0], pr['window_abs_vt'][0]),
                 rel(pe['c_eff_Lambda'], pr['c_eff_Lambda']))
        okp = dw <= tol and pe.get('verdict') == pr.get('verdict')
        line += ' ; P_F window/c_eff dev %.2e, verdict %s (rec %s)' % (dw, pe.get('verdict'), pr.get('verdict'))
        ok = ok and okp
    print('  ' + line + ' -> ' + ('PASS' if ok else 'FAIL'))
    return ok, worst


def best_strict(exact):
    st = [L.numeric(e) for e in exact if L.is_strict(e)]
    return max(st, key=lambda e: e['R_lo'])


ctrl = {}
t_exact = []
# ---------------------------------------------------------------------------------------------------------- C1
print('\nC1 record reproduced at k = 1 (chart route, record overrides)')
assert L.is_restored()
run1 = L.load_json('bau_run_run1.json')
ra = best_strict(run1['cards']['T0-P(real)|H1']['exact'])
card = B.Card('T0-P(real)', 'R', history='H1')
cls = [c for c in card.classes if c[0] == int(ra['cls'])][0]
t0 = time.time()
ea = B.exact_eval(card, ra['u'], cls)
t_exact.append(('H1 run1 best', time.time() - t0))
print('  (a) Test BAU run 1 H1 best strict: R_lo %.10g R_hi %.10g M_3 %.6e cls %d vt %.4e (%.2f s)' % (
    ea['R_lo'], ea['R_hi'], ea['M'][2], ea['cls'], L.vt_of(ea), t_exact[-1][1]))
oka, _ = compare(ea, ra, '(a)')

sign = L.load_json('bau_sign_run_run1.json')
rb = best_strict(sign['jobs']['S|H2']['exact'])
B.fast_eval, B.exact_eval = S.wrapped_fast_eval, S.wrapped_exact_eval
S._MODE['rule'] = 'pf'
try:
    card = B.Card('T0-P(real)', 'R', history='H2')
    cls = [c for c in card.classes if c[0] == int(rb['cls'])][0]
    t0 = time.time()
    eb = B.exact_eval(card, rb['u'], cls)
    t_exact.append(('H2 BAU-S S best', time.time() - t0))
finally:
    S._restore()
print('  (b) Test BAU-S S|H2 best strict: R_lo %.10g M_3 %.6e P_F %s window %s (%.2f s)' % (
    eb['R_lo'], eb['M'][2], eb['pf']['verdict'], eb['pf']['window_abs_vt'], t_exact[-1][1]))
okb, _ = compare(eb, rb, '(b)', with_pf=True)

jobs = L.bau_d_jobs()
jc = [jb for jb in jobs if jb['stage'] == 1 and jb['j'] == 2 and jb['k'] == 6 and jb['history'] == 'H2'][0]
rc = best_strict(jc['res']['exact'])
try:
    D.set_cell(2, 6, 1)
    card = D.make_card('H2')
    cls = [c for c in card.classes if c[0] == int(rc['cls'])][0]
    t0 = time.time()
    ec = B.exact_eval(card, rc['u'], cls)
    t_exact.append(('H2 BAU-D D2M6 best', time.time() - t0))
finally:
    D.restore()
    B.S_SCAN = dict(L._ORIG['S_SCAN'])
print('  (c) Test BAU-D 1|D2 M6|H2 best strict: R_lo %.10g M_3 %.6e delta %.2f deg s23 %.4f P_F %s (%.2f s)' % (
    ec['R_lo'], ec['M'][2], math.degrees(ec['delta']), ec['s23'], ec['pf']['verdict'], t_exact[-1][1]))
okc, _ = compare(ec, rc, '(c)', with_pf=True)

print('  (d) the fixed-vt route at k = 1 (recorded physical parameters):')
okd = True
for tag, r, h in (('(a)', ra, 'H1'), ('(b)', rb, 'H2'), ('(c)', rc, 'H2')):
    t0 = time.time()
    ef = L.eval_fixed(r, 1.0, h, with_pf=True)
    t_exact.append(('fixed ' + tag, time.time() - t0))
    ok, _ = compare(ef, r, 'fixed ' + tag, tol=1e-8, with_pf=('pf' in r and r['pf'] is not None))
    okd &= ok
ctrl['C1'] = dict(pass_=bool(oka and okb and okc and okd), a=oka, b=okb, c=okc, d=okd,
                  points=dict(a=dict(M=ra['M'], R_lo=ra['R_lo']), b=dict(M=rb['M'], R_lo=rb['R_lo']),
                              c=dict(M=rc['M'], R_lo=rc['R_lo'])))
print('C1: %s' % ('PASS' if ctrl['C1']['pass_'] else 'FAIL'))
assert L.is_restored()

# ---------------------------------------------------------------------------------------------------------- C2
print('\nC2 GL-N admitted-pass counts')
chk = L.WORKING / 'main_checks' / 'check_gln_admitted.py'
recorded = (L.WORKING / 'main_checks' / 'check_gln_admitted_output.txt').read_text(encoding='utf-8')
envp = dict(__import__('os').environ, PYTHONIOENCODING='utf-8', PYTHONDONTWRITEBYTECODE='1')
p = subprocess.run([sys.executable, '-B', str(chk)], capture_output=True, text=True, encoding='utf-8', env=envp)
(L.GLNR / ('check_gln_admitted_rerun_run%d_output.txt' % run)).write_text(p.stdout + p.stderr, encoding='utf-8')
same = p.stdout.strip().splitlines() == recorded.strip().splitlines()
print('  (a) check_gln_admitted.py rerun (python %s): exit %d ; output identical to the recorded output: %s' % (
    env['python'], p.returncode, same))
pts = {}
for src, hist, bf, e, pfr in L.record_points():
    if not e.get('accepted') or 'M' not in e:
        continue
    if L.is_strict(e) and L.vt_of(e) > 0 and (e.get('pf') or {}).get('pf_consistent'):
        pts.setdefault(L.point_key(e), (max(e['M']), src, hist, bf))
vals = sorted(pts.values())
light = [v for v in vals if v[0] < 8.2e13]
bf_h2 = min(v[0] for v in vals if v[2] == 'H2' and v[3])
bf_h1 = min(v[0] for v in vals if v[2] == 'H1' and v[3])
fr_h2 = min(v[0] for v in vals if v[2] == 'H2')
fr_h1 = min(v[0] for v in vals if v[2] == 'H1')
print('  (b) admitted (strict, vt>0, P_F-consistent) distinct points: %d ; light (< 8.2e13): %d (V3-S %d, BAU-D %d)' % (
    len(vals), len(light), sum(1 for v in light if 'V3-S' in v[1]), sum(1 for v in light if 'BAU-D' in v[1])))
print('      floors: best-fit H2 %.4e, H1 %.4e ; any angles H2 %.4e, H1 %.4e' % (bf_h2, bf_h1, fr_h2, fr_h1))
mism = sum(1 for jb in jobs if jb['summary'].get('n_passing_strict') != sum(1 for e in jb['res']['exact'] if L.is_strict(e)))
print('      Test BAU-D per-job strict counts against the record\'s summaries: %d jobs, %d mismatches' % (len(jobs), mism))
okb2 = (len(light) == 12 and abs(bf_h2 - 8.8923e13) < 1e9 and abs(bf_h1 - 1.0832e14) < 1e10
        and abs(fr_h2 - 5.1266e13) < 1e9 and abs(fr_h1 - 1.0268e14) < 1e10 and mism == 0 and len(jobs) == 147)
ctrl['C2'] = dict(pass_=bool(same and p.returncode == 0 and okb2), rerun_identical=same, reader_ok=okb2,
                  n_light=len(light), floors=dict(bf_H2=bf_h2, bf_H1=bf_h1, free_H2=fr_h2, free_H1=fr_h1))
print('C2: %s' % ('PASS' if ctrl['C2']['pass_'] else 'FAIL'))

# ---------------------------------------------------------------------------------------------------------- C3
print('\nC3 the H2 scaling (referee item 5) at one pass and one k: Test BAU-S S|H2 best strict pass, k = 1.5')
assert max(rb['M']) > L.m3max(1.70)
k = 1.5
e1 = L.eval_fixed(rb, 1.0, 'H2', with_pf=True)
L.set_k(k, 'abs', tail='abs', cap='record')
ek = L.eval_fixed(rb, k, 'H2', with_pf=True)
snap = L.overrides_snapshot()
L.restore_k()
worst = max(rel(ek[f], e1[f]) for f in FIELDS + ('R_c_ph',))
dM = max(rel(a, b) for a, b in zip(ek['M'], e1['M']))
dK = float(np.max(np.abs(np.array(ek['K']) - np.array(e1['K'])) / np.maximum(np.abs(np.array(e1['K'])), 1e-300)))
p1, pk = e1['pf'], ek['pf']
rt = pk['T_b'] / p1['T_b'] * k * k
rw = pk['window_abs_vt'][1] / p1['window_abs_vt'][1] * k
rwl = pk['window_abs_vt'][0] / p1['window_abs_vt'][0] * k
dce = abs(pk['c_eff_Lambda'] - p1['c_eff_Lambda'])
print('  vt: %.6e -> %.6e (ratio %.12f) ; M_3 %.6e (rel dev %.1e) ; K rel dev %.1e' % (
    L.vt_of(rb), ek['vt_used'], ek['vt_used'] / e1['vt_used'], ek['M'][2], dM, dK))
print('  R_lo %.10g -> %.10g ; worst rel dev over R fields, Delta, DL2_max: %.2e' % (e1['R_lo'], ek['R_lo'], worst))
print('  P_F: T_b x k^2 ratio %.12f ; window upper edge x k ratio %.12f ; lower edge x k %.12f ; c_eff(Lambda) dev %.1e'
      % (rt, rw, rwl, dce))
print('  P_F margin (window_hi / vt): k=1 %.4f ; k=%.1f %.4f (expected ratio 1/k^2 = %.4f, got %.6f)' % (
    p1['window_abs_vt'][1] / e1['vt_used'], k, pk['window_abs_vt'][1] / ek['vt_used'], 1 / k ** 2,
    (pk['window_abs_vt'][1] / ek['vt_used']) / (p1['window_abs_vt'][1] / e1['vt_used'])))
ok3 = (worst <= 1e-8 and dM <= 1e-10 and dK <= 1e-8 and abs(rt - 1) <= 1e-10 and abs(rw - 1) <= 1e-10
       and abs(rwl - 1) <= 1e-10 and dce <= 1e-12 and abs(ek['vt_used'] / e1['vt_used'] / k - 1) <= 1e-14)
# information: moving band and tail
L.set_k(k, 'mov', tail='mov', cap='record')
em = L.eval_fixed(rb, k, 'H2', with_pf=True)
L.restore_k()
print('  information, moving band and tail at k = 1.5: R_lo %.6g (abs %.6g) ; window_hi x k^3 ratio %.10f ; P_F %s' % (
    em['R_lo'], ek['R_lo'], em['pf']['window_abs_vt'][1] / p1['window_abs_vt'][1] * k ** 3, em['pf']['verdict']))
# the chart image: the record's chart route with the shifted chart equals the fixed route
B.fast_eval, B.exact_eval = S.wrapped_fast_eval, S.wrapped_exact_eval
S._MODE['rule'] = 'pf'
try:
    L.set_k(k, 'abs', tail='abs', cap='record')
    card = B.Card('T0-P(real)', 'R', history='H2')
    cls = [c for c in card.classes if c[0] == int(rb['cls'])][0]
    ech = B.exact_eval(card, rb['u'], cls)
finally:
    L.restore_k()
    S._restore()
    B.S_SCAN = dict(L._ORIG['S_SCAN'])
dch = max(rel(ech[f], ek[f]) for f in FIELDS)
dvt = rel(ech['avt'], ek['avt'])
print('  chart image at k = 1.5 (record chart route, vt chart shifted by log10 k): |vt| rel dev %.1e ; R rel dev %.1e ;'
      ' P_F window rel dev %.1e' % (dvt, dch, rel(ech['pf']['window_abs_vt'][1], ek['pf']['window_abs_vt'][1])))
ok3 &= dvt <= 1e-12 and dch <= 1e-8
ctrl['C3'] = dict(pass_=bool(ok3), k=k, worst_R=worst, dM=dM, dK=dK, Tb_ratio=rt, whi_ratio=rw, chart_dvt=dvt,
                  chart_dR=dch, overrides=snap)
print('C3: %s' % ('PASS' if ok3 else 'FAIL'))
assert L.is_restored()

# ---------------------------------------------------------------------------------------------------------- C4
print('\nC4 machinery')
card = B.Card('T0-P(real)', 'R', history='H1')
cls = [c for c in card.classes if c[0] == int(ra['cls'])][0]
L.set_k(1.0, 'abs', tail='mov', cap='record')
card1 = B.Card('T0-P(real)', 'R', history='H1')
e_k1 = B.exact_eval(card1, ra['u'], cls)
same_k1 = all(e_k1[f] == ea[f] for f in FIELDS) and e_k1['M'] == ea['M']
L.restore_k()
print('  (a) set_k(1, abs, tail mov, record cap) equals the untouched record bit for bit (H1 point): %s' % same_k1)
print('  (b) restore_k -> is_restored: %s' % L.is_restored())
tabs = L.tables()
L.set_k(1.4, 'mov', tail='mov', cap='window')
sn = L.overrides_snapshot()
cardw = B.Card('T0-P(real)', 'R', history='H1')
ew = B.exact_eval(cardw, ra['u'], cls)
jp, jf, inf = B.fast_eval(cardw, np.asarray(ra['u'], float)[None], cls, tabs)
L.restore_k()
exp = dict(w=1.4 * L.W0, cap=L.m3max(1.4), M_WR=1.4 * L.MR0, T_G=1.4 * L.MR0 / 13, TAIL_M=1.4 * L.MR0 / 3,
           MDlo=1.4 * L.MR0 / 3, MDhi=3 * 1.4 * L.MR0)
okc4 = (abs(sn['w'] / exp['w'] - 1) < 1e-15 and abs(sn['cap'] / exp['cap'] - 1) < 1e-15
        and abs(sn['M_WR'] / exp['M_WR'] - 1) < 1e-15 and abs(sn['T_G'] / exp['T_G'] - 1) < 1e-15
        and abs(sn['TAIL_M'] / exp['TAIL_M'] - 1) < 1e-15 and abs(sn['MD_band'][0] / exp['MDlo'] - 1) < 1e-15
        and abs(sn['MD_band'][1] / exp['MDhi'] - 1) < 1e-15 and abs(sn['G_R'] - B.G_R) < 1e-15
        and abs(sn['H1']['T_c'] / exp['T_G'] - 1) < 1e-15 and sn['H2']['T_c'] == 1e12
        and abs(sn['VT_HI'] - (L._ORIG['VT_HI'] + math.log10(1.4))) < 1e-15)
print('  (c) overrides at k = 1.4 (mov, mov, window): %s ; %s' % (okc4, {k: sn[k] for k in (
    'w', 'cap', 'M_WR', 'G_R', 'T_G', 'TAIL_M', 'MD_band', 'VT_LO', 'VT_HI')}))
okd4 = (ew.get('accepted') is False) and not np.isfinite(jp[0]) and not np.isfinite(jf[0])
print('  (d) window cap at k = 1.4: the C1(a) point (M_3 %.4e > %.4e) exact accepted = %s ; fast J = %s, %s' % (
    ra['M'][2], L.m3max(1.4), ew.get('accepted'), jp[0], jf[0]))
fresh = [B.table_row(('thermal', 3)), B.table_row(('zero', 40)), B.table_row(('zero', 72))]
oke = all(np.array_equal(tabs[r[0]][r[1]], r[2]) and np.array_equal(tabs[r[0] + '_U'][r[1]], r[3]) for r in fresh)
print('  (e) kappa tables (pickle) equal three freshly built rows bit for bit: %s' % oke)
ctrl['C4'] = dict(pass_=bool(same_k1 and L.is_restored() and okc4 and okd4 and oke), k1=same_k1, values=okc4,
                  cap=okd4, tables=oke)
print('C4: %s' % ('PASS' if ctrl['C4']['pass_'] else 'FAIL'))

# ---------------------------------------------------------------------------------------------------------- C5
print('\nC5 timing')
for tag, dt in t_exact:
    print('  exact evaluation %-22s %.2f s' % (tag, dt))
B.S_SCAN = dict(A=20261108990000, B=20261108995000)      # timing seeds, used nowhere else
B.fast_eval, B.exact_eval = S.wrapped_fast_eval, S.wrapped_exact_eval
S._MODE['rule'] = 'pf'
try:
    R._init(tabs)
    card = B.Card('T0-P(real)', 'R', history='H2')
    t0 = time.time()
    res = B.run_card(card, tabs, 0, 9, 9, (12, 4, 2, 4, 1, ('A',)), log=lambda s: None)
    dt = time.time() - t0
finally:
    S._restore()
    B.S_SCAN = dict(L._ORIG['S_SCAN'])
nx = len(res['exact'])
print('  reduced search job (k = 1, record cap, P_F, best fit, H2, sizes (12, 4, 2, 4, 1, A)): %.0f s, %d exact points'
      % (dt, nx))
print('  per class: %s s' % ', '.join('%.0f' % s['seconds'] for s in res['stats']))
ctrl['C5'] = dict(pass_=True, exact=t_exact, reduced_job_s=dt, n_exact=nx)
assert L.is_restored()

allp = all(v['pass_'] for v in ctrl.values())
print('\nALL CONTROLS: %s' % ('PASS' if allp else 'FAIL'))
REC.update(controls=ctrl, all_pass=allp, end=L.utc())
(L.GLNR / ('glnr_controls_run%d.json' % run)).write_text(json.dumps(L.jsonable(REC), indent=1), encoding='utf-8')
print('done %s' % L.utc())
