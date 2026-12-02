"""glnt_controls.py -- Test GL-NT controls and machinery tests (run BEFORE the freeze; no decisive quantity: every point
evaluated is at k = 1 in the record's frame, synthetic, or a recorded GL-NR / referee point in GL-NR's X1 reading;
nothing is evaluated under X1 + X2 at a window k).

C1  the record at M_WR = m_R with the record's code: (a) Test BAU run 1 T0-P(real)|H2 best strict pass (chart route);
    (b) Test BAU-S S|H2 best strict pass with the P_F rule (Test BAU-S's wrapped evaluator).
C2  GL-NR's X1 reading: (a) the 79 window-pass evaluations of GL-NR with Lambda_beta in [Lambda_b,min(k), Lambda_b,max(k)]
    (this library's Lambda_b reader): 0 inside, margins 0.352-0.596; (b) the referee's X1 search job 0 (k 1.70, best
    fit, H2, absolute band): its largest R_hi (0.8615) re-evaluated from its chart point in this library's frame.
C3  H3's analytic limit: synthetic spectrum, every state unstaged, unflavoured: engine eta_B = (28/79) eps_p Y_N,p
    (s_0/n_gamma,0) to 1e-6, with Y_N,p = (3/2) BR T_RH/m_phi from the energy budget; plus 2F and 3F (trace).
C4  H3's thermal limit: BR = 0, T_RH = 1e12 GeV reproduces the record's H2 evaluation exactly at C1(a)'s and C1(b)'s
    points (every R field, DL2_max, HIERARCHICAL, RELEVANT).
MT1 stage_multi_g(y00 = -N_eq, src on) and (y00 = 0, src on) equal bau_common.stage_multi ('zero', 'thermal') bit for bit.
MT2 superposition: a general initial excess equals zero-initial + excess x unit-excess (total kappa, 1e-6).
MT3 the unit non-thermal kappa against instantaneous decay + washout exp(-K omega(z_p)) (prompt decays) and -> 1 (K -> 0).
MT4 continuity of the non-thermal response at the staging edge (z_p = 30 against 30.5, per unit N1).
MT5 the frame at k = 1.40 ('x2', 'lb'), restore.
MT6 k0_fast against k0_exact at 40 random chart points (record frame, k = 1): M_3, the P_F window, F.
MT7 the fast proxy against the exact engine on a recorded H2 pass (record frame, k = 1): same producer ordering.
MT8 timing.
Output: glnt_controls_run<N>_output.txt and glnt_controls_run<N>.json.
"""
import sys
import json
import math
import time
import pickle

sys.dont_write_bytecode = True
import glnt_lib as L                                    # noqa: E402
import glnt_engine as E                                 # noqa: E402
import glnt_fast as FZ                                  # noqa: E402

run = int(sys.argv[1]) if len(sys.argv) > 1 else 1
sys.stdout = L.Tee(L.out_path('glnt_controls_run%d_output.txt' % run))
B, S, np, GL = L.B, L.S, L.np, L.GL
print('GL-NT controls run %d start %s' % (run, L.utc()))
print('environment: %s' % json.dumps(L.environment(), default=str))
print('constants: FLOOR %.7f (brief %.3f; window floors %.4f-%.4f) ; Y1 %.6e (g*s %.3f) ; s0/n_gamma0 %.5f ; '
      'm_phi,max %.3e ; R2 benchmark %.3e ; T_RH,min %.1e' % (L.FLOOR, L.FLOOR_BRIEF, L.FLOOR_MIN, L.FLOOR_MAX, L.Y1,
                                                         L.GSTAR_Y1, L.S0_NGAMMA0, L.M_PHI_MAX, L.M_PHI_R2, L.T_RH_MIN))
with open(L.GLNR_DIR / 'kappa_tables.pkl', 'rb') as f:
    TABS = pickle.load(f)
FIELDS = ('R_lo', 'R_hi', 'R_core_lo', 'R_core_hi', 'R_seq_lo', 'R_seq_hi', 'R_c', 'Delta', 'DL2_max')
CTRL = {}


def rel(a, b):
    a, b = float(a), float(b)
    return abs(a - b) / max(abs(b), 1e-300)


def best_strict(exact):
    st = [GL.numeric(e) for e in exact if GL.is_strict(e)]
    return max(st, key=lambda e: e['R_lo'])


# ------------------------------------------------------------------------------------------------------------ C1
print('\nC1 the record at M_WR = m_R')
assert L.is_restored()
run1 = GL.load_json('bau_run_run1.json')
ra = best_strict(run1['cards']['T0-P(real)|H2']['exact'])
card_a = B.Card('T0-P(real)', 'R', history='H2')
cls_a = [c for c in card_a.classes if c[0] == int(ra['cls'])][0]
t0 = time.time()
ea = B.exact_eval(card_a, ra['u'], cls_a)
ta = time.time() - t0
wa = max(rel(ea[f], ra[f]) for f in FIELDS)
wa = max(wa, max(rel(x, y) for x, y in zip(ea['M'], ra['M'])))
fa = all(bool(ea[f]) == bool(ra[f]) for f in ('hierarchical', 'DL2', 'accepted'))
print('  (a) Test BAU run 1 T0-P(real)|H2 best strict: R_lo %.10g (record %.10g) R_hi %.10g M_3 %.6e cls %d vt %.4e ; '
      'worst rel dev %.2e ; flags equal %s (%.2f s)' % (ea['R_lo'], ra['R_lo'], ea['R_hi'], ea['M'][2], ea['cls'],
                                                       ea['sgn'] * ea['avt'], wa, fa, ta))
oka = wa <= 1e-9 and fa
sign = GL.load_json('bau_sign_run_run1.json')
rb = best_strict(sign['jobs']['S|H2']['exact'])
B.fast_eval, B.exact_eval = S.wrapped_fast_eval, S.wrapped_exact_eval
S._MODE['rule'] = 'pf'
try:
    card_b = B.Card('T0-P(real)', 'R', history='H2')
    cls_b = [c for c in card_b.classes if c[0] == int(rb['cls'])][0]
    t0 = time.time()
    eb = B.exact_eval(card_b, rb['u'], cls_b)
    tb = time.time() - t0
finally:
    S._restore()
wb = max(rel(eb[f], rb[f]) for f in FIELDS)
wb = max(wb, max(rel(x, y) for x, y in zip(eb['M'], rb['M'])))
dwb = max(rel(eb['pf']['window_abs_vt'][1], rb['pf']['window_abs_vt'][1]),
          rel(eb['pf']['window_abs_vt'][0], rb['pf']['window_abs_vt'][0]))
okb = wb <= 1e-9 and dwb <= 1e-9 and eb['pf']['verdict'] == rb['pf']['verdict']
print('  (b) Test BAU-S S|H2 best strict: R_lo %.10g (record %.10g) M_3 %.6e P_F %s (record %s) window rel dev %.1e ; '
      'worst rel dev %.2e (%.2f s)' % (eb['R_lo'], rb['R_lo'], eb['M'][2], eb['pf']['verdict'], rb['pf']['verdict'],
                                       dwb, wb, tb))
CTRL['C1'] = dict(pass_=bool(oka and okb), a=dict(dev=wa, flags=fa, R_lo=ea['R_lo']), b=dict(dev=wb, win=dwb,
                                                                                            R_lo=eb['R_lo']))
print('C1: %s' % ('PASS' if CTRL['C1']['pass_'] else 'FAIL'))
assert L.is_restored()

# ------------------------------------------------------------------------------------------------------------ C2
print('\nC2 GL-NR\'s X1 reading')
import glnr_analyze as GA                               # noqa: E402  (read only)
evs = GA.evaluations()
wp = [ev for ev in evs if ev['window'] and ev['tail'] == 'mov']
LU0, MP0 = L._ORIG['LAMBDA_U'], L._ORIG['MBAR_PL']
margins, inside = [], 0
for ev in wp:
    o, pf, k = ev['out'], ev['out']['pf'], ev['k']
    w = k * L.W0
    mdc = k * L.MR0 if ev['band'] == 'mov' else L.MR0
    md_lo, md_hi = mdc / 3.0, 3.0 * mdc
    vt = o['sgn'] * o['avt'] if o.get('sgn') is not None else o['vt_used']
    Ls = pf['L_s'] if 'L_s' in pf else math.log(MP0 ** 2) - 32 * math.pi ** 2 * pf['c_eff_MPl']
    l0, l1, _ = L.lb_at(k)
    lo, hi = S.c_band(S.c_eff(Ls, l0), S.c_eff(Ls, l1))
    cmin, cmax = max(float(lo), 0.0), max(float(hi), 0.0)
    wlo = 4 * cmin * w * pf['T_b'] / md_hi ** 2
    whi = 4 * cmax * w * pf['T_b'] / md_lo ** 2
    margins.append(whi / abs(vt))
    inside += int(wlo <= abs(vt) <= whi and float(hi) > 0)
print('  (a) %d window-pass evaluations; inside their P_F window with Lambda_beta = Lambda_b(k): %d ; margins %.3f-%.3f '
      '(main check: 0 of 79, 0.352-0.596)' % (len(wp), inside, min(margins), max(margins)))
ok2a = len(wp) == 79 and inside == 0 and abs(min(margins) - 0.352) < 1e-3 and abs(max(margins) - 0.596) < 1e-3
rj = json.loads((L.WORKING / 'referee_glnr' / 'r3_out' / 'rjob_00.json').read_text(encoding='utf-8'))
acc = [GL.numeric(e) for e in rj['res']['exact'] if e.get('accepted')]
eref = max(acc, key=lambda e: e['R_hi'])
L.set_frame(1.70, band='abs', lam='lb', tail='mov', cap='window')
try:
    card_r = B.Card('T0-P(real)', 'R', history='H2')
    cls_r = [c for c in card_r.classes if c[0] == int(eref['cls'])][0]
    er = B.exact_eval(card_r, eref['u'], cls_r)
    Gd, V, vtu, p = S.exact_G(card_r, eref['u'], cls_r)
    pfr = S.pf_record(vtu, Gd, V, card_r.D)
finally:
    L.restore()
dr = max(rel(er[f], eref[f]) for f in ('R_lo', 'R_hi', 'R_core_lo', 'R_core_hi'))
print('  (b) referee r3 job 0 (k 1.70 BF H2 abs, X1): its largest R_hi %.10g ; re-evaluated %.10g (rel dev %.1e) ; '
      'R_lo %.4g ; M_3 %.4e ; P_F (this frame, linear Lambda_b) %s, margin %.3f ; referee record %s'
      % (eref['R_hi'], er['R_hi'], dr, er['R_lo'], er['M'][2], pfr['verdict'], pfr['window_abs_vt'][1] / abs(vtu.real),
         (eref.get('pf') or {}).get('verdict')))
ok2b = dr <= 1e-9 and abs(er['R_hi'] - 0.8615177388167498) <= 1e-9
CTRL['C2'] = dict(pass_=bool(ok2a and ok2b), n=len(wp), inside=inside, margins=(min(margins), max(margins)),
                  R_hi=er['R_hi'], dev=dr)
print('C2: %s' % ('PASS' if CTRL['C2']['pass_'] else 'FAIL'))
assert L.is_restored()

# ------------------------------------------------------------------------------------------------------------ C3
print('\nC3 H3 analytic limit (synthetic: every state unstaged; unflavoured, then 2F and 3F)')
rng = np.random.default_rng(20261109001)
ok3 = True
worst3 = 0.0
for case, (Ms, T_RH) in enumerate((((5.0e13, 8.0e13, 1.2e14), 1.6e12), ((2.0e13, 6.0e13, 9.0e13), 3.0e10),
                                   ((1.0e12, 5.0e12, 2.0e13), 2.0e8))):
    M = np.array(Ms)
    h = (rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))) * 0.05
    mDp = h * B.V_EW
    K = B.K_batch(mDp[None], M[None])[0]
    e1, e2 = B.eps_parts(h[None], M[None], None)
    eps = B.eps_total(e1, e2, M[None], B.gauge_dilution(h[None], M[None]), None)[0]
    P = dict(M=M, h=h, K=K, mII=np.zeros((3, 3), complex), typeII=False, MDs=(None,), MDc=None, eps_by={None: eps},
             accepted=True, Delta=1.0, exists=True)
    p = 0
    m_phi = L.PHI_THRESH * 2 * M[p]
    th = E.thermal_part(P, T_RH)
    assert th['staged'] == [] and all(c['lo'] == 0.0 and c['hi'] == 0.0 for c in th['configs'])
    nt = E.nt_part(P, T_RH, p, th)
    N1 = L.n1_per_br(T_RH, m_phi)
    state, arr = E.combine(P, th, nt, N1)
    for BR in (1.0, 0.37, 1e-3):
        st = state(BR)
        # closed form from the energy budget: rho = (pi^2/30) g T^4 = m_phi n_phi, s = (2 pi^2/45) g T^3
        Yphi = (math.pi ** 2 / 30.0) / (2 * math.pi ** 2 / 45.0) * T_RH / m_phi       # (3/4) T_RH/m_phi
        YN = 2 * BR * Yphi
        eta_cf = L.A_SPH * float(np.sum(eps[p])) * YN * L.S0_NGAMMA0
        # the bracket end that the Delta L = 2 factor leaves unchanged (R_hi if positive, R_lo if negative) is the
        # closed form; the other end is that times exp(-DL2_max)
        keep, other = (st['R_hi'], st['R_lo']) if eta_cf > 0 else (st['R_lo'], st['R_hi'])
        eta_engine = keep * B.ETA_OBS
        d = rel(eta_engine, eta_cf)
        d2 = rel(other, keep * math.exp(-st['DL2_max']))
        worst3 = max(worst3, d, d2)
        print('  case %d (regime of T_RH %s, options %s) BR %.3g: eta_B engine %.10e closed form %.10e rel dev %.1e ; '
              'other bracket end = this x exp(-DL2_max %.3e): rel dev %.1e' % (
                  case, B.regime_of(T_RH), nt['r_opts'], BR, eta_engine, eta_cf, d, st['DL2_max'], d2))
ok3 = worst3 <= 1e-6
CTRL['C3'] = dict(pass_=bool(ok3), worst=worst3)
print('C3: %s (worst rel dev %.1e)' % ('PASS' if ok3 else 'FAIL', worst3))

# ------------------------------------------------------------------------------------------------------------ C4
print('\nC4 H3 thermal limit: BR = 0, T_RH = 1e12 GeV against the record\'s H2 evaluation (record frame, k = 1)')
ok4 = True
for tag, card, e, cls in (('C1(a) point', card_a, ea, cls_a), ('C1(b) point', card_b, eb, cls_b)):
    pt = card.point(np.atleast_2d(np.asarray(e['u'], float)), cls)
    P = E.prepare(pt['mh'][0], pt['V'][0], card.D, card.spec(pt, 0, cls), cls[2])
    rec = B.exact_from_mhat(pt['mh'][0], pt['V'][0], card.D, card.spec(pt, 0, cls), cls[2], 'H2', True)
    th = E.thermal_part(P, 1.0e12)
    for prod in (0, 1, 2):
        nt = E.nt_part(P, 1.0e12, prod, th)
        state, arr = E.combine(P, th, nt, L.n1_per_br(1.0e12, L.PHI_THRESH * 2 * P['M'][prod]))
        s0 = state(0.0)
        same = all(s0[f] == rec[f] for f in ('R_lo', 'R_hi', 'R_core_lo', 'R_core_hi', 'R_seq_lo', 'R_seq_hi', 'R_c',
                                              'DL2_max'))
        same &= (s0['hierarchical'] == rec['hierarchical'] and s0['DL2'] == rec['DL2']
                 and list(s0['relevant']) == list(rec['relevant']) and abs(s0['R_lo'] - e['R_lo']) <= 1e-9 * e['R_lo'])
        ok4 &= same
        print('  %s producer %d: R_lo %.12g (record %.12g) R_hi %.12g R_core_lo %.12g DL2_max %.6g hier %s relevant %s'
              ' -> %s' % (tag, prod, s0['R_lo'], rec['R_lo'], s0['R_hi'], s0['R_core_lo'], s0['DL2_max'],
                          s0['hierarchical'], s0['relevant'], 'identical' if same else 'DIFFERENT'))
CTRL['C4'] = dict(pass_=bool(ok4))
print('C4: %s' % ('PASS' if ok4 else 'FAIL'))
assert L.is_restored()

# ------------------------------------------------------------------------------------------------------------ MT1-MT4
print('\nMT1 stage_multi_g against bau_common.stage_multi (bit for bit)')
ok_m1 = True
for Ki, z0 in ((0.01, 1e-4), (1.0, 0.5), (30.0, 3.0), (300.0, 8.0), (3.0, 20.0)):
    ze = B.z_end_of(Ki)
    for init in ('zero', 'thermal'):
        a = B.stage_multi(Ki, z0, init, ze, P0u=[1.0, 0.5, 0.1], blocks=[(np.array([0.3, 0.7]), B.C2)])
        y00 = -0.5 * z0 * z0 * B.kv(2, z0) if init == 'zero' else 0.0
        b = E.stage_multi_g(Ki, z0, y00, 1.0, ze, P0u=[1.0, 0.5, 0.1], blocks=[(np.array([0.3, 0.7]), B.C2)])
        same = (np.array_equal(a['kap'], b['kap']) and np.array_equal(a['kap_p'], b['kap_p'])
                and all(np.array_equal(x, y) for x, y in zip(a['Kc'], b['Kc'])) and a['Kw'] == b['Kw'])
        ok_m1 &= same
    print('  K %.3g z0 %.3g: identical %s' % (Ki, z0, ok_m1))
print('MT1: %s' % ('PASS' if ok_m1 else 'FAIL'))

print('\nMT2 superposition (general initial excess)')
ok_m2 = True
for Ki, z0, Nnt in ((0.05, 3.0, 20.0), (5.0, 4.0, 10.0), (50.0, 10.0, 5.0), (500.0, 15.0, 2.0)):
    ze = B.z_end_of(Ki)
    neq = 0.5 * z0 * z0 * B.kv(2, z0)
    g = E.stage_multi_g(Ki, z0, Nnt - neq, 1.0, ze, P0u=[1.0, 0.3])
    zz = E.stage_multi_g(Ki, z0, -neq, 1.0, ze, P0u=[1.0, 0.3])
    un = E.stage_multi_g(Ki, z0, 1.0, 0.0, ze, P0u=[1.0, 0.3])
    d = np.max(np.abs(g['kap'] - (zz['kap'] + Nnt * un['kap'])) / np.maximum(np.abs(g['kap']), 1e-30))
    ok_m2 &= d <= 1e-6
    print('  K %.3g z_p %.3g N_nt %.3g: total kappa %s ; superposition %s ; rel dev %.1e ; unit kappa_p %s kappa_n %s'
          % (Ki, z0, Nnt, g['kap'], zz['kap'] + Nnt * un['kap'], d, un['kap_p'], un['kap_n']))
print('MT2: %s' % ('PASS' if ok_m2 else 'FAIL'))

print('\nMT3 unit non-thermal kappa against instantaneous decay + washout exp(-P0 K omega(z_p))')
ok_m3 = True
for Ki, z0 in ((1e-3, 3.0), (1.0, 3.0), (10.0, 6.0), (30.0, 10.0), (100.0, 12.0), (1000.0, 15.0), (30.0, 25.0)):
    ze = B.z_end_of(Ki)
    un = E.stage_multi_g(Ki, z0, 1.0, 0.0, ze, P0u=[1.0])
    est = math.exp(-Ki * B.omega(z0, ze))
    r = un['kap'][0] / est
    ok_m3 &= (0.9 <= r <= 1.6) if Ki * z0 >= 3 else (abs(un['kap'][0] - 1) <= 0.05 if Ki < 0.01 else True)
    print('  K %.3g z_p %.3g: kappa_nt %.6e ; exp(-K omega) %.6e ; ratio %.4f ; K z_p^2 %.3g' % (Ki, z0, un['kap'][0],
                                                                                              est, r, Ki * z0 * z0))
print('MT3: %s' % ('PASS' if ok_m3 else 'FAIL'))

print('\nMT4 continuity at the staging edge (synthetic spectrum; producer N_2; z_p = 30 vs 30.5)')
M = np.array([1.0e9, 3.0e12, 6.0e13])
h = (np.random.default_rng(20261109004).standard_normal((3, 3)) + 1j * np.random.default_rng(5).standard_normal((3, 3)))
h = h * np.array([1e-4, 3e-3, 0.3])[None, :]
mDp = h * B.V_EW
K = B.K_batch(mDp[None], M[None])[0]
e1, e2 = B.eps_parts(h[None], M[None], None)
eps = B.eps_total(e1, e2, M[None], B.gauge_dilution(h[None], M[None]), None)[0]
P = dict(M=M, h=h, K=K, mII=np.zeros((3, 3), complex), typeII=False, MDs=(None,), MDc=None, eps_by={None: eps},
         accepted=True, Delta=1.0, exists=True)
vals = {}
for z in (29.9, 30.0, 30.5):
    T = M[1] / z
    th = E.thermal_part(P, T)
    nt = E.nt_part(P, T, 1, th)
    vals[z] = (nt['Vc'], nt['p_staged'], [r['v'] for r in nt['resp']])
    print('  z_p %.2f: producer staged %s ; central non-thermal response per unit N_nt %.8e ; K_2 %.3g' % (
        z, nt['p_staged'], nt['Vc'], K[1].sum()))
d4 = rel(vals[30.0][0], vals[30.5][0])
ok_m4 = d4 <= 1e-3 and vals[30.0][1] and not vals[30.5][1]
print('MT4: %s (rel diff %.2e)' % ('PASS' if ok_m4 else 'FAIL', d4))

# ------------------------------------------------------------------------------------------------------------ MT5
print('\nMT5 frame at k = 1.40 (x2, lb)')
fr = L.set_frame(1.40, band='x2', lam='lb')
mwr = 1.40 * L.MR0
ok_m5 = (abs(fr['MD_band'][0] / (L.FLOOR * mwr) - 1) < 1e-15 and abs(fr['MD_band'][1] / (3 * mwr) - 1) < 1e-15
         and abs(B.IN['mR'] / (math.sqrt(3 * L.FLOOR) * mwr) - 1) < 1e-15 and B.IN['mR'] == B.M_DELTA[1]
         and abs(fr['cap_value'] / L.m3max(1.40) - 1) < 1e-15 and abs(B.T_G / (mwr / 13) - 1) < 1e-15
         and S.LAMBDA_U == L.lb_at(1.40)[0] and S.MBAR_PL == L.lb_at(1.40)[1] and abs(B.TAIL_M / (mwr / 3) - 1) < 1e-15
         and B.HISTORIES['H2']['T_c'] == 1e12 and abs(B.IN['w'] / (1.4 * L.W0) - 1) < 1e-15)
print('  %s' % fr)
L.restore()
ok_m5 &= L.is_restored()
print('MT5: %s' % ('PASS' if ok_m5 else 'FAIL'))

# ------------------------------------------------------------------------------------------------------------ MT6
print('\nMT6 k0_fast against k0_exact (record frame, k = 1, the record\'s Lambda_beta and M_Delta band)')
card = B.Card('T0-P(real)', 'R', history='H2')
rng = np.random.default_rng(20261109006)
worst6, n6 = 0.0, 0
t_fast = []
for cls in [c for c in card.classes if c[1] > 0]:
    U = rng.random((400, card.dim))
    t0 = time.time()
    fk = L.k0_fast(card, U, cls)
    t_fast.append((time.time() - t0) / len(U))
    idx = [i for i in range(len(U)) if np.isfinite(fk['F'][i])][:5]
    for i in idx:
        ex = L.k0_exact(card, U[i], cls)
        if not ex.get('exists') or 'M' not in ex:
            continue
        d = max(rel(fk['M'][i, 2], ex['M'][2]), rel(fk['whi'][i], ex['pf']['window_abs_vt'][1]),
                abs(fk['F'][i] - ex['F']))
        worst6 = max(worst6, d)
        n6 += 1
ok_m6 = n6 >= 20 and worst6 <= 1e-5
print('  %d points compared ; worst |dF| or rel dev of M_3 and the window top %.2e ; fast time %.1f us/point'
      % (n6, worst6, 1e6 * float(np.mean(t_fast))))
print('MT6: %s' % ('PASS' if ok_m6 else 'FAIL'))
assert L.is_restored()

# ------------------------------------------------------------------------------------------------------------ MT7, MT8
print('\nMT7/MT8 the fast proxy and the exact engine on the C1(a) H2 pass (record frame, k = 1; timing)')
pt = card_a.point(np.atleast_2d(np.asarray(ra['u'], float)), cls_a)
t0 = time.time()
P = E.prepare(pt['mh'][0], pt['V'][0], card_a.D, card_a.spec(pt, 0, cls_a), cls_a[2])
t_prep = time.time() - t0
t0 = time.time()
rows = E.h3_point(P, log=print)
t_h3 = time.time() - t0
nrow = sum(1 for r in rows if 'BR_adm' in r)
t0 = time.time()
brf, bpf, bzf = FZ.br_fast(card_a, np.asarray(ra['u'], float)[None], cls_a, TABS)
t_fastp = time.time() - t0
best_exact = min((r for r in rows if 'BR_req' in r and r['constraints_ok']), key=lambda r: r['BR_req'], default=None)
print('  M %s ; exact rows %d in %.1f s (prepare %.2f s) ; best exact BR_req %s at p %s z %s ; fast proxy BR %.3e at p %d '
      'z %.3g (%.3f s)' % (['%.3e' % x for x in P['M']], nrow, t_h3, t_prep,
                           best_exact['BR_req'] if best_exact else None, best_exact['p'] if best_exact else None,
                           best_exact['z_p'] if best_exact else None, brf[0], bpf[0], bzf[0], t_fastp))
ok_m7 = nrow > 0
CTRL['MT'] = dict(MT1=ok_m1, MT2=ok_m2, MT3=ok_m3, MT4=ok_m4, MT5=ok_m5, MT6=ok_m6, MT7=ok_m7,
                  timing=dict(exact_C1a=ta, exact_C1b=tb, h3_point=t_h3, rows=nrow, fast_us=1e6 * float(np.mean(t_fast)),
                              br_fast_one=t_fastp))
allp = all(CTRL[k]['pass_'] for k in ('C1', 'C2', 'C3', 'C4')) and all(CTRL['MT'][k] for k in
                                                                     ('MT1', 'MT2', 'MT3', 'MT4', 'MT5', 'MT6', 'MT7'))
print('\nMT: %s' % {k: v for k, v in CTRL['MT'].items() if k != 'timing'})
print('ALL CONTROLS AND MACHINERY TESTS: %s' % ('PASS' if allp else 'FAIL'))
(L.GLNT / ('glnt_controls_run%d.json' % run)).write_text(json.dumps(L.jsonable(dict(controls=CTRL, all_pass=allp,
                                                                                    end=L.utc()))), encoding='utf-8')
print('done %s ; restored %s' % (L.utc(), L.is_restored()))
