"""msj_controls.py -- Test M-J, controls K1-K14 (protocol section 2).

Usage (Codex CPython 3.12 runtime, PYTHONIOENCODING=utf-8, from SR/scripts):
  python msj_controls.py [--run N]                      real run (only after the freeze)
  MSJ_DRY=1 python msj_controls.py [--run N]            dry run (pre-freeze; output in SR/notes/test_mj_2026-10-01/dry)
  MSJ_DRY=1 MSJ_THETA0_SIGMA=1 python msj_controls.py   dry run including K7b and K12 (Sigma at theta = 0; ONCE)
-> msj_controls_runN_output.txt, msj_controls.json, msj_controls_runN.json

K1  prefix hash (real runs), pinned modules and input records, own sha256 (in startup)
K2  s_min recomputed from Test BAU-L's record (V6-L pooled strict passes, doublet.sin2) equals the declared S_MIN;
    the per-history counts and ranges as recorded; the ladder's rungs (H2's least, H1's second, H1's largest) as
    declared
K3  the cached beta tables: T2's coefficient checks (K-T2-1); the closure of dt2_quartics' full one-loop tensor on the
    22 invariants and its agreement with the tables (K-T2-2); beta22 (vectorised) against dt2_quartics.Beta.beta
K4  Test M's recorded point (LRT, Mbar_Pl, n* 1.5583386) through Test M's code path reproduces the record; the 22-coupling
    running (run22) reproduces T2's recorded couplings at m_R (f_L = f and f_L = 0) and K-T4-1's full-running Schur
    complement; the MPP condition in the explicit running at k_tr (K-T2-4)
K5  the two-doublet matching on synthetic couplings: the invariants along the light direction; the generalised Schur
    complement against direct minimisation of the full tree potential (k = 1 and 3); the mass-matrix structure; Q4's
    formula: the phi_d diagonal mass^2 with equal bare column masses is s^2 M_H^2 - c_pi2R w^2/2; the referee's
    ref_check1 C at T2's recorded f_L = 0 couplings reproduced (1e-4; printed to 4 decimals there)
K6  the code path of R8-R11 at Test M's point: the pass-through is bit-identical to the engine; at sin^2 = 0 the PS
    segment is unchanged and the SM boundary is (g, y_t^PS, the full-running Schur complement); at sin^2 = 0.3 the SM
    boundary is (cos(theta) y_t^PS, lambda_light); m_nu3 x cos^2(theta); the consistency and record fields ((c) on
    Phi's quartic, I-16 option (A); c_light and consistent_light for RV-c-light; the light-direction minimum and its
    location inside the PS region; Q4's phi_d record and the kappa_H at which it turns positive; the X_L directions'
    own minimum); the target factor (m_nu3/m_nu3^engine = cos^2(theta) x 0.050/target); the context is restored; a gauge
    fit under the context is unchanged; the mixed matching at sin^2 = 0 equals the engine (SM boundary, M_h, M_t,
    consistency) and at sin^2 = 0.3 uses the engine's truncated quartics
K7  the engine-matching path against records: (a) Test M's central fit (LRT) through this process with no context;
    (b) [Sigma, theta = 0, engine matching; real run, or dry with MSJ_THETA0_SIGMA=1] M-Sigma's central anchor (a
    fixed-n solve at its recorded n* from its recorded solution, M_h and M_t to 1e-5 GeV) and its starting guess
K8  the full-running matching at theta = 0 with f_L = f reproduces T4.A's fit (LRT, Mbar_Pl): n* to 1e-4, M_t to 2e-3
K9  the label logic on synthetic records: M-Sigma's member rules with a census (built on M-Sigma's central curve) and
    the census over the three parts (R12's coverage range); the map: the kappa_H grid (1/(9c^2); kappa_L = 1, 2 at
    g_R = 0.541), the cells and their list order, the interpolated target, I-17's target path, the curves declared at
    B*; the path, B* (PASS:
    the widest W_exp; FAIL: the smallest miss; ties by list order; defaults), the census pairing per f_L reading, the
    census labels of all twelve cells (including MARGINAL + INCONCLUSIVE; a census target), the census queue's order,
    the label of the map (robust, conditional, INCONCLUSIVE, INCOMPLETE, round 2's reading-conditional M3,
    the baseline rule M2, stand-in-limited M3, a census target), the qualifiers Q1, Q2, Q4, Q6, Q7, stand_in_only, the ladder's
    coverage and counts, the schedule on both paths (and forced), m8 (a target from a consistent item-2 root only),
    RV-c-light on synthetic light flags, the strict-pass counts; referee r3: a census code failure voids the cell's
    outcome (m1), the census and its label on the INCONCLUSIVE path (m2), the driver's job list plan_jobs (m3)
K10 the collect code on M-Sigma's own central records (curve and census, run 1) reproduces M-Sigma's collect record;
    m2: compare_curves on M-Sigma's run-1 curve against itself gives every difference 0
K11 the blindness guard (truth table; in a dry run an actual refusal before any integration)
K12 [Sigma, theta = 0, the M-J matching; real run, or dry with MSJ_THETA0_SIGMA=1] fixed-n solves at M-Sigma's central
    anchor and at 10^16.00 (their recorded n* and solutions): the theta = 0 baseline against M-Sigma's records.  With
    MATCH = 'mixed' (theta = 0 is M-Sigma's model) each converged pair must agree to 1e-5 GeV with the same consistency;
    with MATCH = 'full' the shifts, the consistency and the failing conditions are recorded (the full running is a
    model change at theta = 0, not a code check).  K12 fails on a code failure (and, mixed, on a disagreement); a solve
    that does not converge is "not evaluable (solver)" and passes.  (Dry run 2 of the builder had sanity bounds
    |dM_h| < 2.5, |dM_t| < 0.5 GeV for the full matching; its anchor shift -6.18 GeV showed that the bound tested the
    model, not the code: build report I-15.)
K13 R13, the multiple-point condition on the light-direction tree quartic (VMPP-light): beta(c_Phi1) at zero quartics
    equals box_h - 6 y_t^4 - 2 y_nu^4 (the normalisation of Q's residual); the pass-through with mpp = 'phi'; the
    light residual -beta_light(k_tr)/box_h exactly, the standard residual kept; at theta = 0 the two agree; a Q solve
    with the light condition (LRT, Test M's n*, sin^2 = 0.05; Sigma-free) has beta_light(k_tr) = 0; R11's light log (the
    Q solve's n) annotates an item-2 root summary with that point's light-direction consistency
K14 T_33, T_u3 and the ladder's T_33 from Test BAU-L's record with Test BAU's own code (bau_common, pinned): each pass's
    light matrix at m_R from its card, class, point u and recorded vt; m_I = m_D (wG)^-1 m_D^T (T0's m_D = V^dag diag(D)
    V, n = 1) and m_II = vt G^*; the reproduction of m_nu (1e-12) and of the recorded heavy masses (1e-9); m_D diagonal
    in the rotated basis and (V m_I V^T)_33 = D_3^2 [V (wG)^-1 V^T]_33 (1e-20); T_33 = 0.050 eV |(m_I)_33|/m3 equal to
    the declared values (1e-12 relative); T_M3 = 0.050 eV (D_3^2/M_3)/m3 equal to VM3's T_M3 at s_min and to the ladder's
    recorded values; T_u3 = 0.050 eV |a_I|/m3 (a_I + a_II = m3) equal to T_U3 at s_min (record); |a_II|/m3,
    the phase, |(V u3)_3|^2 and T_33(n) recorded (C-T0)
"""
import sys
import pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import msj_common as MJ
ctx = MJ.startup('controls', __file__)
import math
import json
import time
import copy
import itertools
import numpy as np

S, P, M, E, C, J, QT = MJ.S, MJ.P, MJ.M, MJ.E, MJ.C, MJ.J, MJ.QT
say, hdr = MJ.say, MJ.hdr
IDX = MJ.IDX
T0 = time.time()
out = {}
rng = np.random.default_rng(20261001)


def fmt_ok(b):
    return 'PASS' if b else 'FAIL'


def rec_json(rel):
    return json.loads((MJ.SR / rel).read_text(encoding='utf-8'))


def solve_rec(mem, k, n, snap, fb_snap):
    """A fixed-n Q solve, as msig_common.solve_point, whose record is msig_common.point_record_x (with R11's matching
    record and the failing conditions), plus the failed solves and the wrapper counters."""
    S.reset_stats()
    kw = P.kw_of(k)
    with S.member_ctx(mem), S.q_guard(), J.swap_content(M.CONTENTS[mem['content']]):
        st = P.mkstate(snap)
        fbk = (np.array(fb_snap['u'], float), float(fb_snap['Mt']))
        try:
            s = M.q_at(float(n), kw, st, fbk)
        except Exception as ex:
            return dict(error=str(ex)[:300], failed_solves=list(S.FAILED), wrapper=S.stats_snapshot())
        pr = S.point_record_x(s, kw)
    pr.update(n=float(n), logk=math.log10(k), failed_solves=list(S.FAILED), wrapper=S.stats_snapshot(),
              failing=S.failing_of(pr['consistency']))
    return pr


# ================================================================================================================
hdr('K1: prefix, pinned modules and input records, own sha256')
k1_ok = bool(ctx['pins_ok'] and (ctx['prefix_ok'] or MJ.DRY))
say('  prefix %s (%s) ; pins and inputs %s ; source %s' % (ctx['prefix'], 'PASS' if ctx['prefix_ok'] else
                                                           ('not frozen: dry run' if MJ.DRY else 'FAIL'),
                                                           fmt_ok(ctx['pins_ok']), ctx['source_sha256']))
say('  K1 %s' % fmt_ok(k1_ok))
out['K1'] = dict(ok=k1_ok, prefix=ctx['prefix'], prefix_ok=ctx['prefix_ok'], pins=ctx['pins'], inputs=ctx['inputs'],
                 source_sha256=ctx['source_sha256'], rebindings=ctx['rebindings'])

# ================================================================================================================
hdr('K2: s_min from Test BAU-L\'s record (verdict[\'V6-L pooled\'][\'strict_records\'], doublet.sin2)')
smin, per, who = MJ.s_min_from_record()
lad2 = MJ.ladder_from_record()
k2_ok = bool(smin == MJ.S_MIN and round(smin, 4) == 0.1317 and per['H1']['n'] == 9 and per['H2']['n'] == 49 and
             per['H1']['max'] == MJ.S2_TOP and MJ.S2_TOP == 0.5135206948707665
             and [(k, s2) for k, s2, _, _, _ in lad2] == [(k, s2) for k, s2, _, _ in MJ.LADDER])
say('  s_min = %r (declared %r) ; H1: %d passes, %.4f-%.4f, cards %s ; H2: %d passes, %.4f-%.4f, cards %s'
    % (smin, MJ.S_MIN, per['H1']['n'], per['H1']['min'], per['H1']['max'], per['H1']['cards'], per['H2']['n'],
       per['H2']['min'], per['H2']['max'], per['H2']['cards']))
say('  the least-admixed pass: %s' % who)
say('  the ladder from the record: %s ; declared %s' % (lad2, [(k, s2) for k, s2, _, _ in MJ.LADDER]))
say('  K2 %s' % fmt_ok(k2_ok))
out['K2'] = dict(ok=k2_ok, s_min=smin, per_history=per, least_admixed=who, ladder=lad2)

# ================================================================================================================
hdr('K3: the cached beta tables (T2\'s K-T2-1 and K-T2-2 on the cache; beta22 against dt2_quartics.Beta.beta)')
t3 = time.time()
bt = MJ.tables()
i_tR, i_qR, i_P1, i_p1, i_p2 = IDX['tR'], IDX['qR'], IDX['Phi1'], IDX['pi1R'], IDX['pi2R']
Qs = lambda k, i, j: bt.Q[k, i, j] + (bt.Q[k, j, i] if i != j else 0.0)
chk = dict(
    box_alpha=(bt.box['44'][i_tR], bt.box['4R'][i_tR], bt.box['RR'][i_tR]),
    box_beta=(bt.box['44'][i_qR], bt.box['4R'][i_qR], bt.box['RR'][i_qR]),
    scal_alpha=(Qs(i_tR, i_tR, i_tR), Qs(i_tR, i_tR, i_qR), Qs(i_tR, i_qR, i_qR)),
    scal_beta=(Qs(i_qR, i_tR, i_tR), Qs(i_qR, i_tR, i_qR), Qs(i_qR, i_qR, i_qR)),
    cas_X=(bt.S['4'][i_tR, i_tR] / 4, bt.S['R'][i_tR, i_tR] / 4),
    box_lams=(bt.box['44'][i_tR] + bt.box['44'][i_qR], bt.box['4R'][i_tR] + bt.box['4R'][i_qR],
              bt.box['RR'][i_tR] + bt.box['RR'][i_qR]),
    box_lamhs_RR=(bt.box['RR'][i_p1] + bt.box['RR'][i_p2]) / 2,
    box_pi2R_all=max(abs(bt.box[k][i_p2]) for k in bt.box),
    box_lamh=(bt.box['LL'][i_P1], bt.box['RR'][i_P1], bt.box['LR'][i_P1]),
    cas_h=(bt.S['L'][i_P1, i_P1] / 4, bt.S['R'][i_P1, i_P1] / 4),
    yleg=(bt.Y['Phi'][i_P1, i_P1], bt.Y['XR'][i_tR, i_tR], bt.Y['Phi'][i_p1, i_p1], bt.Y['XR'][i_p1, i_p1]),
    # the L-side images used by the light direction (parity of the machinery: X_L carries X_R's SU(4) weights)
    box_alphaL=(bt.box['44'][IDX['tL']], bt.box['4L'][IDX['tL']], bt.box['LL'][IDX['tL']]),
    box_betaL=(bt.box['44'][IDX['qL']], bt.box['4L'][IDX['qL']], bt.box['LL'][IDX['qL']]),
    box_pi2L_all=max(abs(bt.box[k][IDX['pi2L']]) for k in bt.box))
want = dict(box_alpha=(0.84375, 3.375, 1.125), box_beta=(2.25, -2.25, 0.0), scal_alpha=(48.0, 48.0, 12.0),
            scal_beta=(0.0, 24.0, 24.0), cas_X=(1.875, 0.75), box_lams=(99 / 32, 9 / 8, 9 / 8), box_lamhs_RR=9 / 8,
            box_pi2R_all=0.0, box_lamh=(9 / 8, 9 / 8, 3 / 4), cas_h=(0.75, 0.75), yleg=(4.0, 4.0, 2.0, 2.0),
            box_alphaL=(0.84375, 3.375, 1.125), box_betaL=(2.25, -2.25, 0.0), box_pi2L_all=0.0)
dev1 = max(float(np.max(np.abs(np.atleast_1d(chk[k]) - np.atleast_1d(want[k])))) for k in want)
for k in want:
    say('  K-T2-1 %-13s got %s want %s' % (k, np.round(np.atleast_1d(chk[k]), 12).tolist(), want[k]))


class _Full:
    pass


fb_ = _Full()
fb_.R4, fb_.RL, fb_.RR = QT.generators()
fb_.T = QT.invariant_tensors()
fb_.V = np.array([T.ravel() for T in fb_.T])
fb_.G = fb_.V @ fb_.V.T
fb_.Ginv = np.linalg.inv(fb_.G)
say('  dt2_quartics generators and invariant tensors built (%.0f s)' % (time.time() - t3))
poly = []
for _ in range(4):
    phi = rng.normal(size=QT.NF)
    a, b = QT.invariants_direct(phi), QT.invariants_tensor(fb_.T, phi)
    poly.append(float(np.max(np.abs(a - b) / np.maximum(np.abs(a), 1e-12))))
cl = []
for _ in range(3):
    c = rng.normal(scale=0.1, size=22)
    g4, gL, gR, yt, yn, f, fL = rng.uniform(0.3, 0.8, size=7)
    B = QT.Beta.full_beta_tensor(fb_, c, g4, gL, gR, yt, yn, f, fL)
    coef, res = QT.Beta.project(fb_, B)
    fast = QT.Beta.beta(bt, c, g4, gL, gR, yt, yn, f, fL)
    ybox = QT.Beta.beta(bt, np.zeros(22), 0, 0, 0, yt, yn, f, fL)
    cl.append((res, float(np.max(np.abs(coef - (fast - ybox))))))
vb = []
for _ in range(25):
    c = rng.normal(scale=0.15, size=22)
    a7 = rng.uniform(0.2, 1.2, size=7)
    x1 = QT.Beta.beta(bt, c, *a7)
    x2 = MJ.beta22(c, *a7)
    vb.append(float(np.max(np.abs(x1 - x2)) / max(1e-300, float(np.max(np.abs(x1))))))
k3_ok = bool(dev1 < 1e-10 and max(poly) < 1e-10 and max(x[0] for x in cl) < 1e-10 and max(x[1] for x in cl) < 1e-8
             and max(vb) < 1e-13)
say('  K-T2-1 max deviation %.1e ; invariant polynomials %.1e ; closure residuals %s ; tables against the full tensor %s ; '
    'beta22 against Beta.beta max rel %.1e (%.0f s)' % (dev1, max(poly), ['%.1e' % x[0] for x in cl],
                                                       ['%.1e' % x[1] for x in cl], max(vb), time.time() - t3))
say('  K3 %s' % fmt_ok(k3_ok))
out['K3'] = dict(ok=k3_ok, K_T2_1=dict(got={k: np.atleast_1d(v).tolist() for k, v in chk.items()}, max_dev=dev1),
                 poly=max(poly), closure=[x[0] for x in cl], tables_vs_full=[x[1] for x in cl], beta22_vs_Beta=max(vb))

# ================================================================================================================
hdr('K4: Test M\'s recorded point (LRT) and T2\'s recorded 22 couplings at m_R')
MP = rec_json('results/mp_run.json')
CEN = MP['central']
D2 = rec_json('results/dt2_run.json')
with J.swap_content(M.CONTENTS['LRT']):
    u0, Mt0 = M.content_guess('LRT', log=say)
    stateM = dict(u=np.array(u0, float), Mt=CEN['Mt'], s=None)
    sM = M.q_at(CEN['n'], {}, stateM, (np.array(u0, float), Mt0))
ptM = sM['point']
trM = ptM['tr']
d_ktr = float(np.max(np.abs(np.array(ptM['y_ktr'][:6]) - np.array(CEN['y_ktr'][:6])) / np.abs(np.array(CEN['y_ktr'][:6]))))
d_mR = float(np.max(np.abs(np.array(ptM['y_mR']) - np.array(CEN['y_mR'])) / np.maximum(np.abs(np.array(CEN['y_mR'])), 1e-6)))
k4a = bool(abs(ptM['Mt'] - CEN['Mt']) < 1e-4 and abs(ptM['Mh'] - CEN['Mh']) < 1e-4 and d_ktr < 1e-6 and d_mR < 1e-6)
say('  Test M point: M_h %.6f (record %.6f), M_t %.6f (record %.6f); y(k_tr) rel %.1e, y(m_R) rel %.1e -> %s'
    % (ptM['Mh'], CEN['Mh'], ptM['Mt'], CEN['Mt'], d_ktr, d_mR, fmt_ok(k4a)))
segM = trM.segments[0][0]
c22 = {}
devs = {}
for fl, key in (('f', 'central'), ('zero', 'fL0')):
    sol = MJ.run22(segM, trM.t_start, trM.tm, fl)
    c22[fl] = np.array(sol.y[:, -1])
    devs[fl] = max(abs(c22[fl][IDX[n]] - D2[key]['c_mR'][n]) for n in MJ.NAMES)
    say('  run22 f_L = %-4s: max |c_k(m_R) - T2 record (%s)| = %.1e' % (fl, key, devs[fl]))
gRM = float(trM.yps_m[2])
lam_rec = MJ.light_quartic(np.array([D2['central']['c_mR'][n] for n in MJ.NAMES]), 0.0, gRM, 1.0)['lam_light']
lam_run = MJ.light_quartic(c22['f'], 0.0, gRM, 1.0)['lam_light']
yk = ptM['y_ktr']
b0 = MJ.beta22(np.zeros(22), yk[0], yk[1], yk[2], yk[3], yk[4], yk[5], yk[5])
boxh = C.box_h(yk[1], yk[2])
k4_ok = bool(k4a and devs['f'] < 1e-12 and devs['zero'] < 1e-12 and abs(lam_run - lam_rec) < 1e-12
             and abs(lam_rec - (-0.0162287582)) < 5e-11 and abs(b0[i_P1]) / boxh < 1e-10)
say('  the full-running Schur complement (theta = 0): from the record %.12f, from run22 %.12f, K-T4-1 -0.0162287582'
    % (lam_rec, lam_run))
say('  K-T2-4: beta(c_Phi1) at k_tr = %.2e (box_h %.6f)' % (b0[i_P1], boxh))
bl = {}
for fl in ('f', 'zero'):
    b0f = MJ.beta22(np.zeros(22), yk[0], yk[1], yk[2], yk[3], yk[4], yk[5], yk[5] if fl == 'f' else 0.0)
    row = []
    for s2 in [0.0, 0.05, 0.10, MJ.S_MIN] + [r[1] for r in MJ.LADDER]:
        c2 = 1.0 - s2
        row.append(c2 * c2 * b0f[i_P1] + s2 * s2 * (b0f[IDX['tL']] + b0f[IDX['qL']]) + c2 * s2 * (b0f[IDX['pi1L']] + b0f[IDX['pi2L']]))
    bl[fl] = row
    say('  recorded (issue I-4): 16 pi^2 beta of the light-direction tree quartic at k_tr, f_L = %-4s, on the grid: %s'
        % (fl, ['%+.4f' % v for v in row]))
say('  K4 %s' % fmt_ok(k4_ok))
out['K4'] = dict(ok=k4_ok, Mt=ptM['Mt'], Mh=ptM['Mh'], d_ktr=d_ktr, d_mR=d_mR, dev_c22=devs, lam_record=lam_rec,
                 lam_run22=lam_run, beta_Phi1_ktr=float(b0[i_P1]), box_h=boxh, beta_light_tree_ktr=bl, gR_mR=gRM)

# ================================================================================================================
hdr('K5: the two-doublet matching on synthetic couplings (invariants; direct minimisation; mass matrix)')
t5 = time.time()


def put(phi, blk, k, z):
    o, n = QT.BLK[blk]
    phi[o + k] += math.sqrt(2.0) * z.real
    phi[o + n + k] += math.sqrt(2.0) * z.imag


def config(h, theta, XR30=0.0, orient='doublet'):
    c, s = math.cos(theta), math.sin(theta)
    phi = np.zeros(QT.NF)
    for i in range(2):
        put(phi, 'Phi', 2 * i + 0, c * h[i])
    eh = np.array([h[1], -h[0]])
    for i in range(2):
        put(phi, 'XL', 2 * 3 + i, s * np.conj(h[i]) if orient == 'doublet' else s * eh[i])
    put(phi, 'XR', 2 * 3 + 0, complex(XR30))
    return phi


def mix_term(phi):
    Phi, XR, XL, _, _ = QT.fields(phi)
    return complex(np.trace(Phi.conj().T @ XL.conj().T @ XR))


wA = 0.0
wE = 0.0
for trial in range(5):
    h = rng.normal(size=2) + 1j * rng.normal(size=2)
    th = rng.uniform(0.05, 1.4)
    c, s = math.cos(th), math.sin(th)
    h2 = float(np.vdot(h, h).real)
    inv = QT.invariants_direct(config(h, th))
    wnt = np.zeros(22)
    for n, v in (('Phi1', c ** 4), ('tL', s ** 4), ('qL', s ** 4), ('pi1L', c * c * s * s), ('pi2L', c * c * s * s)):
        wnt[IDX[n]] = v * h2 * h2
    wA = max(wA, float(np.max(np.abs(inv - wnt))) / h2 ** 2)
    inv_e = QT.invariants_direct(config(h, th, orient='eps'))
    wE = max(wE, abs(inv_e[IDX['pi2L']]) / h2 ** 2, abs(mix_term(config(h, th, 1.0, 'eps'))) / h2)
    wA = max(wA, abs(abs(mix_term(config(h, th, 1.0))) - c * s * h2) / h2)
o_P, n_P = QT.BLK['Phi']; o_R, n_R = QT.BLK['XR']; o_L, n_L = QT.BLK['XL']
ACT = list(range(o_P, o_P + 2 * n_P)) + [o_R + 6, o_R + 7, o_R + n_R + 6, o_R + n_R + 7] + \
      [o_L + 6, o_L + 7, o_L + n_L + 6, o_L + n_L + 7]
NA = len(ACT)
pos = {g: i for i, g in enumerate(ACT)}
TS = [T[np.ix_(ACT, ACT, ACT, ACT)] for T in fb_.T]
I_PHI00, I_XL30, I_XR30 = pos[o_P + 0], pos[o_L + 6], pos[o_R + 6]


def embed(x):
    phi = np.zeros(QT.NF)
    phi[ACT] = x
    return phi


def cubic_tensor(f3):
    E3 = np.zeros((NA, NA, NA))
    e = np.eye(NA)
    for p in range(NA):
        for q in range(p, NA):
            for r in range(q, NA):
                x, y, z = e[p], e[q], e[r]
                v = (f3(x + y + z) - f3(x + y) - f3(x + z) - f3(y + z) + f3(x) + f3(y) + f3(z))
                for (a, b, cc) in set(itertools.permutations((p, q, r))):
                    E3[a, b, cc] = v
    return E3


def quad_matrix(f2):
    Bm = np.zeros((NA, NA))
    e = np.eye(NA)
    for p in range(NA):
        for q in range(p, NA):
            v = 0.5 * (f2(e[p] + e[q]) - f2(e[p]) - f2(e[q]))
            Bm[p, q] = Bm[q, p] = v
        Bm[p, p] = f2(e[p])
    return Bm


C3 = cubic_tensor(lambda x: 2.0 * mix_term(embed(x)).real)
Bcol0 = quad_matrix(lambda x: float(np.sum(np.abs(QT.fields(embed(x))[0][:, 0]) ** 2)))
Bcol1 = quad_matrix(lambda x: float(np.sum(np.abs(QT.fields(embed(x))[0][:, 1]) ** 2)))
BtR = quad_matrix(lambda x: float(np.sum(np.abs(QT.fields(embed(x))[1]) ** 2)))
BtL = quad_matrix(lambda x: float(np.sum(np.abs(QT.fields(embed(x))[2]) ** 2)))


class Pot:
    def __init__(self, cc, m2u, m2d, m2L, m2R, mu, k):
        self.T = sum(ck * Tk for ck, Tk in zip(cc, TS))
        self.M2 = 2.0 * (m2u * Bcol0 + m2d * Bcol1 + m2L * BtL + m2R * BtR)
        self.mu, self.k = mu, k

    def all(self, x):
        Tx = np.tensordot(self.T, x, axes=([3], [0]))
        Txx = np.tensordot(Tx, x, axes=([2], [0]))
        Txxx = Txx @ x
        V = float(Txxx @ x) / 24.0 + 0.5 * float(x @ self.M2 @ x)
        g = Txxx / 6.0 + self.M2 @ x
        H = Txx / 2.0 + self.M2
        C3x = np.tensordot(C3, x, axes=([2], [0]))
        A, gA, HA = float((C3x @ x) @ x) / 6.0, (C3x @ x) / 2.0, C3x
        if self.k == 1:
            V += self.mu * A; g = g + self.mu * gA; H = H + self.mu * HA
        else:
            B = float(x @ BtR @ x); gB = 2.0 * BtR @ x; HB = 2.0 * BtR
            V += self.mu * A * B
            g = g + self.mu * (gA * B + A * gB)
            H = H + self.mu * (HA * B + np.outer(gA, gB) + np.outer(gB, gA) + A * HB)
        return V, g, 0.5 * (H + H.T)


def minimise(pot, h, nh, x0, iters=60):
    Pc = np.eye(NA) - np.outer(nh, nh)
    x = x0.copy()
    x = x - nh * (nh @ x) + h * nh
    for it in range(iters):
        V, g, H = pot.all(x)
        w_, U = np.linalg.eigh(Pc @ H @ Pc)
        keep = w_ > 1e-9 * max(1.0, abs(w_).max())
        step = -U[:, keep] @ ((U[:, keep].T @ (Pc @ g)) / w_[keep])
        x = x + step
        if np.max(np.abs(step)) < 1e-15:
            break
    V, g, H = pot.all(x)
    return V, x


cases5 = []
for trial in range(4):
    cc = rng.uniform(-0.08, 0.08, size=22)
    cc[IDX['tR']] = rng.uniform(-0.05, 0.02); cc[IDX['qR']] = rng.uniform(0.10, 0.25)
    cc[IDX['pi2R']] = rng.uniform(0.05, 0.15)
    cases5.append(('random %d' % trial, cc, float(rng.uniform(0.02, 0.6)), float(rng.uniform(0.45, 0.65)),
                   float(rng.uniform(0.6, 1.6)), 1 if trial % 2 == 0 else 3))
cases5.append(('T2 central couplings, s2 = s_min', np.array([D2['central']['c_mR'][n] for n in MJ.NAMES]), MJ.S_MIN, gRM,
               1.0, 1))
cases5.append(('T2 f_L = 0 couplings, s2 = 0.40', np.array([D2['fL0']['c_mR'][n] for n in MJ.NAMES]), 0.40, gRM, 1.0, 1))
wB, wC = 0.0, 0.0
rows5 = []
for (lab, cc, s2, gR_, MHr, k) in cases5:
    c, s = math.sqrt(1.0 - s2), math.sqrt(s2)
    w = 1.0
    mR = gR_ * w / 2.0
    MH2 = (MHr * mR) ** 2
    lam_s = cc[IDX['tR']] + cc[IDX['qR']]
    b = -c * s * MH2
    m2u = s * s * MH2 - (cc[IDX['pi1R']] + cc[IDX['pi2R']]) * w * w / 2.0
    m2L = c * c * MH2 - (cc[IDX['rho']] + cc[IDX['rhop']]) * w * w / 2.0
    m2d = 0.7 * mR ** 2 - cc[IDX['pi1R']] * w * w / 2.0
    mu = b * math.sqrt(2.0) / w if k == 1 else b * 2.0 * math.sqrt(2.0) / w ** 3
    pot = Pot(cc, m2u, m2d, m2L, -lam_s * w * w, mu, k)
    x0 = np.zeros(NA); x0[I_XR30] = w
    V0, g0_, H0 = pot.all(x0)
    blk = H0[np.ix_([I_PHI00, I_XL30], [I_PHI00, I_XL30])]
    ev, evec = np.linalg.eigh(blk)
    vl = evec[:, 0] * np.sign(evec[0, 0])
    wC = max(wC, abs(ev[0]) / MH2, abs(ev[1] - MH2) / MH2, abs(vl[0] - c), abs(vl[1] - s))
    nh = np.zeros(NA); nh[I_PHI00] = c; nh[I_XL30] = s
    hs = np.array([0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14, 0.16])
    Vref, x = minimise(pot, 0.0, nh, x0)
    Vs = []
    for hh in hs:
        Vh, x = minimise(pot, hh, nh, x)
        Vs.append(Vh - Vref)
    A = np.array([[hh ** (2 * j) for j in range(1, 6)] for hh in hs])
    lam_num = 4.0 * np.linalg.lstsq(A, np.array(Vs), rcond=None)[0][1]
    lam_f = MJ.light_quartic(cc, s2, 2.0 * math.sqrt(k) * MHr * mR / w, 1.0)['lam_light']   # k M_H^2/w^2 = (g^2/4)
    rel = abs(lam_num - lam_f) / max(abs(lam_f), 1e-3)
    wB = max(wB, rel)
    rows5.append(dict(case=lab, s2=s2, k=k, MH_over_mR=MHr, lam_direct=lam_num, lam_formula=lam_f, rel=rel))
    say('  %-34s s2 %.4f k %d M_H/m_R %.3f : lambda direct %+.10f formula %+.10f (rel %.1e)'
        % (lab, s2, k, MHr, lam_num, lam_f, rel))
wQ4 = 0.0                                         # Q4 (m10): the phi_d diagonal mass^2, PQ-symmetric bare masses
PHID = [pos[o_P + 1], pos[o_P + 3], pos[o_P + n_P + 1], pos[o_P + n_P + 3]]
for (lab, cc, s2, gR_, MHr, k) in cases5:
    c, s = math.sqrt(1.0 - s2), math.sqrt(s2)
    w = 1.0
    mR = gR_ * w / 2.0
    MH2 = (MHr * mR) ** 2
    lam_s = cc[IDX['tR']] + cc[IDX['qR']]
    b = -c * s * MH2
    m2u = s * s * MH2 - (cc[IDX['pi1R']] + cc[IDX['pi2R']]) * w * w / 2.0
    m2L = c * c * MH2 - (cc[IDX['rho']] + cc[IDX['rhop']]) * w * w / 2.0
    mu = b * math.sqrt(2.0) / w if k == 1 else b * 2.0 * math.sqrt(2.0) / w ** 3
    potq = Pot(cc, m2u, m2u, m2L, -lam_s * w * w, mu, k)
    x0 = np.zeros(NA); x0[I_XR30] = w
    _, _, Hq = potq.all(x0)
    want = s * s * MH2 - cc[IDX['pi2R']] * w * w / 2.0
    wQ4 = max(wQ4, max(abs(Hq[i, i] - want) for i in PHID) / max(abs(want), MH2))
say('  Q4: the phi_d diagonal mass^2 with equal bare column masses equals s^2 M_H^2 - c_pi2R w^2/2: worst rel %.1e' % wQ4)
# m10: the referee's ref_check1 part C at T2's recorded f_L = 0 couplings (Test M's point), printed to 4 decimals there
_cpi2R_T2 = float(D2['fL0']['c_mR']['pi2R'])
_kwd = 4.0 / ((1.0 - MJ.S_MIN) * gRM ** 2)         # m_chi = w_d (the referee's last row, kappa_H = 15.75)
refC5 = [(kH, MJ.S_MIN * kH - 2.0 * _cpi2R_T2 / gRM ** 2, want)
         for kH, want in [(1.0 / 3.0, -0.8149), (1.0, -0.7271), (3.0, -0.4637), (_kwd, +1.2152)]]
wRC = max(abs(a - b) for _, a, b in refC5)
say('  m10: the referee\'s ref_check1 C at T2\'s f_L = 0 couplings (c_pi2R %+.5f, g_R(m_R) %.5f): %s ; worst %.1e'
    % (_cpi2R_T2, gRM, ['kappa_H %.2f: %+.4f (ref %+.4f)' % t for t in refC5], wRC))
k5_ok = bool(wA < 1e-12 and wE < 1e-12 and wB < 1e-6 and wC < 1e-10 and wQ4 < 1e-10 and wRC < 1e-4)
say('  invariants along the light direction: worst %.1e ; the eps orientation (pi2L, mixing term): worst %.1e ; '
    'generalised Schur complement vs direct minimisation: worst rel %.1e ; mass matrix: worst %.1e (%.0f s)'
    % (wA, wE, wB, wC, time.time() - t5))
say('  K5 %s' % fmt_ok(k5_ok))
out['K5'] = dict(ok=k5_ok, invariants=wA, eps_orientation=wE, schur_vs_direct=wB, mass_matrix=wC, phid_formula=wQ4,
                 ref_check1_C=refC5, ref_check1_C_worst=wRC, cases=rows5)

# ================================================================================================================
hdr('K6: the code path of R8-R11 at Test M\'s point')
uM = np.array(sM['u'], float)
cfgM = dict(ptM['cfg'])
xM = np.array(uM[:3], float)
c_dr = dict(cfgM)
c_dr['pl_yuk_L'] = (float(uM[3]), float(uM[4]), float(uM[5]))
tZ = math.log(E.INPUTS['MZ'])
k6 = {}
with J.swap_content(M.CONTENTS['LRT']):
    tr1 = E.down_run(xM, 0.0, c_dr, t_end=tZ, dense=True)
    tr0 = S._ORIG_DOWN_RUN(xM, 0.0, c_dr, t_end=tZ, dense=True)
    dA = max(float(np.max(np.abs(np.asarray(tr1.y_end) - np.asarray(tr0.y_end)))),
             float(np.max(np.abs(np.asarray(tr1.yps_m) - np.asarray(tr0.yps_m)))),
             float(np.max(np.abs(tr1.sm.y - tr0.sm.y))) if tr1.sm.y.shape == tr0.sm.y.shape else 1.0)
    k6['a_passthrough_max_diff'] = dA
    with MJ.mj_ctx(0.0, 'f', 1.0):
        pt0 = C.run_point(uM, cfgM)
    trF = pt0['tr']
    segF = trF.segments[0][0]
    dPS = float(np.max(np.abs(segF.y - tr0.segments[0][0].y))) if segF.y.shape == tr0.segments[0][0].y.shape else 1.0
    g123 = E.match_ps_to_sm(trF.yps_m, cfgM['v7'], cfgM['content'])
    bnd0 = np.array([g123[0], g123[1], g123[2], trF.yps_m[3], trF.mj['lam_light']])
    k6['b_ps_segment_diff'] = dPS
    k6['b_lam_light_vs_K4'] = abs(trF.mj['lam_light'] - lam_run)
    k6['b_sm_boundary_diff'] = float(np.max(np.abs(trF.sm.y[:, 0] - bnd0)))
    with MJ.mj_ctx(0.3, 'zero', 2.0):
        pt3 = C.run_point(uM, cfgM)
    tr3 = pt3['tr']
    seg3 = tr3.segments[0][0]
    sol3 = MJ.run22(seg3, tr3.t_start, tr3.tm, 'zero')
    gR3 = float(seg3.sol(tr3.tm)[2])
    lq3 = MJ.light_quartic(sol3.y[:, -1], 0.3, gR3, 2.0)
    k6['c_yt_ratio_err'] = abs(tr3.sm.y[3, 0] - math.sqrt(0.7) * tr3.yps_m[3])
    k6['c_lam_err'] = abs(tr3.sm.y[4, 0] - lq3['lam_light'])
    nu3 = pt3['diag']['neutrino']
    k6['d_mnu_ratio_err'] = abs(nu3['m_nu3_min_eV'] / nu3['m_nu3_engine_eV'] - 0.7)
    d_orig = MJ._ORIG_DIAG(tr3, pt3['cfg'])
    k6['d_engine_mnu_err'] = abs(d_orig['neutrino']['m_nu3_min_eV'] - nu3['m_nu3_engine_eV'])
    k6['d_mj_fields'] = sorted((pt3['diag'].get('mj') or {}).keys())
    k6['d_mnu_used_in_Q'] = abs(pt3['mnu'] - nu3['m_nu3_min_eV'])
    cons3 = M.consistency(dict(ok=True, point=pt3), {})
    k6['e_lam_s_removal_err'] = abs(cons3['lam_s_removal'] - tr3.mj['lam_s'])
    k6['e_engine_flags'] = 'engine' in cons3 and cons3.get('mj_definitions') is True
    k6['e_c_rule'] = bool(cons3['c'] == (pt3['diag']['mj']['PS_min_lam_phi'] >= -1e-12)
                          and cons3['PS_min_lam_h'] == pt3['diag']['mj']['PS_min_lam_phi'])
    k6['e_c_light'] = bool(cons3['c_light'] == (pt3['diag']['mj']['PS_min_lam_light_tree'] >= -1e-12)
                           and cons3['consistent_light'] == bool(cons3['a'] and cons3['b'] and cons3['c_light']
                                                                  and cons3['d']))
    _lmu = pt3['diag']['mj']['PS_min_lam_light_tree_log10mu']
    k6['e_light_location_in_PS'] = bool(tr3.tm / math.log(10.0) - 1e-9 <= _lmu <= tr3.t_start / math.log(10.0) + 1e-9)
    k6['e_phi_vs_light_mins'] = (pt3['diag']['mj']['PS_min_lam_phi'], pt3['diag']['mj']['PS_min_lam_light_tree'], _lmu)
    d3 = pt3['diag']['mj']
    _phid = 0.3 * 2.0 - 2.0 * float(tr3.mj['c22_m'][IDX['pi2R']]) / float(tr3.mj['gR_mR']) ** 2
    k6['k_phid_record_err'] = abs(d3['phid_m2_over_mR2'] - _phid)
    k6['k_phid_kappa_positive'] = (d3['kappa_H_phid_positive'],
                                   2.0 * float(tr3.mj['c22_m'][IDX['pi2R']]) / (0.3 * float(tr3.mj['gR_mR']) ** 2))
    k6['k_XL_min_ratio'] = (d3['PS_min_XL'], d3['light_dip_over_XL_min'])
    with MJ.mj_ctx(0.3, 'zero', 2.0, target=0.025):
        pt3t = C.run_point(uM, cfgM)
    nu3t = pt3t['diag']['neutrino']
    k6['l_target_factor_err'] = abs(nu3t['m_nu3_min_eV'] / nu3t['m_nu3_engine_eV'] - 0.7 * 0.050 / 0.025)
    k6['l_target_recorded'] = (pt3t['diag']['mj']['target_eV'], pt3t['diag']['mj']['m_nu3_phys_eV']
                               / nu3t['m_nu3_engine_eV'])
    pr3 = S.point_record_x(dict(ok=True, point=pt3), {})
    k6['f_record_fields'] = sorted((pr3.get('mj') or {}).keys())
    k6['g_context_cleared'] = MJ._MJ['mode'] is None
    xg_out = E.gauge_fit(1.5, E.default_cfg())[0]
    with MJ.mj_ctx(0.3, 'zero', 1.0):
        xg_in = E.gauge_fit(1.5, E.default_cfg())[0]
    k6['h_gauge_fit_diff'] = float(np.max(np.abs(np.asarray(xg_out) - np.asarray(xg_in))))
    # the mixed matching: at theta = 0 the engine's own matching and consistency; at sin^2 = 0.3 the formula with the
    # engine's truncated lambda_h, lambda_hs, lambda_s
    ptE = C.run_point(uM, cfgM)                                   # no context: the engine
    consE = M.consistency(dict(ok=True, point=ptE), {})
    with MJ.mj_ctx(0.0, 'f', 1.0, 'mixed'):
        ptX = C.run_point(uM, cfgM)
    trX = ptX['tr']
    yX = trX.yps_m
    gX = E.match_ps_to_sm(yX, cfgM['v7'], cfgM['content'])
    bndX = np.array([gX[0], gX[1], gX[2], yX[3], yX[6] - yX[7] ** 2 / yX[8]])
    consX = M.consistency(dict(ok=True, point=ptX), {})
    k6['i_mixed_theta0_boundary_diff'] = float(np.max(np.abs(trX.sm.y[:, 0] - bndX)))
    k6['i_mixed_theta0_vs_engine_MhMt'] = max(abs(ptX['Mh'] - ptE['Mh']), abs(ptX['Mt'] - ptE['Mt']))
    k6['i_mixed_theta0_cons_same'] = bool(all(consX[q] == consE[q] for q in ('a', 'c', 'd', 'consistent'))
                                          and consX['lam_s_removal'] == consE['lam_s_removal']
                                          and consX['PS_min_lam_h'] == consE['PS_min_lam_h'])
    with MJ.mj_ctx(0.3, 'zero', 2.0, 'mixed'):
        ptY = C.run_point(uM, cfgM)
    trY = ptY['tr']
    segY = trY.segments[0][0]
    lqY = MJ.light_quartic(MJ.run22(segY, trY.t_start, trY.tm, 'zero').y[:, -1], 0.3, float(segY.sol(trY.tm)[2]), 2.0,
                           (trY.yps_m[6], trY.yps_m[7], trY.yps_m[8]))
    k6['j_mixed_lam_err'] = abs(trY.sm.y[4, 0] - lqY['lam_light'])
    k6['j_mixed_record'] = (trY.mj.get('match'), ptY['diag']['mj'].get('match'))
k6_ok = bool(k6['a_passthrough_max_diff'] == 0.0 and k6['b_ps_segment_diff'] == 0.0 and k6['b_lam_light_vs_K4'] < 1e-15
             and k6['b_sm_boundary_diff'] == 0.0 and k6['c_yt_ratio_err'] < 1e-15 and k6['c_lam_err'] == 0.0
             and k6['d_mnu_ratio_err'] < 1e-14 and k6['d_engine_mnu_err'] == 0.0 and k6['d_mnu_used_in_Q'] == 0.0
             and 'PS_min_lam_light_tree' in k6['d_mj_fields'] and k6['e_lam_s_removal_err'] == 0.0
             and k6['e_engine_flags'] and k6['e_c_rule'] and k6['e_c_light'] and k6['e_light_location_in_PS']
             and 'lam_light' in k6['f_record_fields'] and 'PS_min_lam_light_tree_log10mu' in k6['f_record_fields']
             and k6['k_phid_record_err'] < 1e-15 and abs(k6['k_phid_kappa_positive'][0] - k6['k_phid_kappa_positive'][1])
             < 1e-12 and k6['k_XL_min_ratio'][0] is not None and k6['l_target_factor_err'] < 1e-14
             and k6['l_target_recorded'][0] == 0.025 and abs(k6['l_target_recorded'][1] - 0.7) < 1e-14
             and k6['g_context_cleared'] and k6['h_gauge_fit_diff'] == 0.0
             and k6['i_mixed_theta0_boundary_diff'] == 0.0 and k6['i_mixed_theta0_vs_engine_MhMt'] < 1e-12
             and k6['i_mixed_theta0_cons_same'] and k6['j_mixed_lam_err'] == 0.0
             and k6['j_mixed_record'] == ('mixed', 'mixed'))
for k, v in k6.items():
    say('  %-26s %s' % (k, v))
say('  sin^2 = 0.3 point (f_L 0, kappa_H 2): lambda_light %+.6f (tree %+.6f, hs_eff %+.6f, lambda_s %.6f), y_t SM/PS '
    '%.6f/%.6f, M_h %.3f, M_t %.3f at the fixed unknowns of Test M\'s point (LRT; a code-path check, not a fit)'
    % (lq3['lam_light'], lq3['lam_tree'], lq3['lam_hs_eff'], lq3['lam_s'], tr3.sm.y[3, 0], tr3.yps_m[3], pt3['Mh'], pt3['Mt']))
say('  K6 %s' % fmt_ok(k6_ok))
out['K6'] = dict(ok=k6_ok, **k6)

# ================================================================================================================
hdr('K7: the engine-matching path (no M-J context) against the records')
memL = dict(S.MEMBERS['central'], content='LRT', sigma=None, desc='LRT (Test M\'s content), no context')
g0L = S.guess_for(memL)
r7, s7 = S.fit_point(memL, MJ.MPLR, g0L, g0L, 1.50)
say('  (a) ' + P.fmt(r7))
k7a = bool('error' not in r7 and abs(r7['n'] - P.TM['n']) < 1e-5 and abs(r7['Mt'] - P.TM['Mt']) < 1e-3 and r7['consistent'])
say('  (a) Test M central fit: n* %s (Test M %.7f), M_t %s (Test M %.6f) -> %s'
    % (r7.get('n'), P.TM['n'], r7.get('Mt'), P.TM['Mt'], fmt_ok(k7a)))
k7b = dict(status='skipped (dry run without MSJ_THETA0_SIGMA)')
k7b_ok = bool(MJ.DRY)
msc = rec_json('results/msig_curve_central_run1.json')
if (not MJ.DRY) or MJ.THETA0_SIGMA:
    memC = dict(S.MEMBERS['central'])
    gC, gnote = S.start_guess(memC)
    dg = max(abs(a - b) / max(abs(b), 1e-12) for a, b in zip(gC['u'], msc['starting_guess']['u']))
    an = msc['anchor']
    rb_ = solve_rec(memC, MJ.MPLR, an['n'], an['snap'], msc['starting_guess'])
    cf7 = S.code_failures(rb_.get('failed_solves'), rb_.get('wrapper'))
    if cf7 or 'error' in rb_:
        k7b = dict(status=('code failure: %s' % cf7[:2]) if cf7 else ('solve failed: %s' % rb_['error']), guess_rel=dg)
        k7b_ok = False
    else:
        dmh, dmt = rb_['Mh'] - an['Mh'], rb_['Mt'] - an['Mt']
        k7b = dict(status='run', guess_rel=dg, dMh=dmh, dMt=dmt, consistent=rb_['consistent'],
                   same_consistency=bool(rb_['consistent'] == an['consistent']))
        k7b_ok = bool(dg < 1e-9 and abs(dmh) < 1e-5 and abs(dmt) < 1e-5 and k7b['same_consistency'])
    say('  (b) M-Sigma\'s central anchor (Sigma, theta = 0, engine matching; fixed n* = %.10f): %s' % (an['n'], k7b))
else:
    say('  (b) %s' % k7b['status'])
k7_ok = bool(k7a and k7b_ok)
say('  K7 %s' % fmt_ok(k7_ok))
out['K7'] = dict(ok=k7_ok, a=dict(ok=k7a, n=r7.get('n'), Mt=r7.get('Mt'), consistent=r7.get('consistent')), b=k7b,
                 b_ok=k7b_ok)

# ================================================================================================================
hdr('K8: the full-running matching at theta = 0 with f_L = f reproduces T4.A\'s fit (LRT, Mbar_Pl)')
T4A = rec_json('results/dt4_job_T4A_central.json')
with MJ.mj_ctx(0.0, 'f', 1.0):
    r8, s8 = S.fit_point(memL, MJ.MPLR, g0L, g0L, 1.50)
say('  ' + MJ.line(dict(r8, status=S.status_of(r8))))
k8_ok = bool('error' not in r8 and abs(r8['n'] - T4A['n']) < 1e-4 and abs(r8['Mt'] - T4A['Mt']) < 2e-3 and r8['consistent'])
say('  n* %s (T4.A %.10f), M_t %s (T4.A %.8f), consistent %s ; lambda_light at n* %s (T4.A tree lambda_eff %.10f at its '
    'own point)' % (r8.get('n'), T4A['n'], r8.get('Mt'), T4A['Mt'], r8.get('consistent'),
                    (r8.get('mj') or {}).get('lam_light'), T4A['detail']['lam_1loop']))
say('  K8 %s' % fmt_ok(k8_ok))
out['K8'] = dict(ok=k8_ok, n=r8.get('n'), Mt=r8.get('Mt'), consistent=r8.get('consistent'), T4A_n=T4A['n'], T4A_Mt=T4A['Mt'],
                 mj=r8.get('mj'))

# ================================================================================================================
hdr('K9: the label logic on synthetic records (built on M-Sigma\'s central run-1 curve)')
cen_curve = msc
cen_census = S.merge_census([rec_json('results/msig_census_central_p1_run1.json'),
                             rec_json('results/msig_census_central_p2_run1.json')])


def lifted(delta, base=None):
    c = copy.deepcopy(cen_curve if base is None else base)
    for rr in list(c['points'].values()) + [c['anchor']]:
        if 'Mt' in rr:
            rr['Mt'] = rr['Mt'] + delta
    return c


NGRID = [round(0.25 + 0.05 * i, 4) for i in range(116)]


def scan_of(solved=None, mh=None, lam=0.1, roots=(), rejected=(), above=False):
    rows = []
    for n in NGRID:
        if solved is None or n in solved:
            rows.append((n, 124.0 if mh is None else mh(n), 173.0, lam, True, None))
        else:
            rows.append((n, None, None, None, None, 'synthetic failure'))
    return dict(roots=list(roots), rejected=list(rejected), n_grid=116, above_range=above, grid=rows,
                n_grid_solved=sum(1 for r in rows if r[5] is None))


def census_full(over=None, drop=()):
    """A synthetic census over the anchor and the three parts (15.25-19.50); `drop` removes points (not run)."""
    over = over or {}
    pts = []
    for lk in [MJ.LMPLR] + [v for v in MJ.CENSUS_GRID if v not in drop]:
        sc = over.get(round(lk, 2))
        if isinstance(sc, str) and sc == 'exception':
            pts.append(dict(label='synthetic', logk=lk, exception='synthetic'))
        else:
            pts.append(dict(label='synthetic', logk=lk, scan=sc if sc is not None else scan_of()))
    return dict(points=pts)


def root(n, Mt, cons=True):
    return dict(n=n, Mh=125.2, Mt=Mt, consistent=cons)


def lab_of(c, census, ctrl=True, msigma_range=False):
    if msigma_range:
        with MJ.msigma_cap():
            sm = S.member_summary(c, ctrl, c.get('grid'), census, MJ.DPRIME_KILL)
    else:
        sm = S.member_summary(c, ctrl, c.get('grid'), census, MJ.DPRIME_KILL)
    return MJ.mj_label_of(sm['label']), sm['label']


thin = scan_of({5.9, 5.95, 6.0}, mh=lambda n: 122.0)
cases9 = [
    ('M-Sigma central + its census', cen_curve, cen_census, True, 'JOINT-PASS'),
    ('lowered 3.0 GeV, full census (the window moves up in k)', lifted(-3.0), census_full(), True, 'JOINT-PASS'),
    ('lifted 2.0 GeV, full census', lifted(2.0), census_full(), True, 'JOINT-FAIL'),
    ('lifted 1.2 GeV, full census (kill window only)', lifted(1.2), census_full(), True, 'JOINT-FAIL (MARGINAL)'),
    ('lifted 2.0, a consistent census root in W_exp at 17.00', lifted(2.0),
     census_full({17.0: scan_of(roots=[root(1.4, 172.80)])}), True, 'JOINT-PASS'),
    ('lifted 2.0, an inconsistent census root in W_exp', lifted(2.0),
     census_full({17.0: scan_of(roots=[root(1.4, 172.80, False)])}), True, 'JOINT-FAIL'),
    ('lifted 2.0, a census root in the kill window only', lifted(2.0),
     census_full({17.0: scan_of(roots=[root(1.4, 173.40)])}), True, 'JOINT-FAIL (MARGINAL)'),
    ('lifted 2.0, five census points thin (3 of 116 solved)', lifted(2.0),
     census_full({15.25: thin, 15.5: thin, 15.75: thin, 16.0: thin, 16.25: thin}), True, 'INCONCLUSIVE'),
    ('lifted 2.0, a census code failure at 16.50', lifted(2.0), census_full({16.5: 'exception'}), True, 'INCONCLUSIVE'),
    ('lifted 2.0, a control failed', lifted(2.0), census_full(), False, 'INCONCLUSIVE'),
    ('lowered 9.0 GeV, full census (every point below the kill window)', lifted(-9.0), census_full(), True, 'JOINT-FAIL'),
    # the census over the three parts (R12: the coverage rule over 15.25-19.50)
    ('lifted 2.0, a consistent census root in W_exp at 19.00 (part p3)', lifted(2.0),
     census_full({19.0: scan_of(roots=[root(1.4, 172.80)])}), True, 'JOINT-PASS'),
    ('lifted 2.0, part p3 missing (five unexplored at 18.50-19.50)', lifted(2.0),
     census_full(drop=(18.5, 18.75, 19.0, 19.25, 19.5)), True, 'INCONCLUSIVE'),
    ('  the same with M-Sigma\'s range 15.25-18.25 (msigma_cap)', lifted(2.0),
     census_full(drop=(18.5, 18.75, 19.0, 19.25, 19.5)), True, 'JOINT-FAIL', True),
    ('lifted 2.0, four p3 points thin (the cap of 4 not exceeded)', lifted(2.0),
     census_full({18.5: thin, 18.75: thin, 19.0: thin, 19.25: thin}), True, 'JOINT-FAIL'),
    ('lifted 2.0, five p3 points thin (the cap of 4 exceeded)', lifted(2.0),
     census_full({18.5: thin, 18.75: thin, 19.0: thin, 19.25: thin, 19.5: thin}), True, 'INCONCLUSIVE'),
]
k9_rows = []
k9_ok = True
for case in cases9:
    (lab, c, cs, ctrl, exp), msr = case[:5], (len(case) > 5 and case[5])
    got, ms_lab = lab_of(c, cs, ctrl, msr)
    ok = (got == exp)
    k9_ok &= ok
    k9_rows.append(dict(case=lab, expected=exp, got=got, msigma_label=ms_lab, ok=ok))
    say('  %-62s %-22s (M-Sigma rule: %-22s) expected %-22s %s' % (lab, got, ms_lab, exp, fmt_ok(ok)))
def k9_case(lab, ok, detail=''):
    global k9_ok
    k9_ok &= bool(ok)
    k9_rows.append(dict(case=lab, ok=bool(ok), detail=str(detail)[:400]))
    say('  %-74s %s %s' % (lab, fmt_ok(ok), detail))


# ---- the declared numbers of the map ------------------------------------------------------------------------------
c2s = 1.0 - MJ.S_MIN
gn = MJ.G_R_NOMINAL
k9_case('kappa_H grid: 0.1280 = 1/(9c^2) (m_chi = m_R/3)', abs(MJ.KAPPA_GRID[0] - 1.0 / (9.0 * c2s)) < 5e-4,
        '1/(9c^2) = %.5f' % (1.0 / (9.0 * c2s)))
k9_case('kappa_H grid: 7.9 = 2 k kappa_L/(c^2 g_R^2) at kappa_L = 1, g_R = 0.541 (Test LR)',
        abs(MJ.KAPPA_GRID[4] - 2.0 / (c2s * gn * gn)) / MJ.KAPPA_GRID[4] < 0.01, '%.4f' % (2.0 / (c2s * gn * gn)))
k9_case('kappa_H grid: 15.8 = the same at kappa_L = 2 (BAU-L\'s m_chi ~ w_d)',
        abs(MJ.KAPPA_GRID[5] - 4.0 / (c2s * gn * gn)) / MJ.KAPPA_GRID[5] < 0.01, '%.4f' % (4.0 / (c2s * gn * gn)))
k9_case('the map: 12 cells, list order Z1-Z6 (f_L = 0) then F1-F6 (f_L = f), kappa_H ascending',
        MJ.MAP_KEYS == ('Z1', 'Z2', 'Z3', 'Z4', 'Z5', 'Z6', 'F1', 'F2', 'F3', 'F4', 'F5', 'F6')
        and all(MJ.curve_spec(k)['s2'] == MJ.S_MIN and MJ.curve_spec(k)['target'] == MJ.T_33 for k in MJ.MAP_KEYS)
        and [MJ.MAP[k]['kappa_H'] for k in MJ.MAP_KEYS[:6]] == list(MJ.KAPPA_GRID)
        and [MJ.MAP[k]['fl'] for k in MJ.MAP_KEYS] == ['zero'] * 6 + ['f'] * 6)
ti1, ti2 = MJ.target_interp(0.05), MJ.target_interp(0.10)
k9_case('the interpolated target 0.050 + (T_33 - 0.050) s/s_min (G1, G2)',
        abs(ti1 - (0.050 + (MJ.T_33 - 0.050) * 0.05 / MJ.S_MIN)) < 1e-15
        and abs(MJ.target_interp(MJ.S_MIN) - MJ.T_33) < 1e-15
        and MJ.target_interp(0.0) == 0.050 and MJ.curve_spec('G1', 'Z3')['target'] == ti1
        and MJ.curve_spec('G2', 'Z3')['target'] == ti2, 'G1 %.9f, G2 %.9f eV' % (ti1, ti2))
tp9 = MJ.target_path(MJ.T_33)
st9 = [MJ.MNU_ENGINE] + tp9
k9_case('I-17: the target continuation to T_33: geometric steps <= TC_RATIO ending at T_33; none at 0.050 eV',
        len(tp9) == 4 and tp9[-1] == MJ.T_33 and max(a / b for a, b in zip(st9[:-1], st9[1:])) <= MJ.TC_RATIO + 1e-12
        and max(a / b for a, b in zip(st9[:-1], st9[1:])) - min(a / b for a, b in zip(st9[:-1], st9[1:])) < 1e-12
        and MJ.target_path(MJ.MNU_ENGINE) == [] and len(MJ.target_path(MJ.T_U3)) == 8
        and len(MJ.target_path(MJ.T_M3)) == 5
        and len(MJ.target_path(MJ.LADDER[0][2])) == 2 and len(MJ.target_path(MJ.LADDER[1][2])) == 4
        and len(MJ.target_path(ti1)) == 2 and MJ.ANCHOR_CONTINUATION is True and MJ.TC_HALVINGS == 3,
        ['%.6f' % t for t in tp9])
kp9 = {kH: MJ.kappa_path(kH) for kH in MJ.KAPPA_GRID}
k9_case('I-17: kappa_H from 1 to each grid value at steps <= KC_RATIO, ending at the value; none at 1',
        kp9[1.0] == [] and all(v[-1] == kH and max(max(a / b, b / a) for a, b in zip([1.0] + v[:-1], v))
                               <= MJ.KC_RATIO + 1e-12 for kH, v in kp9.items() if v)
        and [len(kp9[kH]) for kH in MJ.KAPPA_GRID] == [6, 3, 0, 3, 6, 7],
        {('%.4g' % kH): len(v) for kH, v in kp9.items()})
sp = {k: MJ.curve_spec(k, 'F2') for k in MJ.BSTAR_KEYS}
k9_case('the curves at B* take B*\'s declaration (B* = F2: f_L = f, kappa_H = 1/3)',
        all(s['fl'] == 'f' and s['kappa_H'] == 1.0 / 3.0 and s['bstar'] == 'F2' for s in sp.values())
        and sp['V050']['target'] == 0.050 and sp['VM3']['target'] == MJ.T_M3 and sp['VM3']['s2'] == MJ.S_MIN
        and 'Vu3' not in MJ.BSTAR_KEYS and 'Vu3' not in MJ.STAGE2_PASS and 'Vu3' not in MJ.STAGE2_FAIL
        and sp['Vmix']['match'] == 'mixed' and sp['Vmix']['target'] == MJ.T_33 and sp['VMPP-light']['mpp'] == 'light'
        and sp['L2']['s2'] == MJ.LADDER[1][1] and sp['L2']['target'] == MJ.LADDER[1][2]
        and MJ.curve_spec('G0')['s2'] == 0.0 and MJ.curve_spec('G0')['fl'] == 'zero'
        and MJ.curve_spec('G0')['target'] == 0.050)


def mk_cells(spec, tp=(), census=(), bycensus=()):
    cells = []
    for k in MJ.MAP_KEYS:
        o, miss, width = spec.get(k, (False, 1.0, 0.0))
        c = MJ.MAP[k]
        cells.append(dict(key=k, fl=c['fl'], kappa_H=c['kappa_H'], order=c['order'], outcome=o, miss=miss,
                          width=width, label_curve=None, kill_roots=[], tp_only=(k in tp), code_failure=(o is None),
                          census=(k in census or census == 'all'),
                          target_source=(('census' if k in bycensus else 'curve') if o is True else None)))
    return cells


# ---- path, B*, the census queue (round 2: every map cell on the FAIL path) ----------------------------------------
call = mk_cells({})
k9_case('path: no target, no code failure -> fail', MJ.path_of(call) == 'fail')
k9_case('path: one target -> pass', MJ.path_of(mk_cells({'F5': (True, -0.1, 0.3)})) == 'pass')
k9_case('path: no target, one code failure -> inconclusive', MJ.path_of(mk_cells({'Z2': (None, None, 0.0)})) == 'inconclusive')
k9_case('path: forced (dry) -> the forced path', MJ.path_of(call, 'pass') == 'pass'
        and MJ.path_of(mk_cells({'F5': (True, -0.1, 0.3)}), 'fail') == 'fail')
k9_case('B* (PASS): the widest W_exp', MJ.bstar_pass(mk_cells({'Z3': (True, -0.2, 0.5), 'F2': (True, -0.3, 0.8)})) == 'F2')
k9_case('B* (PASS): a tie goes by list order', MJ.bstar_pass(mk_cells({'Z2': (True, -0.2, 0.5), 'F1': (True, -0.3, 0.5)}))
        == 'Z2')
k9_case('B* (PASS): an item-2-only target (width 0) is a candidate', MJ.bstar_pass(mk_cells({'F4': (True, -0.1, 0.0)}))
        == 'F4')
k9_case('B* (FAIL): the smallest miss, ties by list order',
        MJ.bstar_fail(mk_cells({'Z1': (False, 0.3, 0.0), 'Z4': (False, 0.2, 0.0), 'F2': (False, 0.2, 0.0)})) == 'Z4')
k9_case('B* (FAIL): no consistent root anywhere -> kappa_H = 1, f_L = 0 (Z3)',
        MJ.bstar_fail(mk_cells({k: (False, None, 0.0) for k in MJ.MAP_KEYS})) == 'Z3')
cq = mk_cells(dict([(k, (False, None, 0.0)) for k in MJ.MAP_KEYS] +
                   [('Z2', (False, 0.4, 0.0)), ('Z5', (False, 0.1, 0.0)), ('F6', (False, 0.1, 0.0))]))
co = MJ.census_order(cq)
qq = MJ.census_queue(cq)
k9_case('census order: every map cell, the smallest miss first, ties by list order, cells without a root last',
        co == ['Z5', 'F6', 'Z2', 'Z1', 'Z3', 'Z4', 'Z6', 'F1', 'F2', 'F3', 'F4', 'F5'] and len(qq) == 36
        and qq[:4] == [('Z5', 'p1'), ('Z5', 'p2'), ('Z5', 'p3'), ('F6', 'p1')], co)
# ---- the census labels (every map cell) and the label of the map --------------------------------------------------
ROB = {k: 'NO TARGET (robust)' for k in MJ.MAP_KEYS}


def labs_with(**kw):
    d = dict(ROB)
    d.update(kw)
    return d


for (name, labs, exp) in [('all twelve robust', labs_with(), ('JOINT-FAIL', None)),
                          ('one marginal', labs_with(Z5='NO TARGET (marginal)'), ('JOINT-FAIL (MARGINAL)', None)),
                          ('one INCONCLUSIVE', labs_with(F3='INCONCLUSIVE'), ('INCONCLUSIVE', None)),
                          ('one marginal, one INCONCLUSIVE', labs_with(Z5='NO TARGET (marginal)', F3='INCONCLUSIVE'),
                           ('INCONCLUSIVE', None)),
                          ('a census target and an INCONCLUSIVE', labs_with(F6='TARGET (census)', Z2='INCONCLUSIVE'),
                           ('JOINT-PASS (conditional)', 'census: F6'))]:
    got = MJ.census_label(labs)
    k9_case('census labels of the twelve cells: %s' % name, got == exp, got)
kr_d = [dict(n=1.3, Mt=172.9, consistent=False, failing=['d'], f_ktr=0.6, pert={})]
kr_c = kr_d + [dict(n=1.2, Mt=173.2, consistent=False, failing=['c', 'd'], f_ktr=0.6, pert={})]
callc = mk_cells({}, census='all')
for (lab, args, exp_label, extra) in [
        ('all 12 cells with a target -> JOINT-PASS (robust)',
         (mk_cells({k: (True, -0.1, 0.2) for k in MJ.MAP_KEYS}),), 'JOINT-PASS (robust)', None),
        ('3 cells with a target -> JOINT-PASS (conditional)',
         (mk_cells({'Z1': (True, -0.1, 0.2), 'Z2': (True, -0.1, 0.1), 'F1': (True, -0.2, 0.3)}),),
         'JOINT-PASS (conditional)', None),
        ('no target, a code failure -> INCONCLUSIVE', (mk_cells({'Z6': (None, None, 0.0)}),), 'INCONCLUSIVE', None),
        ('no target, the census incomplete -> INCOMPLETE (None)', (call,), None, None),
        ('no target, every census robust, G0 has a target -> JOINT-FAIL', (callc, labs_with(), [], True), 'JOINT-FAIL',
         None),
        ('... and G0 without a target -> INCONCLUSIVE (baseline, M2)', (callc, labs_with(), [], False), 'INCONCLUSIVE',
         'baseline'),
        ('... and G0 missing -> INCOMPLETE (None)', (callc, labs_with(), [], None), None, None),
        ('a marginal census, every kill-window root failing (d) only -> stand-in-limited',
         (callc, labs_with(Z5='NO TARGET (marginal)'), kr_d, True), 'JOINT-FAIL (MARGINAL)', 'sil'),
        ('... with a root failing (c) as well -> not stand-in-limited',
         (callc, labs_with(Z5='NO TARGET (marginal)'), kr_c, True), 'JOINT-FAIL (MARGINAL)', 'nosil'),
        ('a census target at a non-B* cell (F6) -> JOINT-PASS (conditional) via the census',
         (mk_cells({'F6': (True, -0.1, 0.0)}, census='all', bycensus=('F6',)), labs_with(F6='TARGET (census)'), [], True),
         'JOINT-PASS (conditional)', 'via'),
        ('round 2\'s M3: JOINT-FAIL with Vmix and VM3 holding a target at B* -> reading-conditional',
         (callc, labs_with(), [], True, True, ['VM3', 'Vmix']), 'JOINT-FAIL', 'reading'),
        ('a failed control -> INCONCLUSIVE',
         (mk_cells({k: (True, -0.1, 0.2) for k in MJ.MAP_KEYS}), None, None, True, False), 'INCONCLUSIVE', None)]:
    r = MJ.joint_label(*args)
    ok = (r['label'] == exp_label)
    if extra == 'baseline':
        ok &= bool(r['baseline'])
    if extra == 'sil':
        ok &= (r['stand_in_limited'] is True)
    if extra == 'nosil':
        ok &= (r['stand_in_limited'] is False)
    if extra == 'via':
        ok &= (r['via'] == 'census: F6')
    if extra == 'reading':
        ok &= (r['reading_conditional'] == ['VM3', 'Vmix'])
    k9_case('label: ' + lab, ok, (r['label'], r['reason'][:90] if r['reason'] else None))
r3 = MJ.joint_label(mk_cells({'Z1': (True, -0.1, 0.2), 'Z2': (True, -0.1, 0.1), 'F1': (None, None, 0.0)}))
k9_case('Q1 lists the cells per reading (target / none / code failure; a lower bound without a census); Q2 "both readings" '
        'only with targets in both',
        r3['qualifiers']['Q1']['zero']['target'] == [0.1280, 1.0 / 3.0] and r3['qualifiers']['Q1']['f']['code_failure']
        == [0.1280] and r3['qualifiers']['Q1']['zero']['lower_bound'] is True
        and r3['qualifiers']['Q2'].startswith('only f_L = 0') and 'lower bound' in r3['qualifiers']['Q2']
        and MJ.q2_truncation(mk_cells({'Z1': (True, -0.1, 0.2), 'F6': (True, -0.1, 0.2)})).startswith('both readings')
        and MJ.q2_truncation(call).startswith('neither reading'), r3['qualifiers']['Q1'])
cq1 = mk_cells({'Z1': (True, -0.4, 0.8), 'F6': (True, -0.07, 0.0)}, census='all', bycensus=('F6',))
q1c = MJ.q1_map(cq1)
k9_case('round 2\'s C1: a census target at a non-B* cell enters Q1 (marked) and Q2; no lower bound with every census',
        q1c['f']['target'] == [15.8] and q1c['f']['target_by_census'] == [15.8] and not q1c['f']['lower_bound']
        and MJ.q2_truncation(cq1) == 'both readings', q1c['f'])
k9_case('Q6: every target only above 10^19.09 -> trans-Planckian',
        MJ.q6_cells(mk_cells({'Z1': (True, -0.1, 0.2)}, tp=('Z1',)))['all_targets_trans_planckian']
        and not MJ.q6_cells(mk_cells({'Z1': (True, -0.1, 0.2), 'Z2': (True, -0.1, 0.2)}, tp=('Z1',)))[
            'all_targets_trans_planckian'])
fake = dict(W_exp=[dict(lo=19.25, hi=19.5)], roots_in_W_exp=[dict(logk=19.25)])
fake2 = dict(W_exp=[dict(lo=18.5, hi=19.5)], roots_in_W_exp=[])
k9_case('Q6 on a summary: W_exp from 10^19.25 -> trans-Planckian only; from 10^18.5 -> not',
        MJ.trans_planckian_only(fake) and not MJ.trans_planckian_only(fake2))
k9_case('stand-in only: (d) alone yes; (a) through f yes; (c)+(d) no; (b) without f >= sqrt(4 pi) no',
        MJ.stand_in_only(dict(failing=['d'])) and MJ.stand_in_only(dict(failing=['a']))
        and not MJ.stand_in_only(dict(failing=['c', 'd'])) and not MJ.stand_in_only(dict(failing=['b'], f_ktr=1.0, pert={}))
        and not MJ.stand_in_limited([]))
q4c4 = MJ.q4_census([dict(logk=18.5, n=1.13, Mt=173.0, consistent=True, phid_m2_over_mR2=-0.5, kappa_H_phid_positive=6.0),
                     dict(logk=18.5, n=1.29, Mt=170.8, consistent=True, phid_m2_over_mR2=0.2, kappa_H_phid_positive=1.0)])
k9_case('round 2\'s m1: Q4 at a census-target cell from its census roots in W_exp (the others ignored)',
        len(q4c4['points']) == 1 and q4c4['sign'] == 'negative' and q4c4['kappa_H_positive_range'] == [6.0, 6.0], q4c4)
lad = MJ.ladder_coverage({'s_min': True, 'L1': True, 'L2': False, 'L3': None})
k9_case('ladder: the largest rung with a target (L1) and the strict passes at or below it (H1 1, H2 1)',
        lad['largest_with_target'] == 'L1' and lad['counts']['H1']['le_s_max'] == 1 and lad['counts']['H2']['le_s_max'] == 1,
        (lad['largest_with_target'], lad['largest_s2']))
lad0 = MJ.ladder_coverage({'s_min': True, 'L1': False, 'L2': False, 'L3': True})
k9_case('ladder: L3 with a target -> every H1 pass and 23 of H2\'s', lad0['largest_with_target'] == 'L3'
        and lad0['counts']['H1']['le_s_max'] == 9 and lad0['counts']['H2']['le_s_max'] == 23)
# ---- the schedule ---------------------------------------------------------------------------------------------------
st_ = MJ.schedule(mk_cells({})[:5], set())
k9_case('schedule: stage 1 incomplete -> the missing map cells', not st_['stage1_complete'] and 'Z6' in st_['next_jobs'][0])
st_ = MJ.schedule(mk_cells({'F2': (True, -0.2, 0.4)}), set())
k9_case('schedule: PASS path -> B* = F2, stage 2 = G0, V050, VM3, Vmix, VMPP-light, L1-L3, no census',
        st_['path'] == 'pass' and st_['bstar'] == 'F2' and st_['stage2_keys'] == list(MJ.STAGE2_PASS)
        and not st_['census_required'], st_['next_jobs'])
st_ = MJ.schedule(mk_cells({'Z4': (False, 0.15, 0.0), 'F5': (False, 0.25, 0.0)}), {'G0', 'V050'}, {'Z4': True})
k9_case('schedule: FAIL path -> B* = Z4; the census of all twelve cells, Z4 then F5 then the rest; stage 2 = G0, V050, '
        'VM3, Vmix, VMPP-light, G1, G2',
        st_['path'] == 'fail' and st_['bstar'] == 'Z4' and st_['census_cells'][:2] == ['Z4', 'F5']
        and len(st_['census_cells']) == 12 and len(st_['census_queue']) == 36
        and st_['census_complete']['Z4'] is True and sum(st_['census_complete'].values()) == 1
        and st_['stage2_keys'] == list(MJ.STAGE2_FAIL) and not st_['stage2_complete'], st_['next_jobs'])
st_ = MJ.schedule(mk_cells({'Z2': (None, 0.3, 0.0), 'F4': (False, 0.1, 0.0)}), set())
k9_case('schedule (referee r3\'s m2): INCONCLUSIVE path -> stage 2 of the FAIL path and the census of every map cell, '
        'the closest first',
        st_['path'] == 'inconclusive' and st_['stage2_keys'] == list(MJ.STAGE2_FAIL) and st_['census_required']
        and len(st_['census_cells']) == 12 and len(st_['census_queue']) == 36 and st_['census_cells'][:2] == ['F4', 'Z2']
        and st_['bstar'] == 'F4', st_['census_cells'][:3])
st_ = MJ.schedule(mk_cells({'F2': (True, -0.2, 0.4)}), set(), None, 'fail')
k9_case('schedule: a forced FAIL path (dry) with a target present -> the census of every map cell',
        st_['path'] == 'fail' and st_['forced'] == 'fail' and st_['census_required'] and len(st_['census_cells']) == 12,
        st_['census_cells'])
# ---- round 2's C1: a cell's outcome with its census (member summary level) ----------------------------------------
cen7 = census_full({17.0: scan_of(roots=[dict(n=1.41, Mh=125.2, Mt=172.85, consistent=True, failing=[], f_ktr=0.8,
                                              f_mR=0.7, pert={}, r2x45=0.0, Y15_45=None, Ms_over_mR=None)])})
sm7c = S.member_summary(lifted(2.0), True, lifted(2.0).get('grid'), cen7, MJ.DPRIME_KILL)
ci7 = MJ.cell_info('F6', sm7c, [], census=True)
k9_case('round 2\'s C1: a curve without a target and a census root in W_exp -> the cell has a target, source census',
        sm7c['label'] == 'TARGET (census)' and ci7['outcome'] is True and ci7['target_source'] == 'census'
        and ci7['census'] is True, (sm7c['label'], ci7['target_source']))
# ---- referee r3's m1: a census code failure voids the cell's outcome, whatever the census found elsewhere ----------
cen7x = copy.deepcopy(cen7)
cen7x['points'] = [dict(label='synthetic', logk=cp['logk'], exception='synthetic') if round(cp['logk'], 2) == 16.5
                   else cp for cp in cen7x['points']]
sm7x = S.member_summary(lifted(2.0), True, lifted(2.0).get('grid'), cen7x, MJ.DPRIME_KILL)
ci7x = MJ.census_cell_info('F6', lifted(2.0), sm7x)
ci7y = MJ.census_cell_info('F6', lifted(2.0), sm7c)
lab7x = MJ.joint_label([ci7x if c['key'] == 'F6' else c for c in mk_cells({}, census='all')],
                       labs_with(F6=sm7x['label']), [], True)
k9_case('referee r3\'s m1: a census code failure at 16.50 beside a census root in W_exp at 17.00 -> the cell\'s outcome '
        'void (None), the label INCONCLUSIVE; without the failure the cell has its census target',
        bool(sm7x['code_failures']) and sm7x['roots_in_W_exp'] and ci7x['outcome'] is None and ci7x['code_failure']
        and ci7y['outcome'] is True and ci7y['target_source'] == 'census' and lab7x['label'] == 'INCONCLUSIVE'
        and sm7x['label'] == 'INCONCLUSIVE', (ci7x['outcome'], ci7y['outcome'], lab7x['label']))
# ---- referee r3's m2: the INCONCLUSIVE path (no curve target, a code failure) with the census of every map cell -----
cinc = mk_cells({'Z2': (None, 0.3, 0.0), 'F6': (True, -0.07, 0.0)}, census='all', bycensus=('F6',))
linc = MJ.joint_label(cinc, labs_with(Z2='INCONCLUSIVE', F6='TARGET (census)'), [], True)
cinc0 = mk_cells({'Z2': (None, 0.3, 0.0)}, census='all')
linc0 = MJ.joint_label(cinc0, labs_with(Z2='INCONCLUSIVE'), [], True)
k9_case('referee r3\'s m2: INCONCLUSIVE path, a census target at F6 -> JOINT-PASS (conditional; census: F6); without '
        'one -> INCONCLUSIVE stands',
        linc['label'] == 'JOINT-PASS (conditional)' and linc['via'] == 'census: F6'
        and linc['qualifiers']['Q1']['zero']['code_failure'] == [1.0 / 3.0] and linc0['label'] == 'INCONCLUSIVE'
        and linc0['reading_conditional'] is None and linc0['stand_in_limited'] is None,
        (linc['label'], linc['via'], linc0['label']))
# ---- referee r3's m3: the jobs the schedule calls for (plan_jobs), the driver's only source of jobs --------------------
pj1 = MJ.plan_jobs(MJ.schedule(mk_cells({})[:10], set()), set(MJ.MAP_KEYS[:10]), set(), set())
stf = MJ.schedule(mk_cells({'Z4': (False, 0.15, 0.0), 'F5': (False, 0.25, 0.0)}), {'G0', 'V050'}, {'Z4': True})
pjf = MJ.plan_jobs(stf, set(MJ.MAP_KEYS), {'G0', 'V050'}, {('F5', 'p2')})
stp = MJ.schedule(mk_cells({'F2': (True, -0.2, 0.4)}), {'G0'})
pjp = MJ.plan_jobs(stp, set(MJ.MAP_KEYS), {'G0'}, set())
sti = MJ.schedule(mk_cells({'Z2': (None, 0.3, 0.0)}), set(MJ.STAGE2_FAIL))
pji = MJ.plan_jobs(sti, set(MJ.MAP_KEYS), set(MJ.STAGE2_FAIL), set())
k9_case('referee r3\'s m3: plan_jobs -- the missing map curves before stage 1 is complete; then the missing stage-2 '
        'curves and (FAIL, INCONCLUSIVE) the missing census parts in queue order (a complete cell, a present part none)',
        pj1 == [['curve', 'F5'], ['curve', 'F6']]
        and pjf[:5] == [['curve', 'VM3'], ['curve', 'Vmix'], ['curve', 'VMPP-light'], ['curve', 'G1'], ['curve', 'G2']]
        and pjf[5:7] == [['census', 'F5', 'p1'], ['census', 'F5', 'p3']] and len(pjf) == 5 + 2 + 30
        and not any(j[1] == 'Z4' for j in pjf if j[0] == 'census')
        and pjp == [['curve', k] for k in MJ.STAGE2_PASS if k != 'G0']
        and len(pji) == 36 and pji[0][0] == 'census', (pj1, pjf[:7], len(pjf), len(pjp), len(pji)))
# ---- m8: a target from a consistent item-2 root only (member_summary level; no census) --------------------------
it2 = lifted(2.0)
pt16 = it2['points']['16.00']
pt16['item2'] = dict(kept='rule root (inconsistent)', rule_root=dict(n=pt16.get('n'), Mt=pt16.get('Mt')),
                     scan=dict(roots=[dict(n=1.41, Mh=125.2, Mt=172.80, consistent=True, failing=[], f_ktr=0.8,
                                           f_mR=0.7, pert={}, r2x45=0.0, Y15_45=None, Ms_over_mR=None)]))
sm8 = S.member_summary(it2, True, it2.get('grid'), None, MJ.DPRIME_KILL)
ci8 = MJ.cell_info('Z3', sm8, [])
k9_case('m8: no W_exp, a consistent item-2 root in W_exp -> TARGET (census) without a census; the cell has a target',
        sm8['label'] == 'TARGET (census)' and not sm8['W_exp'] and ci8['outcome'] is True
        and MJ.joint_label(mk_cells({'Z3': (True, ci8['miss'], 0.0)}))['label'] == 'JOINT-PASS (conditional)',
        (sm8['label'], ci8['outcome']))
exc = lifted(2.0)
exc['points']['16.50'] = dict(error='synthetic', fit=dict(method='exception'))
k9_case('a curve with a code failure gives a cell without outcome (None)',
        MJ.cell_info('Z1', S.member_summary(exc, True, exc.get('grid'), None, MJ.DPRIME_KILL),
                     MJ.curve_code_failure(exc))['outcome'] is None)
# ---- Q4 on synthetic records: the point selection, the sign and the kappa_H range (m10) ------------------------------


def with_phid(cur, fn):
    c = copy.deepcopy(cur)
    for r in [c['anchor']] + list(c['points'].values()):
        if S.status_of(r) == 'fit':
            lk = r['logk'] if r.get('logk') is not None else MJ.LMPLR
            r['mj'] = dict(phid_m2_over_mR2=fn(lk), kappa_H_phid_positive=2.0 + lk / 10.0)
    return c


def q4_fits(cur):
    out = []
    for r in [cur['anchor']] + list(cur['points'].values()):
        if S.status_of(r) == 'fit':
            out.append((r['logk'] if r.get('logk') is not None else MJ.LMPLR, r['Mt'], bool(r['consistent'])))
    return sorted(out)


q4c = with_phid(cen_curve, lambda lk: 0.5 * (lk - 16.0))
q4s = S.member_summary(q4c, True, q4c.get('grid'), None, MJ.DPRIME_KILL)
want4 = [lk for lk, _, ok in q4_fits(q4c) if ok and any(iv['lo'] - 1e-9 <= lk <= iv['hi'] + 1e-9 for iv in q4s['W_exp'])]
r4 = MJ.q4_phid(q4c, q4s, 'pass')
k9_case('Q4 (PASS): the consistent fits inside W_exp; a sign change inside -> mixed',
        bool(want4) and [t['logk'] for t in r4['points']] == want4 and r4['sign'] == 'mixed',
        ([round(x, 2) for x in want4], r4['sign']))
q4n = with_phid(cen_curve, lambda lk: -0.3)
r4n = MJ.q4_phid(q4n, q4s, 'pass')
k9_case('Q4 (PASS): negative throughout -> negative, with the kappa_H range at the picked points',
        r4n['sign'] == 'negative' and r4n['kappa_H_positive_range'] == [2.0 + min(want4) / 10.0, 2.0 + max(want4) / 10.0],
        (r4n['sign'], r4n['kappa_H_positive_range']))
q4g = copy.deepcopy(q4s)
q4g['W_exp'] = [dict(lo=15.30, hi=15.40, lo_reason='synthetic', hi_reason='synthetic')]
fits4 = q4_fits(q4c)
br4 = [max(lk for lk, _, ok in fits4 if ok and lk < 15.30), min(lk for lk, _, ok in fits4 if ok and lk > 15.40)]
r4g = MJ.q4_phid(q4c, q4g, 'pass')
k9_case('Q4 (PASS): an interval with no fit inside -> the consistent fits bracketing it',
        [t['logk'] for t in r4g['points']] == br4, [round(x, 2) for x in br4])
q4f = with_phid(lifted(2.0), lambda lk: 0.4)
s4f = S.member_summary(q4f, True, q4f.get('grid'), None, MJ.DPRIME_KILL)
cons4 = [(abs(mt - MJ.MT_EXP), lk) for lk, mt, ok in q4_fits(q4f) if ok]
r4f = MJ.q4_phid(q4f, s4f, 'fail')
k9_case('Q4 (FAIL): the consistent fit closest to 172.57 GeV; positive',
        [t['logk'] for t in r4f['points']] == [min(cons4)[1]] and r4f['sign'] == 'positive',
        (round(min(cons4)[1], 4), r4f['sign']))
# ---- Q7 (the stand-in strain; recorded) on M-Sigma's records and a synthetic census root --------------------------
sr7 = MJ.strain_roots(cen_curve)
fits7 = [q for q in sr7 if q['source'] == 'curve']
nfit7 = sum(1 for r in [cen_curve['anchor']] + list(cen_curve['points'].values()) if S.status_of(r) == 'fit')
k9_case('Q7: a strain row per fit with f(k_tr), f(k_tr)/sqrt(4 pi) and min c_Phi1 from the record',
        len(fits7) == nfit7 and all(q['f_ktr'] is not None and q['c_Phi1_min'] is not None
                                    and abs(q['f_over_sqrt4pi'] - q['f_ktr'] / math.sqrt(4.0 * math.pi)) < 1e-15
                                    for q in fits7), '%d fits, %d rows' % (nfit7, len(sr7)))
cl7 = MJ.q7_closest(sr7)
k9_case('Q7 for a map cell: the root closest to 172.57 GeV, consistent or not',
        bool(cl7) and all(abs(q['Mt'] - MJ.MT_EXP) == min(abs(r['Mt'] - MJ.MT_EXP) for r in sr7) for q in cl7),
        [(round(q['logk'], 2), q['source'], round(q['Mt'], 3)) for q in cl7])
sm7 = S.member_summary(cen_curve, True, cen_curve.get('grid'), None, MJ.DPRIME_KILL)
w7 = MJ.q7_window(sm7, sr7)
want7 = sorted(q['logk'] for q in fits7 if q['consistent']
               and any(iv['lo'] - 1e-9 <= q['logk'] <= iv['hi'] + 1e-9 for iv in sm7['W_exp']))
k9_case('Q7 at B* (PASS path): the consistent fits inside W_exp',
        bool(want7) and sorted(q['logk'] for q in w7) == want7, [round(x, 2) for x in want7])
rq7 = dict(n=1.4, Mh=125.2, Mt=172.9, consistent=False, failing=['c'], f_ktr=3.4,
           consistency=dict(f_ktr=3.4, PS_min_lam_h=-1.0e-3, c=False))
kc7 = MJ.q7_kill(MJ.strain_roots(lifted(2.0), census_full({17.0: scan_of(roots=[rq7])})))
k9_case('Q7 at a census declaration (FAIL path): the kill-window roots with the census root\'s strain',
        any(q['source'] == 'census' and q['f_ktr'] == 3.4 and q['c_Phi1_min'] == -1.0e-3 for q in kc7)
        and all(abs(q['Mt'] - MJ.MT_EXP) <= MJ.BOUND_EXP + MJ.DPRIME_KILL for q in kc7),
        [(round(q['logk'], 2), q['source'], round(q['Mt'], 3), q['f_ktr'], q['c_Phi1_min']) for q in kc7])
# RV-c-light: the labels with (c) on the light direction (synthetic light flags on M-Sigma's records)


def with_light(cur, census, flag):
    c = copy.deepcopy(cur)
    for r in [c['anchor']] + list(c['points'].values()):
        if S.status_of(r) == 'fit':
            r.setdefault('consistency', {})['consistent_light'] = bool(flag and r['consistent'])
        for q in (((r.get('item2') or {}).get('scan') or {}).get('roots') or []):
            q['consistent_light'] = bool(flag and q['consistent'])
    cs = copy.deepcopy(census)
    for cp in cs['points']:
        for q in ((cp.get('scan') or {}).get('roots') or []):
            q.setdefault('consistency', {})['consistent_light'] = bool(flag and q['consistent'])
    return c, cs


low3 = lifted(-3.0)
for (lab, flag, exp) in [('lowered 3.0 GeV, every light flag false', False, 'JOINT-FAIL'),
                         ('lowered 3.0 GeV, light flags = consistency', True, 'JOINT-PASS')]:
    cL, csL = with_light(low3, census_full(), flag)
    rc, u1 = MJ.rv_light_curve(cL)
    rcs, u2 = MJ.rv_light_census(csL)
    got = MJ.mj_label_of(S.member_summary(rc, True, rc.get('grid'), rcs, MJ.DPRIME_KILL)['label'])
    ok = bool(got == exp and u1 == 0 and u2 == 0)
    k9_ok &= ok
    say('  RV-c-light: %-46s -> %s (expected %s ; records without the flag %d, %d) %s' % (lab, got, exp, u1, u2,
                                                                                         fmt_ok(ok)))
rc0, u0 = MJ.rv_light_curve(cen_curve)
ok = bool(u0 > 0 and MJ.same(rc0['anchor'].get('consistent'), cen_curve['anchor'].get('consistent')))
k9_ok &= ok
say('  RV-c-light on a record without light flags: %d records keep their consistency (counted) %s' % (u0, fmt_ok(ok)))
ok = bool(MJ.census_points_needed() == ({round(MJ.LMPLR, 4)} | {round(v, 4) for v in MJ.CENSUS_GRID if v in MJ.grid()})
          and len(MJ.CENSUS_GRID) == 18 and MJ.CENSUS_GRID[0] == 15.25 and MJ.CENSUS_GRID[-1] == 19.5
          and sorted(MJ.CENSUS_PARTS_MJ['p1'] + MJ.CENSUS_PARTS_MJ['p2'][:-1] + MJ.CENSUS_PARTS_MJ['p3'])
          == list(MJ.CENSUS_GRID) and MJ.CENSUS_PARTS_MJ['p2'][-1] == 'anchor'
          )
k9_ok &= ok
say('  the census over the three parts covers the anchor and 15.25-19.50 (%d grid points) %s'
    % (len(MJ.CENSUS_GRID), fmt_ok(ok)))
cnt_cases = [(0.30, 4, 11), (0.10, 0, 0), (MJ.S_MIN, 1, 0), (0.51, 8, 23), (MJ.S2_TOP, 9, 23), (None, 0, 0),
             (1.0, 9, 49)]
for (sm_, h1, h2) in cnt_cases:
    cc_ = MJ.strict_pass_counts(sm_)
    ok = bool(cc_['H1']['le_s_max'] == h1 and cc_['H2']['le_s_max'] == h2)
    k9_ok &= ok
    say('  strict passes with sin^2 <= %s: H1 %d (expected %d), H2 %d (expected %d) %s'
        % (sm_, cc_['H1']['le_s_max'], h1, cc_['H2']['le_s_max'], h2, fmt_ok(ok)))
say('  K9 %s' % fmt_ok(k9_ok))
out['K9'] = dict(ok=bool(k9_ok), rows=k9_rows)

# ================================================================================================================
hdr('K10: the collect code on M-Sigma\'s central run-1 records reproduces M-Sigma\'s collect record')
mcol = rec_json('results/msig_collect_run1.json')['members']['central']
with MJ.msigma_cap():                             # M-Sigma's own coverage range (15.25-18.25) for the reproduction
    cap_in = [S.CAP_LO, S.CAP_HI]
    summ = S.member_summary(cen_curve, True, cen_curve.get('grid'), cen_census, MJ.DPRIME_KILL)
cap_after = [S.CAP_LO, S.CAP_HI]
keys10 = ('label', 'label_reason', 'W_exp', 'W_kill', 'Mt_min', 'n_range_consistent', 'miss', 'counts', 'T_n',
          'n_consistent_roots', 'vertex_in_kill', 'neighbour_hits', 'closest_root', 'roots_in_W_exp', 'roots_in_kill')
diffs = [k for k in keys10 if not MJ.same(json.loads(json.dumps(MJ._jsonable(summ[k]), default=E.json_default)), mcol[k])]
summ12 = S.member_summary(cen_curve, True, cen_curve.get('grid'), cen_census, MJ.DPRIME_KILL)
k10_ok = bool(not diffs and MJ.has_target(cen_curve) and cap_in == [15.25, 18.25] and cap_after == [15.25, 19.5]
              and summ12['label'] == summ['label'])
say('  member summary against msig_collect_run1.json (central), coverage range %s: differing fields %s ; label %s ; W_exp '
    '%s ; has_target %s' % (cap_in, diffs or 'none', summ['label'], [(round(iv['lo'], 4), round(iv['hi'], 4))
                                                                     for iv in summ['W_exp']], MJ.has_target(cen_curve)))
say('  recorded: under R12 (coverage range %s) M-Sigma\'s census (15.25-18.25) leaves %d points unexplored for the cap '
    '(%d with M-Sigma\'s range); the label stays %s (W_exp first)' % (cap_after, summ12['counts']['unexplored_for_cap'],
                                                                      summ['counts']['unexplored_for_cap'], summ12['label']))
cmp10 = MJ.compare_curves(cen_curve, cen_curve)
cs10 = MJ.compare_summary(cmp10)
k10_cmp = bool(cs10['n_common_fits'] > 0 and cs10['dMt_range'] == [0.0, 0.0] and cs10['dn_range'] == [0.0, 0.0]
               and not cs10['status_changes'] and not cs10['consistency_changes'])
k10_ok = bool(k10_ok and k10_cmp)
say('  m2: compare_curves on M-Sigma\'s run-1 curve against itself: %d common fits, every difference 0: %s'
    % (cs10['n_common_fits'], fmt_ok(k10_cmp)))
say('  K10 %s' % fmt_ok(k10_ok))
out['K10'] = dict(ok=k10_ok, differing=diffs, label=summ['label'], coverage_range_reproduction=cap_in,
                  coverage_range_after=cap_after, R12_unexplored_for_cap=summ12['counts']['unexplored_for_cap'])

# ================================================================================================================
hdr('K11: the blindness guard')
tt_ = [((True, True, True, 'full2d', 0.1, True), True), ((True, True, True, 'full2d', 0.0, True), False),
       ((True, True, True, 'full2d', 0.0, False), True), ((True, True, True, None, None, False), True),
       ((True, True, True, None, None, True), False), ((True, False, True, 'full2d', 0.1, False), False),
       ((False, True, True, 'full2d', 0.1, False), False), ((True, True, False, 'full2d', 0.1, False), False)]
k11_ok = True
for (args, refuse) in tt_:
    got = MJ.blind_check(*args) is not None
    k11_ok &= (got == refuse)
    say('  blind_check%s -> refuse %s (expected %s)' % (args, got, refuse))
act = 'not attempted (real run: the guard is a dry-run guard; its logic is checked above)'
if MJ.DRY:
    reached = dict(n=0)
    orig_seg = E._ps_segment

    def _sentinel(*a, **k):
        reached['n'] += 1
        raise RuntimeError('sentinel: integration reached')
    E._ps_segment = _sentinel
    try:
        with J.swap_content(M.SC_LRT + [S.SIGMA_C]), MJ.mj_ctx(0.1, 'zero', 1.0):
            try:
                E.down_run(xM, 0.0, c_dr, t_end=tZ, dense=True)
                act = 'NOT refused'
            except MJ.BlindnessViolation as bv:
                act = 'refused before any integration (%s)' % str(bv)[:80]
    finally:
        E._ps_segment = orig_seg
    k11_ok &= act.startswith('refused') and reached['n'] == 0 and E._ps_segment is orig_seg
say('  actual call (dry): %s' % act)
say('  K11 %s' % fmt_ok(k11_ok))
out['K11'] = dict(ok=bool(k11_ok), actual=act)

# ================================================================================================================
hdr('K12: the theta = 0 baseline with Sigma (the M-J matching, MATCH = %s, f_L 0: G0\'s declaration) against '
    'M-Sigma\'s records' % MJ.MATCH)
k12 = dict(status='skipped (dry run without MSJ_THETA0_SIGMA)')
k12_ok = bool(MJ.DRY)
if (not MJ.DRY) or MJ.THETA0_SIGMA:
    memC = dict(S.MEMBERS['central'])
    pairs = []
    for lab, k, r in (('anchor', MJ.MPLR, msc['anchor']), ('16.00', 10.0 ** 16.0, msc['points']['16.00'])):
        with MJ.mj_ctx(0.0, 'zero', 1.0):
            rr = solve_rec(memC, k, r['n'], r['snap'], msc['starting_guess'])
        cf = S.code_failures(rr.get('failed_solves'), rr.get('wrapper'))
        if cf:
            pairs.append(dict(point=lab, result='code failure', errors=cf[:3]))
        elif 'error' in rr:
            pairs.append(dict(point=lab, result='not evaluable (solver)', error=rr['error']))
        else:
            mj = rr.get('mj') or {}
            d = dict(point=lab, result='solved', n=r['n'], dMh=rr['Mh'] - r['Mh'], dMt=rr['Mt'] - r['Mt'],
                     Mh=rr['Mh'], Mt=rr['Mt'], consistent=rr['consistent'], consistent_msigma=r['consistent'],
                     failing=rr.get('failing'), engine_flags=(rr['consistency'].get('engine') or {}),
                     lam_light=mj.get('lam_light'), lam_engine_trunc=mj.get('lam_engine_trunc'),
                     PS_min_lam_light_tree=mj.get('PS_min_lam_light_tree'), lam_s=mj.get('lam_s'), mj=mj)
            d['agrees'] = bool(abs(d['dMh']) <= 1e-5 and abs(d['dMt']) <= 1e-5 and d['consistent'] == r['consistent'])
            pairs.append(d)
        say('  %s (n* = %.10f): %s' % (lab, r['n'], {kk: vv for kk, vv in pairs[-1].items() if kk not in ('mj',)}))
    codef = [p for p in pairs if p['result'] == 'code failure']
    ev = [p for p in pairs if p['result'] == 'solved']
    if MJ.MATCH == 'mixed':                       # theta = 0 is M-Sigma's model exactly: the pairs must agree
        bad = codef + [p for p in ev if not p['agrees']]
    else:                                         # the full running: the theta = 0 shift is recorded (physics)
        bad = codef
    k12_ok = not bad
    status = 'FAIL' if bad else ('%s' % ('PASS' if len(ev) == len(pairs) else
                                         ('NOT EVALUABLE (solver)' if not ev else 'PASS (not evaluable: %s)'
                                          % [p['point'] for p in pairs if p['result'] != 'solved'])))
    if MJ.MATCH == 'full' and not bad:
        status += ' (recorded shifts: %s)' % [(p['point'], round(p['dMh'], 4), round(p['dMt'], 4), p['consistent'],
                                              p['failing']) for p in ev]
    k12 = dict(status=status, pairs=pairs, match=MJ.MATCH, fl='zero', sigma_q_runs=MJ.STATS_MJ['sigma_q_runs'])
say('  K12 %s (%s)' % (fmt_ok(k12_ok), k12['status']))
out['K12'] = dict(ok=bool(k12_ok), **k12)

# ================================================================================================================
hdr('K13: R13, the multiple-point condition on the light-direction tree quartic (VMPP-light; LRT, Test M\'s point)')
k13 = {}
rng13 = np.random.default_rng(20261002)
nd = 0.0
for _ in range(25):                               # beta(c_Phi1) at zero quartics = box_h - 6 y_t^4 - 2 y_nu^4 exactly
    g4_, gL_, gR_ = rng13.uniform(0.4, 0.7, 3)
    yt_, yn_, f_ = rng13.uniform(0.2, 0.9, 3)
    for fL_ in (0.0, f_):
        b0_ = MJ.beta22(np.zeros(22), g4_, gL_, gR_, yt_, yn_, f_, fL_)
        ref_ = C.box_h(gL_, gR_) - 6 * yt_ ** 4 - 2 * yn_ ** 4
        nd = max(nd, abs(b0_[IDX['Phi1']] - ref_) / max(abs(ref_), 1e-3))
k13['a_betaPhi1_normalisation'] = nd
nl0 = MJ.STATS_MJ['mpp_light_runs']
with J.swap_content(M.CONTENTS['LRT']):
    with MJ.mj_ctx(0.3, 'zero', 2.0, 'full', 'phi'):
        pP = C.run_point(uM, cfgM)
    with MJ.mj_ctx(0.3, 'zero', 2.0, 'full', 'light'):
        pL = C.run_point(uM, cfgM)
    with MJ.mj_ctx(0.0, 'f', 1.0, 'full', 'light'):
        pL0 = C.run_point(uM, cfgM)
    pS = S.run_point_rec(uM, cfgM)               # R5 only: no M-J context
k13['b_passthrough_phi'] = bool('betacond_phi' not in pP and 'betacond_phi' not in pS
                                and pS['betacond'] == ptM['betacond'])
bphiL, blightL, bhL, restL = MJ.light_betas_at(pL['y_ktr'], 0.3, 'zero')
k13['c_light_residual_err'] = abs(pL['betacond'] - (-blightL / bhL))
k13['c_phi_residual_kept_err'] = abs(pL['betacond_phi'] - pP['betacond'])
k13['c_light_differs'] = abs(pL['betacond'] - pL['betacond_phi'])
k13['d_theta0_light_equals_phi'] = abs(pL0['betacond'] - pL0['betacond_phi'])
k13['e_light_runs_counted'] = MJ.STATS_MJ['mpp_light_runs'] - nl0
# a Q solve with the light-direction condition at Test M's n*, sin^2 = 0.05 (LRT; Sigma-free; a code-path check)
with J.swap_content(M.CONTENTS['LRT']):
    st13 = dict(u=np.array(sM['u'], float), Mt=float(ptM['Mt']), s=None)
    try:
        with MJ.mj_ctx(0.05, 'zero', 1.0, 'full', 'light'):
            s13 = M.q_at(CEN['n'], {}, st13, (np.array(u0, float), Mt0))
            cons13 = M.consistency(s13, {})
        p13 = s13['point']
        lb13 = MJ.light_betas_ktr(p13['y_ktr'], 0.05, 'zero')
        k13['f_solved'] = True
        k13['f_beta_light_over_boxh'] = abs(lb13['beta_light_ktr']) / C.box_h(p13['y_ktr'][1], p13['y_ktr'][2])
        k13['f_betacond_phi'] = p13['betacond_phi']
        k13['f_yt_ratio_light_reading'] = lb13['yt_ratio_light_reading']
        k13['f_point'] = dict(Mh=p13['Mh'], Mt=p13['Mt'], yt_ktr=p13['y_ktr'][3], yt_ktr_standard=ptM['y_ktr'][3],
                              consistent=cons13['consistent'], c=cons13['c'], c_light=cons13['c_light'],
                              PS_min_lam_phi=cons13['PS_min_lam_h'], PS_min_lam_light_tree=cons13['PS_min_lam_light_tree'])
        # R11's light log and the item-2 annotation (RV-c-light): a root summary with this point's n and M_t is matched
        del MJ.PR_LOG[:]
        with MJ.mj_ctx(0.05, 'zero', 1.0, 'full', 'light'):
            pr13 = S.point_record_x(s13, {})
        rec13 = dict(item2=dict(scan=dict(roots=[dict(n=float(CEN['n']), Mt=float(pr13['Mt']),
                                                      consistent=bool(pr13['consistent']))])))
        miss13 = MJ.annotate_light(rec13)
        q13 = rec13['item2']['scan']['roots'][0]
        k13['h_light_log_n'] = MJ.PR_LOG[-1]['n'] if MJ.PR_LOG else None
        k13['h_item2_annotation'] = bool(miss13 == 0 and k13['h_light_log_n'] == float(CEN['n'])
                                         and q13.get('consistent_light') == pr13['consistency']['consistent_light'])
    except Exception as ex13:
        k13['f_solved'] = False
        k13['f_error'] = '%s: %s' % (type(ex13).__name__, str(ex13)[:200])
k13['g_context_cleared'] = MJ._MJ['mode'] is None
k13_ok = bool(k13['a_betaPhi1_normalisation'] < 1e-12 and k13['b_passthrough_phi'] and k13['c_light_residual_err'] == 0.0
              and k13['c_phi_residual_kept_err'] == 0.0 and k13['c_light_differs'] > 1e-6
              and k13['d_theta0_light_equals_phi'] < 1e-14 and k13['e_light_runs_counted'] == 2
              and k13.get('f_solved') and k13['f_beta_light_over_boxh'] < 1e-8 and abs(k13['f_betacond_phi']) > 1e-4
              and k13.get('h_item2_annotation') and k13['g_context_cleared'])
for k, v in k13.items():
    say('  %-28s %s' % (k, v))
say('  (the solved point at sin^2 = 0.05 is a Sigma-free code-path check at Test M\'s fixed n*, not a fit)')
say('  K13 %s' % fmt_ok(k13_ok))
out['K13'] = dict(ok=k13_ok, **k13)

# ================================================================================================================
hdr('K14: T_33, T_u3 and the ladder\'s T_33 from Test BAU-L\'s record (Test BAU\'s own Card, reconstruction, Takagi)')
import bau_common as BC                           # pinned (PINS); imported here only
t14 = time.time()
rec14 = rec_json('results/baul_run_run1.json')
sr14 = rec14['verdict']['V6-L pooled']['strict_records']
h1s = sorted(sr14['H1'], key=lambda q: float(q['doublet']['sin2']))
h2s = sorted(sr14['H2'], key=lambda q: float(q['doublet']['sin2']))
picks14 = [('s_min', 'H1', h1s[0], MJ.S_MIN, MJ.T_33)] + \
    [(k, h, e, s2, ti) for (k, s2, ti, _), (h, e) in zip(MJ.LADDER, [('H2', h2s[0]), ('H1', h1s[1]), ('H1', h1s[-1])])]
KIND14 = {'L-II': 'R', 'L-II+': 'R', 'L-II-U': 'R', 'L-II-Y': 'R', 'V-capG': 'R', 'V3-L': 'R', 'V4-L': 'R', 'V6-L': 'C'}
KW14 = {'V3-L': dict(free_osc=True), 'V4-L': dict(order='IO')}


def type_shares(h, e, dps=40):
    """The pass's light matrix at m_R from its record (Test BAU-L's card, class and point u; the recorded vt), split into
    m_I = m_D (wG)^-1 m_D^T (T0's m_D = V^dag diag(D) V, n = 1) and m_II = vt G^*; Takagi of m_nu = m_I + m_II.  T_33:
    (m_I)_33 in the basis where m_D is diagonal, (V m_I V^T)_33 = D_3^2 [V (wG)^-1 V^T]_33; T_u3: a_X = u3^dag m_X u3^*."""
    mp = BC.mp
    kind = KIND14[e['card']]
    card = BC.Card('T0-P(real)' if kind == 'R' else 'T0-P(complex vt)', kind, history=h, **KW14.get(e['card'], {}))
    cls = [c for c in card.classes if c[0] == int(e['cls']) and (kind == 'C' or c[1] == int(e['sgn']))][0]
    p = card.point(e['u'], cls)
    vt = complex(e['sgn'] * e['avt']) if kind == 'R' else complex(e['avt'] * np.exp(1j * e['thvt']))
    with mp.workdps(dps):
        G, ok, _, _ = BC.reconstruct_mp(p['mh'][0], p['V'][0], card.D, ('fixed', vt), BC.IN['w'], cls[2], dps=dps)
        w = mp.mpf(float(BC.IN['w']))
        mD = BC.dirac_mp(p['V'][0], card.D)
        Winv = mp.inverse(G * w)
        mI = mD * Winv * mD.T
        Vm = BC.unitary_mp(p['V'][0])
        Dg = mp.diag([mp.mpf(float(d)) for d in card.D])
        diag_err = float(mp.mnorm(Vm * mD * Vm.H - Dg, 1) / mp.mnorm(Dg, 1))       # m_D is diagonal in this basis
        mI33 = (Vm * mI * Vm.T)[2, 2]
        f33_err = float(abs(mI33 - Dg[2, 2] ** 2 * (Vm * Winv * Vm.T)[2, 2]) / abs(mI33))
        mII = mp.mpc(vt) * G.conjugate()
        mnu = mI + mII
        mh = BC.mp_mat(p['mh'][0])
        Sm, _ = BC.takagi_mp(G * w)
        TM3 = 0.050 * float(mp.mpf(float(card.D[2])) ** 2 / Sm[2])           # T_M3 (round 2's M1), m3 below
        Sn, Un = BC.takagi_mp(mnu)
        u3 = Un[:, 2]
        aI = (u3.H * mI * u3.conjugate())[0, 0]
        aII = (u3.H * mII * u3.conjugate())[0, 0]
        tin = []
        for n in (1.26, 1.40, 1.5559, 1.73):          # record only (C-T0): m_D -> sqrt(n) m_D, M_R fixed
            Sk, _ = BC.takagi_mp(mI * n + mII)
            tin.append((n, 0.050 * float(abs(mI33) * n / Sk[2])))
        return dict(ok=bool(ok), repro_mnu=float(mp.mnorm(mnu - mh, 1) / mp.mnorm(mh, 1)),
                    repro_M=max(abs(float(a) - b) / b for a, b in zip(Sm, e['M'])), m3_GeV=float(Sn[2]),
                    T33=0.050 * float(abs(mI33) / Sn[2]), share33=float(abs(mI33) / Sn[2]), diag_err=diag_err,
                    TM3=TM3 / float(Sn[2]), M_GeV=[float(x) for x in Sm],
                    f33_err=f33_err, overlap_33=float(abs((Vm * u3)[2]) ** 2),
                    TU3=0.050 * float(abs(aI) / Sn[2]), fII=float(abs(aII) / Sn[2]), phase=float(mp.arg(aII / aI)),
                    sum_check=float(abs((aI + aII) / Sn[2] - 1)), T33_n=tin)


k14 = {}
k14_ok = True
for (k, h, e, s2_decl, ti_decl) in picks14:
    r = type_shares(h, e)
    okk = bool(r['ok'] and float(e['doublet']['sin2']) == s2_decl and r['repro_mnu'] < 1e-12 and r['repro_M'] < 1e-9
               and r['sum_check'] < 1e-20 and r['diag_err'] < 1e-20 and r['f33_err'] < 1e-20
               and abs(r['T33'] - ti_decl) <= 1e-12 * ti_decl
               and (k != 's_min' or abs(r['TU3'] - MJ.T_U3) <= 1e-12 * MJ.T_U3)
               and abs(r['TM3'] - (MJ.T_M3 if k == 's_min' else MJ.LADDER_TM3[k])) <= 1e-12 * r['TM3'])
    k14_ok &= okk
    k14[k] = dict(r, history=h, card=e['card'], cls=int(e['cls']), sin2=float(e['doublet']['sin2']), declared=ti_decl,
                  ok=okk)
    say('  %-5s %s %-7s cls %2d sin^2 %.10f : T_33 %.12f eV (declared %.12f ; |(m_I)_33|/m3 %.6f ; m_D diagonal to %.1e ; '
        '(3,3) formula %.1e) ; T_M3 %.12f eV (M = %s GeV) ; T_u3 %.12f eV (record) ; |(V u3)_3|^2 %.4f ; |a_II|/m3 %.6f ; '
        'phase(a_II/a_I) %+.6f rad ; m3(m_R) %.6e GeV ; repro m_nu %.1e, M %.1e ; a_I + a_II = m3 to %.1e ; T_33(n) %s %s'
        % (k, h, e['card'], int(e['cls']), float(e['doublet']['sin2']), r['T33'], ti_decl, r['share33'], r['diag_err'],
           r['f33_err'], r['TM3'], ['%.4e' % x for x in r['M_GeV']], r['TU3'], r['overlap_33'], r['fII'], r['phase'],
           r['m3_GeV'], r['repro_mnu'], r['repro_M'], r['sum_check'], ['%.4f: %.6f' % t for t in r['T33_n']], fmt_ok(okk)))
say('  (T_33 = 0.050 eV x |(m_I)_33|/m3 in the basis where m_D is diagonal -- the primary target; T_M3 = 0.050 eV x '
    '(D_3^2/M_3)/m3, the heaviest-RH-neutrino reading -- VM3 at s_min, the ladder\'s record; T_u3 = 0.050 eV x |a_I|/m3, '
    'the u3 projection -- record only (Vu3 dropped); T_33(n) record only, under C-T0; %.0f s)' % (time.time() - t14))
say('  K14 %s' % fmt_ok(k14_ok))
out['K14'] = dict(ok=bool(k14_ok), passes=k14)

# ================================================================================================================
all_ok = all(out[k]['ok'] for k in MJ.CONTROL_KEYS)
hdr('SUMMARY: %s' % ' '.join('%s %s' % (k, fmt_ok(out[k]['ok'])) for k in MJ.CONTROL_KEYS))
say('ALL CONTROLS %s ; K7b %s ; K12 %s ; Q down-runs with Sigma in this process: %d ; %.0f s'
    % ('PASS' if all_ok else 'FAIL (the run is BROKEN)', out['K7']['b'].get('status'), out['K12'].get('status'),
       MJ.STATS_MJ['sigma_q_runs'], time.time() - T0))
MJ.save(ctx, 'controls', dict(controls=out, all_ok=all_ok, seconds=round(time.time() - T0, 1),
                              stats_mj=dict(MJ.STATS_MJ)))
