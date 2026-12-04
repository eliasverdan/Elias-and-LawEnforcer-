"""Referee of Check ST-R: independent recomputation. Does NOT import str_run.py or st_run.py; does not use
gljn4_rule's response / r6_target / solve_direction, glhe_lib.c0_L1, glhe_lib.LN (poisoned to 777), gljn4_eng.c0_of,
bvec, complete or solve3.

Usage (py -3.11 ref_str.py <mode> ...):
  repro <tag>                         the engine's own gljn4_rule.rule(R) and my assembly at K1's boundary against the
                                      stored RULE_tied.json (for DEVIATIONS_STR D2); prints E_R6 to 17 digits
  point <tag> <lA> <pF> <pS> <fac>    reading A (the check's): my rule assembly at the boundary with R6's (y, s) held,
                                      my completion, my boundary, the fit solved by scipy hybr from fac * a_K1 and
                                      K1's (y, s); the record (gljn2_eng.record2) and the parity control
  eheld <tag> <lA> <pF> <pS>          another reading: K1's direction with the b84 component (and its partner) times
                                      a factor t, and (a, y, s, t) solved so that the fit closes AND the mixing entry
                                      E_ud(m_R) equals K1's stored one; then the record
  scale <tag> <STR json name> [V..]   GL-JN4's scale row and M_t / alpha_s variations (gljn4_eng.margin3 l.816-855)
                                      at the check's stored point (b_src, a, y, s read as data), my boundary and solve
  order <tag> <STR json name> <seed> <max_sec> <mode> [...]   extra ORDER starts there
Writes only to this folder (out/)."""
import json, math, pathlib, sys, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
J1 = NOTES / 'gl_joint_nt_2026-11-10'; J2 = NOTES / 'gl_joint_nt2_2026-11-11'
J3 = NOTES / 'gl_joint_nt3_2026-11-11'; J4 = NOTES / 'gl_joint_nt4_2026-11-11'
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
for p in (J1 / 'working' / 'referee_gljn', J1 / 'gljn', J2 / 'gljn2', J2 / 'working' / 'referee_gljn2',
          J3 / 'working' / 'referee_gljn3', GLMF / 'glhe', J4 / 'gljn4'):
    sys.path.insert(0, str(p))
import numpy as np
from scipy.optimize import root
import glhe_lib as HE
R = HE.make_HR('191')
import gljn4_eng as E4
EN = E4.EN; E2 = E4.E2; gr = E4.gr; RF = E4.RF; C4 = E4.C4; NN = HE.NN; RL = HE.RL; G = HE.G; MR = HE.MR
assert E4.HE is HE and E2.HE is HE and EN.HE is HE
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
STOUT = HERE.parent / 'out'


def log(*a):
    print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True)


K1 = json.loads((J4 / 'gljn4' / 'out' / 'S2_c1_it1.json').read_text(encoding='utf-8'))
FB = K1['final_boundary']; F_IN = [float(x) for x in K1['f_in']]
STORED = json.loads((J4 / 'gljn4' / 'out' / 'RULE_tied.json').read_text(encoding='utf-8'))
AJ = json.load(open(GLMF / 'glhe' / 'out' / 'A.json')); SIG = int(AJ['sig'])
Y6, S6, SIG6 = 0.5288135593220339, 0.005994461723512596, 1          # GL-HR's R6 (typed here, asserted below)
assert (Y6, S6, SIG6) == (HE.R6['y'], HE.R6['s'], HE.R6['sig']) and SIG6 == SIG
A_K1, Y_K1, S_K1 = float(FB['a']), float(FB['y']), float(FB['s'])
E_K1 = np.array(K1['final']['lowE']['E'], float)
EPS = 1e-3
SUB = (84, 85, 86, 93)
PARTNER = {84: {125: 0.5}, 85: {127: 1.0, 128: -1.0}, 86: {127: 1.0}, 93: {136: 1.0}}   # tied sign +1
HE.LN = 777.0                                                        # poison


def uvec(j):
    u = np.zeros(HE.KTOT - NN); u[j - NN] = 1.0
    for k, w in PARTNER[j].items():
        u[k - NN] += w
    return u


U = [uvec(j) for j in SUB]
BH_K1 = sum(float(FB['bhat_src'][j - NN]) * U[i] for i, j in enumerate(SUB))
assert np.abs(BH_K1 - np.array(FB['bhat'], float)).max() < 1e-15


def c0_own(spec, charged):
    lA, pF, pS = spec
    c = np.array(R.c0(lA, pF, pS, math.sqrt(lA * pF), math.sqrt(lA * pS), math.sqrt(pF * pS)), float)
    assert len(c) == HE.KTOT
    c[NN:] = np.asarray(charged, float)
    return c


def set_ghe():
    EN.restore_setting(); st = HE.ST
    assert abs(st.fm - 0.4) < 1e-15 and st.pat == 'D' and HE.LB == 1.5e15
    return st


def set_k1():
    EN.restore_setting(); st = EN.set_majorana(F_IN)
    assert HE.ST is st and HE.LB == 1.5e15
    return st


vecE = lambda Em: np.real(np.asarray(Em)).reshape(-1)


def rule_own(spec, y6=Y6, s6=S6):
    """my assembly of the stage-A rule on the tied vectors at the boundary spec, in GL-HE's setting (0.4 D)."""
    set_ghe()
    zero = np.zeros(HE.KTOT - NN)
    r0 = HE.evaluate(R, c0_own(spec, zero), y6, s6, want_gw=False)
    E0 = vecE(r0['E'])
    Jm = np.zeros((4, 4))
    for i, u in enumerate(U):
        r1 = HE.evaluate(R, c0_own(spec, EPS * u), y6, s6, want_gw=False)
        Jm[:, i] = (vecE(r1['E']) - E0) / EPS
    le = RL.light_eval(np.real(r0['Mu']), np.real(r0['Md']), y6, s6, SIG6)
    LS, u0 = G.light_from(R.hs, r0['bl'], le['d'], math.atan(le['tb']), y6, s6)
    E6 = np.real(LS['M4'][:2, 2:])
    b = np.linalg.solve(Jm, E6.reshape(-1))                         # 4 x 4 solve (the engine uses lstsq)
    sv = np.linalg.svd(Jm, compute_uv=False)
    full = sum(b[i] * U[i] for i in range(4))
    bk = np.array(STORED['b'], float)
    return dict(spec=list(spec), y6=y6, s6=s6, E_R6=E6.tolist(), E_R6_norm=float(np.linalg.norm(E6)),
                E0_max=float(np.abs(E0).max()), modelG=dict(RG=le['RG'], tb=le['tb'], Enorm=le['Enorm'], lam=le['lam'],
                                                            d=[float(x) for x in le['d']], u0=[float(x) for x in le['u0']]),
                J=Jm.tolist(), cond=float(sv[0] / sv[-1]), b=b.tolist(), b84_over_b86=float(b[0] / b[2]),
                cos_to_K1=float(b @ bk / (np.linalg.norm(b) * np.linalg.norm(bk))),
                norm_ratio_to_K1=float(np.linalg.norm(b) / np.linalg.norm(bk)),
                resid=float(np.linalg.norm(Jm @ b - E6.reshape(-1)) / np.linalg.norm(E6))), full, Jm


def fit_resid(x, spec, direction, delta=0.0):
    a, y, s = (float(q) for q in x)
    r = HE.evaluate(R, c0_own(spec, a * direction), y, s, want_gw=False)
    if not r['adm']:
        return np.array([1e3, 1e3, 1e3])
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], SIG)
    return np.array([(lf['y'] - y), (lf['s'] - s) * 100.0, lf['RG'] - delta])


def fit(spec, direction, x0, delta=0.0):
    sol = root(fit_resid, np.array(x0, float), args=(spec, direction, delta), method='hybr',
               options=dict(xtol=1e-13, factor=0.1))
    return sol.x, fit_resid(sol.x, spec, direction, delta), sol


def record(spec, charged, y, s):
    c0 = c0_own(spec, charged)
    rec = E2.record2(R, c0, SIG, y, s, log=log)
    r = HE.evaluate(R, c0, y, s, want_gw=True)
    par = E4.run_parity(R, {}, c0, r, log, 'ref', sign=1.0)
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], SIG)
    d = rec.get('dk1') or {}; h = rec.get('hess') or {}; mj = rec.get('majorana') or {}
    return dict(Mh=rec.get('Mh'), Mh_dK1=rec.get('Mh_dK1'), k=rec.get('MWR_over_mR'), conv=rec.get('conv'),
                iv=(rec.get('iv_full') or {}).get('CW'), tb=float(lf['tb']), Enorm=float(lf['Enorm']),
                E=np.real(np.asarray(r['E'])).tolist(), hess_low=h.get('lowest_nonzero'), M_i=mj.get('M'),
                long_lived=d.get('long_lived'), setting=rec.get('setting'), LN_poison=HE.LN,
                flags=dict(F=bool(rec.get('N3_selfcons')), N1=bool(rec.get('N1')), N2_hess=bool(rec.get('N2_hess')),
                           N3=bool(rec.get('N3')), N4=bool(rec.get('N4')), parity_ok=bool(par['ok'])))


def repro(tag):
    import gljn4_rule as RU
    HE.LN = 1.0                                   # the engine's rule reads glhe_lib.LN through c0_L1: its own default
    eng = RU.rule(R, sign=1.0, tied=True, log=None)
    HE.LN = 777.0
    mine, full, Jm = rule_own((1.0, 0.3, 0.9))
    sb, sE = np.array(STORED['b']), np.array(STORED['E_R6'])
    out = dict(tag=tag, hashseed=__import__('os').environ.get('PYTHONHASHSEED'),
               eng_db=float(np.abs(np.array(eng['b']) - sb).max()), eng_dE=float(np.abs(np.array(eng['E_R6']) - sE).max()),
               eng_dJ=float(np.abs(np.array(eng['J']) - np.array(STORED['J'])).max()),
               own_db=float(np.abs(np.array(mine['b']) - sb).max()), own_dE=float(np.abs(np.array(mine['E_R6']) - sE).max()),
               own_minus_eng_b=float(np.abs(np.array(mine['b']) - np.array(eng['b'])).max()),
               own_minus_eng_E=float(np.abs(np.array(mine['E_R6']) - np.array(eng['E_R6'])).max()),
               own_dfull=float(np.abs(full - np.array(STORED['b_full'])).max()),
               eng_E_R6=[repr(float(x)) for x in np.array(eng['E_R6']).reshape(-1)],
               own_E_R6=[repr(float(x)) for x in np.array(mine['E_R6']).reshape(-1)],
               stored_E_R6=[repr(float(x)) for x in sE.reshape(-1)],
               eng_b=[repr(float(x)) for x in eng['b']], stored_b=[repr(float(x)) for x in sb],
               modelG=mine['modelG'])
    (OUT / f'REPRO_{tag}.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
    log(json.dumps(out, indent=1))


def point(tag, lA, pF, pS, fac):
    f = OUT / f'REFSTR_{tag}.json'
    spec = (lA, pF, pS); t0 = time.time()
    rl, full, Jm = rule_own(spec)
    # control in the same process: my assembly at K1's boundary against the stored rule
    rk, fk, Jk = rule_own((1.0, 0.3, 0.9))
    ctl = dict(db=float(np.abs(np.array(rk['b']) - np.array(STORED['b'])).max()),
               dE=float(np.abs(np.array(rk['E_R6']) - np.array(STORED['E_R6'])).max()),
               dfull=float(np.abs(fk - np.array(STORED['b_full'])).max()))
    # the reading "target matrix held": J(p)^-1 E_R6(P134) (only its ratios matter once a is re-solved)
    bC = np.linalg.solve(Jm, np.array(rk['E_R6']).reshape(-1))
    out = dict(tag=tag, spec=dict(lA=lA, pF=pF, pS=pS), amp_factor=fac, rule=rl, control_K1=ctl,
               target_held=dict(b=bC.tolist(), b84_over_b86=float(bC[0] / bC[2])))
    log(f"{tag}: rule: |E_R6| {rl['E_R6_norm']:.6f} b' {rl['b']} b84/b86 {rl['b84_over_b86']:.6f} cos {rl['cos_to_K1']:.8f} "
        f"norm {rl['norm_ratio_to_K1']:.5f} cond {rl['cond']:.3f} model-G RG at R6's (y, s) {rl['modelG']['RG']:+.3e} tb "
        f"{rl['modelG']['tb']:.5f}; control at K1 db {ctl['db']:.2e} dE {ctl['dE']:.2e}; target-held b84/b86 "
        f"{out['target_held']['b84_over_b86']:.6f} [{time.time() - t0:.0f} s]")
    set_k1()
    x, fr, sol = fit(spec, full, (fac * A_K1, Y_K1, S_K1))
    out['solve'] = dict(a=float(x[0]), y=float(x[1]), s=float(x[2]), resid=[float(q) for q in fr], nfev=int(sol.nfev))
    log(f'{tag}: solve from a0 {fac * A_K1:.6f}: a {x[0]:.10f} y {x[1]:.10f} s {x[2]:.10f} resid {np.abs(fr).max():.1e} '
        f'nfev {sol.nfev} [{time.time() - t0:.0f} s]')
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    if np.abs(fr).max() > 1e-9:
        return
    out.update(record(spec, float(x[0]) * full, float(x[1]), float(x[2])))
    out['sec'] = round(time.time() - t0, 1)
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    log(f"=== {tag}: {spec}: a {x[0]:.8f} y {x[1]:.8f} s {x[2]:.8f} M_h(dK1) {out['Mh_dK1']} k {out['k']} (iv) "
        f"{out['iv']} tb {out['tb']:.4f} |E| {out['Enorm']:.5f} {out['conv']} flags {out['flags']} [{out['sec']} s]")
    EN.restore_setting()


def eheld(tag, lA, pF, pS):
    """K1's direction with the b84 component (and partner 125) times t; (a, y, s, t) with the fit closed and
    E_ud(m_R) = K1's stored entry."""
    f = OUT / f'REFSTR_{tag}.json'
    spec = (lA, pF, pS); t0 = time.time(); set_k1()
    tgt = float(E_K1[0, 1])

    def direction(t):
        b = BH_K1.copy(); b[84 - NN] *= t; b[125 - NN] *= t
        return b

    def res4(x):
        a, y, s, t = (float(q) for q in x)
        r = HE.evaluate(R, c0_own(spec, a * direction(t)), y, s, want_gw=False)
        if not r['adm']:
            return np.array([1e3] * 4)
        lf = HE.light_fit(r['Mu'], r['Md'], r['E'], SIG)
        return np.array([lf['y'] - y, (lf['s'] - s) * 100.0, lf['RG'], (float(np.real(r['E'])[0, 1]) - tgt) * 10.0])
    sol = root(res4, np.array([A_K1, Y_K1, S_K1, 1.0]), method='hybr', options=dict(xtol=1e-13, factor=0.1))
    fr = res4(sol.x); a, y, s, t = (float(q) for q in sol.x)
    out = dict(tag=tag, spec=dict(lA=lA, pF=pF, pS=pS), solve=dict(a=a, y=y, s=s, t84=t, resid=[float(q) for q in fr],
                                                                 nfev=int(sol.nfev)),
               b84_over_b86=float(direction(t)[84 - NN] / direction(t)[86 - NN]), E_ud_target=tgt)
    log(f'{tag}: (a, y, s, t84) = {a:.8f} {y:.8f} {s:.8f} {t:.6f} resid {np.abs(fr).max():.1e} nfev {sol.nfev} '
        f'[{time.time() - t0:.0f} s]')
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    if np.abs(fr).max() > 1e-9:
        return
    out.update(record(spec, a * direction(t), y, s))
    out['sec'] = round(time.time() - t0, 1)
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    log(f"=== {tag}: {spec}: E held: t84 {t:.6f} a {a:.8f} y {y:.8f} M_h(dK1) {out['Mh_dK1']} k {out['k']} tb "
        f"{out['tb']:.4f} |E| {out['Enorm']:.5f} flags {out['flags']} [{out['sec']} s]")
    EN.restore_setting()


def stored_point(name):
    d = json.loads((STOUT / name).read_text(encoding='utf-8'))
    spec = (d['spec']['lA'], d['spec']['pF'], d['spec']['pS'])
    src = np.array(d['rule']['b_src'], float)
    full = sum(float(src[j - NN]) * U[i] for i, j in enumerate(SUB))
    return spec, full, (d['boundary']['a'], d['boundary']['y'], d['boundary']['s'])


def scale(tag, name, vs):
    f = OUT / f'REFSCALE_{tag}.json'
    spec, full, (a, y, s) = stored_point(name); st = set_k1(); t0 = time.time()
    c0 = c0_own(spec, a * full)
    base = HE.full_record(R, c0, SIG, y, s, 'ref', do_order=False, do_iv=False); mt = base['match']
    r = HE.evaluate(R, c0, y, s, want_gw=True)
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], SIG)
    dk = EN.dk1(R, r, lf, mt['lam_mR'], mt['K'], st)
    out = dict(tag=tag, src=name, spec=spec, a=a, y=y, s=s, V0=dk['Mh_dK1'], k=base['MWR_over_mR'], S3=base['S3'])
    log(f"{tag}: V0 {dk['Mh_dK1']} k {base['MWR_over_mR']} S3 {base['S3']} [{time.time() - t0:.0f} s]")
    below = RF.run_below(R, r, x_min=0.45); tab = []
    for x in C4.SCALE_X:
        o = RF.own_matching(R, r, t=math.log(x * MR), below=below, modes=('proj',))
        pl = o['plane']; e = o['modes']['proj']
        ab = RF.own_AB(R, o['_c'], o['_g'], o['_fam'])
        lam_B = 4 * (pl['Lh'] - (pl['K'] + e['dK1']) ** 2 / (4 * ab['B'])) + o['tree']['dl'] + e['dl_1loop']
        tab.append(dict(x=x, Mh_B_held=e['Mh_dK1'], B_mu=float(ab['B']), Mh_B_mu=RF.mh_of(lam_B, o['mu'])[0]))
        log(f"  scale x {x:.2f}: B held {e['Mh_dK1']} | B(mu') {ab['B']:.5e} -> {tab[-1]['Mh_B_mu']}")
    out['scale'] = tab
    # V1-V3 of margin3 (the other GW convention, exact spectra), as reported for N3R
    try:
        om = RF.own_matching(R, r)
        out['V2'] = E2.sm_side(om['modes']['exact']['lam_dK1'], st.mend)['Mh']
        oc = E2.other_convention(R, r)
        if oc is not None:
            om2 = RF.own_matching(R, r, Bgw=oc['B'], v=oc['v'])
            out['V1'] = E2.sm_side(om2['modes']['proj']['lam_dK1'], st.mend)['Mh']
            out['V3'] = E2.sm_side(om2['modes']['exact']['lam_dK1'], st.mend)['Mh']
        log(f"  V1 {out.get('V1')} V2 {out.get('V2')} V3 {out.get('V3')}")
    except Exception as e:
        out['V123_error'] = repr(e); log('  V1-V3 failed', repr(e))
    f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    lam = dk['lam_dK1']; yt0 = E2.sm_side(lam, st.mend)['yt']
    allv = dict(V4=(C4.MT0 + C4.DMT, C4.ALS0), V5=(C4.MT0 - C4.DMT, C4.ALS0), V6=(C4.MT0, C4.ALS0 + C4.DALS),
                V7=(C4.MT0, C4.ALS0 - C4.DALS))
    out['V'] = {}
    for nm in vs:
        Mt, als = allv[nm]; t1 = time.time()
        smv = E2.sm_side(lam, st.mend, Mt=Mt, als=als); delta = smv['yt'] - yt0
        x, fr, sol = fit(spec, full, (a, y, s), delta)
        av, yv, sv = (float(q) for q in x)
        cv = c0_own(spec, av * full)
        bv = HE.full_record(R, cv, SIG, yv, sv, 'ref', do_order=False, do_iv=False)
        rv = HE.evaluate(R, cv, yv, sv, want_gw=True)
        lfv = HE.light_fit(rv['Mu'], rv['Md'], rv['E'], SIG)
        dkv = EN.dk1(R, rv, lfv, bv['match']['lam_mR'], bv['match']['K'], st)
        smx = E2.sm_side(dkv['lam_dK1'], st.mend, Mt=Mt, als=als)
        out['V'][nm] = dict(Mt=Mt, als=als, delta_yt=delta, a=av, resid=float(np.abs(fr).max()), Mh=smx['Mh'],
                            long_lived=smx['long_lived'], k=bv['MWR_over_mR'], band=bv['band'])
        log(f"{nm} (M_t {Mt:.2f}, alpha_s {als:.4f}): a {av:.6f} resid {np.abs(fr).max():.1e} -> M_h {smx['Mh']} "
            f"long-lived {smx['long_lived']} [{time.time() - t1:.0f} s]")
        f.write_text(json.dumps(out, indent=1), encoding='utf-8')
    log(f'=== {tag} done [{time.time() - t0:.0f} s]')
    EN.restore_setting()


def order(tag, name, seed, max_sec, modes):
    spec, full, (a, y, s) = stored_point(name); set_k1(); t0 = time.time()
    r = HE.evaluate(R, c0_own(spec, a * full), y, s, want_gw=True)
    ce = np.asarray(r['gw']['c_e']); fv = gr.FastVS(R.S, ce); C = R.S.C; n = R.S.nD5
    blk = {nm: np.arange(C.off[nm], C.off[nm] + 2 * C.nc[nm]) for nm in ('R', 'L', 'P', 'S')}
    vD5 = float(fv.val_grad(n[None, :])[0][0]); vL = float(fv.val_grad(R.S.sp['D5_L'][None, :])[0][0])
    log(f'{tag}: V(D5) {vD5:+.3e} V(mirror) {vL:+.3e} mu_e {r["gw"]["mu_e"]:.6e} [{time.time() - t0:.0f} s]')
    rng = np.random.default_rng(seed); rows = []; j = 0

    def start(mode):
        x = np.zeros(C.n)
        if mode == 'full':
            x = rng.normal(size=C.n)
        elif mode == 'kickS':
            k = np.zeros(C.n); k[blk['S']] = rng.normal(size=len(blk['S'])); x = n + 0.3 * k / np.linalg.norm(k)
        elif mode == 'kickP':
            k = np.zeros(C.n); k[blk['P']] = rng.normal(size=len(blk['P'])); x = n + 0.3 * k / np.linalg.norm(k)
        else:
            for b in {'RS': ('R', 'S'), 'RP': ('R', 'P'), 'RL': ('R', 'L'), 'RLPS': ('R', 'L', 'P', 'S')}[mode]:
                k = rng.normal(size=len(blk[b])); x[blk[b]] = k / np.linalg.norm(k)
        return x / np.linalg.norm(x)
    while time.time() - t0 < max_sec:
        mode = modes[j % len(modes)]; x0 = start(mode); t1 = time.time()
        v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=1e-14)[0]
        info = gr.orbit_info_S(R.S, x)
        rows.append(dict(j=j, mode=mode, value=float(v), isD5=bool(gr.is_D5_S(info)), normR=info['normR'],
                         normL=info['normL'], normP=info['normP'], normS=info['normS'], stab=info['stab'],
                         sec=round(time.time() - t1, 1)))
        q = rows[-1]
        log(f"  [{j}] {mode:5s} V {v:+.6e} D5 {q['isD5']} |R| {q['normR']:.4f} |L| {q['normL']:.4f} |P| {q['normP']:.4f} "
            f"|S| {q['normS']:.4f} stab {q['stab']} [{q['sec']:.0f} s]")
        (OUT / f'REFORDER_{tag}.json').write_text(json.dumps(dict(tag=tag, seed=seed, V_D5=vD5, V_D5L=vL, rows=rows,
                                                     sec=round(time.time() - t0, 1)), indent=1), encoding='utf-8')
        j += 1
    log(f"=== {tag}: {len(rows)} starts; lowest {min(z['value'] for z in rows):+.3e}; below -1e-9: "
        f"{sum(z['value'] < -1e-9 for z in rows)}; D5 ends {sum(z['isD5'] for z in rows)} [{time.time() - t0:.0f} s]")
    EN.restore_setting()


if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'repro':
        repro(sys.argv[2])
    elif m == 'point':
        point(sys.argv[2], *(float(q) for q in sys.argv[3:7]))
    elif m == 'eheld':
        eheld(sys.argv[2], *(float(q) for q in sys.argv[3:6]))
    elif m == 'scale':
        scale(sys.argv[2], sys.argv[3], sys.argv[4:])
    elif m == 'order':
        order(sys.argv[2], sys.argv[3], int(sys.argv[4]), float(sys.argv[5]), sys.argv[6:])
