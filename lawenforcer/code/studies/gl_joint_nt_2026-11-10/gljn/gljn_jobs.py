"""Test GL-JN: the engine-side jobs (run inside gljn_server.py by a stub jobs/<name>_<worker>.py that reloads the
modules and calls one function here). Protocol: ../working/GLJN_PROTOCOL.txt.
  control_engine   S0, before the freeze: point A reproduced; dK1; the Majorana map; unequal couplings; the couplings
                   that induce the left triplet's vev; GL-HE's amplitude solve at A.
  s2               S2a (and S2b if the rule calls for it) for one candidate and one closure iteration (decisive).
Nothing here edits a file outside gljn/."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
import gljn_common as CM
import gljn_eng as EN

HE = EN.HE; G = EN.G; gr = EN.gr
PINS = ('gljn_common.py', 'gljn_eng.py', 'gljn_jobs.py')
BETA_NEUTRAL = list(range(22, 32))                 # RL~PP (22, 23), RL~PS (24, 25), RL~SS (26-31): PQ-neutral
BETA_CHARGED = list(range(98, 115)) + list(range(118, 125))    # RL~.. and R~L.. with PQ charge
SAF_BOUNDS = (0.90, 1.10)
MH_TARGET = 125.0
T84 = (0.9, 1.1, 0.8, 1.2)


# ============================================================================================== S0: engine controls
def control_engine(R, CTX, log, run):
    out = dict(utc=CM.utc())
    A = EN.point_A(R); S = R.S
    st0 = EN.restore_setting()
    log('C-E1: point A with GL-HE\'s own setting (0.4, D)')
    recA = EN.record(R, A['c0'], A['sig'], A['y'], A['s'], log=log)
    log('  ' + EN.summary(recA))
    exp = dict(k=1.1229661820, Mh=126.21216664, lam=-0.00524223648, ivCW=0.0331379, Mh_dK1=125.103961584,
               ivfull=0.033133)
    b = recA['base']; mt = b['match']
    dev = dict(k=recA['MWR_over_mR'] - exp['k'], Mh=mt['Mh'] - exp['Mh'], lam=mt['lam_mR'] - exp['lam'],
               ivCW=b['iv']['Delta_iv_CW'] - exp['ivCW'], Mh_dK1=recA['dk1']['Mh_dK1'] - exp['Mh_dK1'],
               ivfull=recA['iv_full']['CW'] - exp['ivfull'])
    ok1 = bool(abs(dev['k']) < 1e-6 and abs(dev['Mh']) < 1e-3 and abs(dev['lam']) < 1e-7 and abs(dev['ivCW']) < 1e-5
               and abs(dev['Mh_dK1']) < 1e-3 and abs(dev['ivfull']) < 1e-5 and recA['N1'] and recA['N2'] and recA['N3']
               and recA['N4'])
    log(f'  deviations from the record: {dev} -> C-E1 {"PASS" if ok1 else "FAIL"}')
    out['C_E1'] = dict(rec=recA, expected=exp, dev=dev, ok=ok1)
    CTX['recA'] = recA

    log('C-E2: a custom pattern equal to (0.4, D) reproduces the engine run; unequal couplings in the up-run')
    r0 = HE.evaluate(R, A['c0'], A['y'], A['s'], want_gw=True)
    EN.set_majorana((0.4, 0.4, 0.4))
    r1 = HE.evaluate(R, A['c0'], A['y'], A['s'], want_gw=True)
    d_cm = float(np.abs(np.asarray(r1['c_m']) - np.asarray(r0['c_m'])).max())
    d_k = float(r1['gw']['MWR'] / r0['gw']['MWR'] - 1)
    # unequal: the engine's own hierarchical pattern H = (0.01, 0.1, 1) against the same numbers as a custom pattern
    stH = G.Setting(0.4, 'H'); suH = R.ev.up(stH, A['y'], A['s'])
    stX = EN.set_majorana((0.004, 0.04, 0.4)); suX = R.ev.up(stX, A['y'], A['s'])
    tt = np.linspace(math.log(HE.MR), math.log(HE.LB), 25)
    d_up = float(np.abs(suH.sol(tt) - suX.sol(tt)).max())
    vH = suH.sol(math.log(HE.LB)); gH, famH = R.hs.unpack(vH)
    worst, resmax = R.hs.PY.check(S, ntest=20, seed=9, physical=True)
    ok2 = bool(d_cm < 1e-10 and abs(d_k) < 1e-10 and d_up < 1e-9 and worst < 1e-8)
    log(f'  custom (0.4,0.4,0.4) vs D: max |dc_m| {d_cm:.2e}, dM_WR/M_WR {d_k:.2e}; custom (0.004,0.04,0.4) vs H up-run '
        f'max diff {d_up:.2e}; f_i(Lambda_b) for H: {[round(x["f"], 8) for x in famH]} (three separate couplings); '
        f'polynomial Yukawa beta vs the original at random unequal 3-family points: {worst:.2e} (projection residual '
        f'{resmax:.2e}) -> C-E2 {"PASS" if ok2 else "FAIL"}')
    out['C_E2'] = dict(d_cm=d_cm, d_k=d_k, d_up=d_up, fH_Lb=[x['f'] for x in famH], poly_worst=worst,
                       poly_res=resmax, ok=ok2)
    EN.restore_setting()

    log('C-E3: the Majorana map at D5 (point A)')
    m = recA['majorana']; gw = r0['gw']
    ratio = [Mi / (fi * gw['v'] / math.sqrt(2)) for Mi, fi in zip(m['M'], m['f_mu_e'])]
    fam_m = R.hs.unpack(r0['su'].sol(math.log(HE.MR)))[1]
    ok3 = bool(all(abs(x - 1) < 1e-10 for x in ratio) and m['rank'] == 1 and m['entry'] == [EN.NU_R, EN.NU_R])
    log(f'  M_i = f_i(mu_e) x {m["sv_unit"]:.12f} v (1/sqrt2 = {1 / math.sqrt(2):.12f}); rank of M_f(n_D5) {m["rank"]}, '
        f'entry {m["entry"]}; M_i {m["M"]}; f_i(mu_e) {m["f_mu_e"]} vs f_i(m_R) {[x["f"] for x in fam_m]}; mu_e/m_R '
        f'{gw["mu_e"] / HE.MR:.6f}; M_WR/(g_R v) {m["MWR_over_gRv"]:.12f}; g_R(mu_e) {m["gR_mu_e"]:.6f} -> C-E3 '
        f'{"PASS" if ok3 else "FAIL"}')
    out['C_E3'] = dict(majorana=m, ratio=ratio, f_mR=[x['f'] for x in fam_m], mu_e_over_mR=gw['mu_e'] / HE.MR, ok=ok3)

    log('C-E4: the couplings that induce the left triplet\'s vev (types R L~ X X; indices 22-31 neutral, 98-124 charged)')
    c0 = np.asarray(A['c0']); c_m = np.asarray(r0['c_m']); c_e = np.asarray(gw['c_e'])
    Fkeys = {}
    for key, F in S.Fm.items():
        nz = [i for i in BETA_NEUTRAL + BETA_CHARGED if abs(F[i]) > 1e-12]
        if nz:
            Fkeys['|'.join(key)] = {int(i): float(F[i]) for i in nz}
    Tkeys = {'|'.join(k): float(np.abs(T[BETA_NEUTRAL + BETA_CHARGED]).max()) for k, T in S.Tm.items()}
    row = lambda v, idx: {int(i): float(v[i]) for i in idx}
    out['C_E4'] = dict(c0_neutral=row(c0, BETA_NEUTRAL), c0_charged_max=float(np.abs(c0[BETA_CHARGED]).max()),
                       cm_neutral=row(c_m, BETA_NEUTRAL), cm_charged=row(c_m, BETA_CHARGED),
                       ce_neutral=row(c_e, BETA_NEUTRAL), F_sources=Fkeys, gauge_source_max=Tkeys,
                       typeII=recA.get('typeII'))
    log(f'  at Lambda_b: max |c0| neutral {np.abs(c0[BETA_NEUTRAL]).max():.2e}, charged {np.abs(c0[BETA_CHARGED]).max():.2e}')
    log(f'  at m_R: neutral {row(c_m, BETA_NEUTRAL)}')
    log(f'  at m_R: charged max {np.abs(c_m[BETA_CHARGED]).max():.3e}')
    log(f'  Yukawa sources (F tensor) feeding them: {Fkeys}')
    log(f'  gauge sources (T tensor) max on them: {Tkeys}')
    log(f'  type-II read-out at A: {json.dumps(CM.clean(recA.get("typeII")))}')
    # the same with the Majorana couplings switched off in the F-term only is not run (it would be a new physics point);
    # the symmetry statement is structural: the sources above.

    log('C-E5: GL-HE\'s amplitude solve at A from R6\'s start')
    t0 = time.time()
    sv = EN.solve(R, A['p'], A['bhat'], A['sig'], A['a'], HE.R6['y'], HE.R6['s'])
    ok5 = bool('fail' not in sv and abs(sv['a'] - A['a']) < 1e-7 and abs(sv['y'] - A['y']) < 1e-8
               and abs(sv['s'] - A['s']) < 1e-9)
    log(f'  {dict((k, v) for k, v in sv.items() if k != "c0")} vs A: a {A["a"]}, y {A["y"]}, s {A["s"]} '
        f'[{time.time() - t0:.0f} s] -> C-E5 {"PASS" if ok5 else "FAIL"}')
    out['C_E5'] = dict(sol={k: v for k, v in sv.items() if k != 'c0'}, ok=ok5, sec=time.time() - t0)
    out['all_ok'] = bool(ok1 and ok2 and ok3 and ok5)
    log(f'ENGINE CONTROLS: {"ALL PASS" if out["all_ok"] else "FAIL"} (C-E4 is a read-out, not a pass/fail control)')
    CM.dump(CM.OUT / f'control_engine_run{run}.json', out)
    return out


def control_retune(R, CTX, log, run):
    """C-E6 (before the freeze; point A's own Majorana setting only): the S2b machinery against GL-HE's stored
    fine-step record sAF x 1.01 (a 0.8939314589, y 0.5282916109, s 0.006012495, M_h 121.7481113 GeV, k 1.1250677),
    then the sAF search started from that detuned point: it must come back to |M_h(dK1) - 125| <= 1 GeV near sAF = 1."""
    import gljn_s2 as S2
    out = dict(utc=CM.utc())
    A = EN.point_A(R); EN.restore_setting()
    p = dict(A['p']); p['sAF'] = 1.01
    t0 = time.time()
    sol = EN.solve(R, p, A['bhat'], A['sig'], A['a'], HE.R6['y'], HE.R6['s'])
    q = S2._quick(R, sol['c0'], A['sig'], sol['y'], sol['s'])
    exp = dict(a=0.893931458923382, y=0.5282916108757414, s=0.006012494990936922, Mh=121.74811130477781,
               k=1.125067652671276)
    dev = dict(a=sol['a'] - exp['a'], y=sol['y'] - exp['y'], s=sol['s'] - exp['s'], Mh=q['Mh'] - exp['Mh'],
               k=q['MWR_over_mR'] - exp['k'])
    ok_a = bool(abs(dev['a']) < 1e-6 and abs(dev['y']) < 1e-7 and abs(dev['s']) < 1e-8 and abs(dev['Mh']) < 1e-3
                and abs(dev['k']) < 1e-6)
    log(f'C-E6a: sAF x 1.01: a {sol["a"]:.10f} y {sol["y"]:.10f} s {sol["s"]:.10f} M_h {q["Mh"]:.6f} (with dK1 '
        f'{q["Mh_dK1"]:.4f}) k {q["MWR_over_mR"]:.8f}; deviations {dev} [{time.time() - t0:.0f} s] -> '
        f'{"PASS" if ok_a else "FAIL"}')
    base = dict(p=p, bhat=A['bhat'].copy(), a=sol['a'], y=sol['y'], s=sol['s'])
    budget = dict(n=S2.BUDGET_TRIALS, t_end=time.time() + 1800.0)
    t1 = time.time()
    pt, trials = S2.retune_sAF(R, base, A['sig'], log, budget)
    ok_b = bool(pt is not None and abs(pt['Mh_dK1'] - S2.MH_TARGET) <= S2.MH_TOL and abs(pt['sAF'] - 1.0) < 0.01)
    log(f'C-E6b: sAF search from 1.01: {None if pt is None else S2._pub(pt)}; trials {len(trials)} '
        f'[{time.time() - t1:.0f} s] -> {"PASS" if ok_b else "FAIL"}')
    out.update(a=dict(sol={k: v for k, v in sol.items() if k != 'c0'}, Mh=q['Mh'], Mh_dK1=q['Mh_dK1'],
                      k=q['MWR_over_mR'], dev=dev, ok=ok_a),
               b=dict(point=None if pt is None else S2._pub(pt), trials=[S2._pub(t) for t in trials], ok=ok_b),
               all_ok=bool(ok_a and ok_b))
    CM.dump(CM.OUT / f'control_retune_run{run}.json', out)
    return out


def control_e1(R, CTX, log, run):
    """C-E7 (before the freeze; point A's own Majorana setting only): the Lambda_b loop of the reading E1 with the
    target vev 1.05 v_A. It must return a Lambda_b at which the GW vev is 1.05 v_A to 1e-4 with the third-family fit
    closed. The point is a control point, not a result."""
    import gljn_s2 as S2
    out = dict(utc=CM.utc())
    A = EN.point_A(R)
    vA = json.loads((CM.WORK / 'GLJN_FRAME_A.json').read_text(encoding='utf-8'))['v']
    t0 = time.time()
    Lb, cur, rounds = S2.e1(R, CTX, log, run, None, control=dict(f_in=(0.4, 0.4, 0.4), v_t=1.05 * vA))
    ok = Lb is not None
    out.update(Lb=Lb, cur=cur, rounds=rounds)
    if ok:
        try:
            EN.set_majorana((0.4, 0.4, 0.4)); EN.set_Lb(Lb)
            q = S2._quick(R, HE.c0_L1(R, A['p'], cur['a'] * A['bhat']), A['sig'], cur['y'], cur['s'])
        finally:
            EN.restore_setting()
        dv = math.log(q['base']['GW']['v'] / (1.05 * vA))
        ok = bool(abs(dv) < 1e-4 and q['N3_selfcons'] and q.get('Lb') == Lb)
        log(f'C-E7: target 1.05 v_A: Lambda_b {Lb:.6e} (x {Lb / CM.LB_A:.5f}), a {cur["a"]:.6f}, ln(v/target) {dv:+.2e}, '
            f'S3 {q["N3_selfcons"]}, k {q["MWR_over_mR"]:.6f}, record Lambda_b {q.get("Lb"):.6e}, rounds {len(rounds)} '
            f'[{time.time() - t0:.0f} s] -> {"PASS" if ok else "FAIL"}')
        out.update(dv=dv, k=q['MWR_over_mR'], S3=q['N3_selfcons'])
    else:
        log(f'C-E7: FAIL {rounds}')
    out['restored'] = bool(HE.LB == CM.LB_A and HE.ST.pat == 'D')
    out['all_ok'] = bool(ok and out['restored'])
    log(f'  restored {out["restored"]} -> C-E7 {"PASS" if out["all_ok"] else "FAIL"}')
    CM.dump(CM.OUT / f'control_e1_run{run}.json', out)
    return out
