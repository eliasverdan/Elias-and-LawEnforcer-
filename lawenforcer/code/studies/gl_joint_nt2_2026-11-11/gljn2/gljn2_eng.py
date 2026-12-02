"""Test GL-JN2, engine side (machinery; rules and labels are in ../working/GLJN2_PROTOCOL.txt).

Read-only imports (never edited; sha256 in gljn2_common.SOURCES): GL-JN's gljn_eng (record, solve, set_majorana,
order_check, dk1, iv_full, typeII), GL-JN's gljn_s2 (retune_sAF only), GL-JN's referee library ref_lib
(own_matching, own_AB, run_below, mh_of), and through them GL-HE's engine.
What is added here:
- hess_check: the spherical Hessian at D5 with its zero modes counted against the gauge orbit of D5 (rank of T n,
  plus the radial direction); re-implemented after the referee's job j07 part (a);
- record2: GL-JN's record without its multistart, with the Hessian check and with N3 on the record's window
  122.2-128.2;
- core: GL-JN's chain S2a strict / S2a solved / S2b (gljn_s2.core) with record2 and this test's flags;
- order_job: ORDER from 44 starts with this test's seed, the kicked starts, and the Hessian check;
- margin: the Higgs mass with dK1 in the variations V0-V7, the two matching-scale tables, and the estimate for the
  deeper doublet point;
- s2, order, margin_job: the decisive drivers (one candidate, one iteration); controls: the pre-freeze controls."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
import gljn2_common as C2
import gljn_eng as EN                     # GL-JN (read-only)
import gljn_s2 as J1S2                    # GL-JN (read-only): retune_sAF
import ref_lib as RF                      # GL-JN's referee (read-only)

HE = EN.HE; G = EN.G; L = EN.L; gr = EN.gr
MR = HE.MR
PINS = ('gljn2/gljn2_eng.py', 'gljn2/gljn2_server.py')
BUDGET_TRIALS = 40
BUDGET_SEC = 5400.0


# ------------------------------------------------------------------------------------- the Hessian with its zero modes
def hess_check(R, ce):
    """spherical Hessian of the quartic at D5 at the coefficients ce: P (V'' - (g.n) 1) P on the unit sphere.
    Zero modes (|eigenvalue| < 1e-9) are counted against rank(T n) + 1 (the gauge orbit of D5 and the radial
    direction n) and tested to lie in span(T n, n). ok = tangent gradient zero, no negative eigenvalue, the count
    right, the zero modes inside the span, lowest non-zero eigenvalue > 0."""
    S = R.S; C = S.C; n = S.nD5
    ce = np.asarray(ce)
    Vpp = np.tensordot(ce, S.H_D5, axes=1); g = ce @ S.gD5
    P = np.eye(C.n) - np.outer(n, n)
    Hs = P @ (Vpp - (g @ n) * np.eye(C.n)) @ P
    w, U = np.linalg.eigh(0.5 * (Hs + Hs.T))
    Tn = (C.t @ n)
    rankT = int(np.linalg.matrix_rank(Tn, tol=1e-9))
    zero = np.abs(w) < 1e-9
    nzero = int(zero.sum())
    grad_tan = float(np.linalg.norm(P @ g))
    nz = w[~zero]
    Z = U[:, zero]
    Ug, sv, _ = np.linalg.svd(np.concatenate([Tn.T, n[:, None]], axis=1), full_matrices=False)
    Ug = Ug[:, sv > 1e-9 * sv.max()]
    zres = float(np.linalg.norm(Z - Ug @ (Ug.T @ Z))) if nzero else 0.0
    blk = {nm: np.arange(C.off[nm], C.off[nm] + 2 * C.nc[nm]) for nm in ('R', 'L', 'P', 'S')}
    desc = []
    for k in np.where(~zero)[0][:8]:
        u = U[:, k]
        desc.append(dict(eig=float(w[k]), **{nm: float(np.sum(u[idx] ** 2)) for nm, idx in blk.items()},
                         doublet=float(np.sum(u[list(R.H.DOUB)] ** 2))))
    n_neg = int((w < -1e-9).sum())
    low = float(nz.min()) if len(nz) else None
    ok = bool(grad_tan < 1e-9 and n_neg == 0 and nzero == rankT + 1 and zres < 1e-8 and low is not None and low > 0)
    return dict(grad_tan=grad_tan, nzero=nzero, rankT=rankT, orbit_dim_plus_radial=rankT + 1, zres=zres,
                min=float(w.min()), n_neg=n_neg, lowest_nonzero=low, low=[float(x) for x in nz[:12]], desc=desc,
                ok=ok)


# ------------------------------------------------------------------------------------- one record (no multistart)
def record2(R, c0, sig, y, s, log=None, do_iv=True, do_t2=True):
    """GL-JN's record (gljn_eng.record) with its multistart switched off, plus the Hessian check at the GW
    coefficients, and N3 on the record's window (gljn2_common.MH_WINDOW). N2 is not set here (see order_job);
    N2_hess is the Hessian check."""
    rec = EN.record(R, c0, sig, y, s, do_order=False, do_iv=do_iv, do_t2=do_t2, log=log)
    rec['N3_window_gljn'] = rec.get('N3_window')
    rec['N2'] = None; rec['N2_order'] = None; rec['N2_localmin'] = None; rec['N2_hess'] = False
    if not rec.get('adm'):
        rec['N3_window'] = False
        return rec
    rec['N3_window'] = C2.in_window(rec.get('Mh_dK1'))
    rec['N3'] = bool(rec['N3_selfcons'] and rec['N3_window'] and rec['N3_longlived'])
    if rec.get('gw_ok'):
        r = HE.evaluate(R, c0, y, s, want_gw=True)
        rec['hess'] = hess_check(R, r['gw']['c_e'])
        rec['N2_hess'] = bool(rec['hess']['ok'] and rec['base'].get('Lh_min', -1) > 0)
        if log:
            h = rec['hess']
            log(f"   Hessian: zero modes {h['nzero']} (rank T n {h['rankT']} + 1), outside the span {h['zres']:.1e}, "
                f"negative {h['n_neg']}, lowest non-zero {h['lowest_nonzero']:+.7f} -> {h['ok']}; N3 (122.2-128.2) "
                f"{rec['N3']}")
    return rec


def summary(rec):
    if not rec.get('adm'):
        return 'INADMISSIBLE (up-run or runaway)'
    d = rec.get('dk1') or {}; ivf = rec.get('iv_full') or {}; m = rec.get('majorana') or {}
    lv = rec.get('L_levels') or {}; h = rec.get('hess') or {}
    return (f"k {rec.get('MWR_over_mR')} conv {rec.get('conv')} | N1 {rec['N1']} N2_hess {rec['N2_hess']} (zero modes "
            f"{h.get('nzero')}, lowest non-zero {h.get('lowest_nonzero')}) N3 {rec['N3']} (S3 {rec['N3_selfcons']}, RG "
            f"{rec['yuk']['RG']:+.3e}, M_h {rec.get('Mh')}, with dK1 {rec.get('Mh_dK1')}, long-lived "
            f"{d.get('long_lived')}) N4 {rec['N4']} ((iv) CW full {ivf.get('CW')}) | M_i {m.get('M')} f(mu_e) "
            f"{m.get('f_mu_e')} | M_DeltaL/M_WR {lv.get('six_M_over_MWR')} | y {rec['y']:.6f} s {rec['s']:.6f} tb "
            f"{rec['yuk']['tb']:.4f}")


# ------------------------------------------------------------------------------------- the chain (GL-JN's core)
def core(R, base, sig, log, out):
    """GL-JN's gljn_s2.core with record2: S2a strict, S2a solved, S2b (sAF, then b84; gljn_s2.retune_sAF unchanged).
    The S2b rule's 'N2 holds' is read on the Hessian check here (the multistart is a separate job at the last
    iteration). Fills out (strict, solve, solved, S2b, final, retuned, final_boundary, flags)."""
    c0 = HE.c0_L1(R, base['p'], base['a'] * base['bhat'])
    log('S2a strict: boundary, y and s untouched')
    strict = record2(R, c0, sig, base['y'], base['s'], log=log)
    log('  ' + summary(strict))
    out['strict'] = strict
    final = strict; fb = dict(base); retuned = list(base['retuned'])
    if not (strict.get('adm') and strict.get('N3_selfcons')):
        log('S2a solved: (y, s) and the amplitude a re-solved (third-family fit); L1 numbers and b_hat held')
        sol = EN.solve(R, base['p'], base['bhat'], sig, base['a'], base['y'], base['s'])
        out['solve'] = {k: v for k, v in sol.items() if k != 'c0'}
        if 'fail' in sol:
            log(f'  no amplitude solution: {out["solve"]}')
        else:
            log(f'  a {sol["a"]:.8f} (base {base["a"]:.8f}) y {sol["y"]:.8f} s {sol["s"]:.8f}')
            solved = record2(R, sol['c0'], sig, sol['y'], sol['s'], log=log)
            log('  ' + summary(solved))
            out['solved'] = solved
            final = solved; fb.update(a=sol['a'], y=sol['y'], s=sol['s'])
            if 'a' not in retuned:
                retuned.append('a')
    if final.get('N1') and final.get('N2_hess') and not final.get('N3'):
        budget = dict(n=BUDGET_TRIALS, t_end=time.time() + BUDGET_SEC)
        log('S2b: N1 and the Hessian check hold, N3 fails -> sAF alone')
        got = None
        pt, trials = J1S2.retune_sAF(R, fb, sig, log, budget)
        out['S2b'] = dict(sAF_trials=[J1S2._pub(t) for t in trials])
        if pt is not None:
            rec = record2(R, pt['_sol']['c0'], sig, pt['_sol']['y'], pt['_sol']['s'], log=log)
            log('  sAF point: ' + summary(rec))
            out['S2b']['sAF_record'] = rec
            if rec['N1'] and rec['N2_hess'] and rec['N3']:
                got = (rec, dict(p=pt['_p'], bhat=fb['bhat'], a=pt['_sol']['a'], y=pt['_sol']['y'],
                                 s=pt['_sol']['s']), ['sAF'])
        if got is None:
            log('S2b: sAF alone fails -> b84 as well')
            out['S2b']['b84'] = []
            for t84 in J1S2.T84:
                fb2 = dict(fb); fb2['bhat'] = np.array(fb['bhat'], float).copy(); fb2['bhat'][84 - HE.NN] *= t84
                pt, trials = J1S2.retune_sAF(R, fb2, sig, log, budget)
                ent = dict(t84=t84, sAF_trials=[J1S2._pub(t) for t in trials])
                if pt is not None:
                    rec = record2(R, pt['_sol']['c0'], sig, pt['_sol']['y'], pt['_sol']['s'], log=log)
                    log(f'  b84 x {t84}: ' + summary(rec))
                    ent['record'] = rec
                    if rec['N1'] and rec['N2_hess'] and rec['N3']:
                        got = (rec, dict(p=pt['_p'], bhat=fb2['bhat'], a=pt['_sol']['a'], y=pt['_sol']['y'],
                                         s=pt['_sol']['s']), ['sAF', 'b84'])
                out['S2b']['b84'].append(ent)
                if got is not None:
                    break
        out['S2b']['budget_left'] = dict(n=budget['n'], sec=budget['t_end'] - time.time())
        out['S2b']['exhausted'] = bool(budget['n'] <= 0 or time.time() > budget['t_end'])
        out['S2b']['success'] = got is not None
        if got is not None:
            final = got[0]; fb.update(got[1])
            for x in ['a'] + got[2]:
                if x not in retuned:
                    retuned.append(x)
    out['final'] = final
    out['retuned'] = retuned
    out['final_boundary'] = dict(p=fb['p'], bhat=np.asarray(fb['bhat'], float).tolist(), a=fb['a'], y=fb['y'],
                                 s=fb['s'], retuned=retuned, Lb=float(HE.LB))
    out['flags'] = {k: final.get(k) for k in ('N1', 'N2_hess', 'N3', 'N4')}
    return out


def _cands():
    fs = sorted(C2.OUT.glob('S1_candidates_run*.json'))
    return C2.load(fs[-1])


def _boundary(R, fb):
    return HE.c0_L1(R, fb['p'], fb['a'] * np.array(fb['bhat'], float))


def s2(R, CTX, log, run, cand, it):
    """decisive: the chain for candidate cand at iteration it. Output out/S2_c<cand>_it<it>.json."""
    h = C2.assert_frozen(PINS, C2.ENGINE_SOURCES)
    name = f'S2_c{cand}_it{it}'
    if (C2.OUT / f'{name}.json').exists():
        log(f'{name}.json exists: nothing to do'); return None
    c = [q for q in _cands()['candidates'] if q['id'] == cand][0]
    A = EN.point_A(R); sig = A['sig']
    out = dict(cand=cand, it=it, utc=C2.utc(), frozen_prefix_sha256=h,
               fit=dict(M=c['M'], ang=c['ang'], BR=c['BR'], why=c['why'], origin=c['origin']))
    if it == 0:
        f_in = [float(x) for x in c['f']]
        base = dict(p=dict(A['p']), bhat=A['bhat'].copy(), a=float(A['a']), y=float(A['y']), s=float(A['s']),
                    retuned=[])
    else:
        s3p = C2.load(C2.OUT / f'S3_c{cand}_it{it - 1}.json')
        f_in = [float(x) for x in s3p['f_need']]
        pb = C2.load(C2.OUT / f'S2_c{cand}_it{it - 1}.json')['final_boundary']
        base = dict(p=dict(pb['p']), bhat=np.array(pb['bhat'], float), a=float(pb['a']), y=float(pb['y']),
                    s=float(pb['s']), retuned=list(pb['retuned']))
    EN.restore_setting()
    EN.set_majorana(f_in)
    log(f'{name}: candidate {cand} {c["why"]}, M {c["M"]}; Majorana couplings at m_R set to {f_in}; base re-tuned '
        f'{base["retuned"]}; Lambda_b {HE.LB:.6e}')
    out['f_in'] = f_in
    try:
        core(R, base, sig, log, out)
        log(f'{name} FINAL (re-tuned {out["retuned"]}): ' + summary(out['final']))
    finally:
        EN.restore_setting()
    C2.dump(C2.OUT / f'{name}.json', out)
    return out


# ------------------------------------------------------------------------------------- ORDER at the last iteration
def order_at(R, c0, y, s, lh_min, log=None, nrand=None, seed=None, kseed=None):
    """ORDER (GL-S's flat_first through gljn_eng.order_check: nrand random + 11 special + 9 Sigma starts) with this
    test's seeds, the ten kicked starts, and the Hessian check, all at the GW coefficients of (c0, y, s)."""
    r = HE.evaluate(R, c0, y, s, want_gw=True)
    ce = r['gw']['c_e']
    hess = hess_check(R, ce)
    o = EN.order_check(R, ce, nrand=C2.ORDER_NRAND if nrand is None else nrand,
                       seed=C2.ORDER_SEED if seed is None else seed, kseed=C2.KICK_SEED if kseed is None else kseed)
    n2_order = bool(o['isD5'] and o['minV'] >= -1e-9 and lh_min is not None and lh_min > 0)
    n2_kicks = bool(o['kick_min'] >= o['V_D5'] - 1e-9)
    out = dict(order=o, hess=hess, Lh_min=lh_min, N2_order=n2_order, N2_kicks=n2_kicks, N2_hess=bool(hess['ok']),
               N2=bool(n2_order and n2_kicks and hess['ok']), conv=r['gw']['conv'], mu_e=r['gw']['mu_e'])
    if log:
        log(f"ORDER: {o['nstarts']} starts, lowest {o['minV']:+.3e}, D5 {o['isD5']}, second {o['second']}, V(D5) "
            f"{o['V_D5']:+.3e}; kicks min {o['kick_min']:+.3e} all D5 {o['kick_all_D5']}; Lam_h min {lh_min}; Hessian: "
            f"zero modes {hess['nzero']} (rank T n {hess['rankT']} + 1), lowest non-zero {hess['lowest_nonzero']}; N2 "
            f"{out['N2']} [{o['sec']} s]")
    return out


def order_job(R, CTX, log, run, cand, it):
    """decisive: N2 at the final boundary of out/S2_c<cand>_it<it>.json. Output out/O_c<cand>_it<it>.json."""
    h = C2.assert_frozen(PINS, C2.ENGINE_SOURCES)
    name = f'O_c{cand}_it{it}'
    if (C2.OUT / f'{name}.json').exists():
        log(f'{name}.json exists: nothing to do'); return None
    d = C2.load(C2.OUT / f'S2_c{cand}_it{it}.json'); fb = d['final_boundary']; fin = d['final']
    out = dict(cand=cand, it=it, utc=C2.utc(), frozen_prefix_sha256=h, f_in=d['f_in'],
               seeds=dict(nrand=C2.ORDER_NRAND, seed=C2.ORDER_SEED, kseed=C2.KICK_SEED))
    if not (fin.get('adm') and fin.get('gw_ok')):
        out.update(N2=False, note='no GW point')
        C2.dump(C2.OUT / f'{name}.json', out); return out
    EN.restore_setting(); EN.set_majorana(d['f_in'])
    try:
        out.update(order_at(R, _boundary(R, fb), fb['y'], fb['s'], fin['base'].get('Lh_min'), log=log))
    finally:
        EN.restore_setting()
    C2.dump(C2.OUT / f'{name}.json', out)
    return out


# ------------------------------------------------------------------------------------- the Higgs margin
def sm_run(l, Mt, als, mu1, dense=False):
    return solve_ivp(L.beta_sm, (math.log(Mt), math.log(mu1)), L.sm_init(l, Mt=Mt, als=als), method='DOP853',
                     rtol=1e-11, atol=1e-14, dense_output=dense)


def sm_side(lam, mu1, Mt=C2.MT0, als=C2.ALS0):
    """M_h, lambda(M_t), y_t(mu1) and the lifetime criterion (GL-H's, glhs_lib.stability_at with the top mass and
    alpha_s as arguments) for a matching quartic lam at mu1."""
    Mh, l = RF.mh_of(lam, mu1, Mt=Mt, als=als)
    if Mh is None:
        return dict(Mh=None, lMt=None, yt=None, stability=None, long_lived=False)
    sdn = sm_run(l, Mt, als, mu1, dense=True)
    ts = np.linspace(math.log(Mt), math.log(mu1), 600)
    lam_t = sdn.sol(ts)[4]
    margin = lam_t - np.array([L.lam_crit(math.exp(t)) for t in ts])
    k = int(np.argmin(margin))
    stb = dict(lam_min=float(lam_t.min()), mu_lam_min=float(math.exp(ts[int(np.argmin(lam_t))])),
               margin_min=float(margin[k]), stable=bool(lam_t.min() >= 0), long_lived=bool(margin[k] >= 0))
    return dict(Mh=float(Mh), lMt=float(l), yt=float(sdn.y[3, -1]), stability=stb,
                long_lived=bool(stb['stable'] or stb['long_lived']))


def solve_delta(R, p, bhat, sig, delta, a0, y0, s0):
    """the amplitude a of b = a b_hat with RG = delta on the fixed point (y, s): the third-family fit re-solved for
    a top Yukawa target YT + delta (the b and tau targets held). After the referee's job j03 (solve_for)."""
    last = {}

    def F(a):
        stt = last.get('ys', (y0, s0))
        lf, r = HE.fixed_point(R, HE.c0_L1(R, p, a * bhat), sig, *stt, tol=1e-11)
        if lf is None:
            lf, r = HE.fixed_point(R, HE.c0_L1(R, p, a * bhat), sig, y0, s0, tol=1e-11)
        if lf is None:
            raise ValueError(r)
        last['ys'] = (lf['y'], lf['s'])
        return lf['RG'] - delta
    err = None
    for lo, hi in ((0.96, 1.04), (0.90, 1.10), (0.80, 1.25)):
        try:
            last.clear()
            flo, fhi = F(lo * a0), F(hi * a0)
            if flo * fhi > 0:
                err = f'no sign change on [{lo}, {hi}] a0: {flo:+.3e}, {fhi:+.3e}'; continue
            a = brentq(F, lo * a0, hi * a0, xtol=1e-10, rtol=1e-12)
            lf, r = HE.fixed_point(R, HE.c0_L1(R, p, a * bhat), sig, *last['ys'], tol=1e-11)
            if lf is None:
                err = 'final fixed point: ' + str(r); continue
            return dict(a=float(a), y=float(lf['y']), s=float(lf['s']), RG=float(lf['RG']), bracket=(lo, hi))
        except ValueError as e:
            err = 'fixed point failed: ' + str(e)
    return dict(fail=err)


def other_convention(R, r):
    """B and v of the GW convention that the engine did NOT use at this point.
    Engine M1 (the D5 quartic crosses zero above the matching scale): the other is EXT, B and v from the one-loop
    sums at the matching scale m_R (glhs_lib.HS.gw_point's second branch; computed with ref_lib.own_AB).
    Engine EXT (no crossing above m_R): the other is M1 with the crossing looked for below m_R on the engine's one-loop
    running continued downwards to 0.45 m_R (ref_lib.run_below); None if there is none."""
    st = HE.ST; gw = r['gw']; S = R.S
    if gw['conv'] == 'M1':
        g_m, fam_m = R.hs.unpack(r['su'].sol(math.log(st.mend)))
        ab = RF.own_AB(R, r['c_m'], g_m, fam_m)
        if not ab['B'] > 0:
            return None
        v = st.mend * math.exp(-(ab['lam'] + ab['A']) / (2 * ab['B']) - 0.25)
        return dict(conv='EXT', B=float(ab['B']), A=float(ab['A']), lam_D5=float(ab['lam']), v=float(v),
                    k=float(g_m['R'] * v / math.sqrt(2) / MR), mu=float(st.mend))
    below = RF.run_below(R, r, x_min=0.45)
    f = lambda t: float(below[1].sol(t) @ S.vD5)
    ts = np.linspace(math.log(st.mend), math.log(0.45 * st.mend), 60)
    vals = [f(t) for t in ts]
    for k in range(1, len(ts)):
        if vals[k - 1] > 0 >= vals[k]:
            tstar = brentq(f, ts[k], ts[k - 1], xtol=1e-12)
            c = below[1].sol(tstar); g, fam = R.hs.unpack(below[0].sol(tstar))
            ab = RF.own_AB(R, c, g, fam)
            if not ab['B'] > 0:
                return None
            v = math.exp(tstar) * math.exp(-ab['A'] / (2 * ab['B']) - 0.25)
            return dict(conv='M1-below', B=float(ab['B']), A=float(ab['A']), lam_D5=float(ab['lam']), v=float(v),
                        k=float(g['R'] * v / math.sqrt(2) / MR), mu=float(math.exp(tstar)))
    return None


def _mode(om, mode, mu):
    e = om['modes'][mode]
    sm = sm_side(e['lam_dK1'], mu)
    return dict(Mh=sm['Mh'], Mh_noK1=e['Mh'], lam=e['lam_dK1'], dK1=e.get('dK1'), dl_1loop=e['dl_1loop'],
                dl_1loop_parts=e['dl_1loop_parts'], long_lived=sm['long_lived'], stability=sm['stability'])


def margin(R, fb, sig, log, do_v47=True, do_scale=True):
    """The Higgs mass with dK1 at the boundary fb (dict p, bhat, a, y, s) at the current Majorana setting:
    V0 the frozen convention (gljn_eng.record's number); V1 the engine's other GW convention; V2 exact heavy spectra
    in the thresholds and in dK1; V3 both; V4-V7 M_t +-0.30 GeV and alpha_s +-0.0009 with the SM side and the top
    Yukawa target moved together and the third-family fit re-solved; the two matching-scale tables; the deeper
    doublet point's estimate."""
    st = HE.ST; t0 = time.time()
    p = fb['p']; bhat = np.array(fb['bhat'], float)
    c0 = HE.c0_L1(R, p, fb['a'] * bhat); y, s = fb['y'], fb['s']
    base = HE.full_record(R, c0, sig, y, s, 'gljn2', do_order=False, do_iv=False)
    mt = base['match']
    r = HE.evaluate(R, c0, y, s, want_gw=True)
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
    gw = r['gw']
    dk = EN.dk1(R, r, lf, mt['lam_mR'], mt['K'], st)
    V = {}; out = dict(conv=gw['conv'], k=base['MWR_over_mR'], v=gw['v'], B=gw['B'], RG=base['RG'], S3=base['S3'],
                       a=fb['a'], y=y, s=s, f=[st.fm * x for x in gr.PATS[st.pat]])
    sm0 = sm_side(dk['lam_dK1'], st.mend)
    V['V0'] = dict(Mh=dk['Mh_dK1'], lam=dk['lam_dK1'], long_lived=dk['long_lived'], stability=dk['stability'],
                   Mh_noK1=mt['Mh'], Mh_own_sm=sm0['Mh'], what='frozen convention (%s), projected spectra' % gw['conv'])
    if log:
        log(f"V0 {dk['Mh_dK1']:.6f} (without dK1 {mt['Mh']:.6f}; lambda {dk['lam_dK1']:+.9f}; conv {gw['conv']}; k "
            f"{base['MWR_over_mR']:.9f}; RG {base['RG']:+.2e})")
    # own matching in the frozen convention: projected (must equal V0) and exact
    om = RF.own_matching(R, r)
    V['V0_own'] = _mode(om, 'proj', st.mend)
    V['V2'] = dict(_mode(om, 'exact', st.mend), what='exact heavy spectra in the thresholds and dK1')
    out['own_minus_engine'] = V['V0_own']['Mh'] - dk['Mh_dK1']
    oc = other_convention(R, r)
    out['other_convention'] = oc
    if oc is not None:
        om2 = RF.own_matching(R, r, Bgw=oc['B'], v=oc['v'])
        V['V1'] = dict(_mode(om2, 'proj', st.mend), what='the other GW convention (%s), projected spectra' % oc['conv'])
        V['V3'] = dict(_mode(om2, 'exact', st.mend), what='the other GW convention and exact spectra')
        # the referee's "v held" variant (reported only)
        om3 = RF.own_matching(R, r, Bgw=oc['B'], modes=('proj',))
        out['V1_v_held'] = om3['modes']['proj']['Mh_dK1']
    else:
        V['V1'] = dict(Mh=None, long_lived=False, what='the other GW convention: none found')
        V['V3'] = dict(Mh=None, long_lived=False, what='the other GW convention: none found')
    if log:
        log(f"own projected {V['V0_own']['Mh']:.6f} (own - engine {out['own_minus_engine']:+.2e}); V1 {V['V1']['Mh']} "
            f"({None if oc is None else oc['conv']}); V2 {V['V2']['Mh']}; V3 {V['V3']['Mh']} [{time.time() - t0:.0f} s]")
    # the deeper doublet point of the tuned tree potential (ESTIMATE; no bounce)
    K, Lh, Bg = mt['K'], mt['Lam_h'], gw['B']
    lam = dk['lam_dK1']
    out['doublet_point'] = dict(K=K, Lam_h=Lh, B=Bg, depth_doublet=K * K / (4 * Lh), depth_D5=Bg / 2,
                                ratio=(K * K / (4 * Lh)) / (Bg / 2), h2_over_v2=K / (2 * Lh), lam_mR=lam,
                                tree_quartic=4 * (Lh - K * K / (4 * Bg)),
                                fubini=(8 * math.pi ** 2 / (3 * abs(lam))) if lam < 0 else None, needed=400.0)
    # the matching-scale tables (reported, not graded)
    if do_scale:
        below = RF.run_below(R, r, x_min=0.45)
        tab = []
        for x in C2.SCALE_X:
            o = RF.own_matching(R, r, t=math.log(x * MR), below=below, modes=('proj',))
            pl = o['plane']; e = o['modes']['proj']
            ab = RF.own_AB(R, o['_c'], o['_g'], o['_fam'])
            lam_B = 4 * (pl['Lh'] - (pl['K'] + e['dK1']) ** 2 / (4 * ab['B'])) + o['tree']['dl'] + e['dl_1loop']
            tab.append(dict(x=x, K=pl['K'], Lh=pl['Lh'], dK1=e['dK1'], Mh_noK1=e['Mh'], Mh_B_held=e['Mh_dK1'],
                            B_mu=float(ab['B']), Mh_B_mu=RF.mh_of(lam_B, o['mu'])[0]))
            if log:
                log(f"  scale x {x:.2f}: B held {e['Mh_dK1']} | B(mu') {ab['B']:.5e} -> {tab[-1]['Mh_B_mu']}")
        out['scale'] = tab
    # V4-V7: M_t and alpha_s, SM side and top Yukawa target together, third-family fit re-solved
    if do_v47:
        yt0 = sm_side(lam, st.mend)['yt']
        out['yt_sm_central'] = yt0
        for nm, Mt, als in (('V4', C2.MT0 + C2.DMT, C2.ALS0), ('V5', C2.MT0 - C2.DMT, C2.ALS0),
                            ('V6', C2.MT0, C2.ALS0 + C2.DALS), ('V7', C2.MT0, C2.ALS0 - C2.DALS)):
            t1 = time.time()
            smv = sm_side(lam, st.mend, Mt=Mt, als=als)           # SM side alone, at the unmoved lambda(m_R)
            delta = smv['yt'] - yt0
            ent = dict(Mt=Mt, als=als, delta_yt=delta, Mh_SM_side_only=smv['Mh'],
                       what='M_t %.2f GeV, alpha_s %.4f: SM side and top Yukawa target, fit re-solved' % (Mt, als))
            sol = solve_delta(R, p, bhat, sig, delta, fb['a'], y, s)
            if 'fail' in sol:
                ent.update(Mh=None, long_lived=False, fail=sol['fail'])
            else:
                cv = HE.c0_L1(R, p, sol['a'] * bhat)
                bv = HE.full_record(R, cv, sig, sol['y'], sol['s'], 'gljn2', do_order=False, do_iv=False)
                rv = HE.evaluate(R, cv, sol['y'], sol['s'], want_gw=True)
                lfv = HE.light_fit(rv['Mu'], rv['Md'], rv['E'], sig)
                dkv = EN.dk1(R, rv, lfv, bv['match']['lam_mR'], bv['match']['K'], st)
                smx = sm_side(dkv['lam_dK1'], st.mend, Mt=Mt, als=als)
                ent.update(Mh=smx['Mh'], lam=dkv['lam_dK1'], long_lived=smx['long_lived'], stability=smx['stability'],
                           a=sol['a'], y=sol['y'], s=sol['s'], RG_minus_delta=sol['RG'] - delta, conv=bv['GW']['conv'],
                           k=bv['MWR_over_mR'], band=bv['band'], Mh_central_SM=dkv['Mh_dK1'], bracket=sol['bracket'])
            V[nm] = ent
            if log:
                log(f"{nm} (M_t {Mt:.2f}, alpha_s {als:.4f}): delta y_t {delta:+.6f}; SM side alone {smv['Mh']}; "
                    f"re-solved a {ent.get('a')} -> M_h {ent.get('Mh')} long-lived {ent.get('long_lived')} "
                    f"[{time.time() - t1:.0f} s]")
    out['V'] = V
    names04 = ('V0', 'V1', 'V2', 'V3'); names47 = ('V4', 'V5', 'V6', 'V7')
    have = all(nm in V and V[nm].get('Mh') is not None for nm in names04 + names47)
    out['N3R_inner'] = bool(all(nm in V and C2.in_window(V[nm].get('Mh'), C2.MH_ROOM) and V[nm].get('long_lived')
                                for nm in names04))
    out['N3R_outer'] = bool(all(nm in V and C2.in_window(V[nm].get('Mh'), C2.MH_WINDOW) and V[nm].get('long_lived')
                                for nm in names47))
    out['N3R_defined'] = bool(have)
    out['N3R'] = bool(have and out['N3R_inner'] and out['N3R_outer'])
    out['sec'] = round(time.time() - t0, 1)
    return out


def margin_job(R, CTX, log, run, cand, it):
    """decisive: the Higgs margin at the final boundary of out/S2_c<cand>_it<it>.json. Output
    out/M_c<cand>_it<it>.json."""
    h = C2.assert_frozen(PINS, C2.ENGINE_SOURCES)
    name = f'M_c{cand}_it{it}'
    if (C2.OUT / f'{name}.json').exists():
        log(f'{name}.json exists: nothing to do'); return None
    d = C2.load(C2.OUT / f'S2_c{cand}_it{it}.json'); fb = d['final_boundary']; fin = d['final']
    out = dict(cand=cand, it=it, utc=C2.utc(), frozen_prefix_sha256=h, f_in=d['f_in'])
    if not (fin.get('adm') and fin.get('gw_ok') and fin.get('N3_selfcons')):
        out.update(N3R=False, N3R_defined=False, note='no consistent point (no GW point or the fit does not close)')
        C2.dump(C2.OUT / f'{name}.json', out); return out
    A = EN.point_A(R)
    EN.restore_setting(); EN.set_majorana(d['f_in'])
    try:
        out.update(margin(R, fb, A['sig'], log))
        out['V0_stored'] = fin.get('Mh_dK1')
        log(f"{name}: N3R {out['N3R']} (inner {out['N3R_inner']}, outer {out['N3R_outer']}); "
            + ' '.join(f"{k} {v.get('Mh')}" for k, v in out['V'].items()))
    finally:
        EN.restore_setting()
    C2.dump(C2.OUT / f'{name}.json', out)
    return out


# ------------------------------------------------------------------------------------- S0: controls (before the freeze)
def controls(R, CTX, log, run, part='all'):
    """C1: X5's stored iteration-0 engine record reproduced (GL-JN out/S2_c5_it0.json), with the scale tables against
    the referee's job j06. C2: the variation machinery at GL-JN's C1, iteration 1 (out/S2_c1_it1.json), against the
    referee's table. C4: the Hessian's zero modes at the same point against the referee's job j07."""
    C2.check_sources(C2.ENGINE_SOURCES)
    out = dict(utc=C2.utc(), part=part)
    A = EN.point_A(R); sig = A['sig']
    try:
        if part in ('all', 'C1'):
            d = C2.load(C2.J1OUT / 'S2_c5_it0.json'); fin = d['final']
            EN.restore_setting(); EN.set_majorana(d['f_in'])
            log('C1: X5 at iteration 0: the amplitude solve from A, then the record')
            t0 = time.time()
            sol = EN.solve(R, A['p'], A['bhat'], sig, A['a'], A['y'], A['s'])
            rec = record2(R, sol['c0'], sig, sol['y'], sol['s'], log=log)
            dev = dict(a=sol['a'] - d['solve']['a'], y=sol['y'] - d['solve']['y'], s=sol['s'] - d['solve']['s'],
                       k=rec['MWR_over_mR'] - fin['MWR_over_mR'], Mh=rec['Mh'] - fin['Mh'],
                       Mh_dK1=rec['Mh_dK1'] - fin['Mh_dK1'], iv=rec['iv_full']['CW'] - fin['iv_full']['CW'],
                       hess=rec['hess']['lowest_nonzero'] - fin['order']['sph_hess_min'])
            ok1 = bool(abs(dev['a']) < 1e-7 and abs(dev['k']) < 1e-7 and abs(dev['Mh']) < 1e-3
                       and abs(dev['Mh_dK1']) < 1e-3 and abs(dev['iv']) < 1e-6 and abs(dev['hess']) < 1e-9
                       and rec['N1'] and rec['N2_hess'] and rec['N3'] and rec['N4'] and rec['hess']['nzero'] == 10)
            log(f"C1: a {sol['a']:.10f} k {rec['MWR_over_mR']:.10f} M_h {rec['Mh']:.6f} with dK1 {rec['Mh_dK1']:.6f} "
                f"(iv) {rec['iv_full']['CW']:+.7f}; deviations {dev}; flags N1 {rec['N1']} N2_hess {rec['N2_hess']} N3 "
                f"{rec['N3']} N4 {rec['N4']} [{time.time() - t0:.0f} s] -> {'PASS' if ok1 else 'FAIL'}")
            fb = dict(p=dict(A['p']), bhat=A['bhat'], a=sol['a'], y=sol['y'], s=sol['s'])
            mg = margin(R, fb, sig, log, do_v47=False)
            ref = C2.load(C2.REF / 'out' / 'j06_scale_A_X5_run1.json')['X5']['points']
            dtab = [(a['x'], a['Mh_B_held'] - b['Mh_dK1'], a['Mh_B_mu'] - b['Mh_dK1_Bmu']) for a, b in
                    zip(mg['scale'], ref)]
            ex_ref = [q for q in ref if q['x'] == 1.0][0]['exact_Mh_dK1']
            ok1b = bool(all(abs(u) < 0.02 and abs(w) < 0.02 for _, u, w in dtab)
                        and abs(mg['V']['V2']['Mh'] - ex_ref) < 0.02 and abs(mg['own_minus_engine']) < 1e-3)
            log(f"C1b: scale tables minus the referee's (x, B held, B at mu'): {dtab}; exact spectra "
                f"{mg['V']['V2']['Mh']:.5f} (referee {ex_ref:.5f}) -> {'PASS' if ok1b else 'FAIL'}")
            out['C1'] = dict(solve={k: v for k, v in sol.items() if k != 'c0'}, rec=rec, dev=dev, ok=ok1,
                             margin=mg, scale_dev=dtab, exact_ref=ex_ref, ok_b=ok1b)
        if part in ('all', 'C2'):
            d = C2.load(C2.J1OUT / 'S2_c1_it1.json'); fb = d['final_boundary']; fin = d['final']
            EN.restore_setting(); EN.set_majorana(d['f_in'])
            log('C2: the variations at GL-JN\'s C1, iteration 1')
            r = HE.evaluate(R, _boundary(R, fb), fb['y'], fb['s'], want_gw=True)
            hs_ = hess_check(R, r['gw']['c_e'])
            ok4 = bool(hs_['ok'] and hs_['nzero'] == 10 and hs_['rankT'] == 9
                       and abs(hs_['lowest_nonzero'] - 0.039584840135063665) < 1e-9)
            log(f"C4: Hessian at C1: zero modes {hs_['nzero']} (rank T n {hs_['rankT']} + 1), outside the span "
                f"{hs_['zres']:.1e}, negative {hs_['n_neg']}, lowest non-zero {hs_['lowest_nonzero']:.10f} (referee "
                f"0.0395848401) -> {'PASS' if ok4 else 'FAIL'}")
            mg = margin(R, fb, sig, log)
            refv = dict(V0=122.290, V1=122.213, V2=122.417, V3=122.340, V4=123.08, V5=121.51, V6=121.30, V7=123.29)
            dv = {k: (None if mg['V'][k].get('Mh') is None else mg['V'][k]['Mh'] - x) for k, x in refv.items()}
            ok2 = bool(all(v is not None and abs(v) <= 0.02 for v in dv.values())
                       and abs(mg['V']['V0']['Mh'] - fin['Mh_dK1']) < 1e-4)
            log(f"C2: M_h in V0-V7 {dict((k, mg['V'][k].get('Mh')) for k in refv)}; minus the referee's table {dv}; V0 "
                f"minus the stored record {mg['V']['V0']['Mh'] - fin['Mh_dK1']:+.2e} -> {'PASS' if ok2 else 'FAIL'}")
            out['C2'] = dict(margin=mg, ref=refv, dev=dv, ok=ok2)
            out['C4'] = dict(hess=hs_, ok=ok4)
    finally:
        EN.restore_setting()
    oks = [out[k]['ok'] for k in ('C1', 'C2', 'C4') if k in out] + ([out['C1']['ok_b']] if 'C1' in out else [])
    out['all_ok'] = bool(all(oks))
    log(f"ENGINE CONTROLS ({part}): {'ALL PASS' if out['all_ok'] else 'FAIL'}")
    C2.dump(C2.OUT / f'control_engine_{part}_run{run}.json', out)
    return out
