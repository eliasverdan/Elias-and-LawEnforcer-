"""Test GL-JN, stage S2 (decisive; protocol ../working/GLJN_PROTOCOL.txt s.3.5) and the reading E1 (s.3.8): the
engine side for one candidate. Run inside gljn_server.py by a stub that reloads the modules and calls s2(...) or
e1(...).

core(...) for one base boundary and one Majorana setting:
  S2a strict   the base boundary with its (y, s) exactly as they are: the GW point, the band, the third-family Yukawa
               residuals and M_h as they come out. If the third-family fit still closes (S3), the full record
               (ORDER, local minimum, dK1, (iv)) is taken here.
  S2a solved   otherwise: (y, s) and the amplitude a of the PQ-charged couplings re-solved with GL-HE's own solve
               (the three third-family Yukawa equations; L1's five numbers and the direction b_hat held), then the
               full record.
  S2b          only if N1 and N2 hold and N3 fails: sAF alone moved to bring M_h (with dK1) to 125 GeV (a and (y, s)
               re-solved at every trial); if that fails, b84 x {0.9, 1.1, 0.8, 1.2} as well.
s2(cand, it): base = point A (iteration 0) or the previous iteration's final boundary; couplings = the fit's in the
  frame of its last evaluation. Output out/S2_c<cand>_it<it>.json.
e1(cand): the reading with Lambda_b re-tuned as well, so that the GW vev equals point A's (then the fit's couplings
  are self-consistent by construction). Output out/S2_c<cand>_e1.json. Outputs are never overwritten."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
import gljn_common as CM
import gljn_eng as EN

HE = EN.HE
PINS = ('gljn/gljn_common.py', 'gljn/gljn_eng.py', 'gljn/gljn_s2.py')
SAF_BOUNDS = (0.90, 1.10)
SAF_GRID = (0.99, 1.01, 0.98, 1.02, 0.97, 1.03, 0.95, 1.05, 0.93, 1.07, 0.90, 1.10)
MH_TARGET = 125.0
MH_TOL = 1.0
T84 = (0.9, 1.1, 0.8, 1.2)
BUDGET_TRIALS = 40
BUDGET_SEC = 5400.0
E1_STEP = 0.1                 # scan step in ln Lambda_b
E1_RANGE = 3.0                # |ln(Lambda_b / 1.5e15)| <= 3
E1_ROUNDS = 4


def _latest(pattern):
    fs = sorted(CM.OUT.glob(pattern))
    return json.loads(fs[-1].read_text(encoding='utf-8')) if fs else None


def _pub(t):
    return {k: v for k, v in t.items() if not k.startswith('_')}


def _quick(R, c0, sig, y, s):
    """the matching with dK1, without ORDER, (iv) and the type-II read-out (inside the sAF search only)."""
    return EN.record(R, c0, sig, y, s, do_order=False, do_iv=False, do_t2=False)


def retune_sAF(R, base, sig, log, budget):
    """S2b for one direction b_hat: sAF alone moved until |M_h (with dK1) - 125| <= 1 GeV with the third-family fit
    closed; a and (y, s) re-solved at every trial. Secant from the base sAF with GL-HE's slope -400 GeV per unit, then
    a grid outwards with bisection on a sign change. Returns (trial or None, list of trials)."""
    trials = []

    def trial(x, start):
        if budget['n'] <= 0 or time.time() > budget['t_end']:
            return None
        budget['n'] -= 1
        p = dict(base['p']); p['sAF'] = float(x)
        sol = EN.solve(R, p, base['bhat'], sig, start['a'], start['y'], start['s'])
        if 'fail' in sol:
            trials.append(dict(sAF=float(x), fail=str(sol['fail'])))
            log(f'    sAF {x:.6f}: no amplitude solution ({sol["fail"]})')
            return None
        q = _quick(R, sol['c0'], sig, sol['y'], sol['s'])
        t = dict(sAF=float(x), a=sol['a'], y=sol['y'], s=sol['s'], Mh=q.get('Mh'), Mh_dK1=q.get('Mh_dK1'),
                 N1=q.get('N1'), S3=q.get('N3_selfcons'), long_lived=q.get('N3_longlived'), k=q.get('MWR_over_mR'))
        t['_sol'] = sol; t['_p'] = p
        trials.append(t)
        log(f'    sAF {x:.6f}: a {sol["a"]:.6f} y {sol["y"]:.6f} s {sol["s"]:.6f} k {t["k"]} M_h {t["Mh"]} with dK1 '
            f'{t["Mh_dK1"]} N1 {t["N1"]}')
        return t

    def good(t):
        return bool(t is not None and t['Mh_dK1'] is not None and abs(t['Mh_dK1'] - MH_TARGET) <= MH_TOL and t['S3'])

    def usable(t):
        return t is not None and t['Mh_dK1'] is not None

    start = dict(a=base['a'], y=base['y'], s=base['s'])
    x0 = float(base['p']['sAF'])
    t0 = trial(x0, start)
    pts = [t0] if usable(t0) else []
    if good(t0):
        return t0, trials
    if pts:                                               # secant
        x1 = min(max(x0 + (pts[0]['Mh_dK1'] - MH_TARGET) / 400.0, SAF_BOUNDS[0]), SAF_BOUNDS[1])
        for _ in range(4):
            if abs(x1 - pts[-1]['sAF']) < 1e-9:
                break
            t1 = trial(x1, dict(a=pts[-1]['a'], y=pts[-1]['y'], s=pts[-1]['s']))
            if not usable(t1):
                break
            pts.append(t1)
            if good(t1):
                return t1, trials
            a_, b_ = pts[-2], pts[-1]
            if abs(b_['Mh_dK1'] - a_['Mh_dK1']) < 1e-9:
                break
            x1 = b_['sAF'] + (MH_TARGET - b_['Mh_dK1']) * (b_['sAF'] - a_['sAF']) / (b_['Mh_dK1'] - a_['Mh_dK1'])
            x1 = min(max(x1, SAF_BOUNDS[0]), SAF_BOUNDS[1])
    for x in SAF_GRID:                                    # grid outwards, bisection on a sign change
        if any(abs(x - q['sAF']) < 1e-9 for q in trials):
            continue
        near = min(pts, key=lambda q: abs(q['sAF'] - x)) if pts else None
        st = start if near is None else dict(a=near['a'], y=near['y'], s=near['s'])
        t = trial(x, st)
        if not usable(t):
            continue
        pts.append(t)
        if good(t):
            return t, trials
        srt = sorted(pts, key=lambda q: q['sAF'])
        for u, w in zip(srt[:-1], srt[1:]):
            if (u['Mh_dK1'] - MH_TARGET) * (w['Mh_dK1'] - MH_TARGET) < 0:
                lo, hi = u, w
                for _ in range(8):
                    xm = lo['sAF'] + (MH_TARGET - lo['Mh_dK1']) * (hi['sAF'] - lo['sAF']) / (hi['Mh_dK1'] - lo['Mh_dK1'])
                    tm = trial(xm, dict(a=lo['a'], y=lo['y'], s=lo['s']))
                    if not usable(tm):
                        break
                    pts.append(tm)
                    if good(tm):
                        return tm, trials
                    if (tm['Mh_dK1'] - MH_TARGET) * (lo['Mh_dK1'] - MH_TARGET) < 0:
                        hi = tm
                    else:
                        lo = tm
                break
    return None, trials


def core(R, base, sig, log, out):
    """S2a (strict, solved) and S2b for one base boundary at the current Majorana setting and Lambda_b. Fills out
    (strict, solve, solved, S2b, final, retuned, final_boundary, flags)."""
    c0 = HE.c0_L1(R, base['p'], base['a'] * base['bhat'])
    log('S2a strict: boundary, y and s untouched')
    strict = EN.record(R, c0, sig, base['y'], base['s'], do_order=False, log=log)
    if strict.get('adm') and strict.get('N3_selfcons'):
        log('  the third-family fit closes as it is: full record here')
        strict = EN.record(R, c0, sig, base['y'], base['s'], log=log)
    log('  ' + EN.summary(strict))
    out['strict'] = strict
    final = strict; fb = dict(base); retuned = list(base['retuned'])
    if not (strict.get('adm') and strict.get('N3_selfcons')):
        log('S2a solved: (y, s) and the amplitude a re-solved (third-family fit); L1 numbers and b_hat held')
        sol = EN.solve(R, base['p'], base['bhat'], sig, base['a'], base['y'], base['s'])
        out['solve'] = {k: v for k, v in sol.items() if k != 'c0'}
        if 'fail' in sol:
            log(f'  no amplitude solution: {out["solve"]}')
            if strict.get('N1'):
                log('  N1 holds as it is: ORDER and the local minimum at the untouched point (for the S2b rule)')
                strict = EN.record(R, c0, sig, base['y'], base['s'], log=log)
                log('  ' + EN.summary(strict))
                out['strict'] = strict; final = strict
        else:
            log(f'  a {sol["a"]:.8f} (base {base["a"]:.8f}) y {sol["y"]:.8f} s {sol["s"]:.8f}')
            solved = EN.record(R, sol['c0'], sig, sol['y'], sol['s'], log=log)
            log('  ' + EN.summary(solved))
            out['solved'] = solved
            final = solved; fb.update(a=sol['a'], y=sol['y'], s=sol['s'])
            if 'a' not in retuned:
                retuned.append('a')
    if final.get('N1') and final.get('N2') and not final.get('N3'):
        budget = dict(n=BUDGET_TRIALS, t_end=time.time() + BUDGET_SEC)
        log('S2b: N1 and N2 hold, N3 fails -> sAF alone')
        got = None
        pt, trials = retune_sAF(R, fb, sig, log, budget)
        out['S2b'] = dict(sAF_trials=[_pub(t) for t in trials])
        if pt is not None:
            rec = EN.record(R, pt['_sol']['c0'], sig, pt['_sol']['y'], pt['_sol']['s'], log=log)
            log('  sAF point: ' + EN.summary(rec))
            out['S2b']['sAF_record'] = rec
            if rec['N1'] and rec['N2'] and rec['N3']:
                got = (rec, dict(p=pt['_p'], bhat=fb['bhat'], a=pt['_sol']['a'], y=pt['_sol']['y'],
                                 s=pt['_sol']['s']), ['sAF'])
        if got is None:
            log('S2b: sAF alone fails -> b84 as well')
            out['S2b']['b84'] = []
            for t84 in T84:
                fb2 = dict(fb); fb2['bhat'] = np.array(fb['bhat'], float).copy(); fb2['bhat'][84 - HE.NN] *= t84
                pt, trials = retune_sAF(R, fb2, sig, log, budget)
                ent = dict(t84=t84, sAF_trials=[_pub(t) for t in trials])
                if pt is not None:
                    rec = EN.record(R, pt['_sol']['c0'], sig, pt['_sol']['y'], pt['_sol']['s'], log=log)
                    log(f'  b84 x {t84}: ' + EN.summary(rec))
                    ent['record'] = rec
                    if rec['N1'] and rec['N2'] and rec['N3']:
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
    out['flags'] = {k: final.get(k) for k in ('N1', 'N2', 'N3', 'N4')}
    return out


def s2(R, CTX, log, run, cand, it):
    h = CM.assert_frozen(PINS)
    name = f'S2_c{cand}_it{it}'
    cs = _latest('S1_candidates_run*.json')
    c = [q for q in cs['candidates'] if q['id'] == cand][0]
    A = EN.point_A(R); sig = A['sig']
    out = dict(cand=cand, it=it, utc=CM.utc(), frozen_prefix_sha256=h,
               fit=dict(M=c['M'], ang=c['ang'], BR=c['BR'], why=c['why']))
    if it == 0:
        f_in = [float(x) for x in c['f']]
        base = dict(p=dict(A['p']), bhat=A['bhat'].copy(), a=float(A['a']), y=float(A['y']), s=float(A['s']),
                    retuned=[])
    else:
        s3p = json.loads((CM.OUT / f'S3_c{cand}_it{it - 1}.json').read_text(encoding='utf-8'))
        f_in = [float(x) for x in s3p['f_need']]
        prev = json.loads((CM.OUT / f'S2_c{cand}_it{it - 1}.json').read_text(encoding='utf-8'))
        pb = prev['final_boundary']
        base = dict(p=dict(pb['p']), bhat=np.array(pb['bhat'], float), a=float(pb['a']), y=float(pb['y']),
                    s=float(pb['s']), retuned=list(pb['retuned']))
    EN.restore_setting()
    EN.set_majorana(f_in)
    log(f'{name}: candidate {cand} {c["why"]}, M {c["M"]}; Majorana couplings at m_R set to {f_in}; base re-tuned '
        f'{base["retuned"]}; Lambda_b {HE.LB:.6e}')
    out['f_in'] = f_in
    try:
        core(R, base, sig, log, out)
        log(f'{name} FINAL (re-tuned {out["retuned"]}): ' + EN.summary(out['final']))
    finally:
        EN.restore_setting()
    CM.dump(CM.OUT / f'{name}.json', out)
    return out


def e1(R, CTX, log, run, cand, control=None):
    """READING E1 (not a verdict): Lambda_b re-tuned as well, to the value at which the candidate's GW vev equals
    point A's (so that f_i = sqrt2 M_i / v_A are the couplings the fit needs, by construction); then core().
    control = dict(f_in, v_t) (before the freeze, control C-E7 only): the Lambda_b loop alone for those couplings and
    that target vev; returns (Lambda_b or None, dict(a, y, s), rounds) without a record and without an output file."""
    A = EN.point_A(R); sig = A['sig']
    if control is None:
        h = CM.assert_frozen(PINS)
        name = f'S2_c{cand}_e1'
        cs = _latest('S1_candidates_run*.json')
        c = [q for q in cs['candidates'] if q['id'] == cand][0]
        v_t = json.loads((CM.WORK / 'GLJN_FRAME_A.json').read_text(encoding='utf-8'))['v']
        f_in = [float(x) for x in c['f']]
        out = dict(cand=cand, it='e1', utc=CM.utc(), frozen_prefix_sha256=h, f_in=f_in, v_target=v_t,
                   fit=dict(M=c['M'], ang=c['ang'], BR=c['BR'], why=c['why']))
    else:
        name = 'control'; f_in = [float(x) for x in control['f_in']]; v_t = float(control['v_t']); out = {}
    EN.restore_setting()
    EN.set_majorana(f_in)
    cur = dict(a=float(A['a']), y=float(A['y']), s=float(A['s']))
    l0 = math.log(CM.LB_A)
    log(f'{name}: candidate {cand}, couplings {f_in}; target vev {v_t:.6e}')
    try:
        def g(l):
            EN.set_Lb(math.exp(l))
            r = HE.evaluate(R, HE.c0_L1(R, A['p'], cur['a'] * A['bhat']), cur['y'], cur['s'], want_gw=True)
            if not r['adm']:
                return None
            gw = r['gw']
            if not (gw['B'] > 0 and gw['v']):
                return None
            return math.log(gw['v'] / v_t)
        rounds = []; lsol = None
        for rd in range(E1_ROUNDS):
            # bracket: scan outwards from the current estimate
            lc = l0 if lsol is None else lsol
            gc = g(lc)
            br = None
            if gc is not None and abs(gc) < 1e-7:
                br = (lc, lc)
            else:
                pts = [(lc, gc)]
                for j in range(1, int(E1_RANGE / E1_STEP) + 1):
                    for sgn in (-1, 1):
                        l = lc + sgn * j * E1_STEP
                        if abs(l - l0) > E1_RANGE:
                            continue
                        gl = g(l)
                        pts.append((l, gl))
                    ok = sorted([q for q in pts if q[1] is not None])
                    for (la, ga), (lb_, gb) in zip(ok[:-1], ok[1:]):
                        if ga * gb <= 0 and abs(lb_ - la) <= 2 * E1_STEP + 1e-9:
                            br = (la, lb_); break
                    if br:
                        break
            if br is None:
                rounds.append(dict(round=rd, fail='no bracket for the vev', centre=lc, g_centre=gc))
                lsol = None
                break
            try:
                lsol = br[0] if br[0] == br[1] else brentq(lambda l: g(l), br[0], br[1], xtol=1e-10)
            except Exception as e:                        # g undefined inside the bracket (no GW point there)
                rounds.append(dict(round=rd, fail='vev root failed: ' + repr(e), bracket=br))
                lsol = None
                break
            EN.set_Lb(math.exp(lsol))
            sol = EN.solve(R, A['p'], A['bhat'], sig, cur['a'], cur['y'], cur['s'])
            if 'fail' in sol:
                rounds.append(dict(round=rd, Lb=math.exp(lsol), fail='no amplitude solution: ' + str(sol['fail'])))
                break
            dv = g(lsol)                                  # with the old (a, y, s), ~0
            cur = dict(a=sol['a'], y=sol['y'], s=sol['s'])
            dv2 = g(lsol)                                 # with the new (a, y, s)
            rounds.append(dict(round=rd, Lb=math.exp(lsol), a=sol['a'], y=sol['y'], s=sol['s'], ln_v_ratio_before=dv,
                               ln_v_ratio_after=dv2))
            log(f'  round {rd}: Lambda_b {math.exp(lsol):.6e} a {sol["a"]:.6f} y {sol["y"]:.6f} s {sol["s"]:.6f} '
                f'ln(v/v_A) after the solve {dv2}')
            if dv2 is not None and abs(dv2) < 1e-4:
                break
        else:
            rounds.append(dict(fail='not converged in %d rounds' % E1_ROUNDS))
        out['rounds'] = rounds
        if control is not None:
            good = bool(lsol is not None and rounds and 'fail' not in rounds[-1])
            return (math.exp(lsol) if good else None), dict(cur), rounds
        if lsol is None or not rounds or 'fail' in rounds[-1]:
            out['e1_fail'] = rounds[-1] if rounds else 'none'
            out['final'] = dict(adm=False, N1=False, N2=False, N3=False, N4=False)
            out['retuned'] = ['Lambda_b']
            log(f'{name}: no Lambda_b found: {out["e1_fail"]}')
        else:
            EN.set_Lb(math.exp(lsol))
            out['Lb'] = math.exp(lsol)
            base = dict(p=dict(A['p']), bhat=A['bhat'].copy(), a=cur['a'], y=cur['y'], s=cur['s'],
                        retuned=['Lambda_b', 'a'])
            core(R, base, sig, log, out)
            log(f'{name} FINAL (Lambda_b {out["Lb"]:.6e}; re-tuned {out["retuned"]}): ' + EN.summary(out['final']))
    finally:
        EN.restore_setting()
    CM.dump(CM.OUT / f'{name}.json', out)
    return out
