"""dt3b_run.py -- T3 stage B (RESULTS_2026-09-25_T3B_zero_parameter_testM.md): Test M's model at the values of n fixed
by principles in stage A, with no refit.

Imported unchanged (hashes checked, no startup() called): pt_engine.py, pl_common.py (its upper_start rebinding in
force), jl_common.py (swap_content), mp_common.py. New: a solver for conditions at k_tr, built on pl_common.run_point
like pl_common.solve_Q (hybr on the six unknowns, then the M_t self-consistency iteration), with continuation.

Usage (Codex 3.12 runtime, PYTHONIOENCODING=utf-8):  python dt3b_run.py [ia|ib|iii ...]
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import dt_common as D
D.startup(__file__, 'T3B', imports=['pt_engine.py', 'pl_common.py', 'jl_common.py', 'mp_common.py'])
import math, json, time
import numpy as np
from scipy.optimize import root
import mp_common as M

E, C, J = M.E, M.C, M.J
say = D.say
T0 = time.time()
MP = json.loads((D.RESULTS / 'mp_run.json').read_text(encoding='utf-8'))
NSTAR, MT_REC = MP['central']['n'], MP['central']['Mt']
NK_IA, FT_IA, DNK_IA = 15.0 / 22.0, 21.0 / 22.0, 0.05
N_BT, DN_BT = None, None          # copied from the frozen prefix of the stage-B protocol (set below)
MH_T, MT_EXP, SMT, SMH = 125.20, 172.57, 0.29, 0.11
VAR = [('W1a', 'LRT', dict(k_tr=E.MPL_RED / 10)), ('W1b', 'LRT', dict(k_tr=E.MPL_RED * 10)), ('W2', 'LRT', dict(ps_gl=1)),
       ('W3a', 'LRT', dict(match_c=1.0 / 3.0)), ('W3b', 'LRT', dict(match_c=3.0)), ('W4', 'LRT', dict(v3=True)),
       ('W5', 'LRT', dict(sm_loops=3)), ('W6a', 'LRT', dict(alphas=0.1171)), ('W6b', 'LRT', dict(alphas=0.1189)),
       ('W7a', 'LRT', dict(dlam=+0.00030, dyt=+0.00050)), ('W7b', 'LRT', dict(dlam=-0.00030, dyt=-0.00050)),
       ('W8', 'LRT', dict(mnu_target=C.MNU_TARGET_W8)), ('W10', 'LR0', {}), ('W11', 'LR', {})]


def ktr_ratios(r):
    yk = r['y_ktr']
    T, N, F = yk[3] ** 2, yk[4] ** 2, yk[5] ** 2
    return N / T, F / T


def resid_k(u, cfg, mode, target):
    r = C.run_point(u, cfg)
    nk, ft = ktr_ratios(r)
    g = list(r['gauge_res']) + [r['betacond']]
    if mode == 'ia':
        g += [nk - target[0], ft - target[1]]
    else:
        g += [nk + ft / 3.0 - target[0], math.log(max(r['mnu'], 1e-300) / cfg['mnu_target'])]
    return np.array(g, float), r


def solve_k(cfg, guess, mode, target):
    def fun(u):
        try:
            return resid_k(u, cfg, mode, target)[0]
        except Exception:
            return np.full(6, 1.0e3)
    sol = root(fun, np.asarray(guess, float), method='hybr', options=dict(xtol=1e-13, maxfev=2000))
    try:
        res, r = resid_k(sol.x, cfg, mode, target)
    except Exception as ex:
        return dict(u=sol.x, ok=False, message='final evaluation failed: %s' % ex, point=None)
    return dict(u=sol.x, res=res, ok=bool(np.all(np.isfinite(res)) and np.max(np.abs(res)) < 1e-8),
                message=str(sol.message), point=r)


def solve_k_Mt(cfg, guess, mode, target, itmax=30):
    c = dict(cfg)
    s = None
    for it in range(itmax):
        s = solve_k(c, guess, mode, target)
        if not s['ok']:
            return s
        Mt_new = s['point']['Mt']
        if abs(Mt_new - c['Mt_in']) < 1e-6:
            s['cfg'] = c
            return s
        c = dict(c); c['Mt_in'] = Mt_new
        guess = s['u']
    s['ok'] = False
    s['message'] = 'M_t self-consistency not reached'
    return s


def continuation(cfg, u_start, mode, t_from, t_to, steps=8, log=say):
    guess = np.array(u_start, float)
    s = None
    for k in range(1, steps + 1):
        tgt = [a + (b - a) * k / steps for a, b in zip(t_from, t_to)]
        s = solve_k_Mt(cfg, guess, mode, tgt) if k == steps else solve_k(cfg, guess, mode, tgt)
        if not s['ok']:
            log('    continuation step %d/%d failed (%s) at targets %s' % (k, steps, s.get('message'), tgt))
            s['message'] = 'continuation stopped at step %d/%d (targets %s): %s' % (k, steps, tgt, s.get('message'))
            return s
        guess = s['u']
    return s


def summarize(label, s, kw, content):
    if s is None or not s.get('ok'):
        return dict(label=label, error=(s or {}).get('message', 'no solution'))
    pt = s['point']
    cons = M.consistency(s, kw)
    nk, ft = ktr_ratios(pt)
    yR = pt['y_mR']
    out = dict(label=label, content=content, kw=kw, Mt=pt['Mt'], Mh=pt['Mh'], mnu=pt['mnu'], n_mR=yR[4] ** 2 / yR[3] ** 2,
               n_k=nk, F_over_T_k=ft, mR=pt['mR'], Lambda=pt['Lambda'], y_ktr=pt['y_ktr'], y_mR=yR,
               consistency=cons, u=list(s['u']))
    say('  %-8s M_t = %.4f  M_h = %.4f  m_nu3 = %.4f eV  n(m_R) = %.5f  n_k = %.5f  f^2/y_t^2(k_tr) = %.4f  m_R = %.3e  '
        'consistent %s (a %s b %s c %s d %s)' % (label, pt['Mt'], pt['Mh'], pt['mnu'], out['n_mR'], nk, ft, pt['mR'],
                                               cons['consistent'], cons['a'], cons['b'], cons['c'], cons['d']))
    return out


def testM_solution(content='LRT', kw=None):
    kw = kw or {}
    with J.swap_content(M.CONTENTS[content]):
        u0, Mt0 = M.content_guess(content, log=say)
        state = dict(u=np.array(u0, float), Mt=MT_REC, s=None)
        s = M.q_at(NSTAR, kw, state, (np.array(u0, float), Mt0))
    return s


def run_candidate(cand):
    say('\n================ candidate %s ================' % cand)
    rec = dict(candidate=cand)
    sM = testM_solution()
    nk0, ft0 = ktr_ratios(sM['point'])
    say('  Test M central: n_k = %.5f, f^2/y_t^2(k_tr) = %.5f, M_t = %.4f' % (nk0, ft0, sM['point']['Mt']))
    res = {}
    if cand in ('ia', 'ib'):
        mode = cand
        if cand == 'ia':
            t_from, t_to = [nk0, ft0], [NK_IA, FT_IA]
        else:
            t_from, t_to = [nk0 + ft0 / 3.0], [1.0]
        with J.swap_content(M.CONTENTS['LRT']):
            cfg = C.cfg_pl(); cfg['Mt_in'] = sM['point']['Mt']
            sC = continuation(cfg, sM['u'], mode, t_from, t_to, log=say)
        res['central'] = summarize('central', sC, {}, 'LRT')
        if 'error' in res['central']:
            rec['results'] = res
            rec['label'] = 'INCONCLUSIVE (no central solution: %s)' % res['central']['error']
            say('  -> %s' % rec['label'])
            return rec
        uC = sC['u']
        todo = list(VAR)
        if cand == 'ia':
            todo = [v for v in todo if v[0] != 'W8'] + [('W13a', 'LRT', {}), ('W13b', 'LRT', {})]
        for (lab, content, kw) in todo:
            with J.swap_content(M.CONTENTS[content]):
                c = C.cfg_pl(**kw); c['Mt_in'] = sC['cfg']['Mt_in'] if 'cfg' in sC else sM['point']['Mt']
                tgt = list(t_to)
                if lab == 'W13a':
                    tgt[0] = NK_IA - DNK_IA
                if lab == 'W13b':
                    tgt[0] = NK_IA + DNK_IA
                s = solve_k_Mt(c, uC, mode, tgt)
                if not s['ok']:
                    say('    %s: direct solve failed (%s); continuation from the central solution' % (lab, s.get('message')))
                    # continuation in the variant's own targets from the central solution's values
                    s = continuation(c, uC, mode, t_to, tgt, steps=4)
            res[lab] = summarize(lab, s, kw, content)
    else:   # iii: Test M's own conditions at n = n_btau
        vlist = [('central', 'LRT', {})] + list(VAR) + [('W13a', 'LRT', {}), ('W13b', 'LRT', {})]
        for (lab, content, kw) in vlist:
            n = N_BT - DN_BT if lab == 'W13a' else (N_BT + DN_BT if lab == 'W13b' else N_BT)
            try:
                with J.swap_content(M.CONTENTS[content]):
                    u0, Mt0 = M.content_guess(content, log=lambda *a: None)
                    state = dict(u=np.array(u0, float), Mt=MT_REC, s=None)
                    # walk n from Test M's n* to the target to keep the solver on its branch
                    for k in range(1, 7):
                        nn = NSTAR + (n - NSTAR) * k / 6
                        s = M.q_at(nn, kw, state, (np.array(u0, float), Mt0))
                res[lab] = summarize(lab, s, kw, content)
            except Exception as ex:
                say('  %-8s no solution: %s' % (lab, ex))
                res[lab] = dict(label=lab, error=str(ex))
    rec['results'] = res
    # decision
    cen = res['central']
    if 'error' in cen:
        rec['label'] = 'INCONCLUSIVE (no central solution: %s)' % cen['error']
        say('  -> %s' % rec['label'])
        return rec
    bad = [k for k, v in res.items() if k != 'central' and ('error' in v or not v['consistency']['consistent'])]
    good = {k: v for k, v in res.items() if k != 'central' and k not in bad}
    Dt = max((abs(v['Mt'] - cen['Mt']) for v in good.values()), default=float('nan'))
    Dh = max((abs(v['Mh'] - cen['Mh']) for v in good.values()), default=float('nan'))
    dt, dh = abs(cen['Mt'] - MT_EXP), abs(cen['Mh'] - MH_T)
    bt, bh = 2 * SMT + Dt, 2 * SMH + Dh
    if not cen['consistency']['consistent']:
        lab = 'INCONCLUSIVE (central inconsistent)'
    elif len(bad) > 3:
        lab = 'INCONCLUSIVE (cap: %d excluded)' % len(bad)
    elif not (np.isfinite(Dt) and np.isfinite(Dh)) or Dt > 5 or Dh > 5:
        lab = 'INCONCLUSIVE (Delta_th > 5 GeV)'
    elif dt <= bt and dh <= bh:
        lab = 'PASS'
    else:
        lab = 'FAIL'
    rec.update(label=lab, Delta_th_Mt=Dt, Delta_th_Mh=Dh, dev_Mt=dt, dev_Mh=dh, bound_Mt=bt, bound_Mh=bh, excluded=bad)
    say('  -> %s: |M_t - 172.57| = %.3f against %.3f ; |M_h - 125.20| = %.3f against %.3f ; excluded %s'
        % (lab, dt, bt, dh, bh, bad))
    return rec


if __name__ == '__main__':
    proto = (D.ROOT / D.PROTOS['T3B'][0]).read_text(encoding='utf-8')
    import re
    m = re.search(r'n\(m_R\) = ([0-9.]+) ± ([0-9.]+)', proto)
    N_BT, DN_BT = float(m.group(1)), float(m.group(2))
    say('n_btau from the frozen prefix: %.4f +- %.4f' % (N_BT, DN_BT))
    out = {}
    for cand in (sys.argv[1:] or ['ia', 'ib', 'iii']):
        out[cand] = run_candidate(cand)
        D.save_json('dt3b_run_%s.json' % cand, out[cand])
    say('\nSUMMARY T3B: %s ; %.0f s' % ({k: v.get('label') for k, v in out.items()}, time.time() - T0))
