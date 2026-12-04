"""srb_03b_ma_q.py -- Test SRB, M-a continued (Q2) and the combinations (Q4).

srb_03_ma.py's joint-trace scan (reading Q) stopped at cos(beta) = 0.90 with M_t = 174.70 GeV, so the fitted point was not
bracketed, and every Q point failed PS boundedness.  This script:
 Q1b  continues the Q scan below cos(beta) = 0.90, finds cos(beta)* with M_t = 172.57 (n refitted to M_h at each beta),
      and records there: n*, m_nu3^min, perturbativity, and the PS boundedness with the scale where ld turns negative;
 Q2b  the same for reading Qp (h_d's quartic and l4 in the per-doublet ratio form: ld(Lambda) about 0.3), its own
      cos(beta)*, boundedness;
 Q4   combinations with M-c (composite-carrier contents, srb_01_mc.py): reading Q (and P1 at its m_b-fixed beta) with the
      PS gauge content +F6 (the M-c set with the lowest M_t) and set (ii) (Test A + F3 + F5 + F6).

EXPECTED OUTCOME (written before the first run): Q reaches M_t = 172.57 near cos(beta) about 0.86-0.87 (extrapolating
the slope of srb_03), with n* about 1.6; boundedness fails there (ld < 0 from the scale where the gauge boxes overtake
its tiny start, close to Lambda); Qp reaches 172.57 at a similar beta and is bounded; m_nu3^min there lower than Test A's
(it scales with cos^2 beta).  Q4: with +F6 the fitted beta moves by < 0.01; with set (ii) a larger angle is needed
(M_t starts 2 GeV higher); P1 with either content stays above 181 GeV.
Usage: py -3.11 -u srb_03b_ma_q.py > srb_03b_ma_q_output.txt
"""
import math
import numpy as np
from scipy.optimize import brentq
import srb_lib as L
import srb_ma_lib as M
E = L.E
say = L.say
L.provenance(__file__, call_engine_startup=False)
YB_REF, YTAU_REF = 0.0158, 0.01005
V = E.V_EW
rec = {}


def solve_Q_at(cb, opt, gx, n_guess, w=0.6):
    beta = math.acos(cb)
    s = math.sin(beta)
    opt.setdefault('yb0', 0.009 / s); opt.setdefault('ytau0', 0.0105 / s)
    r = None
    for it in range(4):
        r, _ = M.fit_n2(beta, opt, gx, ngrid=np.linspace(max(0.0, n_guess - w), min(3.0, n_guess + w), 7))
        if r is None:
            return None
        gx, n_guess = r['x'], r['n']
        fb, ft = YB_REF / r['yb_SM'], YTAU_REF / r['ytau_SM']
        opt['yb0'] *= fb; opt['ytau0'] *= ft
        if abs(fb - 1) < 2e-4 and abs(ft - 1) < 2e-4:
            break
    r, _ = M.fit_n2(beta, opt, gx, ngrid=np.linspace(max(0.0, n_guess - 0.2), min(3.0, n_guess + 0.2), 5))
    return r


def ld_negative_scale(tr):
    tt = np.linspace(tr.tL, tr.tR, 2000)
    Y = tr.ps.sol(tt)
    neg = np.where(Y[9] < 0)[0]
    if len(neg) == 0:
        return None, float(np.min(Y[9]))
    return math.exp(tt[neg[0]]), float(np.min(Y[9]))


def describe(lab, r, opt):
    tr = r['traj']
    d = M.ps_diag(tr)
    nu1 = M.neutrino2(tr, 1.0); nu2 = M.neutrino2(tr, 1 / math.sqrt(2))
    sc, mn = ld_negative_scale(tr)
    say('%-5s cos(beta) = %.5f  n* = %.5f  M_t = %.3f  M_h = %.3f  lam(m_R) = %+.5f  m_R = %.4e  Lambda = %.4e' %
        (lab, math.cos(r['beta']), r['n'], r['Mt'], r['Mh'], r['lam_match'], r['mR'], r['Lambda']))
    say('      y_b0 = %.4g  y_tau0 = %.4g at Lambda ; m_b(M_t) %.3f  m_tau(M_t) %.3f GeV' %
        (opt['yb0'], opt['ytau0'], r['yb_SM'] * V / math.sqrt(2), r['ytau_SM'] * V / math.sqrt(2)))
    yp = r['yp']
    say('      at m_R: yt %.4f ynu %.4f yb %.4f ytau %.4f f %.4f | lu %.4f ld %.4g l3 %+.4f l4 %+.4f lhs %.4f lds %+.4f '
        'ls %.4f' % tuple(yp[3:15]))
    say('      PS bounded %s ; ld min %.4g%s ; perturbative %s ; m_nu3^min %.4f eV (engine) / %.4f eV (Ua-1)' %
        (d['PS_bounded'], mn, (' (negative below %.3e GeV)' % sc) if sc else '', d['perturbative'],
         nu1['m_nu3_eV'], nu2['m_nu3_eV']))
    return dict(cosb=math.cos(r['beta']), n=r['n'], Mt=r['Mt'], Mh=r['Mh'], lam_match=r['lam_match'], mR=r['mR'],
                Lambda=r['Lambda'], yb0=opt['yb0'], ytau0=opt['ytau0'], bounded=d['PS_bounded'], ld_min=mn,
                ld_neg_scale=sc, perturbative=d['perturbative'], mnu_engine=nu1['m_nu3_eV'], mnu_ua1=nu2['m_nu3_eV'],
                yp=yp)


def scan_and_fit(reading, cbs, label, x_start, n_start):
    rows = []
    gx, nprev = x_start, n_start
    last_opt = None
    for cb in cbs:
        opt = dict(reading=reading, track_hd=True)
        if last_opt is not None:
            s_old = math.sin(math.acos(last_opt['cb'])); s_new = math.sin(math.acos(cb))
            opt['yb0'] = last_opt['yb0'] * s_old / s_new; opt['ytau0'] = last_opt['ytau0'] * s_old / s_new
        r = solve_Q_at(cb, opt, gx, nprev)
        if r is None:
            say('   %s cos(beta) = %.3f: no n*' % (label, cb)); continue
        gx, nprev = r['x'], r['n']
        last_opt = dict(opt); last_opt['cb'] = cb
        d = M.ps_diag(r['traj'])
        say('   %s cos(beta) = %.3f : n* = %.4f  M_t = %.3f  bounded %s  pert %s' %
            (label, cb, r['n'], r['Mt'], d['PS_bounded'], d['perturbative']))
        rows.append((cb, r, dict(opt)))
        if r['Mt'] < L.MT_EXP - 0.5:
            break
    br = None
    for a, b in zip(rows[:-1], rows[1:]):
        if (a[1]['Mt'] - L.MT_EXP) * (b[1]['Mt'] - L.MT_EXP) < 0:
            br = (a, b); break
    if br is None:
        return None, rows
    cache = {'x': br[0][1]['x'], 'n': br[0][1]['n'], 'opt': dict(br[0][2])}

    def fM(cb):
        s_old = math.sin(math.acos(cache['opt'].get('cb', br[0][0]))); s_new = math.sin(math.acos(cb))
        opt = dict(reading=reading, track_hd=True, yb0=cache['opt']['yb0'] * s_old / s_new,
                   ytau0=cache['opt']['ytau0'] * s_old / s_new)
        r = solve_Q_at(cb, opt, cache['x'], cache['n'], w=0.3)
        cache['x'], cache['n'], cache['r'] = r['x'], r['n'], r
        cache['opt'] = dict(opt); cache['opt']['cb'] = cb
        return r['Mt'] - L.MT_EXP
    cbs_ = brentq(fM, br[1][0], br[0][0], xtol=1e-6)
    return (cache['r'], cache['opt']), rows


x0 = np.array(E.gauge_fit(1.8, E.default_cfg())[0])

say('\n=== Q1b: reading Q, cos(beta) scan continued ===')
res, rows = scan_and_fit('Q', (0.90, 0.88, 0.87, 0.86, 0.85, 0.84, 0.82, 0.80, 0.75, 0.70), 'Q', x0, 1.71)
rec['Q_scan'] = [dict(cosb=cb, n=r['n'], Mt=r['Mt']) for (cb, r, o) in rows]
if res is not None:
    rQ, oQ = res
    rec['Q_fit'] = describe('Q*', rQ, oQ)
    say('      tan(beta)* = %.4f' % math.tan(rQ['beta']))
else:
    say('Q: 172.57 not reached on the scan')
L.save('srb_03b_ma_q.json', rec)

say('\n=== Q2b: reading Qp (per-doublet ratio form for ld, l4), cos(beta) scan ===')
res2, rows2 = scan_and_fit('Qp', (0.97, 0.94, 0.92, 0.90, 0.88, 0.86, 0.84, 0.82, 0.80, 0.75, 0.70), 'Qp',
                           x0, 1.95)
rec['Qp_scan'] = [dict(cosb=cb, n=r['n'], Mt=r['Mt']) for (cb, r, o) in rows2]
if res2 is not None:
    rQp, oQp = res2
    rec['Qp_fit'] = describe('Qp*', rQp, oQp)
else:
    say('Qp: 172.57 not reached on the scan')
L.save('srb_03b_ma_q.json', rec)

# ------------------------------------------------------------------------------------------------------------
say('\n=== Q4: combinations with M-c contents (composite carrier) ===')
F1 = [('1', '2', '2', 1)]; F2 = [('4', '1', '2', 1)]; F3 = [('15', '2', '2', 1)]; F5 = [('10', '3', '1', 1)]
F6 = [('1', '1', '3', 0.5), ('1', '3', '1', 0.5)]
COMBO = [('+F6', F1 + F2 + F6), ('(ii)', F1 + F2 + F3 + F5 + F6), ('+F3', F1 + F2 + F3)]
B1o, BABo = M.B1, M.BAB
rec['Q4'] = {}
for (lab, scal) in COMBO:
    with L.swap('composite', scal) as Cn:
        M.B1, M.BAB = Cn['b'], Cn['bab']
        xg = np.array(E.gauge_fit(1.9, E.default_cfg())[0])
        # P1-type point: per-doublet trace, nd = n, sin(beta) fixed by m_b (start from srb_03's value)
        s = 0.0129; nst = 2.0; gx = xg
        rP = None
        for it in range(4):
            opt = dict(reading='P', track_hd=True, nd=nst)
            rP, _ = M.fit_n2(math.asin(s), opt, gx, ngrid=np.linspace(max(0, nst - 0.4), min(3, nst + 0.4), 5))
            if rP is None:
                break
            gx, nst = rP['x'], rP['n']
            s *= YB_REF / rP['yb_SM']
        if rP is not None:
            say('  %-5s P1: sin(beta) = %.5f  n* = %.4f  M_t = %.3f  m_tau/obs = %.3f' %
                (lab, math.sin(rP['beta']), rP['n'], rP['Mt'], rP['ytau_SM'] / YTAU_REF))
        resC, rowsC = scan_and_fit('Q', (0.98, 0.94, 0.90, 0.88, 0.86, 0.84, 0.82, 0.80, 0.75, 0.70), lab + ' Q', xg, 1.9)
        entry = dict(P1=dict(sinb=math.sin(rP['beta']), n=rP['n'], Mt=rP['Mt']) if rP is not None else None,
                     Q_scan=[dict(cosb=cb, n=r['n'], Mt=r['Mt']) for (cb, r, o) in rowsC])
        if resC is not None:
            entry['Q_fit'] = describe(lab + ' Q*', resC[0], resC[1])
        rec['Q4'][lab] = entry
    M.B1, M.BAB = B1o, BABo
    L.save('srb_03b_ma_q.json', rec)
say('\nDONE')
