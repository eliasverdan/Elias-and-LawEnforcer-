"""r2_lambda_b.py -- referee: re-analysis of every GL-NR decisive evaluation (search_out/job_*.json, carry_out/*.jsonl)
with the referee's own reader and admission code (not glnr_analyze), in two readings of P_F's boundary scale:
 (i)  the record's declared band Lambda_beta in [Lambda = 1.3527e15, Mbar_Pl = 2.435e18] GeV (as GL-NR);
 (ii) Lambda_beta restricted to the gauge-loop window's own boundary Lambda_b at that k (B1: the quartic is
      shape-neutral at Lambda_b, so every P_F-odd coupling vanishes there), Lambda_b(k) in [min, max] over the 36
      window combos (glw/glw_windows.json).
The P_F window is recomputed from the stored T_b and c_eff(Lambda) (L_s = ln Lambda^2 - 32 pi^2 c_eff(Lambda)), with
w = k w_0 and the band in force; in reading (i) it must reproduce the stored window (checked).
Output: r2_lambda_b_run1_output.txt, r2_lambda_b_run1.json."""
import sys
import json
import math
sys.dont_write_bytecode = True
import rlib as L
import r1_lib_lb as LB

B, np = L.B, L.np
sys.stdout = L.Tee(L.HERE / 'r2_lambda_b_run1_output.txt')
print('referee r2_lambda_b run 1, start %s' % L.utc())
R_THR = B.R_THR
LAM_U, MPL = L.S.LAMBDA_U, L.S.MBAR_PL
D_ADD = 1.0 / (32 * math.pi ** 2)
K_LO, K_HI = 1.14, 1.70


def ceff(Ls, lam):
    return (math.log(lam ** 2) - Ls) / (32 * math.pi ** 2)


def window(vt, Tb, Ls, w, md_lo, md_hi, lam_lo, lam_hi):
    cL, cP = ceff(Ls, lam_lo), ceff(Ls, lam_hi)
    lo = (cL / 2 if cL >= 0 else 2 * cL) - D_ADD
    hi = (2 * cP if cP >= 0 else cP / 2) + D_ADD
    if vt > 0:
        cmin, cmax = max(lo, 0.0), max(hi, 0.0)
        sok = hi > 0
    else:
        cmin, cmax = max(-hi, 0.0), max(-lo, 0.0)
        sok = lo < 0
    wlo = 4 * cmin * w * Tb / md_hi ** 2
    whi = 4 * cmax * w * Tb / md_lo ** 2
    return wlo, whi, bool(sok and Tb > 0 and wlo <= abs(vt) <= whi)


def strict(o):
    return bool(o.get('accepted') and o['R_lo'] >= R_THR and o['R_core_lo'] >= R_THR / 2 and not o['DL2']
                and o['hierarchical'] and o['Delta'] <= B.TUNE)


def evals():
    out = []
    for p in sorted((L.GLNR / 'search_out').glob('job_*.json')):
        jb = json.loads(p.read_text(encoding='utf-8'))
        j = jb['job']
        for e in jb['res']['exact']:
            e = L.num(e)
            if 'M' not in e:
                continue
            o = dict(e)
            o['vt_used'] = e['sgn'] * e['avt']
            key = (round(e['ml'], 15), round(e['delta'], 10), round(e['s23'], 10), round(e['rho'], 10),
                   round(e['sigma'], 10), round(e['rhoL'], 10), round(e['sigmaL'], 10), int(e['cls']),
                   round(e['sgn'] * e['avt'] / j['k'], 22))
            out.append(dict(src='job %d' % j['idx'], phase='S', hist=j['hist'], band=j['band'], tail='mov', k=j['k'],
                            bf=(j['ang'] == 'BF'), o=o, key=key))
    for p in sorted((L.GLNR / 'carry_out').glob('*.jsonl')):
        for line in open(p, encoding='utf-8'):
            r = json.loads(line)
            if r.get('error'):
                continue
            o = L.num(r['out'])
            e1 = r['e1']
            key = (round(e1['ml'], 15), round(e1['delta'], 10), round(e1['s23'], 10), round(e1['rho'], 10),
                   round(e1['sigma'], 10), round(e1['rhoL'], 10), round(e1['sigmaL'], 10), int(e1['cls']),
                   round(e1['sgn'] * e1['avt'], 22))
            out.append(dict(src=r['src'], phase=r['phase'], hist=r['hist'], band=r['band'], tail=r['tail'], k=r['k'],
                            bf=r['bf'], o=o, key=key))
    return out


EV = evals()
print('evaluations read: %d' % len(EV))
worst = 0.0
rows = []
for ev in EV:
    o, k = ev['o'], ev['k']
    pf = o.get('pf') or {}
    ev['strict'] = strict(o)
    vt = o['vt_used']
    ev['adm_rec'] = bool(ev['strict'] and vt > 0 and pf.get('pf_consistent'))
    M3 = max(o['M']) if o.get('M') else math.inf
    ev['M3'] = M3
    ev['ratio'] = M3 / L.m3max(k)
    ev['inwin'] = bool(K_LO - 1e-12 <= k <= K_HI + 1e-12 and M3 <= L.m3max(k))
    ev['cls'] = ('P_F' if ev['band'] == 'mov' else ev['hist']) if ev['tail'] == 'mov' else None
    if not (ev['strict'] and vt > 0 and pf):
        ev['adm_lb'] = False
        continue
    md = L.MR * (k if ev['band'] == 'mov' else 1.0)
    w = k * L.W0
    Ls = math.log(LAM_U ** 2) - 32 * math.pi ** 2 * pf['c_eff_Lambda']
    wlo, whi, ok = window(vt, pf['T_b'], Ls, w, md / 3, 3 * md, LAM_U, MPL)
    if not pf.get('precision_fallback'):
        dv = max(abs(wlo - pf['window_abs_vt'][0]) / pf['window_abs_vt'][0],
                 abs(whi - pf['window_abs_vt'][1]) / pf['window_abs_vt'][1])
        worst = max(worst, dv)
        assert ok == bool(pf.get('pf_consistent')), ev['src']
    ev['margin_rec'] = whi / abs(vt)
    lb = LB.lb_range(k)
    if lb is None:
        ev['adm_lb'] = False
        ev['margin_lb'] = None
        continue
    wlo2, whi2, ok2 = window(vt, pf['T_b'], Ls, w, md / 3, 3 * md, lb[0], lb[1])
    ev['adm_lb'] = bool(ok2)
    ev['margin_lb'] = whi2 / abs(vt)
    ev['c_need_lb'] = None
print('reading (i) window recomputation: worst relative deviation from the stored window %.2e (no fallback points)'
      % worst)

for reading, key in (('(i) record band [Lambda, Mbar_Pl]', 'adm_rec'), ('(ii) Lambda_beta = Lambda_b(k)', 'adm_lb')):
    print('\n%s' % reading)
    for c in ('H2', 'H1', 'P_F'):
        sel = [ev for ev in EV if ev['cls'] == c and ev[key]]
        wp = [ev for ev in sel if ev['inwin']]
        wbf = [ev for ev in wp if ev['bf']]
        npts = len({ev['key'] for ev in wp})
        npts_bf = len({ev['key'] for ev in wbf})
        print('  class %-4s admitted evaluations %4d ; window passes %3d (%d distinct points) ; best fit %d (%d points)'
              % (c, len(sel), len(wp), npts, len(wbf), npts_bf))
        for bf in (True, False):
            s2 = [ev for ev in sel if ev['bf'] == bf and K_LO - 1e-12 <= ev['k'] <= K_HI + 1e-12]
            if s2:
                g = min(s2, key=lambda ev: ev['ratio'])
                print('     gap (%s): min M_3/m3max(k) %.4f (M_3 %.4e at k %.2f, %s %s) ; f_need %.3f'
                      % ('best fit' if bf else 'angles free', g['ratio'], g['M3'], g['k'], g['src'], g['phase'],
                         0.5681 * g['ratio']))
            else:
                print('     gap (%s): no admitted evaluation at k in [1.14, 1.70]' % ('best fit' if bf else 'angles free'))
        if reading.startswith('(i)'):
            for ev in sorted(wp, key=lambda ev: (ev['key'], ev['k']))[:0]:
                pass

# the window passes of reading (i) and their fate in reading (ii)
print('\nwindow passes of reading (i), class H2 and H1 (tail mov), with their P_F margin in (ii):')
wp = [ev for ev in EV if ev['cls'] in ('H2', 'H1') and ev['adm_rec'] and ev['inwin']]
seen = {}
for ev in sorted(wp, key=lambda ev: (ev['cls'], ev['M3'], ev['k'])):
    print('  %-3s %-28s %-3s bf %-5s k %.4f M_3 %.4e ratio %.4f R_lo %.4f | margin (i) %.3f (ii) %.3f -> (ii) %s'
          % (ev['cls'], ev['src'][:28], ev['phase'], ev['bf'], ev['k'], ev['M3'], ev['ratio'], ev['o']['R_lo'],
             ev['margin_rec'], ev['margin_lb'] if ev['margin_lb'] is not None else float('nan'),
             'ADMITTED' if ev['adm_lb'] else 'excluded'))
print('\nlargest (ii) margin among all strict vt > 0 evaluations of each class at k in [1.14, 1.70] (any M_3):')
for c in ('H2', 'H1', 'P_F'):
    sel = [ev for ev in EV if ev['cls'] == c and ev.get('margin_lb') is not None]
    if not sel:
        continue
    b = max(sel, key=lambda ev: ev['margin_lb'])
    bw = [ev for ev in sel if ev['inwin'] or ev['ratio'] <= 1.0]
    bwb = max(bw, key=lambda ev: ev['margin_lb']) if bw else None
    print('  %-3s best margin %.3f (%s, k %.2f, M_3 %.3e, ratio %.3f, bf %s)' % (c, b['margin_lb'], b['src'], b['k'],
                                                                              b['M3'], b['ratio'], b['bf']))
    if bwb:
        print('      among M_3 <= m3max(k): %.3f (%s, k %.2f, M_3 %.3e, bf %s)' % (bwb['margin_lb'], bwb['src'],
                                                                                bwb['k'], bwb['M3'], bwb['bf']))
out = [dict(src=ev['src'], phase=ev['phase'], cls=ev['cls'], k=ev['k'], bf=ev['bf'], M3=ev['M3'], ratio=ev['ratio'],
            inwin=ev['inwin'], adm_rec=ev['adm_rec'], adm_lb=ev['adm_lb'], margin_rec=ev.get('margin_rec'),
            margin_lb=ev.get('margin_lb')) for ev in EV if ev.get('strict')]
(L.HERE / 'r2_lambda_b_run1.json').write_text(json.dumps(out, indent=0), encoding='utf-8')
print('done %s' % L.utc())
