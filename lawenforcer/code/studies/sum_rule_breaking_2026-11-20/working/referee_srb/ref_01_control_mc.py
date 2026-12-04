"""ref_01_control_mc.py -- referee check of the SRB control (Test A) and of mechanism M-c (declared multiplets added).

Independent pieces: Dynkin indices and Casimirs from explicit generator matrices (ref_lib), my own one- and two-loop
gauge coefficients (ref_lib.gauge_coeffs, not the engine's ps_gauge_coeffs), my own content swap, my own n grid and root
search, my own self-consistent pole read-out.  Reused: the engine's down_run / gauge_fit / SM RGEs (Test A's model).

EXPECTED OUTCOME (written before the first run):
 - T(R), C2(R): 4: (1/2, 15/8); 6: (1, 5/2); 10: (3, 9/2); 15: (4, 4); SU(2) 2: (1/2, 3/4), 3: (2, 2) -- equal to the
   engine's tables;
 - my b and b_ab equal the report's one-loop column and the engine's two-loop numbers to 1e-12 for every SRB content;
 - control: n* = 1.97100, M_t = 181.331 GeV (pole read at mu = M_t), within 0.002 GeV;
 - every M-c row of REPORT_SRB section 4 reproduced: M_t within 0.01 GeV, n* within 2e-4, m_R, Lambda within 0.1 %;
   no set within 3 GeV of 172.57.
Usage: py -3.11 -u ref_01_control_mc.py > ref_01_control_mc_output.txt
"""
import math
import numpy as np
import ref_lib as R
E = R.E
say = R.say
R.header(__file__)

say('\n=== 1. group data from explicit matrices ===')
for k in ('4', '6', '10', '15'):
    say('  SU(4) %-3s dim %2d  T = %.6f  C2 = %.6f   engine table: %s' % (k, R.D4[k][0], R.D4[k][1], R.D4[k][2],
                                                                        E.SU4R[k]))
for k in ('2', '3'):
    say('  SU(2) %-3s dim %2d  T = %.6f  C2 = %.6f   engine table: %s' % (k, R.D2[k][0], R.D2[k][1], R.D2[k][2],
                                                                        E.SU2R[k]))
ok_tab = all(abs(R.D4[k][1] - E.SU4R[k][1]) < 1e-12 and abs(R.D4[k][2] - E.SU4R[k][2]) < 1e-12 for k in ('4', '6', '10', '15'))
ok_tab = ok_tab and all(abs(R.D2[k][1] - E.SU2R[k][1]) < 1e-12 and abs(R.D2[k][2] - E.SU2R[k][2]) < 1e-12 for k in ('2', '3'))
say('  tables agree: %s' % ok_tab)

F1 = [('1', '2', '2', 1)]; F2 = [('4', '1', '2', 1)]; F3 = [('15', '2', '2', 1)]; F4 = [('10', '1', '3', 1)]
F5 = [('10', '3', '1', 1)]; F6 = [('1', '1', '3', 0.5), ('1', '3', '1', 0.5)]; F7 = [('6', '1', '1', 1)]
P421 = [('4', '2', '1', 1)]
# (label, carrier, scalars, report: n*, M_t, m_R, Lambda, g, one-loop b as printed)
REP = [('A0', 'composite', F1 + F2, 1.97100, 181.331, 3.821e13, 1.222e15, 0.53132, (-31 / 3, -3, -7 / 3)),
       ('+F3', 'composite', F1 + F2 + F3, 2.06312, 184.073, 3.781e13, 1.491e15, 0.55173, (-5, 2, 8 / 3)),
       ('+F4', 'composite', F1 + F2 + F4, 2.09561, 187.124, 1.208e10, 2.053e16, 0.52504, (-22 / 3, -3, 13 / 3)),
       ('+F5', 'composite', F1 + F2 + F5, 2.03623, 181.916, 1.098e14, 7.096e14, 0.54698, (-22 / 3, 11 / 3, -7 / 3)),
       ('+F6', 'composite', F1 + F2 + F6, 1.97261, 181.320, 3.851e13, 1.051e15, 0.53285, (-31 / 3, -8 / 3, -2)),
       ('+F7', 'composite', F1 + F2 + F7, 1.97475, 181.494, 3.788e13, 1.448e15, 0.53085, (-10, -3, -7 / 3)),
       ('(ii)', 'composite', F1 + F2 + F3 + F5 + F6, 2.08102, 183.371, 1.105e14, 7.188e14, 0.55916, (-2, 9, 3)),
       ('(i)', 'general', F1 + F3 + F4 + F5, 2.05433, 187.060, 4.518e13, 1.003e15, 0.57682, (2 / 3, 26 / 3, 26 / 3)),
       ("(i')", 'general', F1 + F3 + F4 + F5 + F7, 2.06022, 187.495, 4.518e13, 1.156e15, 0.57868, (1, 26 / 3, 26 / 3)),
       ('X1', 'composite', F1 + F2 + F3 + P421 + F6, 2.06254, 183.893, 4.518e13, 1.169e15, 0.55360, (-14 / 3, 3, 3)),
       ('X2', 'composite', F1 + F2 + F3 + F4 + F5 + F6 + F7, 2.16117, 187.149, 3.845e13, 1.070e15, 0.58190, (4 / 3, 9, 29 / 3)),
       ('X3', 'general', F1 + F4, 1.74151, 187.830, 1.487e11, 8.115e15, 0.52709, (-23 / 3, -3, 11 / 3))]

say('\n=== 2. gauge coefficients: mine vs engine ps_gauge_coeffs vs report ===')
worst1 = worst2 = worstrep = 0.0
for (lab, car, sc, *_rest) in REP:
    b, bab = R.gauge_coeffs(R.FERMIONS, sc)
    be, babe = E.ps_gauge_coeffs(E.FERMIONS_PS, sc)
    brep = np.array(_rest[-1], float)
    worst1 = max(worst1, float(np.max(np.abs(b - be)))); worst2 = max(worst2, float(np.max(np.abs(bab - babe))))
    worstrep = max(worstrep, float(np.max(np.abs(b - brep))))
    say('  %-5s b = (%9.5f %9.5f %9.5f)  b_44 %9.4f b_LL %9.4f b_RR %9.4f  b_4L %7.2f b_L4 %7.2f b_R4 %7.2f'
        % (lab, b[0], b[1], b[2], bab[0, 0], bab[1, 1], bab[2, 2], bab[0, 1], bab[1, 0], bab[2, 0]))
say('  max |mine - engine|: one-loop %.1e, two-loop %.1e ; max |mine - report one-loop| %.1e' % (worst1, worst2, worstrep))

say('\n=== 3. control and M-c rows (my fit; pole relation at mu = M_t) ===')
rows = []
for (lab, car, sc, n_r, mt_r, mr_r, L_r, g_r, b_r) in REP:
    with R.content(car, sc):
        cfg = E.default_cfg(content=car)
        roots, grid = R.fit_n(cfg, grid=np.linspace(0.0, 3.0, 13))
    if not roots:
        say('  %-5s NO ROOT' % lab); rows.append(dict(label=lab, root=None)); continue
    r = roots[0]
    d = dict(label=lab, n=r['n'], Mt=r['Mt'], mR=r['mR'], Lambda=r['Lambda'], g=r['g'], nroots=len(roots),
             dMt=r['Mt'] - mt_r, dn=r['n'] - n_r, rel_mR=r['mR'] / mr_r - 1, rel_L=r['Lambda'] / L_r - 1, dg=r['g'] - g_r)
    rows.append(d)
    say('  %-5s n* %.5f (rep %.5f, d %+.1e)  M_t %.3f (rep %.3f, d %+.4f)  m_R %.4e (%+.2e)  Lambda %.4e (%+.2e)  '
        'g %.5f (%+.1e)  roots %d' % (lab, r['n'], n_r, d['dn'], r['Mt'], mt_r, d['dMt'], r['mR'], d['rel_mR'],
                                     r['Lambda'], d['rel_L'], r['g'], d['dg'], len(roots)))
ok = all(rw.get('Mt') is not None and abs(rw['dMt']) < 0.01 and abs(rw['dn']) < 2e-4 for rw in rows)
say('\n  all rows reproduced (M_t within 0.01 GeV, n* within 2e-4): %s' % ok)
say('  minimum M_t over the sets: %.3f GeV' % min(rw['Mt'] for rw in rows if rw.get('Mt')))
R.save('ref_01_control_mc.json', dict(tables_ok=ok_tab, coeff_dev=(worst1, worst2, worstrep), rows=rows, all_ok=ok))
say('DONE')
