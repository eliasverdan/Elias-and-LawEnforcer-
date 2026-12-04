"""srb_01_mc.py -- Test SRB, mechanism M-c (Q1): the declared multiplets F3-F7 added between m_R and Lambda.

Model: Test A's reduced model and spectral relations at Lambda (unchanged engine), with extra complex scalar multiplets
in the PS-phase gauge running (one- and two-loop gauge coefficients from the engine's own ps_gauge_coeffs); all heavy
states removed at m_R (tree matching).  The added multiplets enter the gauge running only: their quartics and portals
are not fixed by the record and are not tracked (zero), and the (15,2,2)'s Yukawa couplings are not tracked (the
light-Higgs share of them is Test A's n; see M-b).  For each content (m_R, Lambda, g) are re-fitted from the gauge data
at every n, n is fitted to M_h = 125.20 GeV with the pole relation read at mu = M_t, and M_t is predicted.
Carrier: composite (4bar,1,2) [engine name 'composite', s-sector of Test A] or the linear (10,1,3) [engine name
'general', s-sector of A.5], selected by the content.

Contents (engine complex-multiplet notation; real multiplets have multiplicity 1/2):
  A0   F1+F2 (Test A)                                     control
  +F3  (15,2,2) ; +F4 (10,1,3) ; +F5 (10,3,1) ; +F6 (1,1,3)_R+(1,3,1)_R ; +F7 (6,1,1)    singly, composite carrier
  (ii) F1+F2+F3+F5+F6                                     protocol full set (ii)
  (i)  F1+F3+F4+F5, (10,1,3) carrier                      protocol full set (i): the record's model (SEL F3)
  (i') F1+F3+F4+F5+F7, (10,1,3) carrier                   = secondary model + partner + (15,2,2), as the brief words it
  X1   F1+F2+F3+(4,2,1)+F6                                extra (not a protocol set): composite carrier with its own
                                                          parity partner (Test M's LRT) and the (15,2,2)
  X2   F1+F2+F3+F4+F5+F6+F7                               extra: everything at once, composite carrier
  X3   F1+F4, (10,1,3) carrier                            extra: the linear carrier alone

EXPECTED OUTCOME (written before the first run):
- every content raises M_t^pred above Test A's 181.33 GeV, except possibly the contents that shorten the PS range
  (those with (10,3,1) and no (10,1,3): +F5, (ii)), where the sign is not obvious; the record model (i) gives M_t
  near 190 GeV or more (g(Lambda) about 0.57);
- no content comes within 3 GeV of 172.57 GeV (so Delta_th is not needed);
- contents with a (10,1,3) and no (10,3,1) lower m_R to about 1e11 GeV and give m_nu3^min far above 0.20 eV;
  LR-symmetric contents (i), (i') give m_R near 4.4e13 GeV;
- perturbativity holds to Lambda in all contents (g(Lambda) < 0.6); boundedness as in Test A.
Usage: py -3.11 -u srb_01_mc.py > srb_01_mc_output.txt
"""
import math
import numpy as np
import srb_lib as L
E = L.E
say = L.say
L.provenance(__file__)

F1 = [('1', '2', '2', 1)]
F2 = [('4', '1', '2', 1)]
F3 = [('15', '2', '2', 1)]
F4 = [('10', '1', '3', 1)]
F5 = [('10', '3', '1', 1)]
F6 = [('1', '1', '3', 0.5), ('1', '3', '1', 0.5)]
F7 = [('6', '1', '1', 1)]
P421 = [('4', '2', '1', 1)]
CONF = [
    ('A0', 'composite', F1 + F2, 'Test A content (control)'),
    ('+F3', 'composite', F1 + F2 + F3, 'Test A + (15,2,2)'),
    ('+F4', 'composite', F1 + F2 + F4, 'Test A + (10,1,3) (composite carrier kept)'),
    ('+F5', 'composite', F1 + F2 + F5, 'Test A + (10,3,1)'),
    ('+F6', 'composite', F1 + F2 + F6, 'Test A + real triplets (1,1,3)+(1,3,1)'),
    ('+F7', 'composite', F1 + F2 + F7, 'Test A + (6,1,1)'),
    ('(ii)', 'composite', F1 + F2 + F3 + F5 + F6, 'protocol set (ii): Test A + F3 + F5 + F6'),
    ('(i)', 'general', F1 + F3 + F4 + F5, "protocol set (i): record model F1+F3+F4+F5, (10,1,3) carrier"),
    ("(i')", 'general', F1 + F3 + F4 + F5 + F7, "F1+F3+F4+F5+F7 = secondary + partner + (15,2,2)"),
    ('X1', 'composite', F1 + F2 + F3 + P421 + F6, 'extra: composite carrier + its (4,2,1) partner + F3 + F6'),
    ('X2', 'composite', F1 + F2 + F3 + F4 + F5 + F6 + F7, 'extra: all declared multiplets, composite carrier'),
    ('X3', 'general', F1 + F4, 'extra: (10,1,3) carrier alone'),
]
rec = {}
summary = []
for (lab, carrier, scal, desc) in CONF:
    say('\n' + '=' * 110)
    say('%s : %s ; carrier %s ; scalars %s' % (lab, desc, carrier, scal))
    with L.swap(carrier, scal) as Cn:
        say('   one-loop b = %s ; two-loop b_ab = %s' % (np.round(Cn['b'], 5).tolist(), np.round(Cn['bab'], 4).tolist()))
        cfg = E.default_cfg(content=carrier)
        try:
            roots, rows = L.fit_n_sc(cfg, ngrid=np.linspace(0.0, 3.0, 31))
        except Exception as ex:
            say('   FIT FAILED: %s' % ex)
            rec[lab] = dict(desc=desc, error=str(ex)); summary.append((lab, None)); continue
        entry = dict(desc=desc, carrier=carrier, scalars=scal, b=Cn['b'], bab=Cn['bab'],
                     scan=[dict(n=r['n'], Mh=r['Mh'], Mt=r['Mt'], Mt_fixed=r['Mt_fixed'], mR=r['mR'], Lambda=r['Lambda'],
                                g=r['g'], lam_match=r['lam_match']) for r in rows])
        if not roots:
            mts = [r['Mt'] for r in rows]; mhs = [r['Mh'] for r in rows]
            say('   NO ROOT n* in [0,3]: M_h range [%.2f, %.2f], M_t range [%.2f, %.2f]' % (min(mhs), max(mhs), min(mts), max(mts)))
            entry['root'] = None
            rec[lab] = entry; summary.append((lab, None)); continue
        for k, r in enumerate(roots):
            eng, corr = L.mnu_both(r, cfg)
            sp = r['spectrum']
            say('   ROOT %d: n* = %.5f  M_t = %.3f GeV (fixed-mu %.3f)  dM_t vs A = %+.3f  M_h = %.3f' %
                (k, r['n'], r['Mt'], r['Mt_fixed'], r['Mt'] - 181.331, r['Mh']))
            say('           m_R = %.4e  Lambda = %.4e  Lambda/m_R = %.2f  g = %.5f  lam(m_R) = %+.5f' %
                (r['mR'], r['Lambda'], r['Lambda'] / r['mR'], r['g'], r['lam_match']))
            say('           at Lambda: %s' % {k2: round(v, 4) for k2, v in r['couplings_at_Lambda'].items()})
            say('           at m_R   : %s' % {k2: round(v, 4) for k2, v in r['couplings_at_matching'].items()})
            say('           m_nu3^min = %.4g eV (engine M_N = %.3e) ; Ua-1 normalisation %.4g eV (M_N = %.3e)' %
                (eng['m_nu3_min_eV'], eng['M_N'], corr['m_nu3_min_eV'], corr['M_N']))
            say('           perturbative %s (max|lam| PS %.3f, max y PS %.3f, max g PS %.3f) ; PS bounded %s (min lam_h %.4f, '
                'min lam_s %.4f, min copos %.4f) ; SM lambda zeros %s' %
                (r['perturbative'], r['PS_max_abs_lambda'], r['PS_max_yukawa'], r['PS_max_gauge'], r['PS_bounded'],
                 r['PS_min_lam_h'], r['PS_min_lam_s'], r['PS_min_copositivity'],
                 ['%.2e' % v for v in r['SM_lambda_zero_crossings_GeV']]))
            say('           heavy spectrum: M_WR %.3e  M_X %.3e  M_Zp %.3e  M_s %.3e  M_N(engine) %.3e' %
                (sp['M_WR'], sp['M_X'], sp['M_Zp'], sp['M_s'], sp['M_N']))
            entry.setdefault('roots', []).append(dict(
                n=r['n'], Mt=r['Mt'], Mt_fixed=r['Mt_fixed'], Mh=r['Mh'], mR=r['mR'], Lambda=r['Lambda'], g=r['g'],
                lam_match=r['lam_match'], mnu_engine=eng['m_nu3_min_eV'], mnu_ua1=corr['m_nu3_min_eV'],
                MN_engine=eng['M_N'], MN_ua1=corr['M_N'], perturbative=r['perturbative'], bounded=r['PS_bounded'],
                PS_max_abs_lambda=r['PS_max_abs_lambda'], PS_max_gauge=r['PS_max_gauge'],
                couplings_at_Lambda=r['couplings_at_Lambda'], couplings_at_matching=r['couplings_at_matching'],
                SM_zeros=r['SM_lambda_zero_crossings_GeV'], spectrum=sp))
        r0 = roots[0]
        if abs(r0['Mt'] - 172.57) <= 3.0:
            say('   within 3 GeV: computing Delta_th (V1-V6)')
            var, dth = L.variants(dict(content=carrier), r0['n'], r0['Mt'])
            entry['variants'] = var; entry['Delta_th'] = dth
            say('   Delta_th(M_t) = %.3f GeV ; bound 2x0.29 + Delta_th = %.3f ; deviation %.3f' %
                (dth, 0.58 + dth, abs(r0['Mt'] - 172.57)))
        rec[lab] = entry
        summary.append((lab, r0))
    L.save('srb_01_mc.json', rec)

say('\n' + '=' * 110)
say('SUMMARY M-c (pole relation at mu = M_t; Test A = 181.331 GeV; target 172.57 GeV)')
say('%-6s %9s %9s %9s %11s %11s %8s %10s %10s %6s %6s' %
    ('set', 'n*', 'M_t', 'dM_t(A)', 'm_R', 'Lambda', 'g', 'mnu(eng)', 'mnu(Ua1)', 'pert', 'bnd'))
for (lab, r) in summary:
    if r is None:
        say('%-6s  no root / failed' % lab); continue
    e = rec[lab]['roots'][0]
    say('%-6s %9.5f %9.3f %+9.3f %11.4e %11.4e %8.5f %10.4g %10.4g %6s %6s' %
        (lab, e['n'], e['Mt'], e['Mt'] - 181.331, e['mR'], e['Lambda'], e['g'], e['mnu_engine'], e['mnu_ua1'],
         e['perturbative'], e['bounded']))
L.save('srb_01_mc.json', rec)
