"""srb_00_control.py -- Test SRB step 0: reproduce Test A (and the secondary model A.5) with the unchanged engine.

EXPECTED OUTCOME (written before the first run):
- Test A central, pole relation read at mu = M_t (30 Oct audit): n* = 1.97100 (+-2e-4), M_t = 181.33 (+-0.03) GeV;
  read at the fixed mu = 172.57 GeV: n* = 1.97854, M_t = 181.74 GeV.  m_R = 3.821e13 GeV, Lambda = 1.222e15 GeV,
  g = 0.5313; lam(m_R) about -0.071; m_nu3^min about 0.070 eV in the engine's normalisation (M_N = f w = 3.9 m_R) and
  about 0.10 eV with the Ua-1 normalisation M_N = sqrt8 M_WR.  Perturbative and PS-bounded.
- Secondary model A.5 (complex bidoublet + (10,1,3) + (6,1,1)): n* about 1.744 (fixed-mu reading), m_R = 5.19e10,
  Lambda = 2.10e16, M_t(fixed) about 190.2 GeV, m_nu3^min about 79 eV.
- V7 (finite gauge thresholds) on Test A shifts M_t by about +0.002 GeV.
Small differences (<1e-3 relative) may come from scipy 1.16 (py 3.11) against the record's scipy 1.18 (py 3.12).
If Test A does not reproduce within 0.05 GeV in M_t, STOP.
Usage: py -3.11 -u srb_00_control.py > srb_00_control_output.txt
"""
import math
import numpy as np
import srb_lib as L
E = L.E
say = L.say
L.provenance(__file__)
rec = {}

say('\n=== Test A central, unchanged engine, pole relation read at mu = M_t ===')
cfg = E.default_cfg()
roots, rows = L.fit_n_sc(cfg, ngrid=np.linspace(0.0, 3.0, 31))
assert len(roots) == 1, 'expected one root'
C = roots[0]
eng, corr = L.mnu_both(C, cfg)
say('CENTRAL (mu = M_t): n* = %.5f  M_t = %.3f  M_h = %.3f  m_R = %.4e  Lambda = %.4e  g = %.5f  lam(m_R) = %+.5f'
    % (C['n'], C['Mt'], C['Mh'], C['mR'], C['Lambda'], C['g'], C['lam_match']))
say('   fixed-mu read-out at this n*: M_t = %.3f, M_h = %.3f' % (C['Mt_fixed'], C['Mh_fixed']))
say('   m_nu3^min engine (M_N = %.3e) = %.4f eV ; Ua-1 normalisation (M_N = %.3e) = %.4f eV'
    % (eng['M_N'], eng['m_nu3_min_eV'], corr['M_N'], corr['m_nu3_min_eV']))
say('   perturbative %s ; PS bounded %s (min lam_h %.4f, min lam_s %.4f, min copos %.4f) ; SM lambda zero crossings %s'
    % (C['perturbative'], C['PS_bounded'], C['PS_min_lam_h'], C['PS_min_lam_s'], C['PS_min_copositivity'],
       ['%.3e' % v for v in C['SM_lambda_zero_crossings_GeV']]))
say('   couplings at Lambda: %s' % {k: round(v, 5) for k, v in C['couplings_at_Lambda'].items()})
say('   couplings at m_R  : %s' % {k: round(v, 5) for k, v in C['couplings_at_matching'].items()})
rec['A_sc'] = dict(n=C['n'], Mt=C['Mt'], Mh=C['Mh'], Mt_fixed=C['Mt_fixed'], mR=C['mR'], Lambda=C['Lambda'], g=C['g'],
                   lam_match=C['lam_match'], mnu_engine=eng['m_nu3_min_eV'], mnu_ua1=corr['m_nu3_min_eV'],
                   MN_engine=eng['M_N'], MN_ua1=corr['M_N'], perturbative=C['perturbative'], bounded=C['PS_bounded'],
                   scan=[dict(n=r['n'], Mh=r['Mh'], Mt=r['Mt'], Mt_fixed=r['Mt_fixed']) for r in rows])

say('\n=== Test A central, fixed-mu reading (the frozen run), via the engine itself ===')
rootsF, _ = E.fit_n(cfg, ngrid=np.linspace(1.5, 2.5, 11), log=lambda *a: None)
F = rootsF[0]
say('FIXED-MU: n* = %.5f  M_t = %.3f  M_h = %.3f  m_nu3^min (engine) = %.4f eV' %
    (F['n'], F['Mt'], F['Mh'], F['neutrino']['m_nu3_min_eV']))
rec['A_fixed'] = dict(n=F['n'], Mt=F['Mt'], Mh=F['Mh'], mnu=F['neutrino']['m_nu3_min_eV'])

say('\n=== V7 (finite gauge thresholds at m_R, engine implementation) ===')
cfg7 = E.default_cfg(v7=True)
r7, _ = L.fit_n_sc(cfg7, bracket=(C['n'] - 0.2, C['n'] + 0.2, C['x']))
say('V7: n* = %.5f  M_t = %.3f  dM_t = %+.4f GeV  m_R = %.4e  Lambda = %.4e' %
    (r7[0]['n'], r7[0]['Mt'], r7[0]['Mt'] - C['Mt'], r7[0]['mR'], r7[0]['Lambda']))
rec['A_V7'] = dict(n=r7[0]['n'], Mt=r7[0]['Mt'], dMt=r7[0]['Mt'] - C['Mt'])

say('\n=== Secondary model A.5 (engine content "general"), both read-outs ===')
cfgS = E.default_cfg(content='general')
rootsS, rowsS = L.fit_n_sc(cfgS, ngrid=np.linspace(0.0, 3.0, 31))
for S in rootsS:
    say('SECONDARY (mu = M_t): n* = %.5f  M_t = %.3f  (fixed-mu %.3f)  m_R = %.4e  Lambda = %.4e  g = %.5f  '
        'm_nu3^min = %.3f eV  perturbative %s  bounded %s' %
        (S['n'], S['Mt'], S['Mt_fixed'], S['mR'], S['Lambda'], S['g'], S['neutrino']['m_nu3_min_eV'],
         S['perturbative'], S['PS_bounded']))
rootsSF, _ = E.fit_n(cfgS, ngrid=np.linspace(1.5, 2.0, 6), log=lambda *a: None)
if rootsSF:
    SF = rootsSF[0]
    say('SECONDARY (fixed mu, the frozen read-out): n* = %.5f  M_t = %.3f  m_R = %.4e  Lambda = %.4e  m_nu3 = %.2f eV' %
        (SF['n'], SF['Mt'], SF['mR'], SF['Lambda'], SF['neutrino']['m_nu3_min_eV']))
    rec['A5_fixed'] = dict(n=SF['n'], Mt=SF['Mt'], mR=SF['mR'], Lambda=SF['Lambda'], mnu=SF['neutrino']['m_nu3_min_eV'])
rec['A5_sc'] = [dict(n=S['n'], Mt=S['Mt'], Mt_fixed=S['Mt_fixed'], mR=S['mR'], Lambda=S['Lambda'], g=S['g'],
                     mnu=S['neutrino']['m_nu3_min_eV']) for S in rootsS]

ok = (abs(C['n'] - 1.97100) < 2e-4 and abs(C['Mt'] - 181.33) < 0.05 and abs(F['Mt'] - 181.74) < 0.05)
say('\nCONTROL: Test A reproduced within tolerance: %s' % ok)
rec['control_pass'] = ok
L.save('srb_00_control.json', rec)
