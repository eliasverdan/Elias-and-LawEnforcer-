"""Test QG-I, post-run sensitivities (written after run 1; nothing here changes a frozen label or the verdict).

S1  The data statistic with the first-order slow-roll n_s(x_*) in place of ABP's 1 - 2/N (the O(1/N^2) terms).
S2  The N_* at which P5's P-ACT-LB-BK18 label would change (s = 3 and s = 2, with r = 8/N^2), and the T_RH that the N rule
    would need for it (N_* moves by (1/3) ln T_RH at fixed m, P3).
S3  Check (a)'s ratio between the matter-frame and the scoping's comparison, X_J/X_E = (R_J/6)/(2 H_E^2), per case.
Run: python qg_i_postrun_sensitivity.py > qg_i_postrun_sensitivity_output.txt (reads qg_i_run1.json).
"""
import json
import math

import qg_i_common as Q

Q.check_freeze()
d = json.load(open('qg_i_run1.json'))
mean, sig, sr = Q.DATA['P-ACT-LB-BK18']
print('S1. s on P-ACT-LB-BK18 with the first-order slow-roll n_s(x_*) (r = 8/N^2 kept)')
for h in d['cases']:
    st = Q.statistic(h['ns_sr'], h['r'], mean, sig, sr)
    print('   %-7s N_* %.3f  n_s(ABP) %.5f s %.3f | n_s(SR) %.5f s %.3f -> %s' % (
        h['name'], h['N'], h['n_s'], h['data']['P-ACT-LB-BK18']['s'], h['ns_sr'], st['s'], Q.label_from_s(st['s'])))


def s_of_N(N):
    return Q.statistic(1.0 - 2.0 / N, 8.0 / N**2, mean, sig, sr)['s']


def N_at(target):
    lo, hi = 40.0, 80.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if s_of_N(mid) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


print('\nS2. N_* at which the P-ACT-LB-BK18 label changes (r = 8/N^2), and the T_RH the N rule would need')
ref = [h for h in d['cases'] if h['name'] == 'B1a'][0]
for target, what in ((3.0, 'EXCLUDED -> TENSION'), (2.0, 'TENSION -> CONSISTENT')):
    Nt = N_at(target)
    T_need = ref['T_RH'] * math.exp(3.0 * (Nt - ref['N']))       # fixed-m estimate, dN = (1/3) dln T_RH
    print('   s = %.0f (%s) at N_* = %.3f; from B1a (N_* %.3f, T_RH %.3g GeV) that needs T_RH ~ %.2g GeV' % (
        target, what, Nt, ref['N'], ref['T_RH'], T_need))
print('   (for comparison: m_R = %.3g GeV; T_g = %.4g GeV; the Higgs window caps T_RH at B3 = %.3g GeV)' % (
    Q.M_R, Q.T_G, [h for h in d['cases'] if h['name'] == 'B3'][0]['T_RH']))

print('\nS3. Check (a): matter frame against the scoping comparison, X_J/X_E = (R_J/6)/(2 H_E^2) at N_*')
for h in d['cases']:
    print('   %-7s X_J %.2f  X_E %.3f  ratio %.2f  Omega*^2 %.2f' % (
        h['name'], h['a']['X_J'], h['a']['VE_X_E'], h['a']['X_J'] / h['a']['VE_X_E'], h['Omega']**2))
