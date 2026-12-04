"""Test QG-I driver (frozen protocol QG_I_FROZEN.txt). Run from this folder with the system Python 3.11:
    python qg_i_run.py > qg_i_run1_output.txt
Writes qg_i_run1.json. Item labels (K, P, I, a-d, A/B cases) refer to the frozen protocol.
"""
import json
import math
import sys
from fractions import Fraction

import numpy as np
import scipy

import qg_i_common as Q

OUT = {}
FAILED_K = []


def hdr(t):
    print('\n' + '=' * 118)
    print(t)
    print('=' * 118)


def kcheck(name, ok, detail):
    print('  %-4s %-4s %s' % (name, 'PASS' if ok else 'FAIL', detail))
    OUT.setdefault('K', {})[name] = dict(ok=bool(ok), detail=detail)
    if not ok:
        FAILED_K.append(name)


def g(x):
    return '%.4g' % x


# ------------------------------------------------------------------------------------------------------------------
sha = Q.check_freeze()
hdr('Test QG-I, run 1. Frozen prefix sha256 = %s (matches the witness)' % sha)
print('Python %s; numpy %s; scipy %s' % (sys.version.split()[0], np.__version__, scipy.__version__))
OUT['sha256'] = sha
OUT['versions'] = dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__)

bg = Q.Background(x_init=7.0, extend_after_end=math.log(2.0))
print('Background (P1): x_init = 7, total E-frame e-folds to the end = %.3f, x_end = %.6f, H_end = %.6f m, '
      'eps_H(end) = %.12f' % (bg.N_end_total, bg.x_end, bg.H_end, bg.eps_end))
OUT['background'] = dict(N_total=bg.N_end_total, x_end=bg.x_end, H_end_over_m=bg.H_end, eps_end=bg.eps_end)

# ------------------------------------------------------------------------------------------------------------ K1-K7
hdr('VALIDATION CHECKS K1-K7 (a failure stops the run); K8 = P6 calibration')
# K1 ABP eq. 7.3 in exact rationals: N^2 r = 24/(2 + alpha), N^2 n_T = -3/(2 + alpha)
def r_coef(al):
    return Fraction(24) / (2 + al)


def nT_coef(al):
    return Fraction(-3) / (2 + al)


ok1 = (r_coef(Fraction(0)) == 12 and nT_coef(Fraction(0)) == Fraction(-3, 2) and r_coef(Fraction(16)) == Fraction(4, 3)
       and r_coef(Fraction(1)) == 8 and nT_coef(Fraction(1)) == -1
       and all(r_coef(Fraction(a, 7)) / nT_coef(Fraction(a, 7)) == -8 for a in range(0, 200)))
kcheck('K1', ok1, 'N^2 r: alpha->0 %s, alpha=16 %s, alpha=1 %s; N^2 n_T: alpha->0 %s, alpha=1 %s; r/n_T = -8 on 200 alphas'
       % (r_coef(Fraction(0)), r_coef(Fraction(16)), r_coef(Fraction(1)), nT_coef(Fraction(0)), nT_coef(Fraction(1))))

# K2 Starobinsky slow-roll asymptotics
xe_sr = math.log(1.0 + 2.0 / math.sqrt(3.0))


def x_of_Nsr(N):
    lo, hi = xe_sr, 40.0
    f = lambda x: 0.75 * ((math.exp(x) - x) - (math.exp(xe_sr) - xe_sr)) - N
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


k2 = {}
for N in (50, 55, 60, 1e5):
    x = x_of_Nsr(N)
    ns = Q.ns_slowroll(x)
    r = 16.0 * Q.eps_V(x)
    k2[N] = (N * (1.0 - ns), N**2 * r / 12.0)
ok2 = abs(k2[1e5][0] - 2.0) < 1e-3 and abs(k2[1e5][1] - 1.0) < 1e-3
kcheck('K2', ok2, 'N(1-n_s), N^2 r/12 at N = 1e5: %.6f, %.6f; at 50/55/60: %s' % (
    k2[1e5][0], k2[1e5][1], ', '.join('(%.4f, %.4f)' % k2[N] for N in (50, 55, 60))))

# K3 the N rule
Cp = Q.planck_constant(0.674)
hP = Q.solve_history(bg, lambda m: 1e9, k_mpc=0.002)
hG = Q.solve_history(bg, lambda m: 1.4e8, k_mpc=0.002)
ok3 = abs(Cp - 67.0) < 0.5 and abs(hP['N'] - 54.0) < 1.0 and abs(hG['N'] - 53.27) < 1.0
kcheck('K3', ok3, 'constant %.3f (Planck 67); k*=0.002: N(T_RH=1e9) = %.3f (Planck 54), N(1.4e8) = %.3f (GT 53.27); '
       'constant at k*=0.05: %.4f' % (Cp, hP['N'], hG['N'], Q.nrule_constant(0.05)))

# K4 reheating
m_ref = 3.12e13
T_h0 = Q.T_from_gamma(Q.gamma_H(m_ref, 0.0))
T_a = Q.T_from_gamma(Q.gamma_A(m_ref))
ok4 = abs(T_h0 / 4.9e9 - 1.0) < 0.10 and 0.5 < T_a / 1.4e8 < 2.0
kcheck('K4', ok4, 'm = 3.12e13: T_RH(Gamma_H, xi_BD=0) = %.4g (4.9e9); T_RH(Gamma_A) = %.4g (GT 1.4e8); alphas(m/2) = %s'
       % (T_h0, T_a, ', '.join('%.5f' % a for a in Q.alphas_at(m_ref / 2.0))))

# K5 T_max
c = Q.c_tmax()
tm = Q.T_max(1e12, 8.4e12) / Q.M_R
ok5 = abs(c - 0.449) < 0.001 and abs(tm - 0.67) < 0.01
kcheck('K5', ok5, 'c = %.5f; T_max(1e12, 8.4e12) = %.4f m_R' % (c, tm))

# K6 GW tolerance
tol_mu, M_s = Q.gw_tolerance()
ok6 = abs(tol_mu / 4.976e-4 - 1.0) < 1e-3 and abs(M_s / 7.18e13 - 1.0) < 5e-3
kcheck('K6', ok6, 'tol = 2 B rho*^2/e = %.5e mu0^2 (r4b 4.976e-4); M_s = %.5e GeV' % (tol_mu, M_s))

# K7 background and frames
H_init = bg.H[0]
sel = (bg.N_J >= 50.0) & (bg.N_J <= 60.0)
dev3 = np.max(np.abs(bg.H_J[sel] / np.sqrt(bg.N_J[sel] / 3.0) - 1.0))
dev4 = np.max(np.abs(bg.R_J[sel] / (12.0 * bg.H_J[sel]**2) - 1.0))
ok7 = abs(H_init / 0.5 - 1.0) < 2e-3 and abs(bg.eps_end - 1.0) < 1e-8 and dev3 < 0.10 and dev4 < 0.05
kcheck('K7', ok7, '(i) H_E(x=7)/(m/2) = %.6f; (ii) eps_H(end) - 1 = %.2e; (iii) max|H_J/(m sqrt(N_J/3)) - 1| = %.4f '
       'on N_J in [50, 60] (%d points); (iv) max|R_J/(12 H_J^2) - 1| = %.4f'
       % (H_init / 0.5, bg.eps_end - 1.0, dev3, int(sel.sum()), dev4))

if FAILED_K:
    print('\nBROKEN: validation check(s) %s failed; the run stops here (frozen rule).' % FAILED_K)
    OUT['verdict'] = 'BROKEN'
    json.dump(OUT, open('qg_i_run1.json', 'w'), indent=1, default=float)
    sys.exit(1)

# K8 = P6 calibration
dP = Q.DATA['P-ACT-LB-BK18']
s60 = Q.statistic(1 - 2 / 60, 12 / 60**2, *dP)['s']
s50 = Q.statistic(1 - 2 / 50, 12 / 50**2, *dP)['s']
CALIBRATED = (1.5 <= s60 <= 2.5) and (s50 > 2.0)
print('  K8   %s Starobinsky on P5 (P-ACT-LB-BK18): s(N=60) = %.3f (needs [1.5, 2.5]), s(N=50) = %.3f (needs > 2)'
      % ('PASS' if CALIBRATED else 'FAIL -> labels UNCALIBRATED', s60, s50))
OUT['K8'] = dict(s60=s60, s50=s50, calibrated=CALIBRATED)

# ------------------------------------------------------------------------------------------------------------ cases
hdr('CASES B (bidoublet xi; agravity xi = -xi_BD): reheating, the N rule (P3) and the predictions (P4)')
CASES = []


def add_case(name, xi_bd, T_of_m, note):
    h = Q.solve_history(bg, T_of_m)
    h.update(name=name, xi_bd=xi_bd, xi_ag=(-xi_bd if xi_bd is not None else None), note=note)
    CASES.append(h)
    return h


def T_case(xi_bd, with_N=False, anomaly_norm=1536.0):
    def f(m):
        G = Q.gamma_H(m, xi_bd) + Q.gamma_A(m, anomaly_norm) + (Q.gamma_N_opt(m) if with_N else 0.0)
        return Q.T_from_gamma(G)
    return f


add_case('B1a', 1.0 / 6.0, T_case(1.0 / 6.0), 'record conformal; anomaly only (no accessible N)')
add_case('B1b', 1.0 / 6.0, T_case(1.0 / 6.0, with_N=True), 'record conformal; + one Majorana N at M^2 = m^2/10')
add_case('B2', 0.1, T_case(0.1), 'Higgs window lower end (agravity -0.1)')
add_case('B3', 1.7, T_case(1.7), 'Higgs window upper end (agravity -1.7)')
add_case('B4', 0.0, T_case(0.0), 'minimal (agravity 0)')
for nm, Tt in (('B5', 1e12), ('B6', Q.T_G)):
    h = Q.solve_history(bg, lambda m, Tt=Tt: Tt)
    unit = h['m']**3 / (48.0 * math.pi * Q.MBAR**2)
    s = math.sqrt((Q.gamma_from_T(Tt) - Q.gamma_A(h['m'])) / unit)
    for sign, xi_bd in (('+', (1.0 - s) / 6.0), ('-', (1.0 + s) / 6.0)):
        hh = dict(h)
        hh.update(name=nm + ('ag+' if -xi_bd > 0 else 'ag-'), xi_bd=xi_bd, xi_ag=-xi_bd,
                  note='T_RH = %.4g target; |1 - 6 xi_BD| = %.2f' % (Tt, s))
        CASES.append(hh)

# V-GT (anomaly 768 pi^3) for every case
for h in CASES:
    if h['name'].startswith('B5') or h['name'].startswith('B6'):
        h['N_VGT'] = h['N']          # T_RH is the target: unchanged
    else:
        xi_bd = h['xi_bd']
        withN = h['name'] == 'B1b'
        h['N_VGT'] = Q.solve_history(bg, T_case(xi_bd, with_N=withN, anomaly_norm=768.0))['N']

print('%-7s %-8s %-8s %-11s %-8s %-10s %-9s %-9s %-10s %-10s %-10s %-9s' % (
    'case', 'xi_ag', 'xi_BD', 'T_RH(GeV)', 'N_*', 'm (GeV)', 'n_s', 'r(ABP)', 'n_T', 'r(Staro)', 'n_s(SR)', 'N(V-GT)'))
for h in CASES:
    p = Q.abp(h['N'], 1.0)
    h.update(n_s=p['n_s'], r=p['r'], n_T=p['n_T'], r_staro=12.0 / h['N']**2, ns_sr=Q.ns_slowroll(h['x']))
    print('%-7s %-8.4g %-8.4g %-11.4g %-8.4f %-10.4g %-9.5f %-9.3e %-10.3e %-10.3e %-10.5f %-9.4f' % (
        h['name'], h['xi_ag'], h['xi_bd'], h['T_RH'], h['N'], h['m'], h['n_s'], h['r'], h['n_T'], h['r_staro'],
        h['ns_sr'], h['N_VGT']))
    print('        %s; H_E(N*) = %.4g, H_J(N*) = %.4g, Omega*^2 = %.3f, H_end = %.4g GeV; iterations %d' % (
        h['note'], h['H_E'], h['H_J'], h['Omega']**2, h['H_end'], h['iterations']))

# ------------------------------------------------------------------------------------------------------------- data
hdr('DATA (P5): s and labels; P-ACT-LB-BK18 decides, CMB-SPA reported%s' % ('' if CALIBRATED else ' [UNCALIBRATED]'))
for h in CASES:
    res = {}
    for key, (mean, sig, sr) in Q.DATA.items():
        st = Q.statistic(h['n_s'], h['r'], mean, sig, sr)
        st['label'] = Q.label_from_s(st['s'])
        st['pull1D'] = (mean - h['n_s']) / sig
        res[key] = st
    mean, sig, sr = Q.DATA['P-ACT-LB-BK18']
    variants = {
        'abstract': res['P-ACT-LB-BK18 (abstract rounding)']['s'],
        'rho+0.3': Q.statistic(h['n_s'], h['r'], mean, sig, sr, rho=0.3)['s'],
        'rho-0.3': Q.statistic(h['n_s'], h['r'], mean, sig, sr, rho=-0.3)['s'],
        'V-GT': Q.statistic(1 - 2 / h['N_VGT'], 8 / h['N_VGT']**2, mean, sig, sr)['s'],
    }
    s0 = res['P-ACT-LB-BK18']['s']
    shift = max(abs(v - s0) for v in variants.values())
    near = min(abs(s0 - 2.0), abs(s0 - 3.0)) < shift
    h['data'] = res
    h['variants_s'] = variants
    h['near_boundary'] = near
    h['label'] = res['P-ACT-LB-BK18']['label'] + (' (near the boundary)' if near else '') + (
        '' if CALIBRATED else ' [UNCALIBRATED]')
    print('%-7s n_s %.5f r %.3e | P-ACT-LB-BK18: dchi2 %.3f, 1-CL %.3e, s %.3f -> %s | CMB-SPA: s %.3f -> %s'
          % (h['name'], h['n_s'], h['r'], res['P-ACT-LB-BK18']['dchi2'], res['P-ACT-LB-BK18']['one_minus_CL'], s0,
             h['label'], res['CMB-SPA (+BK18 r)']['s'], res['CMB-SPA (+BK18 r)']['label']))
    print('        variants s: %s; largest shift %.3f; naive 1D pulls: P-ACT-LB %.2f, CMB-SPA %.2f'
          % (', '.join('%s %.3f' % kv for kv in variants.items()), shift, res['P-ACT-LB-BK18']['pull1D'],
             res['CMB-SPA (+BK18 r)']['pull1D']))
head = max((h for h in CASES if h['name'] in ('B1a', 'B1b')), key=lambda h: h['N'])
print('\nHEADLINE DATA LABEL (P5: B1 at the bracket end with the larger N_*, %s, N_* = %.3f): P-ACT-LB-BK18 %s '
      '(s = %.3f); CMB-SPA %s (s = %.3f)' % (head['name'], head['N'], head['label'], head['data']['P-ACT-LB-BK18']['s'],
                                            head['data']['CMB-SPA (+BK18 r)']['label'],
                                            head['data']['CMB-SPA (+BK18 r)']['s']))
OUT['headline_data'] = dict(case=head['name'], N=head['N'], n_s=head['n_s'], r=head['r'], n_T=head['n_T'],
                            label=head['label'], s=head['data']['P-ACT-LB-BK18']['s'],
                            CMB_SPA=head['data']['CMB-SPA (+BK18 r)'])

# ------------------------------------------------------------------------------------------------------- check (a)
hdr('CHECK (a): PS through inflation. A1 (xi_H = -1/6, conformal) per B case; A2, A3 OUT-OF-SCOPE')
tol_GeV2 = tol_mu * Q.MU0**2
band = Q.gw_band_tolerances()
tol_max_mu = max(band.values())
k_max = max(band, key=band.get)
print('tol(kappa_ref, T2) = %.4e mu0^2 = %.4e GeV^2 (m < %.4g GeV); M_s = %.4g GeV; T2 band D7 points: %s'
      % (tol_mu, tol_GeV2, math.sqrt(tol_GeV2), M_s, ', '.join('%.6g: %.3e' % kv for kv in band.items())))
print('largest band tolerance %.4e mu0^2 at kappa = %.6g' % (tol_max_mu, k_max))
OUT['a_inputs'] = dict(tol_mu0sq=tol_mu, tol_GeV2=tol_GeV2, M_s=M_s, band=band, tol_max=tol_max_mu, kappa_max=k_max)
order = np.argsort(bg.N)
Ns_tab = bg.N[order]
RJ_tab = bg.R_J[order]
for h in CASES:
    m2 = h['m']**2

    def X_J(N, tol=tol_GeV2):
        return float(np.interp(N, Ns_tab, RJ_tab)) * m2 / 6.0 / tol

    XJs = X_J(h['N'])
    XJ10 = X_J(h['N'] + 10.0)
    XJend = (3.0 * (math.exp(bg.x_end) - 1.0)) * m2 / 6.0 / tol_GeV2
    # N at which X_J = 1 (X_J increases with N)
    XJ_arr = RJ_tab * m2 / 6.0 / tol_GeV2
    N_one = float(np.interp(1.0, XJ_arr, Ns_tab)) if XJ_arr[0] < 1.0 < XJ_arr[-1] else None
    XJ_band = XJs * tol_mu / tol_max_mu
    XJ_arr_b = XJ_arr * tol_mu / tol_max_mu
    N_one_band = float(np.interp(1.0, XJ_arr_b, Ns_tab)) if XJ_arr_b[0] < 1.0 < XJ_arr_b[-1] else None
    tcs = h['H_J'] / (M_s / 2.0)
    XE = 2.0 * h['H_E']**2 / tol_GeV2
    tcsE = h['H_E'] / (M_s / 2.0)
    if XJ10 < 0.64:
        lab = 'PASS'
    elif XJs > 1.55:
        lab = 'FAIL'
    else:
        lab = 'MARGINAL'
    labE = 'PASS' if 2.0 * (h['H_E']**2) / tol_GeV2 < 0.64 else ('FAIL' if XE > 1.55 else 'MARGINAL')
    xi_crit = tol_GeV2 / (float(np.interp(h['N'], Ns_tab, RJ_tab)) * m2)
    h['a'] = dict(A1=lab, X_J=XJs, X_J_plus10=XJ10, X_J_end=XJend, N_at_XJ_1=N_one, X_J_bandmax=XJ_band,
                  N_at_XJ_1_bandmax=N_one_band, TCS_HJ_over_Ms2=tcs, VE_X_E=XE, VE_label=labE, VE_HE_over_Ms2=tcsE,
                  A2='OUT-OF-SCOPE', A2_xi_bd_crit=xi_crit, A3='OUT-OF-SCOPE')
    print('%-7s A1 %-8s X_J(N*) = %.2f, X_J(N*+10) = %.2f, X_J(end) = %.3f, N(X_J=1) = %s; band max: X_J(N*) = %.3f, '
          'N(X_J=1) = %s' % (h['name'], lab, XJs, XJ10, XJend, ('%.2f' % N_one) if N_one is not None else 'none',
                             XJ_band, ('%.2f' % N_one_band) if N_one_band is not None else 'none'))
    print('        TCS H_J/(M_s/2) = %.3f; V-E (scoping): X_E = 2 H_E^2/tol = %.3f (%s), H_E/(M_s/2) = %.3f; '
          'A2 xi_BD,crit = tol/R_J(N*) = %.3e (agravity %.3e)' % (tcs, XE, labE, tcsE, xi_crit, -xi_crit))

# ----------------------------------------------------------------------------------------------------- (b), (c), (d)
hdr('CHECKS (b) reheating vs the record histories, (c) no restoration, (d) Higgs window; per B case')
ext = bg.extend
sel148 = ext['N_after'] <= math.log(1.48)
Om_148 = float(np.interp(math.log(1.48), ext['N_after'], np.exp(ext['x'] / 2.0)))
Om_max = float(np.max(np.exp(ext['x'] / 2.0)))
Om_min = float(np.min(np.exp(ext['x'] / 2.0)))
print('matter-frame factor (c, sensitivity): Omega at a = 1.48 a_end = %.4f; Omega range over a in [a_end, 2 a_end] = '
      '[%.4f, %.4f]' % (Om_148, Om_min, Om_max))
OUT['c_matter_frame'] = dict(Omega_at_1p48=Om_148, Omega_min=Om_min, Omega_max=Om_max)
for h in CASES:
    T = h['T_RH']
    if Q.H2_BAND[0] <= T <= Q.H2_BAND[1]:
        b = 'MATCHES-H2'
    elif T >= Q.T_G / 1.4:
        b = 'MATCHES-H1'
    else:
        b = 'UNTESTED'
    Tm = Q.T_max(T, h['H_end'])
    cc = 'PASS' if Tm < Q.M_R else 'FAIL'
    d = 'PASS' if Q.XI_BD_WINDOW[0] <= h['xi_bd'] <= Q.XI_BD_WINDOW[1] else 'FAIL'
    h['b'], h['c'], h['d'] = b, cc, d
    h['T_max'] = Tm
    print('%-7s T_RH %.4g GeV -> (b) %-10s | T_max %.4g GeV = %.3f m_R -> (c) %s | xi_BD %.4g -> (d) %s'
          % (h['name'], T, b, Tm, Tm / Q.M_R, cc, h['xi_bd'], d))

# ---------------------------------------------------------------------------------------------------------- verdict
hdr('VERDICT (frozen rule over all pairs (A_i, B_j))')
pairs = []
for A in ('A1', 'A2', 'A3'):
    for h in CASES:
        oa = h['a']['A1'] if A == 'A1' else 'OUT-OF-SCOPE'
        outs = dict(a=oa, b=h['b'], c=h['c'], d=h['d'])
        has_fail = any(v == 'FAIL' for v in outs.values())
        oos = outs['a'] == 'OUT-OF-SCOPE'
        pairs.append(dict(A=A, B=h['name'], outcomes=outs, fail=has_fail, oos=oos))
alive = [p for p in pairs if not p['fail'] and not p['oos']]
needs = [p for p in pairs if not p['fail'] and p['oos']]
if alive:
    verdict = 'ALIVE'
    qual = alive
elif needs:
    verdict = 'NEEDS-D5-EXTENSION'
    qual = needs
else:
    verdict = 'DEAD'
    qual = []
for p in pairs:
    print('  (%s, %-6s) a %-12s b %-10s c %-4s d %-4s %s' % (p['A'], p['B'], p['outcomes']['a'], p['outcomes']['b'],
                                                          p['outcomes']['c'], p['outcomes']['d'],
                                                          '<- qualifies' if p in qual else ''))
conds = sorted({'%s %s' % (k, v) for p in qual for k, v in p['outcomes'].items()
                if v in ('MARGINAL', 'UNTESTED', 'OUT-OF-SCOPE')})
print('\nVERDICT: %s; qualifying pairs: %s; open conditions: %s' % (
    verdict, ', '.join('(%s, %s)' % (p['A'], p['B']) for p in qual) or 'none', '; '.join(conds) or 'none'))
print('Data label (registered with the verdict, not part of it): P-ACT-LB-BK18 %s; CMB-SPA %s' % (
    head['label'], head['data']['CMB-SPA (+BK18 r)']['label']))
OUT['verdict'] = verdict
OUT['qualifying_pairs'] = [(p['A'], p['B']) for p in qual]
OUT['conditions'] = conds
OUT['pairs'] = pairs
OUT['cases'] = CASES
json.dump(OUT, open('qg_i_run1.json', 'w'), indent=1, default=float)
print('\nwrote qg_i_run1.json')
