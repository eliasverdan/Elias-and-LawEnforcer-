"""Dev unit test (not a DIP run): engine wrappers of dip_common against the drafting values of sec. 0.4 / K1 / K7.
Writes nothing outside this folder (no startup(), no results/ access except reading the frozen JSON records)."""
import sys, pathlib, time, math
SCRIPTS = pathlib.Path(__file__).resolve().parents[3] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import dip_common as C  # noqa: E402  (imports pt_engine first)
import numpy as np  # noqa: E402

t0 = time.time()
k0 = C.k0_check(print)
print('K0 pass:', k0['pass'])

pt = C.sm_point()
print('primary: m_R = %.6e (jl_fits 4.51803e13, rel %.1e) g2 = %.6f (rel to 0.540744 %.1e) g3 = %.6f yt = %.5f lam = %.5f'
      % (pt['mR'], pt['mR'] / 4.51803e13 - 1, pt['g2'], pt['g2'] / 0.540744 - 1, pt['g3'], pt['yt'], pt['lam']))
lr = C.read_lr_record()
print('jl_fits LR|central full precision:', lr, ' rel m_R %.2e, rel gR %.2e' % (pt['mR'] / lr['mR'] - 1, pt['gR'] / lr['gR'] - 1))
print('eta_MZ = %.5f (0.7674) eta_Mt = %.5f (0.7821) s = %.5f (0.9045)' % (pt['eta_MZ'], pt['eta_Mt'], pt['s']))
print('lambda profile:', {k: v for k, v in pt['lambda_profile'].items() if k != 'crossings_GeV'}, pt['lambda_profile']['crossings_GeV'])
p7 = C.sm_point(v7=True)
print('V7: m_R = %.5e (4.6182e13) g4 = %.5f gR = %.5f info = %s' % (p7['mR'], p7['g4'], p7['gR'], p7['info']))
for lab, kw in C.SM_U_POINTS:
    p = C.sm_point(**kw)
    print('  U %-18s m_R = %.5e g2 = %.6f g3 = %.6f yt = %.5f eta_MZ = %.5f eta_Mt = %.5f s = %.5f g4=%.5f gR=%.5f'
          % (lab, p['mR'], p['g2'], p['g3'], p['yt'], p['eta_MZ'], p['eta_Mt'], p['s'], p['g4'], p['gR']))
b, bab = C.E.ps_gauge_coeffs(C.E.FERMIONS_PS, C.MENU_LR)
print('b(MENU-LR) =', b, 'max dev from (4/3, 26/3, 26/3):', np.max(np.abs(b - np.array([4 / 3, 26 / 3, 26 / 3]))))
for loops in (1, 2):
    r = C.ps_run(C.MENU_LR, pt['mR'], pt['g4'], pt['gL'], pt['gR'], pt['yt'], loops=loops)
    print('MENU-LR %d loop: Lambda = %.5e g(L) = %.5f gmax = %.5f unified=%s blowup=%s at_Lambda=%s'
          % (loops, r['Lambda'], r['g_Lambda'], r['gmax'], r['unified'], r['blowup'], r['at_Lambda']))
    if loops == 2:
        ps2 = r
an = C.lambda_one_loop_analytic(C.MENU_LR, pt['mR'], pt['g4'], pt['gL'])
an2 = C.lambda_one_loop_analytic(C.TESTLR_CONTENT, pt['mR'], pt['g4'], pt['gL'])
print('one-loop analytic: MENU-LR Lambda = %.5e g = %.5f ; Test LR content Lambda = %.5e g = %.5f' % (an['Lambda'], an['g'], an2['Lambda'], an2['g']))
lv1 = C.read_lr_record('LR|V1 (PS gauge one loop)')
print('jl_fits LR|V1 Lambda = %.5e ; Test LR content rel diff = %.3e' % (lv1['Lambda'], an2['Lambda'] / lv1['Lambda'] - 1))
for nm in ('MIN-LR', 'COMP-LR', 'V-M3'):
    r = C.ps_run(C.CONTENTS[nm], pt['mR'], pt['g4'], pt['gL'], pt['gR'], pt['yt'])
    print('%-8s 2 loop: b = %s Lambda = %s g(L) = %s gmax = %.4f' % (nm, np.round(r['b'], 4), r['Lambda'], r['g_Lambda'], r['gmax']))
for cf, ceil, exp in ((8.5, C.F_CEIL, 1.5882), (4.0, C.F_CEIL, 2.1275), (8.5, C.F_CEIL_2PI, 1.4723)):
    fm = C.f_max(ps2, cf, ceil)
    print('f_max cf=%.1f ceil=%.4f: %.5f (drafting %.4f) backward %.5f monotone %s' % (cf, ceil, fm['f_max'], exp, fm['f_max_backward'], fm['monotone']))
w = C.carrier_w(pt['mR'], pt['gR'], 'M2')
print('w(M2) = %.5e (1.18156e14) cap = %.5e (1.8765e14) sin2w = %.5f (0.3840)' % (w, 1.5882 * w, C.sin2w_mR(pt['g4'], pt['gL'], pt['gR'])))
A = C.read_pt_A_central()
print('K2: m = %.7f eV (0.070656) from %s ; with protocol copies: %.7f' % (C.seesaw_arith(A['y_nu_MN'], A['M_N'], A['eta_W']), A,
      C.seesaw_arith(0.689579, 1.484469e14, 0.727671)))
print('K6:', C.k6_numbers())
for car, cn in (('M2', 'general'), ('M3', 'composite')):
    r = C.heavy_vectors_vs_engine(car, pt['g4'], pt['gL'], pt['gR'], pt['mR'])
    print('K3 %s: max rel %.2e counts %s massless %d massive %d ; ratios X/WR %.5f Zp/WR %.5f ; engine %s'
          % (car, r['max_rel'], r['explicit']['counts'], r['n_massless'], r['n_massive'], r['explicit']['ratio_X_WR'],
             r['explicit']['ratio_Zp_WR'], r['engine']))
print('B4: route1 tau = %.4e yr (3.621e30), route2 tau = %.4e yr (1.452e31) ; nnbar = %.3e s (4.74e51)'
      % (C.tau_p_years(C.C_route1(1e-2, pt['mR'])), C.tau_p_years(C.C_route2(1e-2, pt['mR'], ps2['Lambda'])),
         C.tau_nnbar_s(0.1, 0.1, w, pt['mR'])))
print('I_MM vertex coefficient: %.5f (5.6569)' % C.imm_vertex_coefficient())
rng = np.random.default_rng(1)
Hr = sum(z * B for z, B in zip(rng.normal(size=30) + 1j * rng.normal(size=30), C.sym_basis_103()[0]))
Ug = C.random_group_element_C8(rng)
print('I_MM gauge invariance: %.2e ; charge: %.4f' % (abs(C.imm(Ug @ Hr @ Ug.T) - C.imm(Hr)) / abs(C.imm(Hr)),
                                                     np.angle(C.imm(np.exp(0.37j) * Hr) / C.imm(Hr)) / 0.37))
print('T2 bands:', {o: v['bands'] for o, v in C.t2_bands(pt['eta_MZ'], 1.5882, w).items()})
print('T2 ceiling NO:', C.t2_bands(pt['eta_MZ'], 1.5882, w)['NO']['ceiling'])
print('seeds: K0 %d K13 %d S1 %d S10 %d B1 %d B10 %d' % tuple(C.default_seed(x) for x in ('K0', 'K13', 'S1', 'S10', 'B1', 'B10')))
print('done in %.1f s' % (time.time() - t0))
