"""dip_controls.py -- Test DIP controls K0-K13 (sec. 6 of the frozen protocol
SR/RESULTS_2026-09-28_declared_input_predictions.md, frozen prefix sha256 2ac9f5c7...0690).

Written 28 Sep 2026 after the freeze and before any run.  Usage (rule 2; N = run number of the series):
    python dip_controls.py --run N
Log     SR/results/dip_controls_runN_output.txt
Records SR/results/dip_controls.json and SR/results/dip_controls_runN.json, schema
    {'run': N, 'all_pass': bool, 'controls': {'K0': {'pass': bool, ...}, ..., 'K13': {'pass': bool, ...}}, ...}
which dip_common.require_controls() reads (rule-12 order: dip_structure.py and dip_run.py abort unless every control
of the same run passed).  A failed control makes the run BROKEN (rule 10); every control is run and recorded even if
an earlier one fails.

Map (protocol item -> function):
    K0  hashes, versions                      k0()   (dip_common.k0_check, run by startup())
    K1  parity scale, eta                     k1()
    K2  seesaw arithmetic                     k2()
    K3  heavy vectors vs heavy_spectrum       k3()
    K4  finite geometry (both bases)          k4()
    K5  Casas-Ibarra round trip               k5()
    K6  Sigma numbers, D3 weaker than D2'     k6()
    K7  MENU-LR bookkeeping, one-loop Lambda  k7()
    K8  T0 pipeline in scoping mode           k8()
    K9  U_F = Ad(u), F = +-1                  k9()
    K10 PQ control in the one-family arena    k10()
    K11 theta-bar / menu machinery controls   k11()
    K12 cosmology admissibility               k12()
    K13 covariance / charge negative controls k13()   (f_charge() is the F-charge routine; see the note there)

Every IMPLEMENTATION CHOICE (where the protocol is silent) is marked in a comment and printed in the log.
"""
import sys
import pathlib

_HERE = pathlib.Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))
import pt_engine  # noqa: E402,F401  -- rule 3: first import (it puts SR/scripts/_deps on sys.path before numpy)
import dip_common as C  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
import itertools  # noqa: E402
import traceback  # noqa: E402
import numpy as np  # noqa: E402

say, hdr = C.say, C.hdr
PI = math.pi
_CACHE = {}


def choice(txt):
    """Print an IMPLEMENTATION CHOICE in the log (and keep it for the record)."""
    _CACHE.setdefault('choices', []).append(txt)
    say('  IMPLEMENTATION CHOICE: ' + txt)


def primary_point():
    """The C0 primary SM point (two loops, central inputs, tree matching), computed once."""
    if 'pt' not in _CACHE:
        _CACHE['pt'] = C.sm_point(label='primary')
    return _CACHE['pt']


def cmp_rel(name, value, target, tol):
    dev = value / target - 1.0
    ok = abs(dev) <= tol
    say('  %-58s %.8g vs %.8g : rel %+.3e (tol %.0e) %s' % (name, value, target, dev, tol, 'ok' if ok else 'FAIL'))
    return ok, dev


def cmp_le(name, value, tol):
    ok = value <= tol
    say('  %-58s %.3e (tol <= %.0e) %s' % (name, value, tol, 'ok' if ok else 'FAIL'))
    return ok


def cmp_eq(name, value, target):
    ok = value == target
    say('  %-58s %s (expect %s) %s' % (name, value, target, 'ok' if ok else 'FAIL'))
    return ok


# ======================================================================================================================
# K0
# ======================================================================================================================
def k0(ctx):
    """K0: done by startup() (dip_common.k0_check): prefix hash (rule 1, marker unique), the 12 frozen files of rules
    3-4, the 3 record-only files, runtime versions (rule 5).  Re-printed here as a summary."""
    k = ctx.k0
    say('  prefix sha256 %s (markers %d): %s' % (k['prefix']['sha256'], k['prefix']['markers'], k['prefix']['ok']))
    for r in k['files']:
        say('  %-34s %-58s %s' % (r['role'], r['path'], r['status']))
    for r in k['recorded']:
        say('  %-34s %-58s recorded; matches stated value: %s' % (r['role'], r['path'], r['matches_stated']))
    v = k['versions']
    say('  runtime: ' + ', '.join('%s %s (ok %s)' % (n, v[n]['version'], v[n]['ok'])
                                  for n in ('python', 'numpy', 'scipy', 'sympy', 'mpmath')))
    return {'pass': bool(k['pass']), 'prefix_ok': k['prefix']['ok'],
            'files_ok': all(r['status'] == 'MATCH' for r in k['files']), 'versions_ok': v['pass']}


# ======================================================================================================================
# K1
# ======================================================================================================================
def k1(ctx):
    """K1: the SM two-loop parity root reproduces jl_fits 'LR|central' m_R = 4.51803e13 GeV and gL = gR = 0.540744 to
    relative 1e-4; eta(m_R -> M_Z) = 0.7674 and eta(m_R -> M_t) = 0.7821 to 1e-3 relative."""
    pt = primary_point()
    lr = C.read_lr_record('LR|central')
    choice('K1 compares with both the full-precision jl_fits record and the protocol copy (sec. 0.4); both must pass')
    say('  primary point: m_R = %.6e GeV, g1 = %.6f, g2 = %.6f, g3 = %.6f, y_t = %.6f, lambda = %.6f ; residual of the '
        'parity condition %.1e' % (pt['mR'], pt['g1'], pt['g2'], pt['g3'], pt['yt'], pt['lam'], pt['info']['residual']))
    oks = []
    oks.append(cmp_rel('m_R vs jl_fits LR|central (full precision)', pt['mR'], lr['mR'], 1e-4)[0])
    oks.append(cmp_rel('m_R vs protocol copy 4.51803e13', pt['mR'], 4.51803e13, 1e-4)[0])
    oks.append(cmp_rel('gL vs jl_fits yps_m[1]', pt['gL'], lr['gL'], 1e-4)[0])
    oks.append(cmp_rel('gR vs jl_fits yps_m[2]', pt['gR'], lr['gR'], 1e-4)[0])
    oks.append(cmp_rel('gL = gR vs protocol copy 0.540744', pt['gL'], 0.540744, 1e-4)[0])
    oks.append(cmp_rel('gR vs protocol copy 0.540744', pt['gR'], 0.540744, 1e-4)[0])
    oks.append(cmp_rel('eta(m_R -> M_Z) vs 0.7674', pt['eta_MZ'], 0.7674, 1e-3)[0])
    oks.append(cmp_rel('eta(m_R -> M_t) vs 0.7821', pt['eta_Mt'], 0.7821, 1e-3)[0])
    return {'pass': all(oks), 'mR': pt['mR'], 'g2': pt['g2'], 'g3': pt['g3'], 'gL': pt['gL'], 'gR': pt['gR'],
            'yt': pt['yt'], 'lam': pt['lam'], 'eta_MZ': pt['eta_MZ'], 'eta_Mt': pt['eta_Mt'], 's': pt['s'],
            'jl_fits_LR_central': lr}


# ======================================================================================================================
# K2
# ======================================================================================================================
def k2(ctx):
    """K2: m = y^2 v^2 eta/(2 M_N) with the pt_A_run.json central values reproduces m_nu3_min = 0.070656 eV to 1e-6."""
    A = C.read_pt_A_central()
    m = C.seesaw_arith(A['y_nu_MN'], A['M_N'], A['eta_W'])
    choice('K2 "to 1e-6" is applied as a relative tolerance against the protocol value 0.070656 eV (the absolute '
           'deviation is printed too)')
    say('  pt_A_run.json central: y_nu(M_N) = %.10f, M_N = %.10e GeV, eta_W = %.10f, recorded m_nu3_min = %.10f eV'
        % (A['y_nu_MN'], A['M_N'], A['eta_W'], A['m_nu3_min']))
    ok, dev = cmp_rel('m = y^2 v^2 eta/(2 M_N) vs 0.070656 eV', m, 0.070656, 1e-6)
    say('  absolute deviation %.2e eV ; vs the JSON value %.10f: rel %.2e' % (m - 0.070656, A['m_nu3_min'],
                                                                             m / A['m_nu3_min'] - 1))
    mc = C.seesaw_arith(C.A_CENTRAL['y_nu_MN'], C.A_CENTRAL['M_N'], C.A_CENTRAL['eta_W'])
    say('  (reported) with the protocol copies of sec. 0.4: %.8f eV (rel %+.2e)' % (mc, mc / 0.070656 - 1))
    return {'pass': ok, 'm': m, 'rel': dev, 'abs': m - 0.070656, 'inputs': A, 'm_protocol_copies': mc}


# ======================================================================================================================
# K3
# ======================================================================================================================
def k3(ctx):
    """K3: S4's mass matrices reproduce heavy_spectrum for both carriers ('general' for M2, 'composite' for M3) to
    1e-9 relative (12 massless, 9 massive)."""
    pt = primary_point()
    oks, out = [], {}
    for car in ('M2', 'M3'):
        r = C.heavy_vectors_vs_engine(car, pt['g4'], pt['gL'], pt['gR'], pt['mR'])
        ex = r['explicit']
        say('  %s: engine %s ; explicit M_WR %.6e M_X %.6e M_Zp %.6e ; rel %s ; massless %d massive %d counts %s ; '
            'ratios X/WR %.5f Zp/WR %.5f' % (car, {k: '%.6e' % v for k, v in r['engine'].items()}, ex['M_WR'],
                                            ex['M_X'], ex['M_Zp'], {k: '%.1e' % v for k, v in r['rel'].items()},
                                            r['n_massless'], r['n_massive'], ex['counts'], ex['ratio_X_WR'],
                                            ex['ratio_Zp_WR']))
        ok = (r['max_rel'] <= 1e-9 and r['n_massless'] == 12 and r['n_massive'] == 9
              and ex['counts'] == {'W_R': 2, 'X': 6, 'Zp': 1})
        say('  %s: max rel %.2e (tol 1e-9), 12 massless / 9 massive (W_R 2, X 6, Zp 1): %s' % (car, r['max_rel'],
                                                                                           'ok' if ok else 'FAIL'))
        oks.append(ok)
        out[car] = dict(max_rel=r['max_rel'], n_massless=r['n_massless'], n_massive=r['n_massive'],
                        counts=ex['counts'], ratio_X_WR=ex['ratio_X_WR'], ratio_Zp_WR=ex['ratio_Zp_WR'],
                        engine=r['engine'])
    return {'pass': all(oks), **out}


# ======================================================================================================================
# K4
# ======================================================================================================================
def _realvecs(mats):
    mats = np.asarray(mats)
    return np.concatenate([mats.real.reshape(len(mats), -1), mats.imag.reshape(len(mats), -1)], axis=1)


def geometry_checks(g):
    """K4 quantities of a one-family geometry: J^2, the J relations, order zero over all pairs of the basis of
    pi(A_F), real dim pi(A_F), dim of its anti-Hermitian part, menu dimension."""
    n = g.n
    I = np.eye(n)
    J2 = C.rel_res(g.C @ np.conj(g.C), I)                      # J^2 psi = C conj(C conj psi) = C conj(C) psi
    Jg = C.rel_res(g.J(g.gamma), -g.gamma)
    Jcp = C.rel_res(g.J(g.chi_p), -g.chi_p)
    Jcm = C.rel_res(g.J(g.chi_m), g.chi_m)
    A = g.basis_AF
    JA = g.J(A)
    nA = np.linalg.norm(A, axis=(1, 2))
    oz = 0.0
    for i in range(len(A)):
        Cm = A[i][None] @ JA - JA @ A[i][None]
        oz = max(oz, float(np.max(np.linalg.norm(Cm, axis=(1, 2)) / (nA[i] * nA))))
    s = np.linalg.svd(_realvecs(A), compute_uv=False)
    rank = int(np.sum(s > 1e-10 * s[0]))
    sh = np.linalg.svd(_realvecs(A + np.conj(np.swapaxes(A, 1, 2))), compute_uv=False)
    rank_h = int(np.sum(sh > 1e-10 * sh[0]))
    m = g.build_menu(log=say)
    return dict(J2=J2, J_gamma=Jg, J_chi_p=Jcp, J_chi_m=Jcm, order_zero=oz, dim_piAF=rank,
                dim_antiherm=rank - rank_h, menu_dim=m['dim'], menu_trace=m['trace_Pi_odd'])


def k4(ctx):
    """K4: J^2 = +1, J gamma_F = -gamma_F J, J chi_+ J^-1 = -chi_+, J chi_- J^-1 = +chi_-, order zero for the CC
    assignment <= 1e-12, real dim pi(A_F) = 40, anti-Hermitian part 22 (reproduces
    NOTES/inv_family_menu_check_run1_output.txt, i.e. fst_check2's import-time lines above); one-family menu 272."""
    choice('K4 is evaluated in both finite-geometry bases (fst_check2, the basis of inv_family_menu_check, and the '
           'abstract CC basis of theory_symmetry used by S1(i)); both must pass; the J relations use the order-zero '
           'tolerance 1e-12 (relative Frobenius); order zero is the maximum over all 40 x 40 pairs of basis elements '
           'of ||[a, J b J^-1]|| / (||a|| ||b||)')
    oks, out = [], {}
    for name in ('fst', 'abstract'):
        g = C.make_geometry(name, 1, log=say)
        q = geometry_checks(g)
        say('  %s basis:' % name)
        ok = [cmp_le('J^2 - 1', q['J2'], 1e-12), cmp_le('J gamma_F J^-1 + gamma_F', q['J_gamma'], 1e-12),
              cmp_le('J chi_+ J^-1 + chi_+', q['J_chi_p'], 1e-12), cmp_le('J chi_- J^-1 - chi_-', q['J_chi_m'], 1e-12),
              cmp_le('order zero max over pairs', q['order_zero'], 1e-12),
              cmp_eq('real dim pi(A_F)', q['dim_piAF'], 40), cmp_eq('anti-Hermitian part', q['dim_antiherm'], 22),
              cmp_eq('one-family menu dimension', q['menu_dim'], 272),
              cmp_le('|trace of Pi over the odd basis - 272|', abs(q['menu_trace'] - 272.0), 1e-9)]
        oks.append(all(ok))
        out[name] = q
    return {'pass': all(oks), **out}


# ======================================================================================================================
# K5
# ======================================================================================================================
def k5(ctx):
    """K5: Casas-Ibarra round trip <= 1e-10 on 10 random points."""
    rng = ctx.rng('K5')
    choice('K5 random points (fixed draw order per point): ordering NO/IO with probability 1/2; m_lightest = '
           '10^U(-4, -1) eV; Majorana phases U(0, 2 pi); heavy masses 10^U(8, 14) GeV; a random complex orthogonal R = '
           'exp(A), A antisymmetric with entries 0.3 (N + i N); each point is checked with R = 1 (the B6(a) '
           'construction) and with the random R; light masses taken as m_nu(m_R) directly (eta plays no role in the '
           'round trip)')
    worst, rows = 0.0, []
    for k in range(10):
        order = ('NO', 'IO')[int(rng.integers(2))]
        ml = 10 ** rng.uniform(-4, -1)
        a21, a31 = rng.uniform(0, 2 * PI, 2)
        M = 10 ** rng.uniform(8, 14, 3)
        R = C.random_complex_orthogonal(rng, 0.3)
        U = C.u_pmns(order, None, a21, a31)
        m = C.light_masses(order, ml) * 1e-9
        tgt = U.conj() @ np.diag(m) @ U.conj().T
        res = []
        for Rk in (np.eye(3), R):
            Y = C.casas_ibarra(U, m, M, Rk)
            res.append(float(np.linalg.norm(C.seesaw_light(Y, np.diag(M)) - tgt) / np.linalg.norm(tgt)))
        worst = max(worst, max(res))
        rows.append(dict(order=order, ml=ml, a21=a21, a31=a31, M=M, rt_R1=res[0], rt_R=res[1],
                         RRT=float(np.linalg.norm(R @ R.T - np.eye(3)))))
        say('  point %2d: %s m_l = %.3e eV, phases (%.3f, %.3f), M = %s GeV: round trip R=1 %.2e, random R %.2e '
            '(|R R^T - 1| = %.1e)' % (k, order, ml, a21, a31, np.array2string(M, precision=3), res[0], res[1],
                                     rows[-1]['RRT']))
    ok = cmp_le('worst Casas-Ibarra round trip', worst, 1e-10)
    return {'pass': ok, 'worst': worst, 'points': rows}


# ======================================================================================================================
# K6
# ======================================================================================================================
def k6(ctx):
    """K6: Sigma_min(NO) = 0.0588 eV, Sigma_min(IO) = 0.0989 eV, Sigma(NO, m_1 = 0.023 eV) = 0.103 eV, Sigma(IO,
    m_3 = 0.023 eV) = 0.132 eV (three significant figures, D1 central); hence D3 (0.163 eV) is weaker than D2' in
    both orderings."""
    k = C.k6_numbers()
    exp = dict(Sigma_min_NO=0.0588, Sigma_min_IO=0.0989, Sigma_NO_0023=0.103, Sigma_IO_0023=0.132)
    oks = []
    for key, e in exp.items():
        r3 = float('%.3g' % k[key])
        ok = (r3 == e)
        oks.append(ok)
        say('  %-16s = %.6f eV -> 3 s.f. %.4g (expect %.4g) %s' % (key, k[key], r3, e, 'ok' if ok else 'FAIL'))
    d3 = C.DATA['D3']['Sigma_max']
    weaker = (d3 >= k['Sigma_NO_0023']) and (d3 >= k['Sigma_IO_0023'])
    say('  D3 = %.3f eV >= Sigma(NO, 0.023) = %.4f and >= Sigma(IO, 0.023) = %.4f: D3 weaker than D2\' in both '
        'orderings: %s' % (d3, k['Sigma_NO_0023'], k['Sigma_IO_0023'], weaker))
    oks.append(weaker)
    return {'pass': all(oks), 'numbers': k, 'D3_weaker_than_D2p': weaker}


# ======================================================================================================================
# K7
# ======================================================================================================================
def k7(ctx):
    """K7: ps_gauge_coeffs(FERMIONS_PS, MENU-LR) = (4/3, 26/3, 26/3) exactly (<= 1e-12); one-loop Lambda 1.4352e15 GeV
    (MENU-LR) and 1.435e15 GeV (Test LR content, theory_lambda) to 1e-3, g(Lambda) = 0.5735 (MENU-LR) and 0.5340
    (Test LR) to 1e-3; the Test LR value within 2 % of jl_fits 'LR|V1 (PS gauge one loop)'."""
    pt = primary_point()
    b, _ = C.E.ps_gauge_coeffs(C.E.FERMIONS_PS, C.MENU_LR)
    dev_b = float(np.max(np.abs(b - np.array([4.0 / 3.0, 26.0 / 3.0, 26.0 / 3.0]))))
    oks = [cmp_le('max |b(MENU-LR) - (4/3, 26/3, 26/3)|', dev_b, 1e-12)]
    choice('K7 inputs (m_R, g4, gL) are the K1 primary point (theory_lambda used the drafting copies 4.5180e13, '
           '0.568100, 0.540761); the one-loop Lambda is checked both by the theory_lambda analytic formula and by the '
           'numerical ps_run (loops = 1, the B2 code path with the explicit rule-3 content dict); both must pass')
    out = {'b': b, 'dev_b': dev_b}
    for nm, sc, L0, g0 in (('MENU-LR', C.MENU_LR, 1.4352e15, 0.5735), ('Test LR', C.TESTLR_CONTENT, 1.435e15, 0.5340)):
        an = C.lambda_one_loop_analytic(sc, pt['mR'], pt['g4'], pt['gL'])
        nu = C.ps_run(sc, pt['mR'], pt['g4'], pt['gL'], pt['gR'], pt['yt'], loops=1)
        say('  %s: b = %s ; analytic Lambda = %.6e GeV, g = %.6f ; numerical (ps_run, 1 loop) Lambda = %s, g = %s'
            % (nm, np.round(an['b'], 6), an['Lambda'], an['g'], nu['Lambda'], nu['g_Lambda']))
        oks.append(cmp_rel('%s one-loop Lambda (analytic)' % nm, an['Lambda'], L0, 1e-3)[0])
        oks.append(cmp_rel('%s one-loop g(Lambda) (analytic)' % nm, an['g'], g0, 1e-3)[0])
        if nu['unified']:
            oks.append(cmp_rel('%s one-loop Lambda (ps_run)' % nm, nu['Lambda'], L0, 1e-3)[0])
            oks.append(cmp_rel('%s one-loop g(Lambda) (ps_run)' % nm, nu['g_Lambda'], g0, 1e-3)[0])
        else:
            say('  %s: ps_run found no unification: FAIL' % nm)
            oks.append(False)
        out[nm] = dict(analytic=an, numerical=C.point_summary(nu))
    v1 = C.read_lr_record('LR|V1 (PS gauge one loop)')
    rv = out['Test LR']['analytic']['Lambda'] / v1['Lambda'] - 1
    ok = abs(rv) <= 0.02
    say('  Test LR one-loop Lambda %.6e vs jl_fits LR|V1 %.6e: rel %+.3e (tol 2e-2) %s'
        % (out['Test LR']['analytic']['Lambda'], v1['Lambda'], rv, 'ok' if ok else 'FAIL'))
    oks.append(ok)
    out['LR_V1'] = dict(Lambda=v1['Lambda'], rel=rv)
    return {'pass': all(oks), **out}


# ======================================================================================================================
# K8
# ======================================================================================================================
def k8(ctx):
    """K8: T0 in scoping mode (eta = 1, V_L = 1, f_max = 1.0, w = sqrt2 x 4.5180e13/0.540761 GeV, D1 central): the
    bisection-refined m_1,min in [0.97, 1.00] x 3.69e-3 eV and the first accepted point of the 400-point grid (bisection
    over the grid index, full 90 x 90 phase grid and polish at each point) in [1.00, 1.03] x 3.69e-3 eV.  References
    3.660e-3 eV (0.992) and 3.7276e-3 eV (1.010), index 285."""
    pt = primary_point()
    choice('K8 M_D uses the K1 primary point (y_t(m_R) and s), V_L = 1; w and f_max as frozen in K8')
    MD, mD = C.t0_dirac(pt, np.eye(3))
    w = C.SQ2 * 4.5180e13 / 0.540761
    S = C.T0Setting('NO', MD, 1.0, 1.0 * w, P=C.osc('NO'), label='K8 scoping')
    say('  M_D diag = %s GeV ; w = cap = %.6e GeV' % (np.array2string(mD, precision=8), w))
    r = C.t0_mmin(S, log=say)
    oks = []
    if r['m_min'] is None or r['status'] != 'ok':
        say('  refined m_1,min not found (status %s): FAIL' % r['status'])
        ratio = None
        oks.append(False)
    else:
        ratio = r['m_min'] / 3.69e-3
        ok = 0.97 <= ratio <= 1.00
        say('  refined m_1,min = %.6e eV = %.5f x 3.69e-3 (window [0.97, 1.00]; reference 3.660e-3, 0.992) %s'
            % (r['m_min'], ratio, 'ok' if ok else 'FAIL'))
        oks.append(ok)
    t0 = time.time()
    k, gv = C.t0_first_accepted_index(S)
    if k is None:
        say('  no accepted grid point: FAIL')
        oks.append(False)
        ratio_k = None
    else:
        ratio_k = C.T0_GRID[k] / 3.69e-3
        ok = 1.00 <= ratio_k <= 1.03
        say('  first accepted grid point k = %d, m = %.6e eV = %.5f x 3.69e-3 (window [1.00, 1.03]; reference k = 285, '
            '3.7276e-3 eV, 1.010) ; %d grid evaluations [%.0f s] %s'
            % (k, C.T0_GRID[k], ratio_k, len(gv), time.time() - t0, 'ok' if ok else 'FAIL'))
        if k > 0 and (k - 1) in gv and k in gv:
            say('  exp(g) at k-1, k: %.6f, %.6f (referee: 1.030566, 0.948112)' % (math.exp(gv[k - 1]),
                                                                              math.exp(gv[k])))
        oks.append(ok)
    return {'pass': all(oks), 'refined': {kk: v for kk, v in r.items() if kk not in ('P',)}, 'ratio': ratio,
            'first_accepted_index': k, 'ratio_grid': ratio_k, 'grid_g': {int(a): b for a, b in gv.items()}}


# ======================================================================================================================
# K9
# ======================================================================================================================
def k9(ctx):
    """K9: U_F(b) = Ad(u) (<= 1e-12) and F = +1 on all 16 particle states, -1 on the antiparticles."""
    choice('K9 is evaluated in both bases for N_f = 1 and 3 at b in {0.37, 1.9, -2.6}; F is read off the phases of '
           'Ad(u) at b = 0.37 (Ad(u) must be diagonal); particle states are the chi_+ = +1 states (the "4" sector that '
           'carries the particles in the CC bimodule, sec. 2 D1) and, in the abstract basis, independently the '
           'sector-p labels of theory_symmetry')
    oks, out = [], {}
    for name in ('fst', 'abstract'):
        for nf in (1, 3):
            g = C.make_geometry(name, nf, build_menu=False)
            res = max(C.rel_res(g.Ad(g.u_F_alg(b)), g.U_F(b)) for b in (0.37, 1.9, -2.6))
            b = 0.37
            A = g.Ad(g.u_F_alg(b))
            offd = float(np.linalg.norm(A - np.diag(np.diag(A))) / np.linalg.norm(A))
            F = np.angle(np.diag(A)) / b
            part = g.cpd > 0.5
            if name == 'abstract':
                lab = np.array([C.SECT_NAMES[(k // nf) // 8][0] == 'p' for k in range(g.n)])
                same = bool(np.all(lab == part))
            else:
                same = True
            dev = float(max(np.max(np.abs(F[part] - 1.0)), np.max(np.abs(F[~part] + 1.0))))
            n_part = int(part.sum())
            ok = (res <= 1e-12) and (offd <= 1e-12) and (dev <= 1e-12) and (n_part == 16 * nf) and same
            say('  %-8s N_f = %d: max ||Ad(u) - U_F(b)||/||U_F|| = %.1e ; off-diagonal %.1e ; max |F - (+-1)| = %.1e ; '
                '%d states with F = +1 (expect %d)%s -> %s'
                % (name, nf, res, offd, dev, n_part, 16 * nf,
                   ' ; chi_+ = +1 coincides with the sector-p labels: %s' % same if name == 'abstract' else '',
                   'ok' if ok else 'FAIL'))
            oks.append(ok)
            out['%s_nf%d' % (name, nf)] = dict(res=res, offdiag=offd, F_dev=dev, n_particle=n_part, labels_agree=same)
    return {'pass': all(oks), **out}


# ======================================================================================================================
# K10
# ======================================================================================================================
def k10(ctx):
    """K10: in the one-family arena (phi in M_2(C), H = w e_nu e_nu^T) the spectral invariants are unchanged under
    phi -> e^{i alpha} phi (<= 1e-12)."""
    rng = ctx.rng('K10')
    choice('K10: abstract basis; phi with N(0,1) real and imaginary parts, w ~ U(0.5, 2), 5 random alpha ~ U(0, 2 pi); '
           'invariants Tr D^{2k} (k = 1..4) and Tr exp(-D^2); the residual is the largest relative change')
    g1 = C.make_geometry('abstract', 1, log=say)
    phi = rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))
    w = rng.uniform(0.5, 2.0)
    alphas = rng.uniform(0, 2 * PI, 5)
    D = C.arena_operator(g1, phi, w)
    s0 = C.spectral_invariants(D)
    worst, conj = 0.0, 0.0
    for a in alphas:
        Da = C.arena_operator(g1, np.exp(1j * a) * phi, w)
        s1 = C.spectral_invariants(Da)
        worst = max(worst, max(abs(s1[k] / s0[k] - 1.0) for k in s0))
        U = g1.U_LR(-a, 0.0)
        conj = max(conj, C.rel_res(U @ D @ U.conj().T, Da))
    say('  arena: w = %.4f ; D in the menu: residual %.1e ; invariants %s' % (w, g1.menu_residual(D),
                                                                           {k: '%.6g' % v for k, v in s0.items()}))
    say('  (reported) phi -> e^{i alpha} phi equals conjugation by U(-alpha, 0): max residual %.1e' % conj)
    ok = cmp_le('max relative change of the spectral invariants', worst, 1e-12)
    return {'pass': ok, 'worst': worst, 'alphas': alphas, 'w': w, 'conj_residual': conj}


# ======================================================================================================================
# K11
# ======================================================================================================================
def imm_checks(rng, nel=20):
    """K11(b): I_MM gauge invariance (nel random SU(4) x SU(2)_R elements, relative), charge 4 x charge(Delta) (the
    relative residual of I(e^{i th} H) - e^{4 i th} I(H)), and the <nu nu>(uu)(dd)(dd) coefficient."""
    B103, _ = C.sym_basis_103()
    c = rng.standard_normal(30) + 1j * rng.standard_normal(30)
    H = sum(ck * Bk for ck, Bk in zip(c, B103))
    I0 = C.imm(H)
    gi = 0.0
    for _ in range(nel):
        U = C.random_group_element_C8(rng)
        gi = max(gi, abs(C.imm(U @ H @ U.T) - I0) / abs(I0))
    th = 0.37
    q = float(np.angle(C.imm(np.exp(1j * th) * H) / I0) / th)
    qres = abs(C.imm(np.exp(1j * th) * H) - np.exp(4j * th) * I0) / abs(I0)
    coef = C.imm_vertex_coefficient()
    return dict(gauge=gi, charge=q, charge_res=qres, coefficient=coef, I0=abs(I0))


def k11(ctx):
    """K11 (2000 samples each, S3(d) method): (a) non-Hermitian Yukawas, real M^2: d > 1e-3 in >= 90 %; (b) I_MM
    (gauge invariance <= 1e-12, charge 4, coefficient 5.66 to 1e-3); (c) a random non-menu Hermitian operator has
    menu residual > 0.1; (d) (1,3), (2,4) real + complex alpha_2 (1,2): d > 1e-6 in >= 50 %; (e) every off-diagonal
    entry real: d <= 1e-10 in every sample."""
    rng = ctx.rng('K11')
    choice('K11 uses one stream default_rng(20260939) in the order (a), (b), (c), (d), (e); K11(b) uses 20 random '
           'group elements; K11(c) is evaluated in both bases for N_f = 1 and 3 with X = (Z + Z^dag)/2, Z complex '
           'Gaussian; the coefficient is compared with the protocol value 5.66 (relative) and printed against the '
           'theory_scalars run2 value 5.6569')
    out, oks = {}, []
    say('  (a)')
    ra = C.s3d_run(C.S3D_K11A, rng, 2000, log=say)
    ok = ra['frac_gt_1e3'] >= 0.9
    say('  (a) fraction with d > 1e-3 = %.4f (>= 0.9 required; drafting toy 0.999) %s' % (ra['frac_gt_1e3'],
                                                                                      'ok' if ok else 'FAIL'))
    oks.append(ok)
    out['a'] = {k: v for k, v in ra.items() if k != 'd'}
    say('  (b)')
    rb = imm_checks(rng)
    okb = [cmp_le('I_MM gauge invariance (20 elements, relative)', rb['gauge'], 1e-12),
           cmp_le('I_MM charge residual |I(e^{i th}H) - e^{4i th} I(H)|/|I|', rb['charge_res'], 1e-12),
           cmp_rel('I_MM <nu nu>(uu)(dd)(dd) coefficient vs 5.66', rb['coefficient'], 5.66, 1e-3)[0]]
    say('  (b) charge from the phase: %.12f (4 x charge(Delta)) ; coefficient vs run2 5.6569: rel %+.2e'
        % (rb['charge'], rb['coefficient'] / 5.6569 - 1))
    oks.append(all(okb))
    out['b'] = rb
    say('  (c)')
    rc = {}
    okc = []
    for name in ('fst', 'abstract'):
        for nf in (1, 3):
            g = C.make_geometry(name, nf, log=say)
            Z = rng.standard_normal((g.n, g.n)) + 1j * rng.standard_normal((g.n, g.n))
            X = 0.5 * (Z + Z.conj().T)
            r = g.menu_residual(X)
            ok = r > 0.1
            say('  (c) %-8s N_f = %d: menu residual of a random Hermitian operator %.4f (> 0.1 required) %s'
                % (name, nf, r, 'ok' if ok else 'FAIL'))
            okc.append(ok)
            rc['%s_nf%d' % (name, nf)] = r
    oks.append(all(okc))
    out['c'] = rc
    say('  (d)')
    rd = C.s3d_run(C.S3D_K11D, rng, 2000, log=say)
    ok = rd['frac_gt_1e6'] >= 0.5
    say('  (d) fraction with d > 1e-6 = %.4f (>= 0.5 required; drafting toy 1.000) %s' % (rd['frac_gt_1e6'],
                                                                                      'ok' if ok else 'FAIL'))
    oks.append(ok)
    out['d'] = {k: v for k, v in rd.items() if k != 'd'}
    say('  (e)')
    re_ = C.s3d_run(C.S3D_K11E, rng, 2000, log=say)
    ok = re_['d_max'] <= 1e-10
    say('  (e) max d = %.3e (<= 1e-10 required in every sample; drafting toy 2.1e-13) %s' % (re_['d_max'],
                                                                                         'ok' if ok else 'FAIL'))
    oks.append(ok)
    out['e'] = {k: v for k, v in re_.items() if k != 'd'}
    out['sub_pass'] = dict(a=oks[0], b=oks[1], c=oks[2], d=oks[3], e=oks[4])
    return {'pass': all(oks), **out}


# ======================================================================================================================
# K12
# ======================================================================================================================
def k12(ctx):
    """K12: D2' (allows m_lightest = 0), D2 (0.0642 eV) and D3 (0.163 eV) allow Sigma_min(NO) of K6, D4 (0.053 eV)
    does not; D2' decisive for three-neutrino predictions, D2 REPORTED (prior mixing, OD1), D3 secondary."""
    k = C.k6_numbers()
    smin = k['Sigma_min_NO']
    D = C.DATA
    allow = {'D2p': 0.0 < D['D2p']['m_lightest_max'] and smin < D['D2p']['Sigma_NO'],
             'D2': smin < D['D2']['Sigma_max'], 'D3': smin < D['D3']['Sigma_max'], 'D4': smin < D['D4']['Sigma_max']}
    for r in ('D2p', 'D2', 'D3', 'D4'):
        say('  %-4s allows the generic NO minimum (m_lightest = 0, Sigma = %.5f eV): %s' % (r, smin, allow[r]))
    d3_weaker = D['D3']['Sigma_max'] >= max(k['Sigma_NO_0023'], k['Sigma_IO_0023'])
    cls = {}
    for r in ('D2p', 'D2', 'D3', 'D4'):
        if not allow[r]:
            cls[r] = 'INADMISSIBLE'
        elif r == 'D2p':
            cls[r] = 'DECISIVE'
        elif r == 'D2':
            cls[r] = 'REPORTED (prior mixing, OD1)'
        else:
            cls[r] = 'SECONDARY' if d3_weaker else 'DECISIVE?'
    say('  classification: %s' % cls)
    ok = (allow == {'D2p': True, 'D2': True, 'D3': True, 'D4': False}
          and cls['D2p'] == 'DECISIVE' and cls['D3'] == 'SECONDARY' and cls['D4'] == 'INADMISSIBLE'
          and cls['D2'].startswith('REPORTED'))
    say('  matches the protocol statement (D2\', D2, D3 admissible; D4 not; D2\' decisive, D2 reported, D3 secondary): '
        '%s' % ('ok' if ok else 'FAIL'))
    return {'pass': ok, 'allow': allow, 'classification': cls, 'Sigma_min_NO': smin}


# ======================================================================================================================
# K13
# ======================================================================================================================
def block_field_charge(geom, Q, target, source, rng):
    """Charge of a field that is a coordinate of the D_F block (target <- source) under the diagonal charge Q acting
    as U D U^dag: operator_charge of a random element of that block."""
    X = np.zeros((geom.n, geom.n), complex)
    it, js = np.where(geom.sector_mask(target))[0], np.where(geom.sector_mask(source))[0]
    X[np.ix_(it, js)] = rng.standard_normal((len(it), len(js))) + 1j * rng.standard_normal((len(it), len(js)))
    return C.operator_charge(Q, X)


def field_F_charges(geom, rng):
    """U(1)_F charges of the MENU-LR fields from the U(1)_F action on the finite geometry (sec. 2 D1): Majorana-R
    block (aR <- pR) for S_R and Delta_R, Majorana-L block (aL <- pL) for S_L and Delta_L, Dirac block (pR <- pL) for
    Phi and Sigma; returns {field: (charge, residual)}."""
    Q = geom.charges['F']
    mR = block_field_charge(geom, Q, 'aR', 'pR', rng)
    mL = block_field_charge(geom, Q, 'aL', 'pL', rng)
    di = block_field_charge(geom, Q, 'pR', 'pL', rng)
    return {'S_R': mR, 'Delta_R': mR, 'S_L': mL, 'Delta_L': mL, 'Phi': di, 'Sigma': di}


def f_charge(op, fields, charges, b=0.1):
    """F-charge routine (S2 / K13(b)): the charge q of a polynomial operator op(fields) from the U(1)_F action on its
    fields (field f -> e^{i q_f b} f; conjugated fields inside op transform with the opposite phase automatically):
    q = arg(op(rephased) / op) / b (b = 0.1, so |q| <= 8 is unambiguous) and the relative residual
    |op(rephased) - e^{i round(q) b} op| / |op|.
    K13(b) controls S2's own routine (dip_structure.s2_f_charge); this independent routine is its cross-check."""
    O0 = op(**fields)
    O1 = op(**{k: np.exp(1j * charges[k] * b) * v for k, v in fields.items()})
    q = float(np.angle(O1 / O0) / b)
    qi = round(q)
    res = float(abs(O1 - np.exp(1j * qi * b) * O0) / abs(O0))
    return q, res, abs(O0)


def _eps4():
    e = np.zeros((4, 4, 4, 4))
    for p in itertools.permutations(range(4)):
        e[p] = np.linalg.det(np.eye(4)[list(p)])
    return e


EPS4 = _eps4()


def op_SL_SRdag(S_L, S_R):
    """S_L S_R^dag = Tr(S_L S_R^dag) (colour antisymmetric 4x4 (6,1,1) matrices; the weak eps factor is common)."""
    return np.trace(S_L @ S_R.conj().T)


def op_ISS(S_L, S_R):
    """I_SS = eps_{ijkl} S_L^{ij} S_R^{kl}."""
    return np.einsum('ijkl,ij,kl->', EPS4, S_L, S_R)


def rand_six(rng):
    A = rng.standard_normal((4, 4)) + 1j * rng.standard_normal((4, 4))
    return A - A.T


def k13a(ctx):
    """K13(a): S1(i) applied to U_fam (theta = 1.0) on the (P) datum must return non-closed (residual > 1e-3)."""
    say('  (a)')
    choice('K13(a) obtains the (P) datum and V2 through dip_common.s1i_main(seed 20260928, kinds=("P",)), the same '
           'draw order as S1(i); it passes iff U_fam passes the S1(a) commutation checks (<= 1e-11) and its S1(i) '
           'residual exceeds 1e-3; the rank rule is printed; the U_F residual on the same data is printed as a '
           'reference; U_PQ is not evaluated here')
    g3 = C.make_geometry('abstract', 3, log=say)
    res = C.s1i_main(g3, kinds=('P',), log=say)
    r = res['P']
    D, Q2 = r['datum']['D'], r['V2']['Q']
    U = g3.U_fam(1.0)
    comm = dict(J=C.rel_res(g3.J(U), U), gamma=C.rel_res(U @ g3.gamma, g3.gamma @ U),
                chi_p=C.rel_res(U @ g3.chi_p, g3.chi_p @ U), chi_m=C.rel_res(U @ g3.chi_m, g3.chi_m @ U),
                basis_AF=max(C.rel_res(U @ a, a @ U) for a in g3.basis_AF))
    say('  (a) U_fam(1.0) commutation residuals: %s' % {k: '%.1e' % v for k, v in comm.items()})
    ok_comm = all(v <= 1e-11 for v in comm.values())
    cr = C.covariance_residual(g3, D, Q2, U)
    crF = C.covariance_residual(g3, D, Q2, g3.U_F(0.61))
    say('  (a) rank rule: %s %s ; U_fam residual %.4e (vector %.3e, subspace %.3e) ; reference U_F(0.61) residual %.2e'
        % ('DECIDED' if r['decided'] else 'UNDECIDED', r['undecided_reasons'], cr['residual'], cr['vector'],
           cr['subspace'], crF['residual']))
    oka = ok_comm and cr['residual'] > 1e-3 and bool(r['decided'])   # audit defect 3 (pre-run fix)
    say('  (a) U_fam non-closed (residual > 1e-3) and S1(a)-clean: %s' % ('ok' if oka else 'FAIL'))
    return oka, dict(commutation=comm, residual=cr, U_F_reference=crF['residual'], rank_V1=r['V1']['rank'],
                     rank_V2=r['V2']['rank'], rank_V2ext=r['V2ext']['rank'], decided=r['decided'],
                     undecided_reasons=r['undecided_reasons'])


def k13b(ctx):
    """K13(b): the F-charge routine of S2 returns 0 for S_L S_R^dag and -4 for I_SS (<= 1e-12)."""
    say('  (b)')
    rng = ctx.rng('K13')
    choice('K13(b) controls the F-charge routine of S2 itself: dip_structure.s2_f_charge with its LR field model '
           '(fm_random, op_SLSR, op_ISS; the module has no side effects at import); the field F charges passed to it '
           'are read off the U(1)_F action on the abstract-basis D_F blocks (field_F_charges; fermion spurions from the '
           'pL, pR sectors) and must equal dip_structure.D1_FIELD_CHARGES; the sha256 of dip_structure.py is recorded '
           '(the official dip_structure run must use the same file); this module\'s own f_charge is a cross-check that '
           'must pass too; if dip_structure cannot be imported, K13(b) FAILS')
    g1 = C.make_geometry('abstract', 1, log=say)
    fc = field_F_charges(g1, rng)
    say('  (b) field F charges from the U(1)_F action (charge, residual): %s'
        % {k: ('%+.12f' % v[0], '%.1e' % v[1]) for k, v in fc.items()})
    ch = {k: v[0] for k, v in fc.items()}
    okb, rb = [], {}
    fields = dict(S_L=rand_six(rng), S_R=rand_six(rng))
    q0, r0, n0 = f_charge(op_SL_SRdag, fields, ch)
    q4, r4, n4 = f_charge(op_ISS, fields, ch)
    say('  (b) cross-check with this module\'s f_charge:')
    okb += [cmp_le('|F(S_L S_R^dag) - 0| (own routine)', abs(q0), 1e-12), cmp_le('residual (own)', r0, 1e-12),
            cmp_le('|F(I_SS) + 4| (own routine)', abs(q4 + 4.0), 1e-12), cmp_le('residual (own)', r4, 1e-12),
            cmp_le('field charge residuals (block rephasing)', max(v[1] for v in fc.values()), 1e-12)]
    rb['own'] = dict(F_SLSRdag=q0, res_SLSRdag=r0, F_ISS=q4, res_ISS=r4, norms=(n0, n4))
    try:
        import dip_structure as DS
        need = ('s2_f_charge', 'fm_charge', 'fm_random', 'op_SLSR', 'op_ISS', 'D1_FIELD_CHARGES', 'ALPHA')
        miss = [n for n in need if not hasattr(DS, n)]
        if miss:
            raise ImportError('dip_structure lacks %s' % miss)
    except Exception as ex:
        say('  (b) dip_structure (the S2 routine) cannot be used: %s -> FAIL' % ex)
        return False, dict(field_charges=fc, error=str(ex), **rb)
    ds_sha = C.sha256_file(pathlib.Path(DS.__file__))
    say('  (b) S2 routine: %s (sha256 %s)' % (pathlib.Path(DS.__file__).name, ds_sha))
    Fch = {'Phi': ch['Phi'], 'Sig': ch['Sigma'], 'DR': ch['Delta_R'], 'DL': ch['Delta_L'], 'SR': ch['S_R'],
           'SL': ch['S_L']}
    for f, sec in (('FL', 'pL'), ('FR', 'pR')):
        v = sorted(set(np.round(np.real(np.diag(g1.charges['F']))[g1.sector_mask(sec)], 12)))
        Fch[f] = float(v[0]) if len(v) == 1 else float('nan')
    dev = max(abs(Fch[k] - DS.D1_FIELD_CHARGES['F'][k]) for k in DS.D1_FIELD_CHARGES['F'])
    okb.append(cmp_le('field F charges vs dip_structure.D1_FIELD_CHARGES', dev, 1e-12))
    charges = {'F': Fch, 'PQ': dict(DS.D1_FIELD_CHARGES['PQ'])}
    for nm, op, qexp in (('S_L S_R^dag', DS.op_SLSR, 0.0), ('I_SS', DS.op_ISS, -4.0)):
        q = DS.s2_f_charge(op, charges, rng)
        cfg = DS.fm_random(rng)
        q2, v0, v1 = DS.fm_charge(op, cfg, 'F', charges)
        res = float(abs(v1 - np.exp(1j * qexp * DS.ALPHA) * v0) / abs(v0))
        okb += [cmp_le('|F(%s) - (%+g)| (S2 routine s2_f_charge)' % (nm, qexp), abs(q - qexp), 1e-12),
                cmp_le('|F(%s) - (%+g)| (fm_charge, second configuration)' % (nm, qexp), abs(q2 - qexp), 1e-12),
                cmp_le('%s charge residual |O(e^{i q a} f) - e^{i q a} O(f)|/|O|' % nm, res, 1e-12)]
        rb[nm] = dict(F=q, F_second=q2, residual=res, norm=float(abs(v0)))
    return all(okb), dict(field_charges=fc, field_charges_S2=Fch, dip_structure_sha256=ds_sha, **rb)


def k13(ctx):
    """K13 (a) S1(i) applied to U_fam (theta = 1.0) on the (P) datum must return non-closed (residual > 1e-3);
    (b) the F-charge routine of S2 returns 0 for S_L S_R^dag and -4 for I_SS (<= 1e-12)."""
    oka, ra = k13a(ctx)
    okb, rb = k13b(ctx)
    return {'pass': bool(oka and okb), 'a': ra, 'b': rb, 'sub_pass': dict(a=bool(oka), b=bool(okb))}


# ======================================================================================================================
CONTROLS = (('K0', k0), ('K1', k1), ('K2', k2), ('K3', k3), ('K4', k4), ('K5', k5), ('K6', k6), ('K7', k7),
            ('K8', k8), ('K9', k9), ('K10', k10), ('K11', k11), ('K12', k12), ('K13', k13))


def main(argv=None):
    ctx = C.startup('controls', __file__, argv)
    C.import_fst_check2(log=say)
    results, times = {}, {}
    for name, fn in CONTROLS:
        doc = (fn.__doc__ or '').strip().splitlines()
        hdr('%s -- %s' % (name, doc[0] if doc else fn.__name__))
        t0 = time.time()
        try:
            rec = fn(ctx)
        except Exception:                            # a crash is a failed control (rule 10); the traceback is logged
            tb = traceback.format_exc()
            say(tb)
            rec = {'pass': False, 'error': tb}
        times[name] = time.time() - t0
        rec['pass'] = bool(rec.get('pass', False))
        rec['seconds'] = times[name]
        results[name] = rec
        say('%s: %s [%.1f s]' % (name, 'PASS' if rec['pass'] else 'FAIL', times[name]))
    all_pass = all(results[k]['pass'] for k, _ in CONTROLS)
    hdr('Summary of the controls (run %d)' % ctx.run)
    for name, _ in CONTROLS:
        say('  %-4s %s  [%.1f s]' % (name, 'PASS' if results[name]['pass'] else 'FAIL', times[name]))
    failed = [k for k, _ in CONTROLS if not results[k]['pass']]
    say('all_pass = %s%s' % (all_pass, '' if all_pass else ' ; failed: %s -> the run series is BROKEN (rule 10)'
                             % failed))
    ctx.record['controls'] = results
    ctx.record['all_pass'] = all_pass
    ctx.record['failed'] = failed
    ctx.record['implementation_choices'] = _CACHE.get('choices', [])
    ctx.save()
    say('dip_controls finished in %.1f s' % ctx.elapsed())
    return all_pass


if __name__ == '__main__':
    main()
