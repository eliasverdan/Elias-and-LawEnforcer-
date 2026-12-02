"""tss_controls.py -- Test S, stage S0 (pins) and S1 (unit-free certification) and the controls of the frozen protocol
SR/RESULTS_2026-09-30_testS_superselected_D5.md (sec. 4).  Nothing here uses a heavy spectrum of a comparison set, computes
mu_* at any m_WR other than the named control reproductions, or combines chat4 with mu_* or with heavy spectra.

Controls (all must pass before tss_run.py runs): C0 pins/runtime/prefix; P1 chat4 (S0.1); P2 carrier, alpha~, matching
constants (S0.2); P3 zeta data and t_K by two paths (S0.3); K1-K4 the Hessian-model controls of phh_run.py; T2 the
three-family identity; T5 character-resolved spectra against Gelfand-Tsetlin counts; T6 W_B bookkeeping; R1-R4 the scale
chain (coefficients, the single-scale crossing, the KK repair LOW-mR crossings, g_L = g_R at the crossing); LA the set-(a)
loader on SYNTHETIC Test BAU-L-format records written here (round-1 F5) and on the pinned record written by the frozen Test
BAU-L code in its dry mode (referee round 2); S2A the decisive-stage arithmetic on synthetic inputs and the named control
point m_R = 1.545e9 GeV only (round-1 F6).  C0 also recomputes Test BAU-L's protocol prefix against BAUL_PREFIX_SHA.
Structural conditions (S1; recorded; FULL and OVERLAP need them): T1 the KK-extended twisted block; T3 the level-1
twisted gauge sector; T4 the in-sector Galerkin check at sigma_hi.

Usage (Codex CPython 3.12.14, PYTHONIOENCODING=utf-8):
  python tss_controls.py --run N            (real run: only after the freeze)
  TSS_DRY=1 python tss_controls.py --run N  (development: writes to SR/notes/test_s_2026-09-30/dry/)
"""
import sys
import pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import tss_common as T  # noqa: E402

ctx = T.startup('controls', __file__)
np, mp, math = T.np, T.mp, T.math
say, check = T.say, T.check
mp.mp.dps = 40
CTRL, STRUCT, PINS = {}, {}, {}


def rel(a, b):
    return abs(float(a) - float(b)) / max(abs(float(b)), 1e-300)


# ======================================================================================================================
@T.guarded('C0 pins: protocol prefix (enforced in a real run), runtime, input files', CTRL)
def c0():
    rv = T.runtime_versions()
    ok_rt = check('runtime versions %s' % rv['versions'], rv['ok'])
    ok_pins = True
    for relp, sha in T.INPUT_PINS.items():
        got, ok = T.pin_file(relp, sha)
        ok_pins &= check('pin %-72s %s' % (relp, 'MATCH' if ok else 'MISMATCH (%s)' % got), ok)
    h, n = T.prefix_hash()
    if T.DRY:
        say('  prefix: %s (marker occurrences %d) -- dry run, not enforced' % (h, n))
        ok_pref = True
    else:
        ok_pref = check('frozen prefix = EXPECTED_SHA', n == 1 and h == T.EXPECTED_SHA, h)
    hl, nl = T.baul_prefix_hash()                                  # referee round 2, finding 2: the pin is verified
    ok_l = check('Test BAU-L protocol %s: marker occurrences %d, prefix %s = BAUL_PREFIX_SHA' % (T.PROTOCOL_L.name, nl, hl),
                 nl == 1 and hl == T.BAUL_PREFIX_SHA)
    return dict(pass_=bool(ok_rt and ok_pins and ok_pref and ok_l), runtime=rv, prefix=h, markers=n, baul_prefix=hl,
                baul_markers=nl)


# ======================================================================================================================
@T.guarded('P1 S0.1 chat4: heat-kernel structure, Bloch momentum-space coefficients, canonical and physical units', CTRL)
def p1():
    rng = np.random.default_rng(20260930101)
    ok = True
    for t in range(3):
        lhs, rhs, cliff = T.gamma_trace_identity(rng)
        ok &= check('(a) tr(E^2) = 4 Tr D^4 + 4 Tr (dD)^2, draw %d' % t, rel(lhs, rhs) < 1e-12 and cliff < 1e-14,
                    'rel %.1e, Clifford %.1e' % (rel(lhs, rhs), cliff))
    say('  (a) hence f0 a4 contains (f0/(32 pi^2)) tr(E^2) = (f0/(8 pi^2)) [Tr D_F^4 + Tr (D_mu D_F)^2]: equal coefficients')
    bl = {}
    for name, g, f0, f2 in (('exp', T.bloch_g_exp, 1.0, 1.0), ('lin', T.bloch_g_lin, 1.0, 2.0)):
        c = T.bloch_coefficients(g)
        A_p, B_p, D_p = -f2 / (8 * T.PI ** 2), f0 / (16 * T.PI ** 2), f0 / (8 * T.PI ** 2) * 3 / 8
        ckin, cq = c['B'] / 0.5, c['D'] / (3 / 8)
        ok &= check('(b) Bloch %s: A = %.10f (-f2/(8 pi^2) = %.10f)' % (name, c['A'], A_p), rel(c['A'], A_p) < 1e-6)
        ok &= check('(b) Bloch %s: B = %.10f (f0/(16 pi^2) = %.10f)' % (name, c['B'], B_p), rel(c['B'], B_p) < 1e-6)
        ok &= check('(b) Bloch %s: D = %.10f (3 f0/(64 pi^2) = %.10f)' % (name, c['D'], D_p), rel(c['D'], D_p) < 1e-5)
        ok &= check('(b) Bloch %s: kinetic/quartic coefficient ratio = %.8f (1), chat4 = %.8f' % (name, ckin / cq, cq / (2 * ckin)),
                    abs(ckin / cq - 1) < 1e-5)
        bl[name] = dict(c, ratio=ckin / cq, chat4=cq / (2 * ckin))
    rows = T.canonical_route(rng)
    for i, r in enumerate(rows):
        ok &= check('(c) draw %d (f0 %.3f): physical shape m^2/M_eff^2 = %s (six x -2)' % (i, r['f0'], np.round(r['shape_over_Meff2'], 9)),
                    r['n_shape'] == 6 and max(abs(x + 2) for x in r['shape_over_Meff2']) < 1e-8 and r['grad'] < 1e-10)
        ok &= check('(c) draw %d: radial m^2/M_eff^2 = %.9f (4)' % (i, r['radial_over_Meff2']), abs(r['radial_over_Meff2'] - 4) < 1e-8)
        ok &= check('(d) draw %d: canonical sum y^2 - 8 g^2 = %.1e, lambda - rho sum y^2 = %.1e, M_i = y h %s, '
                    'M_eff^2/(lambda h^2) = %.12f, shape (canonical)/M_eff^2 = %.12f'
                    % (i, r['sum_y2_minus_8g2'], r['lambda_minus_rho_y2'], r['Mi_eq_yh'], r['Meff2_over_lambda_h2'],
                       r['shape_canonical_over_Meff2']),
                    abs(r['sum_y2_minus_8g2']) < 1e-9 and abs(r['lambda_minus_rho_y2']) < 1e-9 and r['Mi_eq_yh']
                    and abs(r['Meff2_over_lambda_h2'] - 1) < 1e-12 and abs(r['shape_canonical_over_Meff2'] + 2) < 1e-12)
    chat4 = 0.5
    ok &= check('pinned CHAT4 = %.12f equals the derived 1/2' % T.CHAT4, T.CHAT4 == chat4)
    PINS['CHAT4'] = chat4
    return dict(pass_=bool(ok), bloch=bl, canonical=rows, chat4=chat4)


# ======================================================================================================================
@T.guarded('P2 S0.2 carrier conventions (W_R mass in the spectral cone), alpha~ normalisation, matching constants', CTRL)
def p2():
    rng = np.random.default_rng(20260930202)
    ok = True
    rows = T.carrier_check(rng)
    for i, r in enumerate(rows):
        a = r['g2=g_spec']; b = r['g2=0.29']
        ok &= check('(a) draw %d: sum M_i^2/M_WR^2 at g_R = g_spec = %.12f (K_A7 = 8) ; W+- degenerate %.1e'
                    % (i, a['ratio'], a['Wpm_degenerate']), abs(a['ratio'] - T.K_A7) < 1e-9 and a['Wpm_degenerate'] < 1e-12)
        ok &= check('(a) draw %d: at g_R^2 = 0.29 the ratio times 2 c4 g^2 = %.12f (1): sum (M/M_WR)^2 = 8 g_spec^2/g_R^2'
                    % (i, b['ratio_times_2c4g2']), abs(b['ratio_times_2c4g2'] - 1) < 1e-9 and abs(b['ratio_over_8gspec2_g2'] - 1) < 1e-9)
        ok &= check('(a) draw %d: |delta_LQ H|^2/|delta_WR H|^2 = %.12f (M_LQ,vev = (g4/g_R) M_WR)' % (i, r['lq_over_wr']),
                    abs(r['lq_over_wr'] - 1) < 1e-12)
    say('  (a) consistent pairings: (M_WR = g_R w/2, M_N = (y/2) w) or (M_WR = g_R w/sqrt2 [Test BAU M2], M_N = (y/sqrt2) w);'
        ' the brief\'s (g_R w/2 with y/sqrt2) gives 16: recorded variant only')
    at = T.alpha_tilde_check()
    ok &= check('(b) T15 = sqrt(3/8)(B-L), Tr T15^2 = 1/2 ; SM hypercharges on the 16 ; 1/alpha1 = (3/5)/alphaR + (2/5)/alpha~',
                at['pass_'], str(at))
    ca2, e2 = T.casimir_adjoint(2)
    ca3, e3 = T.casimir_adjoint(3)
    ok &= check('(c) C_A(SU2) = %.12f, C_A(SU3) = %.12f' % (ca2, ca3), abs(ca2 - 2) < 1e-12 and abs(ca3 - 3) < 1e-12 and max(e2, e3) < 1e-12)
    d_wr, d_kk = 1.5 * ca2 / (12 * T.PI), (ca3 - 0.0) / (12 * T.PI)
    ok &= check('(c) DELTA_MS = (3/2) C(SU2_R)/(12 pi) = %.12f = C(SU3)/(12 pi) = %.12f (pinned %.12f)' % (d_wr, d_kk, T.DELTA_MS),
                abs(d_wr - T.DELTA_MS) < 1e-14 and abs(d_kk - T.DELTA_MS) < 1e-14)
    say('  (c) one-loop estimate of the MS-bar-consistent shift relative to the tree convention: mu_* x exp(2 pi (2 DELTA_MS)/11.5)'
        ' = x %.4f, sigma x %.4f (not a decisive number; the chain computes it exactly)'
        % (math.exp(2 * T.PI * 2 * T.DELTA_MS / 11.5), math.exp(4 * T.PI * 2 * T.DELTA_MS / 11.5)))
    # (d) round-1 F16: Chain.to_lr itself on synthetic couplings: 1/alpha_Y = 1/alpha_R + (2/3)/alpha~ - (2/3) offset
    #     (tree: offset 0; MS-bar: (2/3) DELTA_MS = 2/(12 pi)), g_L = g_R = g_2, g_3 and y_t continuous
    rng2 = np.random.default_rng(20260930212)
    devs = []
    for matching in ('tree', 'MSbar'):
        ch = T.Chain(matching)
        for t in range(5):
            ysm = [0.62 + 0.05 * rng2.uniform(), 0.52 + 0.05 * rng2.uniform(), 0.55 + 0.05 * rng2.uniform(), 0.45 + 0.1 * rng2.uniform()]
            g3o, gL, gR, gt, yto = ch.to_lr(ysm)
            aYi = (5.0 / 3.0) * 4 * T.PI / ysm[0] ** 2
            rhs = 4 * T.PI / gR ** 2 + (2.0 / 3.0) * 4 * T.PI / gt ** 2 - (2.0 / 3.0) * ch.off
            devs.append(max(abs(aYi - rhs) / aYi, abs(gL - ysm[1]), abs(gR - ysm[1]), abs(g3o - ysm[2]), abs(yto - ysm[3])))
        say('  (d) %s offset %.12f (MS-bar: (2/3) offset = %.12f = 2/(12 pi) = %.12f)' % (
            matching, ch.off, 2.0 / 3.0 * ch.off, 2.0 / (12 * T.PI)))
    ok &= check('(d) to_lr on 10 synthetic coupling sets: 1/alpha_Y = 1/alpha_R + (2/3)/alpha~ - (2/3) offset, g_L = g_R = g_2, '
                'g_3 and y_t continuous (max dev %.1e)' % max(devs), max(devs) < 1e-12)
    PINS['K_A7'] = T.K_A7
    PINS['DELTA_MS'] = T.DELTA_MS
    return dict(pass_=bool(ok), carrier=rows, alpha_tilde=at, casimirs=(ca2, ca3), to_lr_dev=max(devs))


# ======================================================================================================================
ZETA = {}


@T.guarded('P3 S0.3 zeta data (two paths) and t_K for the declared bulk content', CTRL)
def p3():
    ok = True
    coefs = T.tower_coefs()
    for key, (co, nu0, c0) in coefs.items():
        zA = T.zeta_closed(co, nu0, c0)
        zB = T.zeta_mellin(co, nu0, c0)
        tol = 1e-12 if key[0] != 's5' else 1e-11
        ok &= check('(a) %-8s zeta(0) A %s B %s ; zeta\'(0) A %s B %s' % (str(key), mp.nstr(zA[0], 10), mp.nstr(zB[0], 10),
                    mp.nstr(zA[1], 16), mp.nstr(zB[1], 16)), abs(zA[1] - zB[1]) < tol and abs(zA[0] - zB[0]) < 1e-12)
        ZETA[key] = zA
    # controls: full S^3 scalar Laplacian and the nu^2 (x nu^2) operator (RESULTS_2026-09-27_kk_thresholds.md K0 (vii), (ii))
    full = {r: [T.Fr(0), T.Fr(0), T.Fr(1)] for r in range(3)}
    ex = -mp.zeta(3) / (2 * mp.pi ** 2) - mp.log(mp.pi)
    for name, fn in (('A', T.zeta_closed), ('B', T.zeta_mellin)):
        z = fn(full, 2, 1)
        ok &= check('(b) full S^3 Laplacian path %s: zeta(0) = %s (-1), zeta\'(0) = %s (-zeta(3)/2pi^2 - ln pi = %s)'
                    % (name, mp.nstr(z[0], 12), mp.nstr(z[1], 16), mp.nstr(ex, 16)), abs(z[1] - ex) < 1e-12 and abs(z[0] + 1) < 1e-12)
        z = fn(full, 1, 0)
        ok &= check('(b) nu^2 with multiplicity nu^2 path %s: zeta(0) = %s (0), zeta\'(0) = %s (-zeta(3)/2pi^2)'
                    % (name, mp.nstr(z[0], 12), mp.nstr(z[1], 16)), abs(z[1] + mp.zeta(3) / (2 * mp.pi ** 2)) < 1e-12 and abs(z[0]) < 1e-12)
    # S^1 analytic
    Z0p = 4 * mp.zeta(0, derivative=1)
    Z1p = 2 * (mp.zeta(0, mp.mpf(1) / 3, 1) + mp.zeta(0, mp.mpf(2) / 3, 1))
    tks1 = mp.e ** ((Z0p - Z1p) / 2) * 3
    ok &= check('(c) S^1: t_K = %s (3 sqrt3/(2 pi) = %s ; pinned %.12f)' % (mp.nstr(tks1, 14), mp.nstr(3 * mp.sqrt(3) / (2 * mp.pi), 14), T.T_K_S1),
                abs(tks1 - 3 * mp.sqrt(3) / (2 * mp.pi)) < 1e-12 and abs(tks1 - T.T_K_S1) < 1e-12)
    # recorded values (s2_explore_output.txt, printed digits)
    recs = [(('s', 0), -0.28179386669985, 1e-13), (('s', 1), -0.46191646663317, 1e-13), (('co', 0), 1.00717701645, 1e-10),
            (('co', 1), 1.27339164407, 1e-10)]
    for key, val, tol in recs:
        ok &= check('(d) recorded %s zeta\'(0) = %.14f' % (str(key), val), abs(float(ZETA[key][1]) - val) < tol,
                    'here %.15f' % float(ZETA[key][1]))
    ok &= check('(d) co-exact zeta_c(0) = dim ker(scalar)_c: %s' % [mp.nstr(ZETA[('co', c)][0], 6) for c in range(3)],
                abs(ZETA[('co', 0)][0] - 1) < 1e-12 and abs(ZETA[('co', 1)][0]) < 1e-12 and abs(ZETA[('co', 2)][0]) < 1e-12)
    for c in range(3):
        co, nu0, c0 = coefs[('s', c)]
        ds = T.zeta_direct(co, nu0, c0, 3.0)
        cs = float(T.zeta_closed_s(co, nu0, c0, 3))
        ok &= check('(e) L(3,1) scalar c=%d: direct zeta(3) %.12f = closed %.12f' % (c, ds, cs), rel(ds, cs) < 1e-9)
    dT = T.su4_character_dT()
    ok &= check('(f) (T3 - T~) per character: adjoint %s (3, -3/2, -3/2), fundamental %s (-3/8, 3/8, 0)'
                % (np.round(dT['adj'], 12), np.round(dT['fund'], 12)),
                np.allclose(dT['adj'], [3, -1.5, -1.5], atol=1e-12) and np.allclose(dT['fund'], [-0.375, 0.375, 0], atol=1e-12)
                and dT['T15_is_sqrt38_BL'])
    tab = T.content_table(dT['adj'], dT['fund'])
    db0 = -22.0 / 6 * dT['adj'][0] + 2.0 / 6 * 4 * dT['fund'][0]
    ch = T.Chain('tree')
    ok &= check('(f) zero-mode db0 = %.12f = b3 - b~ of the declared G_3221 content %.12f (pinned %.1f)'
                % (db0, ch.b[0] - ch.b[3], T.DB0), abs(db0 - (ch.b[0] - ch.b[3])) < 1e-12 and abs(db0 - T.DB0) < 1e-12)
    tk, lnmuR, tot = T.t_k_from(ZETA, tab, db0)
    tkg, _, _ = T.t_k_from(ZETA, tab, -11.0, include=('V', 'A'))
    tks = mp.e ** ((ZETA[('s', 0)][1] - ZETA[('s', 1)][1]) / 2) / mp.sqrt(3)
    tk5 = mp.e ** ((ZETA[('s5', 0)][1] - ZETA[('s5', 1)][1]) / 2) / mp.sqrt(5)
    ok &= check('(g) t_K declared content = %s (pinned T_K = %.12f) ; ln(mu_* R) = %s' % (mp.nstr(tk, 15), T.T_K, mp.nstr(lnmuR, 15)),
                abs(tk - T.T_K) < 1e-11)
    say('      [pure gauge (no precursors): %s ; sum db zeta\' = %s]' % (mp.nstr(tkg, 15), mp.nstr(tot, 15)))
    ok &= check('(g) t_K scalar towers = %s (pinned %.12f; scoping 0.6318)' % (mp.nstr(tks, 15), T.T_K_SCALAR), abs(tks - T.T_K_SCALAR) < 1e-11)
    ok &= check('(g) t_K S^5/Z3 scalar towers = %s (pinned %.12f)' % (mp.nstr(tk5, 15), T.T_K_S5), abs(tk5 - T.T_K_S5) < 1e-11)
    say('  (h) gauge-parameter independence: in R_xi the unphysical modes of each massive level (longitudinal +1, exact A_y +1,'
        ' ghosts -2, real-scalar units) sit at xi lambda_n and carry net weight 0; the threshold is xi-independent (T3 checks'
        ' the spectrum)')
    PINS.update(T_K=float(tk), T_K_pure_gauge=float(tkg), T_K_SCALAR=float(tks), T_K_S5=float(tk5), T_K_S1=float(tks1),
                ln_muR=float(lnmuR), DB0=float(db0))
    return dict(pass_=bool(ok), zeta={str(k): (float(v[0]), float(v[1])) for k, v in ZETA.items()}, t_K=float(tk),
                content=tab, db0=float(db0))


# ======================================================================================================================
#  K1-K4: the Hessian-model controls (COPIED from scripts/phh_run.py; certified numbers from its frozen record)
# ======================================================================================================================
@T.guarded('K1 traces reproduce the certified three-family sample (vacuum_general_seed.py)', CTRL)
def k1():
    F = np.array([[1, 1j], [2, 1 - 1j]])
    S = np.array([[1, 1 + 1j, 0, 0], [1 - 1j, 2, 0, 0], [0, 0, -1, 0], [0, 0, 0, 3]], complex)
    X = np.array([[1, 1j], [0, 1], [1, 0], [2, 1 - 1j]])
    Yu = np.diag([1, 2, 4]).astype(complex)
    Yd = np.array([[2, 1, 0], [0, 3, 1], [1, 0, 5]], complex)
    Yn = np.array([[1, 1j, 1], [2, 5, 0], [0, 1, 3]], complex)
    Ye = np.array([[7, 0, 1j], [1, 2, 0], [0, 0, 1]], complex)
    R = np.array([[1, 1j, 0], [1j, 2, 1], [0, 1, 3]], complex)
    tr2, tr4, _ = T.traces(T.Bof(F, S, [Yu, Yd, Yn, Ye]), np.kron(T.composite(X), R))
    ok = check('Tr D^2 = 46368', abs(tr2 - 46368) < 1e-9 * 46368, 'Tr D^2 = %.6f' % tr2)
    ok &= check('Tr D^4 = 63195696', abs(tr4 - 63195696) < 1e-9 * 63195696, 'Tr D^4 = %.6f' % tr4)
    return dict(pass_=ok, tr2=tr2, tr4=tr4)


@T.guarded('K2 universal seed reproduces the certified Hessians (correlated_vacuum_run3_output.txt)', CTRL)
def k2():
    c2, c4 = 2.0, 1.0
    QB = T.QB

    def Xof(p):
        x = p[4:]
        return np.array([[x[2 * (2 * I + a)] + 1j * x[2 * (2 * I + a) + 1] for a in range(2)] for I in range(4)])

    def Vu(p):
        phi = sum(p[k] * QB[k] for k in range(4))
        tr2, tr4, _ = T.traces(np.kron(np.eye(4), phi), T.composite(Xof(p)))
        return c4 * tr4 - c2 * tr2

    def Gu(p):
        E = np.eye(20)
        X = Xof(p)
        L = []
        for k in range(20):
            e = E[k]
            dphi = sum(e[m] * QB[m] for m in range(4))
            dX = Xof(e)
            L.append((np.kron(np.eye(4), dphi), T.composite(X + dX) - T.composite(X) - T.composite(dX)))
        return np.array([[4 * np.real(np.vdot(L[i][0], L[j][0])) + 2 * np.real(np.vdot(L[i][1], L[j][1])) for j in range(20)]
                         for i in range(20)])
    E = np.eye(20)
    ok = True
    out = {}
    for name, Xm, expect in (('PS rank one', {(3, 0): 1.0}, {-3.5: 4, -4.0: 6, 0.0: 9, 8.0: 1}),
                             ('equal rank two', {(3, 0): 1.0, (2, 1): 1.0}, {-2.0: 4, 0.0: 12, 8.0: 4})):
        p = np.zeros(20)
        for (I, a), val in Xm.items():
            p[4 + 2 * (2 * I + a)] = val
        g, Hm = T.grad_hess(Vu, p, [E[k] for k in range(20)])
        lam, _, _ = T.gen_eig(Hm, Gu(p))
        match = all(sum(1 for l in lam if abs(l - k) < 1e-6) == m for k, m in expect.items()) and len(lam) == sum(expect.values())
        ok &= check('universal seed %s: spectrum %s' % (name, expect), match and np.max(np.abs(g)) < 1e-8,
                    'got %s, |grad| %.1e' % (np.round(lam, 6), np.max(np.abs(g))))
        out[name] = lam
    return dict(pass_=ok, spectra=out)


@T.guarded('K3 general seed, F = 0: six shape eigenvalues = -2 c2 (corpus A2)', CTRL)
def k3():
    ok = True
    for (c2, c4, y) in ((2.0, 1.0, T.CCVS_Y), (3.0, 0.7, (1.3, 0.6, 0.9, 1.7))):
        m = T.Model(y, c2, c4)
        r = (c2 / (2 * c4)) ** 0.25
        q = T.aligned_point(0.0, 0.3, r)
        g, Hm = T.grad_hess(m.V, q, T.eye40(T.XIDX))
        Gx = m.metric(q, T.eye40(T.XIDX))
        sub = [T.XIDX.index(i) for i in T.SHAPE_IDX]
        lam, _, _ = T.gen_eig(Hm[np.ix_(sub, sub)], Gx[np.ix_(sub, sub)])
        ok &= check('c2=%.1f c4=%.1f: shape eigenvalues = -2c2' % (c2, c4),
                    np.allclose(lam, -2 * c2, atol=1e-8 * c2) and np.max(np.abs(g)) < 1e-8, 'eigenvalues %s' % np.round(lam, 9))
    return dict(pass_=ok)


@T.guarded('K4 gauge invariance and gauge zero modes', CTRL)
def k4():
    rng = np.random.default_rng(20260927)
    m = T.Model(T.CCVS_Y, 2.0, 1.0)
    q = T.aligned_point(0.5, 2.0, 1.0) + 0.1 * rng.normal(size=40)
    F, S, X = T.unpack(q)
    U4, UL, UR = T.random_unitary(4, rng), T.random_unitary(2, rng), T.random_unitary(2, rng)
    q2 = T.pack(UL @ F @ UR.conj().T, U4 @ S @ U4.conj().T, U4 @ X @ UR.T)
    ok = check('V invariant under finite SU(4) x SU(2)_L x SU(2)_R', abs(m.V(q2) - m.V(q)) < 1e-10 * abs(m.V(q)),
               'dV = %.2e' % (m.V(q2) - m.V(q)))
    qc = T.aligned_point(0.5, 2.0, 1.0)
    g, Hm = T.grad_hess(m.V, qc, T.eye40(T.ALL40))
    GV = T.gauge_vectors(qc)
    rank = np.linalg.matrix_rank(GV, tol=1e-9)
    res = np.max(np.abs(GV @ Hm)) / np.max(np.abs(Hm))
    ok &= check('CCvS point: gauge span has dimension 12', rank == 12, 'rank %d' % rank)
    ok &= check('CCvS point: gauge vectors are Hessian null vectors', res < 1e-6, 'max |Hv|/|H| = %.1e' % res)
    return dict(pass_=ok, rank=int(rank), null_residual=float(res))


# ======================================================================================================================
@T.guarded('T2 three-family identity: shape eigenvalue -2 c2 with 2 c2 = 4 c4 M_eff^2; KK crossing at lambda = 2 c2', CTRL)
def t2():
    rng = np.random.default_rng(20260930303)
    ok = True
    rows = []
    specs = [np.array([1.0, 0.3, 0.05]), np.array([1.0, 0.1, 0.001]), np.array([1.0, 0.6, 0.3])]
    for trial, sc in enumerate(specs):
        A = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        Gf = (A + A.T) / 2 * sc[:, None] * sc[None, :]
        c2, c4 = 1.7, 0.6
        p = float(np.sum(np.abs(Gf) ** 2))
        GG = Gf @ Gf.conj().T
        qq = float(np.trace(GG @ GG).real)
        r = (c2 * p / (2 * c4 * qq)) ** 0.25
        x0 = np.zeros(16); x0[2 * (2 * 3 + 0)] = r
        g, Hm = T.grad_hess(lambda x: T.V3(x, Gf, c2, c4), x0, [np.eye(16)[k] for k in range(16)], tau=0.05 * r)
        G = T.metric3(x0, Gf)
        lam, _, _ = T.gen_eig(Hm, G)
        Mi = r ** 2 * np.linalg.svd(Gf, compute_uv=False)
        Meff2 = float(np.sum(Mi ** 4) / np.sum(Mi ** 2))
        neg = lam[lam < -1e-6 * c2]
        tw = T.X_TWISTED_16
        Pt = np.zeros((16, 16))
        for k in tw:
            Pt[k, k] = 1.0
        cr = []
        for lk in (2 * c2 * (1 - 1e-6), 2 * c2 * (1 + 1e-6)):
            lt, _, _ = T.gen_eig(Hm + lk * (Pt @ G @ Pt), G)
            cr.append(int(np.sum(lt < -1e-9 * c2)))
        good = (len(neg) == 6 and np.allclose(neg, -2 * c2, atol=1e-8 * c2) and abs(4 * c4 * Meff2 - 2 * c2) < 1e-9 * c2
                and abs(lam[-1] - 4 * c2) < 1e-8 * c2 and cr == [6, 0] and np.max(np.abs(g)) < 1e-9)
        ok &= check('trial %d: M_i = %s ; six negative at %s (-2c2 = %.4f) ; 4 c4 M_eff^2 = %.12f (2c2) ; radial %.6f (4c2) ; '
                    'negatives just below/above lambda = 2c2: %s' % (trial, np.round(Mi / Mi.max(), 4), np.round(neg, 9), -2 * c2,
                                                                     4 * c4 * Meff2, lam[-1], cr), good)
        rows.append(dict(Mi=Mi, negatives=neg, fourc4Meff2=4 * c4 * Meff2, radial=float(lam[-1]), crossing_counts=cr,
                         Meff_over_M3=math.sqrt(Meff2) / float(Mi.max())))
    return dict(pass_=ok, trials=rows)


@T.guarded('T5 character-resolved spectra: Gelfand-Tsetlin + Hodge against the Hopf-weight formulas; lowest eigenvalues', CTRL)
def t5():
    ok = True
    gt0, gt1 = T.gt_s3_table(0, 30), T.gt_s3_table(1, 30)
    ok0 = all(gt0.get(l * (l + 2)) == [T.s3_scalar_mult(l, c) for c in range(3)] for l in range(1, 30))
    ok1 = all(gt1.get((k + 1) ** 2) == [T.s3_coexact_mult(k, c) for c in range(3)] for k in range(1, 30))
    ok &= check('L(3,1) scalars (l <= 29) and co-exact 1-forms (k <= 29): GT + Hodge = Hopf-weight formulas', ok0 and ok1)
    okd = all(sum(T.s3_scalar_mult(l, c) for c in range(3)) == (l + 1) ** 2 for l in range(40)) and \
        all(sum(T.s3_coexact_mult(k, c) for c in range(3)) == 2 * k * (k + 2) for k in range(1, 40)) and \
        all(sum(T.s5_mult(l, c) for c in range(3)) == (l + 1) * (l + 2) ** 2 * (l + 3) // 12 for l in range(30))
    ok &= check('sum over characters = full dimensions (S^3 scalars (l+1)^2, co-exact 2k(k+2), S^5 harmonics)', okd)
    low = {}
    low['L31 scalar'] = [next(l * (l + 2) for l in range(0, 20) if T.s3_scalar_mult(l, c) > 0 and (l > 0 or c != 0)) for c in range(3)]
    low['L31 coexact'] = [next((k + 1) ** 2 for k in range(1, 20) if T.s3_coexact_mult(k, c) > 0) for c in range(3)]
    low['S5Z3 scalar'] = [next(l * (l + 4) for l in range(0, 20) if T.s5_mult(l, c) > 0 and (l > 0 or c != 0)) for c in range(3)]
    s1 = [min(((n + k / 3.0) ** 2) for n in range(-3, 4) if (n + k / 3.0) != 0) for k in range(3)]
    ok &= check('lowest eigenvalues (R = 1): L(3,1) scalar %s (8, 3, 3), co-exact %s (4, 4, 4), S^5/Z3 %s (12, 5, 5), S^1 %s'
                % (low['L31 scalar'], low['L31 coexact'], low['S5Z3 scalar'], np.round(s1, 6)),
                low['L31 scalar'] == [8, 3, 3] and low['L31 coexact'] == [4, 4, 4] and low['S5Z3 scalar'] == [12, 5, 5]
                and abs(s1[1] - 1 / 9) < 1e-12 and abs(s1[2] - 1 / 9) < 1e-12)
    ok &= check('declared twisted gaps: lambda_1 = %s' % T.LAMBDA1,
                T.LAMBDA1['L31'] == low['L31 scalar'][1] and T.LAMBDA1['S5Z3'] == low['S5Z3 scalar'][1] and abs(T.LAMBDA1['S1'] - s1[1]) < 1e-12)
    return dict(pass_=ok, lowest=low)


@T.guarded('T6 W_B bookkeeping: Wilson-line scan, action on the 16, Hessian coordinates, su(4), shape vs leptoquarks', CTRL)
def t6():
    ok = True
    seen = T.scan_holonomies(12)
    n_all = len(seen)
    n_h = sum(1 for v in seen.values() if v['higgs'])
    n_iso = sum(1 for v in seen.values() if v['higgs'] and v['nuRnuR_isolated'])
    n_split = sum(1 for v in seen.values() if v['higgs'] and v['majorana_split'])
    cone = [v for v in seen.values() if v['higgs'] and v['X_all_leptonic']]
    ok &= check('scan (order <= 12): classes %d (488), with Higgs %d (62), isolated nuRnuR %d (0), split triplet %d (0), '
                'cone arena (Higgs + X leptonic) %d (4)' % (n_all, n_h, n_iso, n_split, len(cone)),
                (n_all, n_h, n_iso, n_split, len(cone)) == (488, 62, 0, 0, 4))
    wb = [complex(np.exp(2j * T.PI * (1 / 3 if lab[0] != 'l' else -1.0))) for f in ('psi_L(4,2,1)', 'psi_R(4,1,2)')
          for lab, w in T.TOPO_FIELDS[f]]
    acts = []
    for v in cone:
        ph = T.fermion_phases(v['H'])
        acts.append(bool(np.allclose(ph, wb) or np.allclose(ph, np.conj(wb))))
    ok &= check('each cone class acts on the 16 exactly as W_B or W_B^-1: %s ; fermion zero modes %s'
                % (acts, [v['fermion_zero_modes'] for v in cone]), all(acts) and all(v['fermion_zero_modes'] == 4 for v in cone))
    tw, un = T.twist_split()
    cnt = dict(F=(sum(1 for k in un if k < 8), sum(1 for k in tw if k < 8)),
               S=(sum(1 for k in un if 8 <= k < 24), sum(1 for k in tw if 8 <= k < 24)),
               X=(sum(1 for k in un if k >= 24), sum(1 for k in tw if k >= 24)))
    ok &= check('Hessian coordinates (untwisted, twisted): %s (F (8,0), S (10,6), X (4,12))' % cnt,
                cnt == dict(F=(8, 0), S=(10, 6), X=(4, 12)))
    ph_lq = [T.WB_DIAG[j] * np.conj(T.WB_DIAG[3]) for j in range(3)]
    ph_shape = [T.WB_DIAG[j] for j in range(3)]
    n_tw_su4 = sum(1 for i in range(4) for j in range(4) if i != j and abs(T.WB_DIAG[i] * np.conj(T.WB_DIAG[j]) - 1) > 1e-12)
    ok &= check('su(4): %d off-diagonal twisted generators (6 = leptoquarks); shape-mode phases %s = leptoquark phases %s'
                % (n_tw_su4, np.round(ph_shape, 6), np.round(ph_lq, 6)), n_tw_su4 == 6 and np.allclose(ph_shape, ph_lq))
    sha, okp = T.pin_file('results/dt1_run.json', T.INPUT_PINS['results/dt1_run.json'])
    rec = T.json.loads((T.SR / 'results/dt1_run.json').read_text(encoding='utf-8'))
    pj = rec['b'].get('projectors_equal_WB_on_HF')
    ok &= check('recorded dt1_run.json (finite reading-A objects): projector classes equal W_B^+-1 on H_F: %s' % pj,
                okp and pj == [True, True, True, True])
    return dict(pass_=ok, counts=(n_all, n_h, n_iso, n_split, len(cone)), coordinate_split=cnt)


# ======================================================================================================================
#  S1 structural conditions
# ======================================================================================================================
@T.guarded('T1 KK-extended twisted block at the physical hierarchy (40 coordinates; lambda G on the 18 twisted ones)', STRUCT)
def t1():
    ok = True
    rows = {}
    c2, c4 = 2.0, 1.0
    tw, un = T.twist_split()
    E40 = T.eye40(T.ALL40)
    for eps in (1e-2, 1e-3):
        v = eps / 2
        m = T.Model(T.CCVS_Y, c2, c4, delta=c2 - 8 * c4 * v * v)
        q = T.aligned_point(v, 2.0, 1.0)
        g, Hm = T.grad_hess(m.V, q, E40)
        G = m.metric(q, E40)
        offH = float(np.max(np.abs(Hm[np.ix_(tw, un)])))
        offG = float(np.max(np.abs(G[np.ix_(tw, un)])))
        Ht, Gt = Hm[np.ix_(tw, tw)], G[np.ix_(tw, tw)]
        pred = -2 * c2 + 4 * c4 * (2 * v) ** 2
        lc = -pred
        l0, _, _ = T.gen_eig(Ht, Gt)
        neg0 = l0[l0 < -1e-9 * c2]
        cnt = {}
        for lab, lk in (('0.999999 lambda_c', lc * (1 - 1e-6)), ('1.000001 lambda_c', lc * (1 + 1e-6)),
                        ('2 c2 (sigma = 1)', 2 * c2), ('sigma_hi 2 c2', T.SIGMA_HI * 2 * c2)):
            lt, _, _ = T.gen_eig(Ht + lk * Gt, Gt)
            cnt[lab] = (int(np.sum(lt < -1e-12 * c2)), float(lt.min()))
        lu, nnu, ru = T.gen_eig(Hm[np.ix_(un, un)], G[np.ix_(un, un)])
        good = (np.max(np.abs(g)) < 1e-8 and offH < 1e-9 and offG == 0.0 and len(neg0) == 6
                and np.allclose(neg0, pred, atol=1e-8 * c2) and cnt['0.999999 lambda_c'][0] == 6
                and cnt['1.000001 lambda_c'][0] == 0 and cnt['2 c2 (sigma = 1)'][0] == 0 and cnt['sigma_hi 2 c2'][0] == 0
                and cnt['sigma_hi 2 c2'][1] > 0)
        ok &= check('eps %.0e: |grad| %.1e ; |Hess(tw,un)| %.1e |G(tw,un)| %.1e ; twisted negatives at lambda=0: %s (pred %.9f) ; '
                    'counts (n_neg, min) %s' % (eps, np.max(np.abs(g)), offH, offG, np.round(neg0, 9), pred, cnt), good)
        say('    untwisted spectrum (recorded; %d G-null coordinates, residual %.1e): negatives %d, min %.3e'
            % (nnu, ru, int(np.sum(lu < -1e-6 * c2)), lu.min()))
        rows['eps=%g' % eps] = dict(grad=float(np.max(np.abs(g))), offH=offH, offG=offG, twisted0=l0, pred=pred, counts=cnt,
                                    untwisted=lu, untwisted_negatives=int(np.sum(lu < -1e-6 * c2)))
    m, q, g, Hx, Gx, r = T.xblock_model(1.0, 0.5)
    twx = T.X_TWISTED_16
    Pt = np.zeros((16, 16))
    for k in twx:
        Pt[k, k] = 1.0
    cc = []
    for lk in (0.0, 2 * (1 - 1e-6), 2 * (1 + 1e-6), T.SIGMA_HI * 2):
        lt, _, _ = T.gen_eig(Hx + lk * (Pt @ Gx @ Pt), Gx)
        cc.append(int(np.sum(lt < -1e-9)))
    ok &= check('pure Majorana X block (c2 = 1): negatives at lambda = 0, 2c2(1 -+ 1e-6), sigma_hi 2c2: %s (6, 6, 0, 0)' % cc,
                cc == [6, 6, 0, 0])
    rows['pure_majorana'] = cc
    return dict(pass_=ok, rows=rows)


@T.guarded('T3 level-1 twisted gauge sector (leptoquark A_mu, exact and co-exact A_y) with vev mixing', STRUCT)
def t3():
    ok = True
    m, q, g, Hx, Gx, r = T.xblock_model(1.0, 0.5)
    tw = T.X_TWISTED_16
    Ht, Gt = Hx[np.ix_(tw, tw)], Gx[np.ix_(tw, tw)]
    X0 = T.unpack(q)[2]
    Tm = np.array([T.pack(np.zeros((2, 2), complex), np.zeros((4, 4), complex), 1j * Tg @ X0)[24:40][tw]
                   for Tg in T.lq_generators()]).T
    sh = [tw.index(k) for k in T.X_SHAPE_16]
    flat = float(np.max(np.abs(Ht @ Tm)))
    orth = float(np.max(np.abs(Tm.T @ Gt[:, sh])))
    TGT = Tm.T @ Gt @ Tm
    ok &= check('gauge directions are flat (|Hess t_a| = %.1e) and G-orthogonal to the six shape directions (%.1e); '
                'G(t_a, t_b) = %.6f x identity' % (flat, orth, TGT[0, 0]),
                flat < 1e-9 and orth < 1e-12 and np.allclose(TGT, TGT[0, 0] * np.eye(6), atol=1e-12))
    rows = []
    for sigma in (T.SIGMA_HI, 1.0 + 1e-6):
        lam = sigma * 2.0
        for gg in (0.0, 0.1, 0.5, 1.0, 3.0):
            MV2 = gg * gg * TGT[0, 0]
            physical = None
            for xi in (0.5, 1.0, 2.0):
                M, K, Mv, Mgh = T.level1_forms(Ht, Gt, Tm, lam, gg, xi)
                ev, _, _ = T.gen_eig(M, K)
                expect = sorted([lam - 2.0] * 6 + [lam + MV2] * 6 + [xi * (lam + MV2)] * 6 + [4.0 / 3.0 * lam + MV2] * 6)
                okm = np.allclose(ev, expect, atol=1e-8 * max(1.0, lam + MV2))
                ev_phys = sorted(list(ev))
                for x in [xi * (lam + MV2)] * 6:
                    j = int(np.argmin(np.abs(np.array(ev_phys) - x)))
                    ev_phys.pop(j)
                if physical is None:
                    physical = ev_phys
                okx = np.allclose(ev_phys, physical, atol=1e-8 * max(1.0, lam + MV2))
                okv = np.allclose(np.linalg.eigvalsh(Mv), lam + MV2) and np.allclose(np.linalg.eigvalsh(Mgh), xi * (lam + MV2))
                ok &= bool(okm and okx and okv and min(ev_phys) > -1e-9)
                rows.append(dict(sigma=sigma, g=gg, xi=xi, scalars=ev, physical=ev_phys, match=bool(okm), xi_indep=bool(okx),
                                 vectors_ghosts=bool(okv), min_physical=float(min(ev_phys))))
            say('    sigma %.6f g %.1f: physical scalars {shape %.6f x6, P %.6f x6, co-exact %.6f x6}, vectors %.6f x6 ; '
                'xi = 0.5, 1, 2 consistent: %s' % (sigma, gg, lam - 2.0, lam + MV2, 4.0 / 3.0 * lam + MV2, lam + MV2,
                                                    all(rw['match'] and rw['xi_indep'] for rw in rows[-3:])))
    ok &= check('spectrum = {lambda - 2c2, lambda + M_V^2, xi (lambda + M_V^2), (4/3) lambda + M_V^2} (x6 each) for every g, xi;'
                ' physical part xi-independent; no negative physical mode at sigma_hi and at sigma = 1+', ok)
    return dict(pass_=ok, flat=flat, orth=orth, GTT=float(TGT[0, 0]), rows=rows)


@T.guarded('T4 in-sector Galerkin global check (zero modes + lowest twisted multiplet) at sigma_hi; sensitivity at sigma = 0.9',
           STRUCT)
def t4():
    gk = T.Galerkin()
    rng = np.random.default_rng(20260930404)
    p = rng.normal(size=28) * 0.7
    lam = T.SIGMA_HI * 2.0
    E0, gr = gk.energy(p, lam)
    h = 1e-6
    gn = np.array([(gk.energy(p + h * np.eye(28)[k], lam, False) - gk.energy(p - h * np.eye(28)[k], lam, False)) / (2 * h)
                   for k in range(28)])
    gchk = float(np.max(np.abs(gr - gn)) / np.max(np.abs(gn)))
    ok = check('analytic gradient against central differences: max rel %.1e' % gchk, gchk < 1e-7)
    # quadrature exactness: the quadratic KK energy of a shape fluctuation reproduces lambda (Hess + lambda G)
    pS = gk.p_sm()
    d = np.zeros(28)
    d[2 * (2 + 0 * 4 + 1 * 2 + 0)] = 1.0                            # Re x_{j=0, a=1, i=z1}: shape direction e_0 (x) e_1 times z1
    e_eps = [(gk.energy(pS + t * d, lam, False) - gk.e_sm()) / t ** 2 for t in (1e-3, 2e-3)]
    quad = (4 * e_eps[0] - e_eps[1]) / 3
    # expected: 1/2 (lambda - 2 c2) G(v, v) <|z1|^2> with G(v, v) = 4 r^2 = 4 (per unit real amplitude), <|z1|^2> = 1/2
    exp_q = 0.5 * (lam - 2.0) * 4.0 * 0.5
    ok &= check('quadratic shape-mode energy %.9f = (1/2)(lambda - 2 c2) G <|z1|^2> = %.9f' % (quad, exp_q), abs(quad - exp_q) < 1e-6)
    res = {}
    for sigma, n in ((T.SIGMA_HI, 40), (1.0, 20), (0.9, 20)):
        r = gk.search(sigma, n, 20260930500 + int(1000 * sigma))
        res['%.6f' % sigma] = r
        say('    sigma %.6f: min E %.12f (E_SM %.12f) ; twisted norm %.3e ; starts below E_SM %d of %d'
            % (sigma, r['E_min'], r['E_SM'], r['twisted_norm'], r['n_below'], n))
    hi = res['%.6f' % T.SIGMA_HI]
    ok &= check('sigma_hi: nothing below the SM orbit (min E - E_SM = %.2e)' % (hi['E_min'] - hi['E_SM']),
                hi['E_min'] >= hi['E_SM'] - 1e-9 * abs(hi['E_SM']) and hi['n_below'] == 0)
    lo = res['%.6f' % 0.9]
    ok &= check('search sensitivity: at sigma = 0.9 a lower configuration is found (min E - E_SM = %.3e)' % (lo['E_min'] - lo['E_SM']),
                lo['E_min'] < lo['E_SM'] - 1e-4)
    return dict(pass_=ok, grad_check=gchk, quadratic=quad, searches=res)


# ======================================================================================================================
#  R1-R4: scale-chain controls (reproductions named by the design brief; no other m_WR is evaluated)
# ======================================================================================================================
@T.guarded('R1 two-loop coefficients: SM (reference values) and the declared G_3221 content', CTRL)
def r1():
    ch = T.Chain('tree')
    ok = check('SM b = %s (41/10, -19/6, -7)' % np.round(ch.bSM, 10), np.allclose(ch.bSM, [41 / 10, -19 / 6, -7], atol=1e-12))
    ok &= check('SM B = reference (max dev %.1e)' % np.max(np.abs(ch.BSM - T.BSM_REF)), np.max(np.abs(ch.BSM - T.BSM_REF)) < 1e-12)
    ok &= check('G_3221 + Phi + chi_L + chi_R: b = %s (-7, -17/6, -17/6, 9/2)' % np.round(ch.b, 10),
                np.allclose(ch.b, [-7, -17 / 6, -17 / 6, 4.5], atol=1e-12))
    bD, _ = T.coeffs(T.LRF, T.LR_FERM, T.CONTENTS['LR-Delta'])
    ok &= check('LR-Delta (control content): b = %s (-7, -7/3, -7/3, 7)' % np.round(bD, 10), np.allclose(bD, [-7, -7 / 3, -7 / 3, 7], atol=1e-12))
    return dict(pass_=ok)


@T.guarded('R2 the single-scale crossing alpha3 = alpha~ with alpha_R = alpha_2 (Test LR; quotient_running control)', CTRL)
def r2():
    ok = True
    out = {}
    for loops, ref in ((2, 4.518e13), (1, 5.171e13)):
        mu = T.Chain('tree', loops=loops).corner()
        out[loops] = mu
        ok &= check('%d-loop SM: mu_c = %.5e GeV (record %.3e)' % (loops, mu, ref), rel(mu, ref) < 1e-3)
    ok &= check('2-loop mu_c against Test LR central (jl_fits: 4.51803e13): rel %.1e' % rel(out[2], 4.51803e13), rel(out[2], 4.51803e13) < 1e-3)
    return dict(pass_=ok, mu_c=out)


@T.guarded('R3 KK repair LOW-mR crossings (quotient_running_output.txt: alpha3 = alpha~ at 1/a, g_L = g_R at m_R)', CTRL)
def r3():
    ok = True
    rows = []
    for content, mR, loops, ref in (('LR-chi', 1.545e9, 2, 5.016e17), ('LR-chi', 2.213e9, 1, 5.038e17),
                                    ('LR-Delta', 1.699e6, 2, 5.017e17), ('LR-Delta', 5.412e6, 1, 5.038e17)):
        ch = T.Chain('tree', loops=loops, content=content)
        mu, y = ch.crossing(mR)
        ok &= check('%s %d-loop, m_R = %.4e: crossing %.5e GeV (1/a record %.3e)' % (content, loops, mR, mu, ref), rel(mu, ref) < 1e-3)
        rows.append((content, loops, mR, mu, ref))
    return dict(pass_=ok, rows=rows)


@T.guarded('R4 g_L = g_R at the single-scale crossing (Test LR: 0.540744)', CTRL)
def r4():
    ch = T.Chain('tree')
    mu = ch.corner()
    g2 = ch.g2_at(mu)
    ok = check('g_2(mu_c) = %.6f (Test LR 0.540744)' % g2, abs(g2 - 0.540744) < 1e-4)
    return dict(pass_=ok, g2=g2)


# ======================================================================================================================
#  LA and S2A (round-1 F5, F6): the set-(a) loader and the decisive-stage arithmetic
# ======================================================================================================================
SYNTH_BAUL_BASE = T.OUT / 'tss_synth_baul' / ('run%d' % ctx.run)


@T.guarded('LA the set-(a) loader on SYNTHETIC Test BAU-L-format records (v4 layout: the strict records of the L-II union '
           'and of L-II+, both X-parities; counts, records, signs, completeness, first run, F-L rows) and on the pinned record '
           'of the frozen Test BAU-L code', CTRL)
def la():
    import copy
    ok = True
    pref = T.SYNTH_BAUL_PREFIX
    quiet = lambda *a: None

    def load(**kw):
        kw.setdefault('pattern', T.SYNTH_BAUL_PATTERN)
        kw.setdefault('log', quiet)
        return T.load_set_a(**kw)

    def summary(res):
        return dict(by_card=res['by_card'], fl=res['n_fl'], dup=res['n_dup'], a=len(res['a']), P=res['n_parity']['P'],
                    PZ=res['n_parity']['PZ'], both=res['n_both'], a_prime=len(res['a_prime']),
                    dc=res['labels']['doublet_content']['label'], dc_parity=res['labels']['doublet_content']['parity'],
                    L_II=res['labels']['L_II']['primary'], L_II_plus=res['labels']['L_II_plus']['primary'])
    got, exp = {}, {}
    for case, what in (('ok', 'the spectra read from the strict records of the L-II union (L-II, L-II-U, L-II-Y) and of '
                              'L-II+, checked against the jobs; the zero-strict jobs read; V3-L, V4-L, V-capG, V6-L and the '
                              'pooled items ignored; the non-reproduced and non-strict F-L rows excluded; three duplicate '
                              'spectra counted once, one under both X-parities; the JSON strings inf read as numbers'),
                       ('empty', 'no strict pass in any cone card or F-L row: accepted with set (a) empty; the excluded '
                                 'cards\' strict passes not read')):
        p, exp[case] = T.write_synthetic_baul(SYNTH_BAUL_BASE / case, 1, pref, T.SYNTH_CAP, 20260930601, case)
        res = load(run_n=1, root=SYNTH_BAUL_BASE / case, expected_prefix=pref, log=say if case == 'ok' else quiet)
        got[case] = summary(res)
        ok &= check('record "%s" (%s): %s (expected %s; %s)' % (case, p.name, got[case], exp[case], what),
                    got[case] == exp[case])
        if case == 'ok':
            okt = (all(('PZ' in e['parities']) if e['source'] == 'BAU-L L-II+' else ('P' in e['parities']) for e in res['a'])
                   and all(e['vt'] < 0 for e in res['a'] if e['parities'] == ['P'])
                   and all(e['vt'] > 0 for e in res['a'] if e['parities'] == ['PZ'])
                   and sum(1 for e in res['a'] if sorted(e['parities']) == ['P', 'PZ']) == 1
                   and len(T.parity_subset(res['a'], 'P')) + len(T.parity_subset(res['a'], 'PZ')) - 1 == len(res['a']))
            ok &= check('X-parity tags: L-II, L-II-U, L-II-Y and F-L entries P (vt < 0), L-II+ entries P o Z2^L (vt > 0), '
                        'the shared spectrum in both subsets', bool(okt))
    for case in ('count', 'count_plus', 'sign', 'union', 'records', 'card', 'dry', 'synthetic', 'prefix', 'run_field',
                 'missing_job', 'missing_verdict', 'fl_count', 'fl_failed', 'fl_synthetic', 'fl_vt', 'incomplete'):
        T.write_synthetic_baul(SYNTH_BAUL_BASE / case, 1, pref, T.SYNTH_CAP, 20260930601, case)
        try:
            load(run_n=1, root=SYNTH_BAUL_BASE / case, expected_prefix=pref)
            msg, rej = 'accepted', False
        except RuntimeError as e:
            msg, rej = str(e), str(e).startswith('INCOMPLETE')
        ok &= check('record broken by "%s" is refused (INCOMPLETE)' % case, rej, msg[:150])
    base = SYNTH_BAUL_BASE / 'first'
    T.write_synthetic_baul(base, 1, pref, T.SYNTH_CAP, 20260930602, 'ok')
    T.write_synthetic_baul(base, 2, pref, T.SYNTH_CAP, 20260930603, 'ok')
    try:
        load(run_n=2, root=base, expected_prefix=pref)
        rej2 = False
    except RuntimeError as e:
        rej2 = 'earlier complete' in str(e)
    acc1 = len(load(run_n=1, root=base, expected_prefix=pref)['a']) == exp['ok']['a']
    ok &= check('first-complete-run rule: run 2 refused while run 1 is complete; run 1 read', rej2 and acc1)
    base2 = SYNTH_BAUL_BASE / 'first_incomplete'
    T.write_synthetic_baul(base2, 1, pref, T.SYNTH_CAP, 20260930604, 'incomplete')
    T.write_synthetic_baul(base2, 2, pref, T.SYNTH_CAP, 20260930605, 'ok')
    acc2 = len(load(run_n=2, root=base2, expected_prefix=pref)['a']) == exp['ok']['a']
    ok &= check('an INCOMPLETE earlier run does not block: run 2 read after an incomplete run 1', acc2)
    for tag, kw in (('a missing file', dict(run_n=3, root=base, expected_prefix=pref)),
                    ('an unpinned Test BAU-L prefix (TO_BE_PINNED)',
                     dict(run_n=1, root=SYNTH_BAUL_BASE / 'ok', expected_prefix='TO_BE_PINNED')),
                    ('the pinned Test BAU-L prefix (BAUL_PREFIX_SHA, the real-run default) against a record written under '
                     'another prefix', dict(run_n=1, root=SYNTH_BAUL_BASE / 'ok', expected_prefix=None))):
        try:
            load(**kw)
            rej3 = False
        except RuntimeError as e:
            rej3 = str(e).startswith('INCOMPLETE')
        ok &= check('%s is refused (INCOMPLETE)' % tag, rej3)
    try:
        T._check_count('synthetic card', [1, 2], dict(n_passing_strict=3))
        rej4 = False
    except RuntimeError:
        rej4 = True
    ok &= check('the count check refuses a strict count that differs from n_passing_strict (both sets use it)', rej4)
    # the pinned record written by the frozen Test BAU-L code in its dry mode (referee round 2, finding 5): its top-level
    # flags patched in memory, so that the loader runs on Test BAU-L's own field layout (synthetic texture, not physics)
    sha, okp = T.pin_file(T.BAUL_DRY_RECORD, T.INPUT_PINS[T.BAUL_DRY_RECORD])
    d0 = T.json.loads((T.SR / T.BAUL_DRY_RECORD).read_text(encoding='utf-8')) if okp else {}
    src = (d0.get('source_sha256') or {}).get('baul_run.py')
    okf = okp and src == T.BAUL_RUN_PY_FROZEN and d0.get('dry_run') is True and d0.get('synthetic') is True
    ok &= check('pinned record %s: sha256 %s, written by baul_run.py %s (frozen %s), dry and synthetic'
                % (T.BAUL_DRY_RECORD, 'MATCH' if okp else 'MISMATCH (%s)' % sha, src, T.BAUL_RUN_PY_FROZEN[:8]), okf)

    def patched():
        d = copy.deepcopy(d0)
        d.update(run=1, frozen_prefix_sha256=pref, dry_run=False, synthetic=False)
        d['card_FL']['synthetic'] = False
        d['card_FL'].setdefault('counts', {})['strict'] = sum(1 for x in d['card_FL'].get('rows', [])
                                                             if x.get('evaluated') and x.get('reproduced') and x.get('strict_L'))
        return d

    def union_rec(d, h, i=0):
        return d['verdict']['L-II union']['strict_records'][h][i]

    def drop(d):
        d['verdict']['L-II union']['strict_records']['H2'].pop()

    def vt_plus(d):
        union_rec(d, 'H1')['sgn'] = 1

    def other_card(d):
        union_rec(d, 'H1')['card'] = 'V4-L'

    def count(d):
        d['jobs']['L-II-U|H1']['summary']['n_passing_strict'] = 3

    def no_dc(d):
        del d['verdict']['doublet content']

    def fl_failed(d):
        d['card_FL_status'] = 'FAILED: test'

    def off(d):
        m = union_rec(d, 'H1')['M']
        m[2] = m[2] * 1.000001
    gotf, okb = None, False
    if okf:
        res = T.set_a_from_record(patched(), pref, 1, log=quiet, name='frozen-code record')
        gotf = dict(a=len(res['a']), P=res['n_parity']['P'], PZ=res['n_parity']['PZ'], a_prime=len(res['a_prime']),
                    records=res['n_records'], dc=res['labels']['doublet_content']['label'],
                    dc_parity=res['labels']['doublet_content']['parity'])
        expf = dict(a=5, P=5, PZ=0, a_prime=41, records={'L-II union|H1': 2, 'L-II union|H2': 3, 'L-II+|H1': 0, 'L-II+|H2': 0},
                    dc='PASS', dc_parity='X-parity P')
        ok &= check('frozen-code record, flags patched in memory: accepted, %s (expected %s, as the referee found)'
                    % (gotf, expf), gotf == expf)
        refused = []
        for name, fn in (('a union record dropped', drop), ('a union record with vt > 0', vt_plus),
                         ('a union record of another card', other_card), ('an n_passing_strict mismatch', count),
                         ("'doublet content' missing", no_dc), ('card F-L FAILED', fl_failed),
                         ('a record spectrum off by 1e-6', off)):
            d = patched()
            fn(d)
            try:
                T.set_a_from_record(d, pref, 1, log=quiet, name='frozen-code record')
                refused.append((name, False))
            except RuntimeError as e:
                refused.append((name, str(e).startswith('INCOMPLETE')))
        okb = all(r for _, r in refused)
        ok &= check('frozen-code record: broken variants refused (INCOMPLETE): %s' % refused, okb)
    return dict(pass_=bool(ok), got=got, expected=exp, frozen_record=gotf)


@T.guarded('S2A the decisive-stage arithmetic (synthetic inputs and the named control point m_R = 1.545e9 GeV only)', CTRL)
def s2a():
    ok = True
    # (a) the two MS-bar constants: corner ratio exp(1/22) at one loop (synthetic SM couplings), crossing ratio at the named
    #     R3 point (LR-chi, two loops) exp(2 pi (2 DELTA_MS)/11.5) = 1.0908
    cms = T.Chain('MSbar', loops=1, sm_scale=T.SYNTH_SM_SCALE).corner()
    ctr = T.Chain('tree', loops=1, sm_scale=T.SYNTH_SM_SCALE).corner()
    ok &= check('(a) one-loop corner ratio MS-bar/tree = %.8f (exp(1/22) = %.8f; synthetic couplings)' % (cms / ctr, math.exp(1 / 22.0)),
                abs(cms / ctr / math.exp(1 / 22.0) - 1) < 3e-3)
    mu_ms, _ = T.Chain('MSbar').crossing(1.545e9)
    mu_tr, _ = T.Chain('tree').crossing(1.545e9)
    exp_r = math.exp(2 * T.PI * 2 * T.DELTA_MS / 11.5)
    ok &= check('(a) m_R = 1.545e9 GeV (LR-chi, two loops): MS-bar/tree crossing = %.5f (exp(2 pi 2 DELTA_MS/11.5) = %.5f)'
                % (mu_ms / mu_tr, exp_r), abs(mu_ms / mu_tr / exp_r - 1) < 1e-2)
    # (b) sigma_of and meff_star
    devb = 0.0
    for mu, M in ((3.3e13, 1.1e14), (7.0e12, 2.0e12), (1.0e15, 4.4e15)):
        devb = max(devb, abs(T.sigma_of(mu, M) / (mu ** 2 / (2 * T.T_K ** 2 * M ** 2)) - 1),
                   abs(T.meff_star(mu) / (mu / (math.sqrt(2.0) * T.T_K)) - 1))
    ok &= check('(b) sigma_of = mu^2/(2 t_K^2 M^2) and meff_star = mu/(sqrt2 t_K) (max rel dev %.1e)' % devb, devb < 1e-14)
    # (c) capping (synthetic chain): m_WR(L1) above the corner -> SINGLE-SCALE-CAPPED, sigma = corner^2/(2 t_K^2 M_eff^2)
    ch = T.Chain('MSbar', sm_scale=T.SYNTH_SM_SCALE)
    corner = ch.corner()
    ec = dict(M=[1e8, 1e11, 4.0 * math.sqrt(8.0) * corner])
    rc = T.evaluate_entry(ec, ch, corner)
    Ms, s2, meff = T.spec_stats(ec['M'])
    okc = (rc['flag'] == 'SINGLE-SCALE-CAPPED' and rc['mu'] == corner
           and abs(rc['sigma'] / (corner ** 2 / (2 * T.T_K ** 2 * meff ** 2)) - 1) < 1e-14 and rc['mWR_eff'] == corner)
    eu = dict(M=[1e6, 1e9, 0.5 * corner])
    ru = T.evaluate_entry(eu, ch, corner)
    _, s2u, meffu = T.spec_stats(eu['M'])
    oku = (ru['flag'] == 'OK' and ru['mu'] > ru['mWR'] and abs(ru['mWR'] - math.sqrt(s2u / 8.0)) < 1e-6 * ru['mWR']
           and abs(ru['sigma'] / (ru['mu'] ** 2 / (2 * T.T_K ** 2 * meffu ** 2)) - 1) < 1e-14)
    ok &= check('(c) capped entry: flag %s, mu = corner %s, sigma = corner^2/(2 t_K^2 M_eff^2); uncapped entry: flag %s, '
                'm_WR = sqrt(sum M^2/8), mu_* > m_WR' % (rc['flag'], rc['mu'] == corner, ru['flag']), okc and oku)
    # (d) labels on hand-built lists (values exactly at sigma_hi and sigma_lo included)
    hi, lo = T.SIGMA_HI, T.SIGMA_LO
    cases = [([3.0, 5.0], 1.0, True, 'OVERLAP'), ([3.0, 5.0], 3.0, True, 'FULL'), ([3.0, 0.1], 1.0, True, 'OVERLAP'),
             ([1.0, 0.1], 1.0, True, 'MARGINAL'), ([0.1, 0.5], 0.1, True, 'FAIL'), ([hi, 0.1], 0.1, True, 'OVERLAP'),
             ([lo, lo], 0.1, True, 'FAIL'), ([hi, hi], hi, True, 'FULL'), ([hi * (1 - 1e-12), 1.0], 0.1, True, 'MARGINAL'),
             ([lo * (1 + 1e-12), 0.1], 0.1, True, 'MARGINAL'), ([3.0, 5.0], 3.0, False, 'MARGINAL (S1 STRUCTURAL FAIL)'),
             ([3.0, 0.1], 0.1, False, 'MARGINAL (S1 STRUCTURAL FAIL)'), ([], 3.0, True, 'EMPTY')]
    okd = True
    for sig, cap, s1, want in cases:
        got = T.decisive_label(sig, cap, s1)
        okd &= (got == want)
        if got != want:
            say('    label case %s cap %s s1 %s: got %s, want %s' % (sig, cap, s1, got, want))
    rows = [dict(sigma=3.0, flag='OK'), dict(sigma=float('inf'), flag='NO-CROSSING'), dict(sigma=9.0, flag='ABOVE-PLANCK'),
            dict(sigma=0.1, flag='SINGLE-SCALE-CAPPED')]
    l1 = T.label_of_rows(rows, dict(sigma=0.1, flag='SINGLE-SCALE-CAPPED'), True)
    l2 = T.label_of_rows([dict(sigma=float('inf'), flag='NO-CROSSING'), dict(sigma=0.1, flag='OK')], None, True)
    okd &= (l1 == ('OVERLAP', 2, 1) and l2 == ('FAIL', 1, 0))
    pu = [T.pu_label('a', 'OVERLAP', 'OVERLAP', True), T.pu_label('a', 'OVERLAP', 'MARGINAL', True),
          T.pu_label('a', 'FAIL', 'EMPTY', True), T.pu_label('b', 'OVERLAP', 'OVERLAP', True), T.pu_label('b', 'FAIL', 'FAIL', True),
          T.pu_label('a', 'FULL', 'FULL', False), T.pu_label('a', 'FAIL', 'OVERLAP', True),
          T.pu_label('a', 'FAIL', 'OVERLAP', False), T.pu_label('a', 'FAIL', 'MARGINAL', True)]
    okd &= pu == ['P_U SUPERSELECTED', 'P_U INCONCLUSIVE', 'P_U REFORMULATION', 'P_U INCONCLUSIVE', 'P_U INCONCLUSIVE',
                  'P_U INCONCLUSIVE', 'P_U SUPERSELECTED', 'P_U REFORMULATION', 'P_U REFORMULATION']
    ok &= check('(d) %d label cases (sigma_hi and sigma_lo inclusive); ABOVE-PLANCK and NO-CROSSING rows excluded and counted, '
                'only SINGLE-SCALE-CAPPED counted as capped (%s, %s); P_U logic %s' % (len(cases), l1, l2, pu), okd)
    # (e) sigma(L1) <= sigma(L2) and m_WR(L2) < m_WR(L1) on synthetic spectra (synthetic chain)
    syn = T.synthetic_set(12, 20260930611, T.SYNTH_CAP)
    oke = True
    for e in syn:
        a1 = T.evaluate_entry(e, ch, corner)
        a2 = T.evaluate_entry(e, ch, corner, link='L2')
        oke &= (a2['mWR'] < a1['mWR'] and a1['sigma'] <= a2['sigma'] * (1 + 1e-12))
    ok &= check('(e) 12 synthetic spectra: m_WR(L2) < m_WR(L1) and sigma(L1) <= sigma(L2)', oke)
    # (f) label B: subset r >= 1 and evaluation at m_WR = m_gen (synthetic chain, synthetic m_gen)
    mg = T.SYNTH_M_R_GEN
    sub = T.select_B(syn, mg)
    want_sub = [e for e in syn if math.sqrt(T.spec_stats(e['M'])[1]) >= math.sqrt(8.0) * mg]
    rowsB = [T.evaluate_entry(e, ch, corner, m_fixed=mg, m_gen=mg) for e in sub]
    muB, flagB, _ = ch.mu_star(mg, corner)
    okf = (sub == want_sub and 0 < len(sub) < len(syn) and all(r['mu'] == muB and r['mWR'] == mg for r in rowsB)
           and all(abs(r['sigma'] / (muB ** 2 / (2 * T.T_K ** 2 * r['meff'] ** 2)) - 1) < 1e-14 for r in rowsB)
           and all(r['r'] >= 1 for r in rowsB))
    labB = T.label_of_rows(rowsB, T.evaluate_entry(dict(M=[0.0, 0.0, T.SYNTH_CAP]), ch, corner, m_fixed=mg, m_gen=mg), True)
    empty = T.label_of_rows([T.evaluate_entry(e, ch, corner, m_fixed=mg * 1e6, m_gen=mg * 1e6)
                             for e in T.select_B(syn, mg * 1e6)], None, True)[0]
    okf &= (empty == 'EMPTY')
    ok &= check('(f) label B: subset r >= 1 selected (%d of %d), all at m_WR = m_gen with one mu_*, sigma formula; label %s; an '
                'empty subset gives %s' % (len(sub), len(syn), labB[0], empty), okf)
    return dict(pass_=bool(ok), corner_ratio_1loop=cms / ctr, crossing_ratio_R3=mu_ms / mu_tr)


# ======================================================================================================================
for part in (c0, p1, p2, p3, k1, k2, k3, k4, t2, t5, t6, r1, r2, r3, r4, la, s2a, t1, t3, t4):
    part()

T.hdr('SUMMARY')
all_pass = all(CTRL.get(k, {}).get('pass') is True for k in T.CONTROL_NAMES)
s1_pass = all(STRUCT.get(k, {}).get('pass') is True for k in T.STRUCTURAL_NAMES)
for k in T.CONTROL_NAMES:
    say('  control    %-4s %s' % (k, 'PASS' if CTRL.get(k, {}).get('pass') else 'FAIL/MISSING'))
for k in T.STRUCTURAL_NAMES:
    say('  structural %-4s %s' % (k, 'PASS' if STRUCT.get(k, {}).get('pass') else 'FAIL/MISSING'))
say('  pins: %s' % PINS)
say('\n  all controls pass: %s ; S1 structural conditions: %s' % (all_pass, 'PASS' if s1_pass else 'FAIL'))
T.write_json(ctx, dict(controls=CTRL, structural=STRUCT, pins=PINS, all_pass=bool(all_pass), s1_structural_pass=bool(s1_pass)))
