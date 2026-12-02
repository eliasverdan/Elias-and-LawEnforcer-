"""jl_J_run.py -- test J of the frozen protocol RESULTS_2026-09-24_adjoint_parity_tests.md: J.1 (the adjoint's orbit),
J.2 (alignment of the heavy condensate: linear heavy scan, cone heavy scan, light-adjoint scan, random box) and J.3
(origin of the adjoint). J.4 (running fits) is in jl_fits.py. The pool workers import this module without running
the main block."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import jl_common as J
import math, json, time, itertools
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.integrate import solve_ivp
from scipy.optimize import minimize


def work(args):
    """pool worker: one grid point."""
    kind, p, seed, nrand, check_bound = args
    rng = np.random.default_rng(seed)
    out = dict()
    if check_bound:
        fun, dim = (J.vj, 20) if kind == 'J' else (J.vlr, 37)
        mb = J.quartic_min_on_sphere(fun, p, rng, dim, nstart=16)
        out['quartic_min'] = mb
        if mb < -1e-10:
            out.update(cls='UNBOUNDED', V=None, gap=None, amb=False)
            return out
    r = J.solve_point(kind, p, rng, nrand=nrand)
    z = r['z']
    if kind in ('J', 'cone'):
        a, tau, X = J.unpack_J(z)
        out.update(a=a.tolist(), tau=float(tau), absA=float(np.linalg.norm(a)), t=float(np.sum(np.abs(X) ** 2)),
                   orbit=J.orbit_of(a))
    else:
        a, tL, tR, XL, XR = J.unpack_LR(z)
        out.update(a=a.tolist(), tauL=float(tL), tauR=float(tR), tXL=float(np.sum(np.abs(XL) ** 2)),
                   tXR=float(np.sum(np.abs(XR) ** 2)))
    out.update(cls=r['cls'], V=r['V'], gap=r['gap'], amb=r['ambiguous'], d=r['info'].get('d'))
    return out


def say(*a):
    print(*a, flush=True)


def adjacent_pair(cells):
    s = set(cells)
    return any((i + 1, j) in s or (i, j + 1) in s for (i, j) in s)


if __name__ == '__main__':
    J.startup(__file__)
    t00 = time.time()
    rng = np.random.default_rng(424242)
    ctrl = json.loads((J.RESULTS / 'jl_controls.json').read_text(encoding='utf-8'))
    ctrl_ok = all(v['ok'] for v in ctrl['verdicts'].values())
    say('controls (results/jl_controls.json): all pass = %s' % ctrl_ok)
    K6 = ctrl['K-J6']
    L1a, L1b = J.lock_L1()
    lam0_L2 = K6['lam_s_mR']
    L2a, L2b = J.lock_L2(lam0_L2)
    LOCKS = {'L1': (L1a, L1b), 'L2': (L2a, L2b)}
    say('locks: L1 (alpha, beta) = (%.9f, %.9f), lambda0 = %.9f ; L2 lambda0 = lambda_s(m_R) = %.9f -> (%.9f, %.9f)'
        % (L1a, L1b, L1a + L1b, lam0_L2, L2a, L2b))
    rec = dict(locks={k: dict(alpha=v[0], beta=v[1], lam0=v[0] + v[1]) for k, v in LOCKS.items()}, controls_ok=ctrl_ok)

    # ==============================================================================================================
    say('\n==== J.1 (i) tree-level orbit of the SU(4) adjoint ====')
    def fA(y, p):
        V, g = J._VA(J.BD @ y, p)
        return V, J.BD.T @ g
    N1 = 4000
    counts = dict()
    n_bounded = 0
    rows_a30 = []
    for k in range(N1):
        a3 = rng.uniform(-1, 1); l1 = rng.uniform(0.05, 1); l2 = rng.uniform(-0.5, 0.5)
        if not (l1 + l2 / 4 > 0 and l1 + 7 * l2 / 12 > 0):
            continue
        n_bounded += 1
        pa = J.params(mA2=-1.0, a3=a3, lA1=l1, lA2=l2)
        best = None
        starts = [s * J.BD.T @ J.A31 for s in (0.5, 1.0, -0.5, -1.0)] + [J.BD.T @ J.A22 * s for s in (0.7, -0.7)] \
            + [rng.normal(size=3) for _ in range(6)]
        for y0 in starts:
            r = minimize(fA, y0, args=(pa,), jac=True, method='L-BFGS-B', options=dict(maxiter=5000, ftol=1e-16, gtol=1e-13))
            if best is None or r.fun < best.fun:
                best = r
        o = J.orbit_of(J.BD @ best.x)
        counts[o] = counts.get(o, 0) + 1
    frac31 = counts.get('31', 0) / n_bounded
    say('  bounded points %d of %d ; global-minimum orbits %s ; fraction on (3,1) = %.4f' % (n_bounded, N1, counts, frac31))
    # analytic check at a3 = 0 (D4): (3,1) iff lambda_2 < 0
    chk = []
    for l2 in np.linspace(-0.45, 0.45, 19):
        if abs(l2) < 1e-12:
            continue
        pa = J.params(mA2=-1.0, a3=0.0, lA1=0.5, lA2=float(l2))
        best = None
        for y0 in [s * J.BD.T @ J.A31 for s in (1.0, -1.0)] + [J.BD.T @ J.A22] + [rng.normal(size=3) for _ in range(6)]:
            r = minimize(fA, y0, args=(pa,), jac=True, method='L-BFGS-B', options=dict(maxiter=5000, ftol=1e-16, gtol=1e-13))
            if best is None or r.fun < best.fun:
                best = r
        o = J.orbit_of(J.BD @ best.x)
        chk.append((float(l2), o, o == ('31' if l2 < 0 else '22')))
    say('  D4 check at a3 = 0, lambda_1 = 0.5: all agree = %s' % all(c[2] for c in chk))
    rec['J1_tree'] = dict(n_bounded=n_bounded, counts=counts, frac31=frac31, D4_check=chk)

    say('\n==== J.1 (ii) one loop ====')
    co = J.adjoint_beta_coeffs(4)
    c1, c2 = float(co['box'][0]), float(co['box'][1])
    say('  gauge box: 16 pi^2 beta_l1 contains %.10f g^4 ; 16 pi^2 beta_l2 contains %.10f g^4 (projection residual %.1e)'
        % (c1, c2, co['proj_residual']))
    say('  scalar loop: 11 %s 12 %s 22 %s ; leg Casimir C2 = %.6f' % (co['scalar']['11'], co['scalar']['12'],
                                                                    co['scalar']['22'], co['C2']))
    # declared ultraviolet check: r = tr A^4/(tr A^2)^2 on the orbits; gauge box along each orbit ~ c1 + r c2
    say('  gauge-box quartic along the orbits: (3,1) c1 + 7/12 c2 = %.6f ; (2,2) c1 + 1/4 c2 = %.6f'
        % (c1 + 7 / 12 * c2, c1 + 0.25 * c2))
    g4R, mR, Lam = K6['g4_mR'], K6['mR'], K6['Lambda']
    b4 = -29.0 / 3.0
    tR = math.log(mR)
    def g_of_t(t):
        return 1.0 / math.sqrt(1.0 / g4R ** 2 - b4 / (8 * math.pi ** 2) * (t - tR))
    def rhs(t, y):
        return J.adjoint_beta(y, g_of_t(t), co) / (16 * math.pi ** 2)
    runs = {}
    for lab, tUV in (('Lambda', math.log(Lam)), ('MPl', math.log(J.MPL_RED))):
        sol = solve_ivp(rhs, (tUV, tR), [0.0, 0.0], rtol=1e-11, atol=1e-14)
        l1R, l2R = sol.y[:, -1]
        runs[lab] = dict(l1=float(l1R), l2=float(l2R), g_UV=g_of_t(tUV))
        say('  from zero at %s (g4 = %.5f there): lambda_1(m_R) = %+.6e, lambda_2(m_R) = %+.6e ; orbit favoured: %s'
            % (lab, g_of_t(tUV), l1R, l2R, '(3,1)' if l2R < 0 else '(2,2)'))
    SELECTS = c2 > 0
    SIZE = abs(runs['Lambda']['l2'])
    say('J.1 label: %s ; SIZE = |lambda_2(m_R)| = %.3e -> %s' % ('SELECTS' if SELECTS else 'ANTI', SIZE,
                                                                 'SMALL' if SIZE < 0.01 else 'not small'))
    rec['J1_loop'] = dict(c1=c1, c2=c2, scalar={k: v.tolist() for k, v in co['scalar'].items()}, C2=co['C2'], runs=runs,
                          label='SELECTS' if SELECTS else 'ANTI', SIZE=SIZE, SMALL=SIZE < 0.01)

    # ==============================================================================================================
    say('\n==== J.3 origin of the adjoint ====')
    FO = J.finite_objects()
    # calibration of the Casimirs on the 16 (vectors): -sum G G
    P16 = FO['P16']
    idx = np.where(np.abs(np.diag(P16)) > 0.5)[0]
    def cas_vec(gens):
        M = -sum(G @ G for G in gens)
        return np.linalg.eigvalsh(0.5 * (M[np.ix_(idx, idx)] + M[np.ix_(idx, idx)].conj().T))
    e4 = cas_vec(FO['so6']); eL = cas_vec(FO['suL']); eR = cas_vec(FO['suR'])
    c4u = float(np.max(e4)) / (15 / 8); cLu = float(np.max(eL)) / 0.75; cRu = float(np.max(eR)) / 0.75
    say('  calibration on the 16: su(4) eigenvalues %s -> unit %.6f ; su(2)_L %s ; su(2)_R %s'
        % (np.round(np.unique(np.round(e4, 8)), 6), c4u, np.round(np.unique(np.round(eL, 8)), 6),
           np.round(np.unique(np.round(eR, 8)), 6)))
    names4 = {0.0: '1', 15 / 8: '4', 2.5: '6', 4.5: '10', 4.0: '15'}
    names2 = {0.0: '1', 0.75: '2', 2.0: '3'}
    def nm(val, table):
        for k, v in table.items():
            if abs(val - k) < 1e-6:
                return v
        return '?%.4f' % val
    menus = {}
    for lab, W in (('W66 (reading A)', FO['W66']), ('W_E (Euclidean)', FO['WE'])):
        M4 = J.casimir_on_menu(W, FO['so6']); ML = J.casimir_on_menu(W, FO['suL']); MR = J.casimir_on_menu(W, FO['suR'])
        comm = max(float(np.max(np.abs(M4 @ ML - ML @ M4))), float(np.max(np.abs(M4 @ MR - MR @ M4))))
        Mc = M4 + math.pi * ML + math.e * MR
        w, U = np.linalg.eigh(Mc)
        tally = {}
        for k in range(U.shape[1]):
            u = U[:, k]
            v4 = -float(u @ M4 @ u) / c4u; vL = -float(u @ ML @ u) / cLu; vR = -float(u @ MR @ u) / cRu
            key = '(%s,%s,%s)' % (nm(v4, names4), nm(vL, names2), nm(vR, names2))
            tally[key] = tally.get(key, 0) + 1
        absent = [k for k in ('(15,1,1)', '(1,1,3)', '(1,3,1)') if k not in tally]
        menus[lab] = dict(dim=len(W), tally=tally, commutator=comm, adjoints_absent=len(absent) == 3)
        say('  %s: dim %d ; real multiplicities %s ; Casimirs commute (%.1e) ; (15,1,1), (1,1,3), (1,3,1) absent: %s'
            % (lab, len(W), dict(sorted(tally.items())), comm, len(absent) == 3))
    # (b) so(6,4)
    G = np.diag([1.0] * 6 + [-1.0] * 4)
    basis = []
    for i in range(10):
        for j in range(i + 1, 10):
            S = np.zeros((10, 10)); S[i, j] = 1; S[j, i] = -1
            basis.append(G @ S)
    Kf = np.array([[np.trace(A @ B) for B in basis] for A in basis])
    ev = np.linalg.eigvalsh(Kf)
    npos, nneg = int(np.sum(ev > 1e-9)), int(np.sum(ev < -1e-9))
    comp = [M for M in basis if np.allclose(M[:6, 6:], 0) and np.allclose(M[6:, :6], 0)]
    ncomp = [M for M in basis if not (np.allclose(M[:6, 6:], 0) and np.allclose(M[6:, :6], 0))]
    say('  so(6,4): dim %d ; Killing-form signature (+%d, -%d) ; compact block-diagonal part %d = 15 + 3 + 3, '
        'off-diagonal part %d = (6,2,2)' % (len(basis), npos, nneg, len(comp), len(ncomp)))
    r4 = []
    for _ in range(20000):
        Kc = sum(rng.normal() * M for M in comp); Nn = sum(rng.normal() * M for M in ncomp)
        tk, tn = np.trace(Kc @ Kc), np.trace(Nn @ Nn)
        s = math.sqrt(-tk / tn)
        Om = Kc + s * Nn
        nrm = np.sum(Om * Om)
        r4.append(float(np.trace(Om @ Om @ Om @ Om)) / nrm ** 2)
    say('  null cone of tr Omega^2 (20000 random points): tr Omega^4/|Omega|^4 in [%.4f, %.4f] -> both signs: %s'
        % (min(r4), max(r4), min(r4) < 0 < max(r4)))
    # (c) gauge-Higgs portal costs: components (i, alpha), charges B-L = (1/3,1/3,1/3,-1) and T3R = -(1/2) sigma_alpha
    # (X -> X W^+, so column alpha carries T3R = -sigma_alpha/2); Y = T3R + (B-L)/2
    BL = np.array([1 / 3, 1 / 3, 1 / 3, -1.0]); T3 = -0.5 * J.SIG
    costs = {}
    for lab, (w1, w2) in (('W ~ Y', (0.5, 1.0)), ('W ~ B-L', (1.0, 0.0)), ('W ~ T3R', (0.0, 1.0))):
        c = (w1 * BL[:, None] + w2 * T3[None, :]) ** 2
        zero = [(i, al) for i in range(4) for al in range(2) if c[i, al] < 1e-12]
        cmin = float(np.min(c)); argmin = [(i, al) for i in range(4) for al in range(2) if abs(c[i, al] - cmin) < 1e-12]
        costs[lab] = dict(costs=c.round(6).tolist(), zero_cost=zero, cheapest=argmin)
        say('  gauge-Higgs %s: zero-cost components %s ; cheapest %s ; costs %s' % (lab, zero, argmin, c.round(4).tolist()))
    J3_label = 'IN-CONSTRUCTION' if not all(m['adjoints_absent'] for m in menus.values()) else 'EXTENSION'
    say('J.3 label: %s' % J3_label)
    rec['J3'] = dict(menus=menus, so64=dict(dim=len(basis), sig=(npos, nneg), compact=len(comp), noncompact=len(ncomp),
                                            null_quartic_range=(min(r4), max(r4))), gauge_higgs=costs, label=J3_label)
    J.save_json('jl_J_run.json', rec)

    # ==============================================================================================================
    say('\n==== J.2 building the task lists ====')
    GRID = [0.2 * k for k in range(16)]
    tasks, keys = [], []
    def add(key, kind, p, nrand, bound=False):
        keys.append(key)
        tasks.append((kind, p, 1000003 * len(keys) + 17, nrand, bound))
    for L, (al, be) in LOCKS.items():
        lam0 = al + be
        for M2 in (4.0, 16.0, 64.0, 256.0):
            M = math.sqrt(M2)
            for i, fa in enumerate(GRID):
                for j, ft in enumerate(GRID):
                    cA, cT = fa * lam0, ft * lam0
                    p = J.params(alpha=al, beta=be, mA2=M2, mT2=M2, lA1=0.5, lT=0.5, lA2=0.0, a3=0.0,
                                 muA=2 * M * math.sqrt(cA), muT=2 * M * math.sqrt(cT))
                    add(('a', L, M2, i, j), 'J', p, 8)
        # variation: beta +- 20 % at M^2 = 64 (alpha kept)
        for sgn in (+1, -1):
            be2 = be * (1 + 0.2 * sgn)
            for i, fa in enumerate(GRID):
                for j, ft in enumerate(GRID):
                    cA, cT = fa * lam0, ft * lam0
                    p = J.params(alpha=al, beta=be2, mA2=64.0, mT2=64.0, lA1=0.5, lT=0.5,
                                 muA=16 * math.sqrt(cA), muT=16 * math.sqrt(cT))
                    add(('beta', L, sgn, i, j), 'J', p, 8)
        # variation: 32 starts on the 6 x 6 subgrid, and the a3 = +-0.5 sign check (mu_A both signs)
        SUB = [0, 3, 6, 9, 12, 15]
        for i in SUB:
            for j in SUB:
                cA, cT = GRID[i] * lam0, GRID[j] * lam0
                p = J.params(alpha=al, beta=be, mA2=64.0, mT2=64.0, lA1=0.5, lT=0.5,
                             muA=16 * math.sqrt(cA), muT=16 * math.sqrt(cT))
                add(('s32', L, i, j), 'J', p, 24)
                for a3 in (0.5, -0.5):
                    for sm in (1, -1):
                        p = J.params(alpha=al, beta=be, mA2=64.0, mT2=64.0, lA1=0.5, lT=0.5, a3=a3,
                                     muA=sm * 16 * math.sqrt(cA), muT=16 * math.sqrt(cT))
                        add(('sign', L, a3, sm, i, j), 'J', p, 8)
        # (c) light-adjoint scan
        for l2 in (-0.2, 0.2):
            for a3 in (-0.5, 0.0, 0.5):
                for muA in np.linspace(-2, 2, 11):
                    p = J.params(alpha=al, beta=be, mA2=-1.0, lA1=0.5, lA2=l2, a3=a3, mT2=16.0, muT=0.0, muA=float(muA))
                    add(('c', L, l2, a3, round(float(muA), 2)), 'J', p, 8)
        # (d) random box
        for k in range(300):
            mA2 = rng.uniform(-1, 16); mT2 = rng.uniform(-1, 16)
            p = J.params(alpha=al, beta=be, mA2=mA2, mT2=mT2, a3=rng.uniform(-1, 1), lA1=rng.uniform(0.1, 1),
                         lT=rng.uniform(0.1, 1), lA2=rng.uniform(-0.3, 0.3),
                         muA=rng.uniform(-1, 1) * 2 * math.sqrt(3 * lam0 * (1 + abs(mA2))),
                         muT=rng.uniform(-1, 1) * 2 * math.sqrt(3 * lam0 * (1 + abs(mT2))),
                         kA=rng.uniform(-0.2, 0.2) * lam0, kpA=rng.uniform(-0.2, 0.2) * lam0,
                         kT=rng.uniform(-0.2, 0.2) * lam0, kATX=rng.uniform(-0.2, 0.2) * lam0, kAT=rng.uniform(-0.1, 0.1))
            add(('d', L, k), 'J', p, 8, bound=True)
    # (b) cone
    CG = [0.25 * k for k in range(17)]
    for M2 in (16.0, 64.0):
        M = math.sqrt(M2)
        for gam in (0.0, 0.1):
            for i, ca in enumerate(CG):
                for j, ct in enumerate(CG):
                    p = J.params(m2c=1.0, b=1.0, gam=gam, mA2=M2, mT2=M2, lA1=0.5, lT=0.5, a3=0.0,
                                 muA=M * math.sqrt(ca), muT=M * math.sqrt(ct))
                    add(('b', M2, gam, i, j), 'cone', p, 6)
    say('  %d tasks' % len(tasks))

    t1 = time.time()
    res = {}
    with ProcessPoolExecutor(max_workers=10) as ex:
        for k, (key, r) in enumerate(zip(keys, ex.map(work, tasks, chunksize=8))):
            res[key] = r
            if (k + 1) % 1000 == 0:
                say('  ... %d / %d done (%.0f s)' % (k + 1, len(tasks), time.time() - t1))
    say('  pool finished in %.0f s' % (time.time() - t1))

    # ==============================================================================================================
    say('\n==== J.2 (a) linear arena, heavy-adjoint scan ====')
    J2a = {}
    for L, (al, be) in LOCKS.items():
        lam0 = al + be
        J2a[L] = {}
        for M2 in (4.0, 16.0, 64.0, 256.0):
            sm_cells, amb, agree, n_in, beyond_sm, beyond_n, classes = [], 0, 0, 0, 0, 0, {}
            for i, fa in enumerate(GRID):
                for j, ft in enumerate(GRID):
                    r = res[('a', L, M2, i, j)]
                    classes[r['cls']] = classes.get(r['cls'], 0) + 1
                    cA, cT = fa * lam0, ft * lam0
                    eft_bounded = 0.75 * cA + 0.5 * cT < lam0
                    eft_sm = cA + cT > be
                    is_sm = r['cls'] == 'SM' and not r['amb']
                    amb += bool(r['amb'])
                    if is_sm:
                        sm_cells.append((i, j))
                    if eft_bounded:
                        n_in += 1
                        agree += (is_sm == eft_sm)
                    else:
                        beyond_n += 1
                        beyond_sm += is_sm
            J2a[L][M2] = dict(n_SM=len(sm_cells), SM_cells=sm_cells, adjacent=adjacent_pair(sm_cells), ambiguous=amb,
                              eft_agree=agree / max(n_in, 1), n_eft_bounded=n_in, beyond_edge_SM=beyond_sm,
                              beyond_edge_n=beyond_n, classes=classes)
            say('  %s M^2 = %5.0f: SM points %3d (adjacent pair %s), ambiguous %d ; agreement with D1 inside the EFT-bounded '
                'region %.3f (%d points) ; SM beyond the EFT edge %d of %d ; classes %s'
                % (L, M2, len(sm_cells), adjacent_pair(sm_cells), amb, agree / max(n_in, 1), n_in, beyond_sm, beyond_n,
                   classes))
        # map at M^2 = 64
        say('  %s map at M^2 = 64 (rows c_A/lambda0 = 0 ... 3.0, columns c_T/lambda0; S = SM, s = spread, a = anti, '
            'o = other, n = none, ? = ambiguous):' % L)
        for i, fa in enumerate(GRID):
            row = ''
            for j, ft in enumerate(GRID):
                r = res[('a', L, 64.0, i, j)]
                ch = {'SM': 'S', 'SPREAD': 's', 'ANTI': 'a', 'NONE': 'n'}.get(r['cls'], 'o')
                row += '?' if r['amb'] else ch
            say('    c_A = %.1f  %s' % (fa, row))
        # EFT prediction map
        say('  %s D1 prediction (S = SM and EFT-bounded, u = SM shape but EFT-unbounded, . = spread):' % L)
        for i, fa in enumerate(GRID):
            row = ''
            for j, ft in enumerate(GRID):
                cA, cT = fa * lam0, ft * lam0
                row += ('S' if 0.75 * cA + 0.5 * cT < lam0 else 'u') if cA + cT > be else '.'
            say('    c_A = %.1f  %s' % (fa, row))
    WINDOW = {L: J2a[L][64.0]['n_SM'] >= 2 and J2a[L][64.0]['adjacent'] for L in LOCKS}
    say('J.2(a): ' + ', '.join('%s %s' % (L, 'WINDOW' if WINDOW[L] else 'NO-WINDOW') for L in LOCKS))

    # variations
    J2var = {}
    for L, (al, be) in LOCKS.items():
        lam0 = al + be
        for sgn in (+1, -1):
            cells = [(i, j) for i in range(16) for j in range(16)
                     if res[('beta', L, sgn, i, j)]['cls'] == 'SM' and not res[('beta', L, sgn, i, j)]['amb']]
            J2var[(L, 'beta%+d' % (20 * sgn))] = dict(n_SM=len(cells), adjacent=adjacent_pair(cells))
            say('  variation %s beta %+d %%: SM points %d (adjacent %s)' % (L, 20 * sgn, len(cells), adjacent_pair(cells)))
        SUB = [0, 3, 6, 9, 12, 15]
        diff32 = sum(1 for i in SUB for j in SUB
                     if (res[('s32', L, i, j)]['cls'] == 'SM') != (res[('a', L, 64.0, i, j)]['cls'] == 'SM'))
        dV32 = max(abs(res[('s32', L, i, j)]['V'] - res[('a', L, 64.0, i, j)]['V']) / max(1.0, abs(res[('a', L, 64.0, i, j)]['V']))
                   for i in SUB for j in SUB)
        J2var[(L, 's32')] = dict(class_changes=diff32, max_rel_dV=dV32)
        say('  variation %s 32 starts on the 6x6 subgrid: class changes %d, max relative dV %.2e' % (L, diff32, dV32))
        sign_rows = []
        for i in SUB:
            for j in SUB:
                cl = {(a3, sm): res[('sign', L, a3, sm, i, j)]['cls'] for a3 in (0.5, -0.5) for sm in (1, -1)}
                base = res[('a', L, 64.0, i, j)]['cls']
                sign_rows.append(dict(i=i, j=j, a30=base, **{'%+.1f,%+d' % k: v for k, v in cl.items()}))
        nchg = sum(1 for r in sign_rows if len({r['%+.1f,%+d' % k] for k in ((0.5, 1), (0.5, -1), (-0.5, 1), (-0.5, -1))}
                                                 | {r['a30']}) > 1)
        J2var[(L, 'sign')] = dict(points_with_any_change=nchg, rows=sign_rows)
        say('  sign check %s (a3 = +-0.5, mu_A = +-): subgrid points whose class depends on the signs or on a3: %d of 36'
            % (L, nchg))

    say('\n==== J.2 (b) cone arena, heavy-adjoint scan ====')
    J2b = {}
    for M2 in (16.0, 64.0):
        for gam in (0.0, 0.1):
            cells, amb, sat, classes = [], 0, [], {}
            for i, ca in enumerate(CG):
                for j, ct in enumerate(CG):
                    r = res[('b', M2, gam, i, j)]
                    classes[r['cls']] = classes.get(r['cls'], 0) + 1
                    amb += bool(r['amb'])
                    if r['cls'] == 'SM' and not r['amb']:
                        cells.append((i, j))
                        sat.append(r['absA'] * math.sqrt(0.5) / math.sqrt(M2))
            eft = [(i, j) for i, ca in enumerate(CG) for j, ct in enumerate(CG)
                   if ca + ct >= 2.0 and 1.0 + gam - 0.75 * ca - 0.5 * ct > 0]
            J2b[(M2, gam)] = dict(n_SM=len(cells), SM_cells=cells, ambiguous=amb, classes=classes,
                                  saturation=(min(sat), max(sat)) if sat else None, eft_cells=eft)
            say('  M^2 = %4.0f gamma = %.1f: SM points %d, ambiguous %d, classes %s ; D2 window cells %s ; '
                '|A| sqrt(lA1)/M on SM points %s' % (M2, gam, len(cells), amb, classes, eft,
                                                     ('[%.3f, %.3f]' % (min(sat), max(sat))) if sat else '-'))
            say('    SM cells (c_A, c_T): %s' % [(CG[i], CG[j]) for (i, j) in cells])
    CONE = 'CONE-NO-GO' if J2b[(64.0, 0.0)]['n_SM'] == 0 else 'SATURATION-WINDOW'
    say('J.2(b): %s' % CONE)

    say('\n==== J.2 (c) light-adjoint scan (recorded) ====')
    J2c = {}
    for L in LOCKS:
        for l2 in (-0.2, 0.2):
            for a3 in (-0.5, 0.0, 0.5):
                row = []
                for muA in np.linspace(-2, 2, 11):
                    r = res[('c', L, l2, a3, round(float(muA), 2))]
                    row.append((round(float(muA), 2), r['cls'], r['orbit']))
                J2c[(L, l2, a3)] = row
                say('  %s lambda_2 = %+.1f a3 = %+.1f: ' % (L, l2, a3) +
                    ' '.join('%+.1f:%s/%s' % (m, {'SM': 'S', 'SPREAD': 's', 'ANTI': 'a', 'NONE': 'n'}.get(c, 'o'), o)
                             for (m, c, o) in row))

    say('\n==== J.2 (d) random box (recorded) ====')
    J2d = {}
    for L in LOCKS:
        cl = {}
        for k in range(300):
            r = res[('d', L, k)]
            c = r['cls'] if not r.get('amb') else 'AMBIGUOUS'
            cl[c] = cl.get(c, 0) + 1
        nb = 300 - cl.get('UNBOUNDED', 0)
        J2d[L] = dict(counts=cl, bounded=nb, frac_SM_of_bounded=cl.get('SM', 0) / max(nb, 1))
        say('  %s: %s ; SM fraction among bounded points %.3f' % (L, cl, cl.get('SM', 0) / max(nb, 1)))

    rec.update(J2a={L: {str(k): v for k, v in d.items()} for L, d in J2a.items()}, WINDOW=WINDOW,
               J2var={str(k): v for k, v in J2var.items()}, J2b={str(k): v for k, v in J2b.items()}, CONE=CONE,
               J2c={str(k): v for k, v in J2c.items()}, J2d=J2d)
    J.save_json('jl_J_run.json', rec)
    say('\nSUMMARY J (J.1, J.2, J.3): J.1 %s (SIZE %.2e, %s) ; J.2 WINDOW(L1) %s, WINDOW(L2) %s ; cone %s ; J.3 %s ; '
        'time %.0f s' % (rec['J1_loop']['label'], SIZE, 'SMALL' if SIZE < 0.01 else 'not small', WINDOW['L1'],
                         WINDOW['L2'], CONE, J3_label, time.time() - t00))
