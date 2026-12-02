"""typr_controls.py -- controls of Test Y-PR (protocol section 5; RESULTS_2026-11-29_testYPR_parity_yukawa.md).
An edited copy of Test Y's ty_controls.py: the model is ModelPR (typr_common), K-3 runs V2 P-Y-R plants only
(the 'hier' construction writes Test Y's log-H coordinate and is not used), and K-PR is added.


K-0 (prefix, runtime, input pins) runs in ty_common.startup; the typed programme scales and the v_t band are checked
against the pinned records here. K-1 (SM running against Huang-Zhou), K-2 (extraction and conventions), K-3 (synthetic
recovery by the frozen global search) and the record cross-checks K-5 (reported). Writes ty_controls_runN.json.
"""
import sys
import re
import math
import pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ty_common as T  # noqa: E402
import typr_common as P  # noqa: E402
import numpy as np  # noqa: E402



def k0_records():
    T.hdr('K-0 (records): typed scales against bau_common.py IN, v_t band against the BAU-S record')
    src = (T.SR / 'scripts' / 'bau_common.py').read_text(encoding='utf-8')
    blk = src[src.index('IN = dict('):]
    blk = blk[:blk.index(')\n')]
    got = {k: float(re.search(r'\b%s=([-+0-9.eE]+)' % k, blk).group(1)) for k in ('mR', 'w', 'fmax', 'eta')}
    typed = dict(mR=T.MR, w=T.W, fmax=T.FMAX, eta=T.ETA_RECORD)
    ok_scales = all(got[k] == typed[k] for k in got)
    for k in got:
        T.say('  %-5s record %.17g typed %.17g -> %s' % (k, got[k], typed[k], 'PASS' if got[k] == typed[k] else 'FAIL'))
    lo, hi, nneg = T.vt_band_from_record()
    ok_vt = (lo == T.VT_BAND[0] and hi == T.VT_BAND[1] and nneg == 0)
    T.say('  v_t band from the record [%.17g, %.17g], n_vt_neg = %d ; typed %s -> %s'
          % (lo, hi, nneg, T.VT_BAND, 'PASS' if ok_vt else 'FAIL'))
    gR = math.sqrt(2.0) * T.MR / T.W
    T.say('  implied g_R(m_R) = sqrt2 m_R / w = %.12f (reported)' % gR)
    return dict(ok=bool(ok_scales and ok_vt), record=got, typed=typed, vt_record=[lo, hi, nneg], gR=gR)


def k1_running():
    T.hdr('K-1: SM running of the Huang-Zhou M_Z inputs (alpha_s 0.1179) to 1e12 GeV; all nine masses within 1 %')
    central = {k: v[0] for k, v in T.MASS_MZ.items()}
    ckm = (T.CKM['s12'][0], T.CKM['s23'][0], T.CKM['s13'][0], T.CKM['delta'][0])
    run = T.run_sm(central, ckm, 1e12, alpha_s=T.ALPHA_S_HZ)
    rows = {}
    worst = 0.0
    for k in T.MASS_KEYS:
        ratio = run['masses'][k] / T.MASS_1E12_HZ[k]
        worst = max(worst, abs(ratio - 1))
        rows[k] = dict(ours=run['masses'][k], hz=T.MASS_1E12_HZ[k], ratio=ratio)
        T.say('  %-4s ours %.6g  HZ %.6g  ratio %.5f' % (k, run['masses'][k], T.MASS_1E12_HZ[k], ratio))
    T.say('  CKM at 1e12 (s12, s23, s13, delta) = %s ; R_kappa = %.5f ; lambda = %.5f'
          % (tuple(round(v, 6) for v in run['ckm']), run['R_kappa'], run['lam']))
    ok = worst <= 0.01
    T.say('  max |ratio - 1| = %.5f -> %s' % (worst, 'PASS' if ok else 'FAIL'))
    one = T.run_sm(central, ckm, 1e12, alpha_s=T.ALPHA_S_HZ, two_loop_yukawa=False)
    w1 = max(abs(one['masses'][k] / T.MASS_1E12_HZ[k] - 1) for k in T.MASS_KEYS)
    T.say('  (reported) one-loop Yukawa running: max |ratio - 1| = %.5f' % w1)
    return dict(ok=bool(ok), worst=worst, rows=rows, ckm=run['ckm'], R_kappa=run['R_kappa'], worst_one_loop=w1)


def k2_extraction():
    T.hdr('K-2: extraction and conventions')
    rng = np.random.default_rng(20261011)
    # (a) PDG round trip with random rephasings
    err_a = 0.0
    for _ in range(1000):
        s12, s23, s13 = rng.uniform(0.01, 0.99, 3)
        d = rng.uniform(0, 2 * math.pi)
        V = T.ckm_standard(s12, s23, s13, d)
        V = np.diag(np.exp(1j * rng.uniform(0, 2 * math.pi, 3))) @ V @ np.diag(np.exp(1j * rng.uniform(0, 2 * math.pi, 3)))
        e = T.mixing_params(V)
        err_a = max(err_a, abs(e[0] - s12), abs(e[1] - s23), abs(e[2] - s13),
                    abs((e[3] - d + math.pi) % (2 * math.pi) - math.pi))
    ok_a = err_a < 1e-10
    T.say('  (a) PDG round trip, 1000 random matrices with rephasings: max error %.2e -> %s'
          % (err_a, 'PASS' if ok_a else 'FAIL'))
    # (b) a planted CKM through left_rotation (psi^T M chi: M = U^* D X^dag)
    err_b = 0.0
    for _ in range(200):
        pars = (rng.uniform(0.05, 0.5), rng.uniform(0.01, 0.2), rng.uniform(0.001, 0.05), rng.uniform(0, 2 * math.pi))
        V = T.ckm_standard(*pars)
        X1, X2 = T.haar_unitary(rng), T.haar_unitary(rng)
        Uu = T.haar_unitary(rng)
        Mu = np.conj(Uu) @ np.diag([1e-3, 0.3, 80.0]) @ X1.conj().T
        Md = np.conj(Uu @ V) @ np.diag([1e-3, 0.02, 1.0]) @ X2.conj().T
        su, Au = T.left_rotation(Mu[None])
        sd, Ad = T.left_rotation(Md[None])
        e = T.mixing_params(Au[0].conj().T @ Ad[0])
        err_b = max(err_b, abs(e[0] - pars[0]), abs(e[1] - pars[1]), abs(e[2] - pars[2]),
                    abs((e[3] - pars[3] + math.pi) % (2 * math.pi) - math.pi))
    ok_b = err_b < 1e-10
    T.say('  (b) planted CKM through left_rotation (200 cases, random bases): max error %.2e -> %s'
          % (err_b, 'PASS' if ok_b else 'FAIL'))
    # (c) Takagi
    A = rng.normal(size=(1000, 3, 3)) + 1j * rng.normal(size=(1000, 3, 3))
    A = A + np.swapaxes(A, -1, -2)
    d, U, res = T.takagi(A)
    uni = np.max(np.abs(np.conj(np.swapaxes(U, -1, -2)) @ U - np.eye(3)))
    asc = bool(np.all(np.diff(d, axis=1) >= 0))
    ok_c = float(np.max(res)) < 1e-12 and uni < 1e-12 and asc
    T.say('  (c) Takagi, 1000 random symmetric: max residual %.2e, unitarity %.2e, ascending %s -> %s'
          % (float(np.max(res)), uni, asc, 'PASS' if ok_c else 'FAIL'))
    # (d) basis-change invariance of the observables (psi -> U psi for the whole 16: M -> U^T M U)
    model = T.Model('V2')
    data = T.data_at(T.MR, 'NO', 'SK')
    err_d = 0.0
    for _ in range(20):
        x = T.start_informed(model, data, rng)
        mm = model.matrices(x[None])
        U3 = T.haar_unitary(rng)
        rot = lambda M: U3.T @ M[0] @ U3
        for ordering in ('NO', 'IO'):
            o1, e1 = T.observables_from(mm['Mu'], mm['Md'], mm['Me'], mm['mlight'], ordering)
            o2, e2 = T.observables_from(rot(mm['Mu'])[None], rot(mm['Md'])[None], rot(mm['Me'])[None],
                                        rot(mm['mlight'])[None], ordering)
            rel = np.abs(o1 - o2) / np.maximum(np.abs(o1), 1e-300)
            rel[0, T.K_CKM_DELTA] = abs((o1[0, T.K_CKM_DELTA] - o2[0, T.K_CKM_DELTA] + math.pi) % (2 * math.pi) - math.pi)
            dp = abs((e1['dpmns'][0] - e2['dpmns'][0] + math.pi) % (2 * math.pi) - math.pi)
            err_d = max(err_d, float(np.max(rel)), dp, abs(e1['mbb'][0] - e2['mbb'][0]) / e1['mbb'][0])
    ok_d = err_d < 1e-8
    T.say('  (d) invariance of the 18 observables, delta_PMNS and m_bb under M -> U^T M U (20 points, NO and IO): '
          'max relative change %.2e -> %s' % (err_d, 'PASS' if ok_d else 'FAIL'))
    # (e) planted PMNS and spectra in both orderings
    err_e = 0.0
    for ordering in ('NO', 'IO'):
        for _ in range(50):
            p12, p23, p13 = rng.uniform(0.3, 0.7), rng.uniform(0.5, 0.9), rng.uniform(0.1, 0.2)
            dl = rng.uniform(0, 2 * math.pi)
            Up = T.ckm_standard(p12, p23, p13, dl) @ np.diag(np.exp(1j * rng.uniform(0, 2 * math.pi, 3)))
            ml = 10 ** rng.uniform(-4, -1.5)
            if ordering == 'NO':
                mvec = np.array([ml, math.sqrt(ml ** 2 + 7.5e-5), math.sqrt(ml ** 2 + 2.5e-3)])
            else:
                mvec = np.array([math.sqrt(ml ** 2 + 2.5e-3 - 7.5e-5), math.sqrt(ml ** 2 + 2.5e-3), ml])
            m = np.conj(Up) @ np.diag(mvec) @ Up.conj().T
            Me = np.diag([5e-4, 0.1, 1.7]).astype(complex)
            o, e = T.observables_from(np.eye(3)[None] * 1.0, np.eye(3)[None] * 1.0, Me[None], m[None], ordering)
            dm21 = mvec[1] ** 2 - mvec[0] ** 2
            dm3l = (mvec[2] ** 2 - mvec[0] ** 2) if ordering == 'NO' else (mvec[2] ** 2 - mvec[1] ** 2)
            mbb = abs(np.sum(Up[0, :] ** 2 * mvec))
            k = T.OBS_NAMES.index
            err_e = max(err_e, abs(o[0, k('s12sq')] - p12 ** 2), abs(o[0, k('s23sq')] - p23 ** 2),
                        abs(o[0, k('s13sq')] - p13 ** 2), abs(o[0, k('dm21')] - dm21) / dm21,
                        abs(o[0, k('dm3l')] - dm3l) / abs(dm3l), abs(e['mbb'][0] - mbb) / mbb,
                        abs((e['dpmns'][0] - dl + math.pi) % (2 * math.pi) - math.pi))
    ok_e = err_e < 1e-8
    T.say('  (e) planted PMNS, spectra and m_bb, 50 per ordering: max error %.2e -> %s'
          % (err_e, 'PASS' if ok_e else 'FAIL'))
    return dict(ok=bool(ok_a and ok_b and ok_c and ok_d and ok_e), a=err_a, b=err_b, c=float(np.max(res)),
                d=err_d, e=err_e)


def planted(model, data, seed, ordering, kind='informed'):
    """A feasible planted point from the informed or the random generator, and its synthetic data (sec. 5, K-3)."""
    rng = np.random.default_rng(seed)
    d = T.data_at(T.MR, ordering, 'SK') if ordering != data['ordering'] else data
    for _ in range(2000):
        xp = T.start_informed(model, d, rng) if kind == 'informed' else T.start_random(model, rng)
        obs, ext = model.observables(xp[None, :], ordering)
        if ext['viol'][0] == 0 and np.all(np.isfinite(obs)) and (ordering == 'NO' or obs[0, -1] < 0):
            break
    else:
        raise RuntimeError('no feasible planted point')
    syn = dict(d)
    vals = obs[0].copy()
    rel = d['sig'] / np.abs(d['vals'])
    sig = np.abs(vals) * rel
    for k in ('ckm_delta', 's12sq', 's13sq', 's23sq'):
        i = T.OBS_NAMES.index(k)
        sig[i] = d['sig'][i]
    syn['vals'], syn['sig'] = vals, sig
    return xp, syn


def planted_hier(model, data, seed, ordering, need_typeII=False, max_tries=400000):
    """A planted point with a data-like quark sector (referee M6; protocol sec. 5, K-3).
    - V1 structure: M_d = W* D_d W^dag and M_u = U_u* D_u U_u^dag with U_u = W V^dag, so that CKM = V, the data's CKM
      at m_R with random rephasings, and the data's masses at m_R. With r and s drawn, F = (M_d - M_u/r)/(1 - s) and
      H = M_d - F, Takagi-rotated so that H is real diagonal.
    - V2 adds G with entries log-uniform in [1e-7, 1e-4] GeV and t's with |t| log-uniform in [0.1, 10] (the quark sector
      then moves slightly).
    - The neutrino sector (z_v, z_t, arg r) is redrawn until it is feasible and ordering-like: dm21/|dm3l| < 0.1 and
      s13^2 < 0.1 in the case's labelling, and, if asked, a type-II share > 0.3. A new charged sector is drawn every
      200 neutrino draws."""
    rng = np.random.default_rng(seed)
    d = T.data_at(T.MR, ordering, 'SK') if ordering != data['ordering'] else data
    m = d['run']['masses']
    Dd = np.array([m['d'], m['s'], m['b']])
    Du = np.array([m['u'], m['c'], m['t']])
    Vd = T.ckm_standard(*d['run']['ckm'])
    x = None
    for attempt in range(max_tries):
        if attempt % 200 == 0:
            W = T.haar_unitary(rng)
            V = np.diag(np.exp(1j * rng.uniform(0, 2 * math.pi, 3))) @ Vd @ np.diag(np.exp(1j * rng.uniform(0, 2 * math.pi, 3)))
            Uu = W @ V.conj().T
            Md = np.conj(W) @ np.diag(Dd) @ W.conj().T
            Mu = np.conj(Uu) @ np.diag(Du) @ Uu.conj().T
            while True:
                s = math.exp(rng.uniform(math.log(1e-2), math.log(1e2))) * np.exp(1j * rng.uniform(-math.pi, math.pi))
                if abs(1 - s) > 0.05:
                    break
            rmag = 10 ** rng.uniform(1.0, 2.5)
            F = (Md - Mu / rmag) / (1 - s)
            H0 = Md - F
            h, UH, _ = T.takagi(H0[None])
            h, UH = h[0], UH[0]
            F = UH.T @ F @ UH
            x = np.zeros(model.n)
            x[0:3] = np.log(np.maximum(h, 1e-10))
            for k, (i, j) in enumerate(T.IDX_SYM):
                x[3 + 2 * k], x[4 + 2 * k] = np.arcsinh(F[i, j].real / T.F0), np.arcsinh(F[i, j].imag / T.F0)
            x[15] = math.log(rmag)
            x[17], x[18] = np.arcsinh(s.real / T.S0), np.arcsinh(s.imag / T.S0)
            if model.form == 'V2':
                gm = np.exp(rng.uniform(math.log(1e-7), math.log(1e-4), 6)) * rng.choice([-1.0, 1.0], 6)
                x[21:27] = np.arcsinh(gm / T.F0)
                for k in range(3):
                    tm = math.exp(rng.uniform(math.log(0.1), math.log(10.0)))
                    tp = rng.uniform(-math.pi, math.pi)
                    x[27 + 2 * k], x[28 + 2 * k] = np.arcsinh(tm * math.cos(tp) / T.S0), np.arcsinh(tm * math.sin(tp) / T.S0)
        x[16] = rng.uniform(-math.pi, math.pi)
        x[19:21] = rng.normal(0.0, 3.0, 2)
        xp = model.clip(x.copy())
        with np.errstate(all='ignore'):
            obs, ext = model.observables(xp[None, :], ordering)
        if not (np.all(np.isfinite(obs)) and ext['viol'][0] == 0):
            continue
        dm21, dm3l, s13sq = obs[0, -2], obs[0, -1], obs[0, T.OBS_NAMES.index('s13sq')]
        if not (dm21 / abs(dm3l) < 0.1 and s13sq < 0.1):
            continue
        if need_typeII:
            mm = ext['mm']
            nL, nI = np.linalg.norm(mm['mL'][0]), np.linalg.norm(mm['mI'][0])
            if not nL / (nL + nI) > 0.3:
                continue
        syn = dict(d)
        vals = obs[0].copy()
        rel = d['sig'] / np.abs(d['vals'])
        sig = np.abs(vals) * rel
        for k in ('ckm_delta', 's12sq', 's13sq', 's23sq'):
            i = T.OBS_NAMES.index(k)
            sig[i] = d['sig'][i]
        syn['vals'], syn['sig'] = vals, sig
        return xp, syn, attempt + 1
    raise RuntimeError('no planted point met the conditions in %d draws' % max_tries)


PLANT_BUDGET = dict(n_starts=88, nfev1=300, frac_informed=0.5, k2=8, p2=6, rounds2=1, scales2=(0.05, 0.2, 0.5, 1.0),
                    nfev2=600, k3=4, nfev3=2000)


def synthetic_target(data, ordering, rng):
    """A synthetic, data-like but non-data target (K-3, sec. 5): masses and CKM angles of the data at m_R times
    10^U(-0.3, 0.3), delta_CKM uniform; large lepton mixing outside the NuFIT 6.0 3-sigma ranges
    (s12^2 in [0.20, 0.26] or [0.36, 0.42], s13^2 in [0.03, 0.06], s23^2 in [0.30, 0.40] or [0.62, 0.70]);
    dm21/|dm3l| in [0.04, 0.09]; |dm3l| = the data's x 10^U(-0.5, 0.5), signed by the ordering."""
    vals = data['vals'].copy()
    for i in range(12):
        vals[i] *= 10 ** rng.uniform(-0.3, 0.3)
    vals[12] = rng.uniform(0, 2 * math.pi)
    k = T.OBS_NAMES.index
    vals[k('s12sq')] = rng.uniform(0.20, 0.26) if rng.uniform() < 0.5 else rng.uniform(0.36, 0.42)
    vals[k('s13sq')] = rng.uniform(0.03, 0.06)
    vals[k('s23sq')] = rng.uniform(0.30, 0.40) if rng.uniform() < 0.5 else rng.uniform(0.62, 0.70)
    d3 = abs(data['vals'][k('dm3l')]) * 10 ** rng.uniform(-0.5, 0.5)
    vals[k('dm3l')] = d3 if ordering == 'NO' else -d3
    vals[k('dm21')] = d3 * rng.uniform(0.04, 0.09)
    rel = data['sig'] / np.abs(data['vals'])
    sig = np.abs(vals) * rel
    for name in ('ckm_delta', 's12sq', 's13sq', 's23sq'):
        sig[k(name)] = data['sig'][k(name)]
    return dict(data, vals=vals, sig=sig)


def planted_fit(pool, model, data, seed, ordering, need_typeII=False, attempts=6):
    """A realistic planted point made with the fitter (referee M6): fit the model to a synthetic target
    (synthetic_target) with a small search (PLANT_BUDGET, seeds independent of the recovery search) and plant the best
    admissible point. Its own observables are the synthetic data. Accepted when ordering-like (dm21/|dm3l| < 0.1),
    with s12^2, s23^2 > 0.1 and s13^2 < 0.1 and, if asked, a type-II share > 0.3; otherwise the next attempt.
    Returns (x, synthetic data, attempt) or None. For need_typeII the search is confined to v126 near v_min and v_t near
    the top of its band."""
    d = T.data_at(T.MR, ordering, 'SK') if ordering != data['ordering'] else data
    lb, ub = model.lb.copy(), model.ub.copy()
    if need_typeII:
        model.lb[19], model.ub[19] = -25.0, -8.0
        model.lb[20], model.ub[20] = 8.0, 25.0
    try:
        for att in range(attempts):
            rng = np.random.default_rng(seed * 100 + att)
            tgt = synthetic_target(d, ordering, rng)
            gs = T.global_search(pool, model, tgt, PLANT_BUDGET, seed=seed * 100 + att, log=False)
            b = gs['best_admissible']
            if b is None:
                continue
            xp = b['x']
            with np.errstate(all='ignore'):
                obs, ext = model.observables(xp[None, :], ordering)
            k = T.OBS_NAMES.index
            o = obs[0]
            ok = (np.all(np.isfinite(o)) and ext['viol'][0] <= T.VIOL_MAX and o[k('dm21')] / abs(o[k('dm3l')]) < 0.1
                  and o[k('s12sq')] > 0.1 and o[k('s23sq')] > 0.1 and o[k('s13sq')] < 0.1
                  and (ordering == 'NO' or o[k('dm3l')] < 0))
            share = None
            if ok and need_typeII:
                mm = ext['mm']
                nL, nI = np.linalg.norm(mm['mL'][0]), np.linalg.norm(mm['mI'][0])
                share = float(nL / (nL + nI))
                ok = share > 0.3
            if not ok:
                continue
            syn = dict(d)
            rel = d['sig'] / np.abs(d['vals'])
            sig = np.abs(o) * rel
            for name in ('ckm_delta', 's12sq', 's13sq', 's23sq'):
                sig[k(name)] = d['sig'][k(name)]
            syn['vals'], syn['sig'] = o.copy(), sig
            return xp, syn, att + 1, float(b['chi2'])
        return None
    finally:
        model.lb[:], model.ub[:] = lb, ub


K3_CASES = [
    # (form, ordering, case seed, construction, options); Y-PR protocol sec. 5. V2 P-Y-R only.
    ('V2', 'NO', 9601, 'informed', {}), ('V2', 'NO', 9603, 'informed', {}), ('V2', 'IO', 9605, 'informed', {}),
    ('V2', 'NO', 9602, 'random', {}), ('V2', 'NO', 9604, 'random', {}),
    ('V2', 'NO', 9621, 'fit', {}), ('V2', 'NO', 9622, 'fit', {}), ('V2', 'NO', 9626, 'fit', {}),
    ('V2', 'IO', 9623, 'fit', {}), ('V2', 'IO', 9627, 'fit', {}),
    ('V2', 'NO', 9624, 'fit', dict(typeII=True)), ('V2', 'NO', 9625, 'fit', dict(scales='free')),
]


def k3_recovery(pool, budget):
    T.hdr('K-3: synthetic recovery by the frozen global search (primary budget); each constructed case: the job result '
          '(best admissible fit over all stages) has chi2 < 0.1')
    data = T.data_at(T.MR, 'NO', 'SK')
    out = []
    for form, ordering, seed, kind, opt in K3_CASES:
        model = T.Model(form, scales=opt.get('scales', 'programme'))
        extra = {}
        if kind in ('informed', 'random'):
            xp, syn = planted(model, data, seed, ordering, kind)
        elif kind == 'hier':
            xp, syn, n = planted_hier(model, data, seed, ordering)
            extra['draws'] = n
        else:
            res = planted_fit(pool, model, data, seed, ordering, need_typeII=opt.get('typeII', False))
            if res is None:
                T.say('  case %s %s seed %d (%s %s): NO PLANT could be constructed -> not counted'
                      % (form, ordering, seed, kind, opt))
                out.append(dict(form=form, ordering=ordering, seed=seed, kind=kind, opt=opt, constructed=False))
                continue
            xp, syn, att, c2t = res
            extra.update(attempt=att, chi2_to_target=c2t)
        with np.errstate(all='ignore'):
            o, ex = model.observables(xp[None, :], ordering)
        mm = ex['mm']
        nL, nI = np.linalg.norm(mm['mL'][0]), np.linalg.norm(mm['mI'][0])
        v = syn['vals']
        T.say('  case %s %s seed %d (%s %s): masses %s ; CKM %s ; PMNS s2 %.3f %.3f %.3f ; dm21/|dm3l| %.3g ; '
              'type-II share %.2f' % (form, ordering, seed, kind, opt, ' '.join('%.3g' % q for q in v[:9]),
                                      ' '.join('%.3g' % q for q in v[9:13]), v[13], v[14], v[15],
                                      v[16] / abs(v[17]), nL / (nL + nI)))
        gs = T.global_search(pool, model, syn, budget, seed=seed * 10)
        b = gs['best_admissible']
        ok = b is not None and b['chi2'] < 0.1
        out.append(dict(form=form, ordering=ordering, seed=seed, kind=kind, opt=opt, constructed=True,
                        chi2=(b['chi2'] if b else float('inf')), viol=(b['viol'] if b else float('inf')), ok=bool(ok),
                        typeII_share=float(nL / (nL + nI)), elapsed_s=gs['elapsed_s'], s1_quantiles=gs['s1_quantiles'],
                        s2_history=gs['s2_history'], s2_capped=gs['s2_capped'], **extra))
        T.say('    -> job result chi2 %s, %.0f s -> %s' % ('%.3g' % b['chi2'] if b else 'none', gs['elapsed_s'],
                                                          'RECOVERED' if ok else 'NOT RECOVERED'))
    built = [c for c in out if c['constructed']]
    n_ok = sum(c['ok'] for c in built)
    ok = n_ok == len(built) and len(built) >= 10
    T.say('  K-3: %d of %d constructed cases recovered (%d of %d constructed) -> %s'
          % (n_ok, len(built), len(built), len(out), 'PASS' if ok else 'FAIL'))
    return dict(ok=bool(ok), n_ok=n_ok, n_built=len(built), cases=out)


def k5_crosschecks():
    T.hdr('K-5 (reported): the running at m_R against the BAU record (different engine and inputs)')
    data = T.data_at(T.MR, 'NO', 'SK')
    m = data['run']['masses']
    rk = data['run']['R_kappa']
    T.say('  R_kappa(m_R) = %.5f ; record 1/eta = %.5f ; ratio %.4f' % (rk, 1 / T.ETA_RECORD, rk * T.ETA_RECORD))
    for k, rec in zip(('u', 'c', 't'), T.MD_RECORD):
        T.say('  m_%s(m_R) = %.6g ; record IN[MD] %.6g ; ratio %.4f' % (k, m[k], rec, m[k] / rec))
    T.say('  data vector at m_R (NO, SK, primary floors):')
    for n, v, s in zip(T.OBS_NAMES, data['vals'], data['sig']):
        T.say('    %-10s %.6e +- %.3e' % (n, v, s))
    return dict(R_kappa=rk, eta_record=T.ETA_RECORD, masses_mR=m, MD_record=T.MD_RECORD,
                data_NO=dict(vals=data['vals'], sig=data['sig']), g_mR=data['run']['g'], lam_mR=data['run']['lam'],
                ckm_mR=data['run']['ckm'])


if __name__ == '__main__':
    import os
    if os.environ.get('TY_DEV_FAST', '') == '1':
        if not T.DRY:
            raise SystemExit('ABORT: TY_DEV_FAST is a dry-run switch (TY_DRY=1 required)')
        K3_CASES[:] = [K3_CASES[0], K3_CASES[3], K3_CASES[5]]
        T.BUDGET_PRIMARY = dict(T.BUDGET_PRIMARY, n_starts=44, rounds2=1, k2=6, p2=4, k3=4, nfev3=1000)
    ctx = T.startup('pr_controls', __file__)
    rec = dict(k0=k0_records(), k1=k1_running(), k2=k2_extraction(), kpr=P.kpr_hermiticity())
    pool = T.make_pool(T.N_WORKERS)
    try:
        rec['k3'] = k3_recovery(pool, T.BUDGET_PRIMARY)
    finally:
        if pool is not None:
            pool.shutdown()
    rec['k5'] = k5_crosschecks()
    rec['ok'] = bool(rec['k0']['ok'] and rec['k1']['ok'] and rec['k2']['ok'] and rec['kpr']['ok'])
    rec['k3_ok'] = bool(rec['k3']['ok'])
    T.hdr('controls: K-0 %s, K-1 %s, K-2 %s, K-PR %s -> %s ; K-3 %s (%d/%d)'
          % tuple(['PASS' if rec[k]['ok'] else 'FAIL' for k in ('k0', 'k1', 'k2', 'kpr')]
                  + ['ALL PASS' if rec['ok'] else 'FAILED', 'PASS' if rec['k3_ok'] else 'FAIL', rec['k3']['n_ok'],
                     len(rec['k3']['cases'])]))
    T.save(ctx, rec)
