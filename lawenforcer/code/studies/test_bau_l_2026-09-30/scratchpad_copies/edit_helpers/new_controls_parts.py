# ------------------------------------------------------------------------------------------------------------- C1 (d)
_S0 = np.eye(2, dtype=complex)
_S1 = np.array([[0, 1], [1, 0]], complex)
_S2 = np.array([[0, -1j], [1j, 0]], complex)
_S3 = np.array([[1, 0], [0, -1]], complex)
_Z2 = np.zeros((2, 2), complex)


def _blk(a, b, c, d):
    return np.block([[a, b], [c, d]])


def _kron(*m):
    out = m[0]
    for x in m[1:]:
        out = np.kron(out, x)
    return out


def _cliff(sg):
    """Gammas with g_a^2 = sg_a (Jordan-Wigner, as SR/notes/missing_ingredients_2026-09-22/working/stage2/p3_parity_lr.py)."""
    k = len(sg) // 2
    E = []
    for j in range(k):
        E.append(_kron(*([_S3] * j + [_S1] + [_S0] * (k - j - 1))))
        E.append(_kron(*([_S3] * j + [_S2] + [_S0] * (k - j - 1))))
    return [e if x > 0 else 1j * e for e, x in zip(E, sg)]


def _chir(g):
    G = g[0]
    for x in g[1:]:
        G = G @ x
    c = (G @ G)[0, 0]
    return G / np.sqrt(c)


def _scalar_of(M):
    """(c, residual): M = c I."""
    c = complex(M[0, 0])
    return c, float(np.max(np.abs(M - c * np.eye(M.shape[0]))))


def c1d():
    """C1 (d): the two discrete properties of the parity (referee r1, finding 1).  (i) four-component identities for
    psi -> eta gamma^0 psi, eta = 1 and i; (ii) the construction's Pin lift in Cl(1,3) x Cl(6,4) (p3_parity_lr.py):
    P_total^2 = -1, [P_total, Gamma] = 0, a real structure J with J^2 = +1, [J, Gamma] = [J, P_total] = 0; (iii) the
    operator route for the four combinations (P^2 on fermions, P^2 on X): the sign of vt that reproduces the light
    masses is (P^2 on fermions)(P^2 on X)."""
    out = {}
    # (i)
    reps = {'Dirac': [_blk(_S0, _Z2, _Z2, -_S0)] + [_blk(_Z2, s, -s, _Z2) for s in (_S1, _S2, _S3)],
            'Weyl': [_blk(_Z2, s, sb, _Z2) for s, sb in zip((_S0, _S1, _S2, _S3), (_S0, -_S1, -_S2, -_S3))]}
    dev_id, rows_i = 0.0, []
    for name, G in reps.items():
        g5 = 1j * G[0] @ G[1] @ G[2] @ G[3]
        PL, PR = (np.eye(4) - g5) / 2, (np.eye(4) + g5) / 2
        C = 1j * G[2] @ G[0]
        Ci = np.linalg.inv(C)
        dev_id = max(dev_id, max(float(np.max(np.abs(C @ g.T @ Ci + g))) for g in G),
                     float(np.max(np.abs(G[0].T @ C @ G[0] + C))), float(np.max(np.abs(G[0] @ PL @ G[0] - PR))),
                     float(np.max(np.abs(PL.T @ C - C @ PL))))
        for eta in (1.0, 1j):
            Pm = eta * G[0]
            maj = Pm.T @ (C @ PL) @ Pm
            coef = np.trace(maj.conj().T @ (C @ PR)) / np.trace((C @ PR).conj().T @ (C @ PR))
            dirac = Pm.conj().T @ (G[0] @ PR) @ Pm
            dcoef = np.trace(dirac.conj().T @ (G[0] @ PL)) / np.trace((G[0] @ PL).conj().T @ (G[0] @ PL))
            dev_id = max(dev_id, float(np.max(np.abs(maj - coef * (C @ PR)))), abs(coef - (-eta ** 2)),
                         abs(dcoef - 1.0))
            rows_i.append((name, str(eta), complex(coef), complex(dcoef)))
    oki = dev_id <= 1e-12
    say('C1 (d)(i) psi -> eta gamma^0 psi (Dirac and Weyl representations): C g^T C^-1 = -g, g0^T C g0 = -C, g0 P_L g0 = '
        'P_R; psi_L^T C psi_L -> -eta^2 psi_R^T C psi_R and psibar_L psi_R -> |eta|^2 psibar_R psi_L for eta = 1, i: max '
        'dev %.1e -> %s (so m_L = -eta^2 M_R^* at the P point: eta = +-i gives m_L = +M_R^*)'
        % (dev_id, 'PASS' if oki else 'FAIL'))
    out['i'] = dict(pass_=bool(oki), dev=dev_id, rows=rows_i)
    # (ii)
    gb = _cliff([1, -1, -1, -1])
    Gb = _chir(gb)
    gf = _cliff([1] * 6 + [-1] * 4)
    n = gf[0].shape[0]
    G14 = [np.kron(x, np.eye(n)) for x in gb] + [np.kron(Gb, y) for y in gf]
    acdev = max(float(np.max(np.abs(G14[a] @ G14[b] + G14[b] @ G14[a]))) for a in range(14) for b in range(a + 1, 14))
    Gt = _chir(G14)
    Pt = G14[1] @ G14[2] @ G14[3] @ G14[10] @ G14[11] @ G14[12]
    p2, p2res = _scalar_of(Pt @ Pt)
    comm = float(np.max(np.abs(Pt @ Gt - Gt @ Pt)))
    lam = complex(np.trace(gb[1] @ gb[2] @ gb[3] @ Gb @ np.linalg.inv(gb[0])) / 4)
    ph2, _ = _scalar_of(gf[6] @ gf[7] @ gf[8] @ gf[6] @ gf[7] @ gf[8])
    realg = [g for g in G14 if np.allclose(g.conj(), g)]
    imagg = [g for g in G14 if np.allclose(g.conj(), -g)]
    js = []
    for S in (realg, imagg):
        Cm = np.eye(G14[0].shape[0], dtype=complex)
        for g in S:
            Cm = Cm @ g
        Ci = np.linalg.inv(Cm)
        eps = [complex(np.trace(Cm @ g.conj() @ Ci @ np.linalg.inv(g)) / g.shape[0]) for g in G14]
        uniform = all(np.allclose(Cm @ g.conj() @ Ci, e.real * g) for g, e in zip(G14, eps)) and \
            len({round(e.real) for e in eps}) == 1
        j2, j2res = _scalar_of(Cm @ Cm.conj())
        js.append(dict(uniform=bool(uniform), J2=j2.real, J2res=j2res,
                       JG=bool(np.allclose(Cm @ Gt.conj() @ Ci, Gt)), JP=bool(np.allclose(Cm @ Pt.conj() @ Ci, Pt))))
    okj = any(x['uniform'] and abs(x['J2'] - 1) <= 1e-12 and x['J2res'] <= 1e-12 and x['JG'] and x['JP'] for x in js)
    okii = acdev <= 1e-12 and abs(p2 + 1) <= 1e-12 and p2res <= 1e-12 and comm <= 1e-12 and okj
    say('C1 (d)(ii) the construction\'s Pin lift (Cl(1,3) x Cl(6,4), P_total = g1 g2 g3 g10 g11 g12 of p3_parity_lr.py): '
        'Clifford relations %.1e ; P_total^2 = %+.0f (residual %.1e) ; [P_total, Gamma] %.1e ; spacetime factor '
        '(g1 g2 g3) Gb = (%+.0f%+.0fi) g0 ; fibre-only lift (g6 g7 g8)^2 = %+.0f ; real structures (J^2, [J, Gamma] = 0, '
        '[J, P_total] = 0): %s -> %s'
        % (acdev, p2.real, p2res, comm, lam.real, lam.imag, ph2.real,
           [(round(x['J2']), x['JG'], x['JP']) for x in js], 'PASS' if okii else 'FAIL'))
    out['ii'] = dict(pass_=bool(okii), P2=p2.real, commutator=comm, spacetime_factor=lam, fibre_lift_sq=ph2.real,
                     real_structures=js)
    # (iii)
    r = np.random.default_rng(seed(1) + 5)
    cases = {}
    for p2f, p2x in ((-1, +1), (-1, -1), (+1, +1), (+1, -1)):
        rows = []
        for t in range(240):
            cR = r.normal(size=(3, 3)) + 1j * r.normal(size=(3, 3))
            cR = (cR + cR.T) / 2
            cR = cR * 10 ** r.uniform(12, 14) / (np.max(svals(cR)) * L.W_D ** 2)
            V, D, mDW = hier_dirac(r)
            beta = r.uniform(0, 2 * math.pi)
            ph = 1.0 if p2x > 0 else 1j            # mu_i e^{-i beta} real (P) or imaginary (P o Z2^L)
            mu1, mu2 = ph * r.normal() * np.exp(1j * beta), ph * r.normal() * np.exp(1j * beta)
            kap, kp = abs(r.normal()), r.normal()
            wdir = -(mu1 * kap + mu2 * kp)
            wL = wdir / abs(wdir) * math.sqrt(r.uniform(0.05, 0.95)) * L.V246
            cL = -p2f * cR.conj() * np.exp(2j * beta)          # P image with eta^2 = P^2 on the fermions
            MW = np.block([[cL * np.conj(wL) ** 2, mDW], [mDW.T, cR * L.W_D ** 2]])
            M_R, mD = (cR * L.W_D ** 2).conj(), mDW.conj()
            G = M_R / L.W_BAU
            ratio = np.linalg.norm(L.W_BAU * abs(wL / L.W_D) ** 2 * G) / np.linalg.norm(mD @ np.linalg.inv(M_R) @ mD.T)
            if not (0.1 <= ratio <= 10):
                continue
            phys = np.array(light_svals_mp(MW))
            pred = p2f * p2x * L.W_BAU * abs(wL / L.W_D) ** 2
            dp = float(np.max(np.abs(svals(mhat_bau(pred, G, mD)) - phys) / phys))
            da = float(np.max(np.abs(svals(mhat_bau(-pred, G, mD)) - phys) / phys))
            rows.append((dp, da))
            if len(rows) >= 25:
                break
        cases['%+d,%+d' % (p2f, p2x)] = dict(n=len(rows), dev=max(x[0] for x in rows), alt_min=min(x[1] for x in rows))
    okiii = all(c['n'] >= 20 and c['dev'] <= 1e-8 and c['alt_min'] > 1e-3 for c in cases.values())
    say('C1 (d)(iii) operator route for (P^2 on fermions, P^2 on X) = %s: vt = (P^2_F)(P^2_X) w_BAU |w_L/w_d|^2 reproduces '
        'the light masses to %s ; the opposite sign misses by >= %s ; the protocol\'s pair: fermions -1 (Pin lift, (ii)) '
        'with X-parity P (+1) -> vt < 0 (L-II), with P o Z2^L (-1) -> vt > 0 (L-II+) -> %s'
        % (list(cases), ['%.1e' % c['dev'] for c in cases.values()], ['%.3f' % c['alt_min'] for c in cases.values()],
           'PASS' if okiii else 'FAIL'))
    out['iii'] = dict(pass_=bool(okiii), cases=cases)
    return dict(pass_=all(v['pass_'] for v in out.values()), parts=out)


# ------------------------------------------------------------------------------------------------------------- C3
def _probe(spec):
    """Inside a worker: the state a job installs, the card's classes, and the restore."""
    name, vi, kind, kw, sizes, sgn, cap, chart = spec
    L.restore()
    try:
        L.install(chart, 'f1', cap)
        st = L.state()
        card = B.Card('probe', kind, history='H1', **kw)
        card.classes = [c for c in card.classes if c[1] == sgn]
        return dict(name=name, kind=kind, chart=chart, state=st, classes=sorted(c[0] for c in card.classes),
                    signs=sorted({c[1] for c in card.classes}))
    finally:
        L.restore()


def _after(_):
    return dict(restored=L.is_restored())


def c3(pool):
    """C3 charts and ceilings (synthetic, rng seed(3))."""
    r = np.random.default_rng(seed(3))
    out = {}
    lim = L.VT_CEIL
    # (a) the L-II chart for s = -1 reaches the ceiling and never exceeds it; double and mpmath agree; the ceiling is the
    #     y_t^PS = sqrt(4 pi) value and lies below vt_EW (1 - 1e-9)
    try:
        L.install('L', 'f1')
        us = np.array([0.0, 0.25, 0.5, 0.75, 1 - 1e-9, 1.0, 1.5])
        sig1 = 10 ** r.uniform(-14, -6, len(us))
        vt, ex, win, vmax = B.vt_chart('R', -1, us, None, sig1, B.IN['w'])
        top = float(np.max(np.abs(vt)))
        oka = bool(np.all(ex) and np.all(np.abs(vt) <= lim) and top >= lim * (1 - 1e-7) and np.all(vt.real < 0))
        mpdev = 0.0
        with mp.workdps(40):
            for u, s1, v in zip(us, sig1, vt):
                vm = B._vt_mp(('R', -1, float(u)), mp.mpf(float(s1)), mp.mpf(B.IN['w']))
                mpdev = max(mpdev, abs(complex(vm) - v) / abs(v))
                oka &= abs(complex(vm)) <= lim
        oka &= mpdev <= 1e-12
    finally:
        L.restore()
    yt_ceil = L.doublet_of(lim)['y_t_PS']
    below = lim < L.VT_EW * (1 - B.U_EPS)
    oka &= abs(yt_ceil / L.YT_PERT - 1) <= 1e-12 and below
    say('C3 (a) L-II chart: max |vt| %.10e GeV against vt_ceil %.10e (reached to 1e-7: %s) ; never above ; mpmath chart = '
        'double to %.1e ; y_t^PS at vt_ceil %.15f (sqrt(4 pi) %.15f) ; vt_ceil below vt_EW (1 - 1e-9): %s -> %s'
        % (top, lim, top >= lim * (1 - 1e-7), mpdev, yt_ceil, L.YT_PERT, below, 'PASS' if oka else 'FAIL'))
    out['a'] = dict(pass_=bool(oka), max_vt=top, ceiling=lim, mp_dev=mpdev, yt_at_ceiling=yt_ceil)
    # (b) s = -1: every branch exists (double at 2000 points, mpmath at 40)
    n_all, n_pts, mp_ok = 0, 0, 0
    try:
        L.install('L', 'f1')
        for t in range(2000):
            V, D, _ = hier_dirac(r)
            mh = synth_mhat(r, 1e-7)
            sig, UZ = B.z_takagi_batch(mh[None], V, D)
            vt, ex, win, vmax = B.vt_chart('R', -1, np.array([r.uniform()]), None, sig[:, 0], B.IN['w'])
            oks = [bool(B.roots_batch(sig, vt, B.IN['w'], bits)[1][0]) for bits in ALL_BITS]
            n_pts += 1
            n_all += all(oks) and bool(ex[0])
            if t < 40:
                G, okm, vtu, cm = B.reconstruct_mp(mh, V, D, ('R', -1, float(r.uniform())), B.IN['w'],
                                                   ALL_BITS[t % 8])
                mp_ok += bool(okm) and abs(vtu) <= lim
    finally:
        L.restore()
    okb = n_all == n_pts and mp_ok == 40
    say('C3 (b) s = -1 existence: all 8 branches at %d of %d synthetic points (double) ; mpmath reconstruction exists and '
        'stays within vt_ceil at %d of 40 -> %s' % (n_all, n_pts, mp_ok, 'PASS' if okb else 'FAIL'))
    out['b'] = dict(pass_=bool(okb), n=n_pts, all8=n_all, mp_ok=mp_ok)
    # (c) L-II+ (s = +1): ceiling min(vt_ceil, w sigma_1^2/4)
    bad_in = bad_out = bad_top = n_in = n_out = 0
    try:
        L.install('L', 'f1')
        for t in range(2000):
            V, D, _ = hier_dirac(r)
            mh = synth_mhat(r, 1e-7)
            sig, UZ = B.z_takagi_batch(mh[None], V, D)
            vt, ex, win, vmax = B.vt_chart('R', +1, np.array([r.uniform()]), None, sig[:, 0], B.IN['w'])
            edge = B.IN['w'] * sig[0, 0] ** 2 / 4
            if ex[0]:
                n_in += 1
                bad_top += abs(vt[0]) > min(lim, edge)
                bad_in += not all(bool(B.roots_batch(sig, vt, B.IN['w'], bits)[1][0]) for bits in ALL_BITS)
            if edge < lim:
                n_out += 1
                bad_out += any(bool(B.roots_batch(sig, np.array([edge * (1 + 1e-6) + 0j]), B.IN['w'], bits)[1][0])
                               for bits in ALL_BITS)
    finally:
        L.restore()
    okc = bad_in == 0 and bad_out == 0 and bad_top == 0 and n_in > 100 and n_out > 100
    say('C3 (c) L-II+ chart (s = +1): %d existing chart points, branch failures %d, above min(vt_ceil, w sigma_1^2/4) %d ; '
        '%d points with w sigma_1^2/4 below vt_ceil, branches existing just above that limit %d -> %s'
        % (n_in, bad_in, bad_top, n_out, bad_out, 'PASS' if okc else 'FAIL'))
    out['c'] = dict(pass_=bool(okc), n_in=n_in, bad_in=bad_in, bad_top=bad_top, n_out=n_out, bad_out=bad_out)
    # (d) round trips of the doublet quantities
    worst = 0.0
    for t in range(1000):
        avt = 10 ** r.uniform(-14, math.log10(lim))
        d = L.doublet_of(avt)
        worst = max(worst, abs(d['w_L'] ** 2 / (2 * L.W_BAU) - avt) / avt, abs(d['sin2'] - d['w_L'] ** 2 / L.V246 ** 2),
                    abs(L.W_BAU * (d['w_L'] / L.W_D) ** 2 - avt) / avt,
                    abs((1 - (L.MT_MR / (L.V174 * d['y_t_PS'])) ** 2) - d['sin2']) / max(d['sin2'], 1e-3),
                    abs(d['tan_theta'] ** 2 / (1 + d['tan_theta'] ** 2) - d['sin2']) / max(d['sin2'], 1e-3),
                    abs(d['mu_over_kLwd'] * math.sqrt(2) - d['tan_theta']) / max(d['tan_theta'], 1e-3))
    y_at = L.doublet_of(L.SIN2_YT1 * L.VT_EW)['y_t_PS']
    wd = 2 * B.M_WR / B.G_R
    okd = worst <= 1e-12 and abs(y_at - 1) <= 1e-12 and abs(wd / L.W_D - 1) <= 1e-15
    say('C3 (d) round trips w_L <-> |vt| <-> sin^2 theta <-> tan theta <-> y_t^PS <-> mu_Phi/(kappa_L w_d) and vt = '
        '-w_BAU (w_L/w_d)^2 = -w_L^2/(2 w_BAU): max dev %.1e ; y_t^PS at sin^2 = %.6f: %.15f ; w_d = 2 M_WR/g_R = sqrt2 '
        'w_BAU: %.1e -> %s' % (worst, L.SIN2_YT1, y_at, abs(wd / L.W_D - 1), 'PASS' if okd else 'FAIL'))
    out['d'] = dict(pass_=bool(okd), dev=worst, yt_at_threshold=y_at)
    # (e) worker plumbing
    specs = L.job_specs()
    probes = pool.map(_probe, specs)
    oke = True
    for spec, pr in zip(specs, probes):
        name, vi, kind, kw, sizes, sgn, cap, chart = spec
        st = pr['state']
        oke &= (st['VT_HI'] == {'L': L.VT_HI_L, 'U': L.VT_HI_L, 'Y': L.VT_HI_Y}[chart]
                and st['vt_chart'] == ('vt_chart_U' if chart == 'U' else 'vt_chart')
                and st['_vt_mp'] == ('_vt_mp_U' if chart == 'U' else '_vt_mp')
                and st['M_DELTA'] == [B.IN['mR']] and st['eps_total'] == 'eps_total_f1'
                and st['cap'] == cap and st['S_SCAN'] == L.S_SCAN_L)
        oke &= pr['classes'] == (list(range(8, 16)) if sgn > 0 else list(range(8))) and pr['signs'] == [sgn]
    aft = pool.map(_after, range(4 * L.NPROC))
    oke &= all(x['restored'] for x in aft)
    say('C3 (e) worker plumbing: each job installs its chart (L, U or Y), one M_Delta configuration with f = 1, its cap and '
        'the scan seeds, keeps the eight classes of its sign (V6-L: its eight branch classes), and restores the frozen '
        'state -> %s' % ('PASS' if oke else 'FAIL'))
    out['e'] = dict(pass_=bool(oke), probes=probes)
    # (f) V6-L chart (complex vt, Test BAU's V6 window) with the L-II ceiling
    n_pts, n_ok, bad_top, mpdev, win_min = 0, 0, 0, 0.0, 1.0
    try:
        L.install('L', 'f1')
        for t in range(2000):
            V, D, _ = hier_dirac(r)
            mh = synth_mhat(r, 1e-7)
            sig, UZ = B.z_takagi_batch(mh[None], V, D)
            uvt, uth = (np.array([1.0]) if t == 0 else np.array([r.uniform()])), np.array([r.uniform()])
            vt, ex, win, vmax = B.vt_chart('C', 0, uvt, uth, sig[:, 0], B.IN['w'])
            n_pts += 1
            bad_top += abs(vt[0]) > lim * (1 + 1e-12)
            win_min = min(win_min, float(win[0]))
            n_ok += all(bool(B.roots_batch(sig, vt, B.IN['w'], bits)[1][0]) for bits in ALL_BITS)
            if t < 40:
                with mp.workdps(40):
                    vm = B._vt_mp(('C', float(uvt[0]), float(uth[0])), mp.mpf(float(sig[0, 0])), mp.mpf(B.IN['w']))
                mpdev = max(mpdev, abs(complex(vm) - vt[0]) / abs(vt[0]))
    finally:
        L.restore()
    okf = n_ok == n_pts and bad_top == 0 and mpdev <= 1e-12
    say('C3 (f) V6-L chart (complex vt, Test BAU V6 window, |vt| <= vt_ceil): all 8 branches at %d of %d synthetic points ; '
        'above vt_ceil %d ; smallest window fraction %.2e ; mpmath chart = double to %.1e -> %s'
        % (n_ok, n_pts, bad_top, win_min, mpdev, 'PASS' if okf else 'FAIL'))
    out['f'] = dict(pass_=bool(okf), n=n_pts, all8=n_ok, bad_top=bad_top, window_min=win_min, mp_dev=mpdev)
    # (g) L-II-U chart: edge min(vt_ceil, 24.75 w sigma_1^2 (1 - 1e-9)); every chart point untuned (Delta <= 10)
    n_pts, n_ex, n_ok, bad_top, bad_tuned, reach, mpdev, mp_ok = 0, 0, 0, 0, 0, 0.0, 0.0, 0
    try:
        L.install('U', 'f1')
        for t in range(2000):
            V, D, _ = hier_dirac(r)
            mh = synth_mhat(r, 1e-7)
            sig, UZ = B.z_takagi_batch(mh[None], V, D)
            edge = min(lim, L.UNTUNED_K * B.IN['w'] * sig[0, 0] ** 2 * (1 - B.U_EPS))
            us = np.array([r.uniform(), 1 - 1e-9])
            vt, ex, win, vmax = B.vt_chart('R', -1, us, None, np.repeat(sig[:, 0], 2), B.IN['w'])
            n_pts += 1
            if not ex[0]:
                continue
            n_ex += 1
            bad_top += int(np.any(np.abs(vt) > edge * (1 + 1e-12)))
            reach = max(reach, 1 - abs(vt[1]) / edge)
            deltas = []
            ok8 = True
            for bits in ALL_BITS:
                y, okb_, cm = B.roots_batch(sig, vt[:1], B.IN['w'], bits)
                ok8 &= bool(okb_[0])
                deltas.append(float(np.max(cm[0])))
            n_ok += ok8
            bad_tuned += max(deltas) > B.TUNE
            if mp_ok < 40:
                with mp.workdps(40):
                    vm = B._vt_mp(('R', -1, float(us[0])), mp.mpf(float(sig[0, 0])), mp.mpf(B.IN['w']))
                if vm is not None:
                    mpdev = max(mpdev, abs(complex(vm) - vt[0]) / abs(vt[0]))
                    G, okm, vtu, cmm = B.reconstruct_mp(mh, V, D, ('R', -1, float(us[0])), B.IN['w'], ALL_BITS[t % 8])
                    mp_ok += bool(okm) and max(cmm) <= B.TUNE
    finally:
        L.restore()
    okg = n_ex > 100 and n_ok == n_ex and bad_top == 0 and bad_tuned == 0 and reach <= 1e-7 and mpdev <= 1e-12 and \
        mp_ok == 40
    say('C3 (g) L-II-U chart (vt < 0, edge min(vt_ceil, 24.75 w sigma_1^2 (1 - 1e-9))): %d existing of %d synthetic points, '
        'all 8 branches at %d, above the edge %d, TUNED %d, edge reached to %.1e ; mpmath chart = double to %.1e, mpmath '
        'reconstruction untuned at %d of 40 -> %s'
        % (n_ex, n_pts, n_ok, bad_top, bad_tuned, reach, mpdev, mp_ok, 'PASS' if okg else 'FAIL'))
    out['g'] = dict(pass_=bool(okg), n=n_pts, n_exist=n_ex, all8=n_ok, bad_top=bad_top, tuned=bad_tuned, reach=reach,
                    mp_dev=mpdev, mp_ok=mp_ok)
    # (h) L-II-Y chart: ceiling at the RV-YT1 threshold
    try:
        L.install('Y', 'f1')
        us = np.array([0.0, 0.5, 1 - 1e-9, 1.0, 1.5])
        sig1 = 10 ** r.uniform(-14, -6, len(us))
        vt, ex, win, vmax = B.vt_chart('R', -1, us, None, sig1, B.IN['w'])
        topy = float(np.max(np.abs(vt)))
        with mp.workdps(40):
            vms = [complex(B._vt_mp(('R', -1, float(u)), mp.mpf(float(s1)), mp.mpf(B.IN['w']))) for u, s1 in zip(us, sig1)]
    finally:
        L.restore()
    yts = [L.doublet_of(abs(v))['y_t_PS'] for v in vt]
    y_th = L.doublet_of(L.VT_YT1)['y_t_PS']
    okh = bool(np.all(ex) and topy <= L.VT_YT1 and topy >= L.VT_YT1 * (1 - 1e-7) and max(yts) <= 1.0 and
               abs(y_th - 1) <= 1e-12 and max(abs(a - b) / abs(b) for a, b in zip(vms, vt)) <= 1e-12)
    say('C3 (h) L-II-Y chart: max |vt| %.10e GeV against the RV-YT1 threshold %.10e (reached to 1e-7), largest y_t^PS '
        '%.12f, y_t^PS at the threshold %.15f, mpmath = double -> %s' % (topy, L.VT_YT1, max(yts), y_th,
                                                                          'PASS' if okh else 'FAIL'))
    out['h'] = dict(pass_=bool(okh), max_vt=topy, ceiling=L.VT_YT1, yt_max=max(yts))
    return dict(pass_=all(v['pass_'] for v in out.values()), parts=out)


# ------------------------------------------------------------------------------------------------------------- C5 (b)
def _fake(R_lo, R_hi, sin2, hier=True, Delta=1.0, DL2=False, sgn=-1, cls=0):
    avt = sin2 * L.VT_EW
    e = dict(accepted=True, exists=True, R_lo=R_lo, R_hi=R_hi, R_core_lo=R_lo, R_core_hi=R_hi, R_seq_lo=R_lo,
             R_seq_hi=R_hi, R_core_seq_lo=R_lo, R_core_seq_hi=R_hi, DL2=DL2, hierarchical=hier, hierarchical_alt=hier,
             Delta=Delta, heavy_overlap=0, avt=avt, sgn=sgn, cls=cls, ml=1e-3, Sigma=0.06, mbb=1e-3, delta=3.7, s23=0.47,
             thvt=math.pi, window=1.0, M=[1e10, 1e12, 1e13], dominant=1, u=[0.5] * 6)
    e['doublet'] = L.doublet_of(avt)
    return e


def _fake_job(label, exact, marginal=False, reasons=None, T_c=1e12):
    ex = [e for e in exact if e.get('accepted')]
    strict = [e for e in ex if all(B.passes(e))]
    res = dict(exact=exact, stats=[])
    lab_yt, dg_yt, rs_yt = L.label_yt1(res)
    summary = dict(label=label, label_RV_HIER10=label, label_RV_TUNE100=label, label_RV_SEQ=label, marginal=marginal,
                   theory_limited_reasons=reasons or [])
    extra = dict(kind='R', label_RV_YT1=lab_yt, RV_YT1_reasons=rs_yt, strict=L.strict_ranges(strict, T_c, 'R'))
    return dict(res=res, summary=summary, extra=extra)


def c5b():
    """C5 (b): the label logic on hand-made exact records (referee r1, finding 14)."""
    checks = []
    Rt = B.R_THR
    # EW-DOMINATED true / false; CEILING true / false
    pa = [_fake(5, 9, 0.6), _fake(5, 9, 0.7)]
    pb = [_fake(5, 9, 0.6), _fake(5, 9, 0.3)]
    pc = [_fake(5, 9, 0.96), _fake(5, 9, 0.9 * L.VT_CEIL / L.VT_EW + 1e-6)]
    va = L.card_verdict(_fake_job('PASS', pa), _fake_job('PASS', pa))
    vb = L.card_verdict(_fake_job('PASS', pb), _fake_job('FAIL', [_fake(0.01, 0.02, 0.5)]))
    vc = L.card_verdict(_fake_job('PASS', pc), _fake_job('PASS', pc))
    checks.append(('EW-DOMINATED true', va['ew_dominated'] is True))
    checks.append(('EW-DOMINATED false (mixed)', vb['ew_dominated'] is False))
    checks.append(('CEILING true (y_t > 2 or |vt| >= 0.9 vt_ceil)', vc['ceiling'] is True))
    checks.append(('CEILING false (interior pass)', va['ceiling'] is False))
    # MARGINAL over two PASS histories
    vm1 = L.card_verdict(_fake_job('PASS', pa, marginal=True), _fake_job('PASS', pa, marginal=True))
    vm2 = L.card_verdict(_fake_job('PASS', pa, marginal=True), _fake_job('PASS', pa, marginal=False))
    checks.append(('MARGINAL when both PASS histories are marginal', vm1['marginal'] is True))
    checks.append(('not MARGINAL when one PASS history is not', vm2['marginal'] is False))
    # RV-YT1 with passes only at y_t^PS > 1: THEORY-LIMITED with 'yt' and without 'near-miss'
    lab, dg, rs = L.label_yt1(dict(exact=[_fake(5, 9, 0.9)], stats=[]))
    checks.append(('RV-YT1 THEORY-LIMITED with yt first, no near-miss', lab == 'THEORY-LIMITED' and rs[:1] == ['yt']
                   and 'near-miss' not in rs))
    lab2, dg2, rs2 = L.label_yt1(dict(exact=[_fake(5, 9, 0.5)], stats=[]))
    checks.append(('RV-YT1 PASS at y_t^PS <= 1', lab2 == 'PASS'))
    # union of L-II and L-II-U: a strict pass only in the untuned sub-scan makes the union PASS
    lii = _fake_job('FINE-TUNED-ONLY', [_fake(5, 9, 0.9, Delta=30.0)])
    liu = _fake_job('PASS', [_fake(3, 6, 0.4, Delta=4.0)])
    Tc = {h: B.HISTORIES[h]['T_c'] for h in ('H1', 'H2')}
    un = L.union_verdict({'H1': [lii, liu], 'H2': [lii, liu]}, Tc)
    checks.append(('union L-II + L-II-U PASS from the untuned sub-scan', un['label']['primary'] == 'PASS'))
    un2 = L.union_verdict({'H1': [_fake_job('FAIL', [_fake(0.01, 0.02, 0.5)]), _fake_job('EMPTY', [])],
                           'H2': [_fake_job('FAIL', [_fake(0.01, 0.02, 0.5)]), _fake_job('FAIL', [_fake(0.01, 0.02, 0.3)])]},
                          Tc)
    checks.append(('union FAIL from FAIL and EMPTY components', un2['label']['H1'] == 'FAIL' and
                   un2['label']['primary'] == 'FAIL'))
    # RV-YT1 union: L-II-Y's strict pass decides; otherwise 'yt' when only y_t > 1 passes exist
    ly_pass = _fake_job('PASS', [_fake(4, 8, 0.5)])
    ly_fail = _fake_job('FAIL', [_fake(0.01, 0.02, 0.5)])
    ry = L.rv_yt1_union({'H1': [lii, liu], 'H2': [lii, liu]}, {'H1': ly_pass, 'H2': ly_fail})
    checks.append(('RV-YT1 union PASS from L-II-Y', ry['label_RV_YT1']['H1'] == 'PASS'))
    lii_hi = _fake_job('PASS', [_fake(5, 9, 0.9)])
    liu_hi = _fake_job('PASS', [_fake(5, 9, 0.85)])
    ry2 = L.rv_yt1_union({'H1': [lii_hi, liu_hi], 'H2': [lii_hi, liu_hi]},
                         {'H1': _fake_job('THEORY-LIMITED', [_fake(0.5, 2, 0.5)], reasons=['configuration']),
                          'H2': _fake_job('THEORY-LIMITED', [_fake(0.5, 2, 0.5)], reasons=['configuration'])})
    checks.append(('RV-YT1 union THEORY-LIMITED with yt', ry2['label_RV_YT1']['H1'] == 'THEORY-LIMITED'
                   and ry2['RV_YT1_reasons']['H1'][:1] == ['yt'] and 'near-miss' not in ry2['RV_YT1_reasons']['H1']))
    # doublet content: the better of L-II and L-II+, with the parity
    d1 = L.doublet_content(dict(label=dict(primary='FAIL')), dict(label=dict(primary='PASS')))
    d2 = L.doublet_content(dict(label=dict(primary='PASS')), dict(label=dict(primary='THEORY-LIMITED')))
    d3 = L.doublet_content(dict(label=dict(primary='PASS')), dict(label=dict(primary='PASS')))
    checks.append(('doublet content PASS under P o Z2^L', d1['label'] == 'PASS' and d1['parity'] == L.PARITY['L-II+']))
    checks.append(('doublet content PASS under P', d2['label'] == 'PASS' and d2['parity'] == L.PARITY['L-II']))
    checks.append(('doublet content PASS under both', d3['label'] == 'PASS' and d3['parity'] == 'both'))
    # card F-L counts, with a non-reproduced and a not-evaluated row
    def row(inside_L, passes, strict, yt1, reproduced=True):
        d = L.doublet_of((0.9 if inside_L else 0.99) * L.VT_EW)
        return dict(evaluated=True, reproduced=reproduced, doublet=d, passes_L=passes and inside_L,
                    strict_L=strict and inside_L, passes_yt1=yt1 and passes and inside_L)
    rows = [row(True, True, True, False), row(True, True, False, False), row(False, True, True, False),
            row(True, True, True, False, reproduced=False), dict(evaluated=False)]
    cnt = L.fl_counts(rows)
    checks.append(('F-L counts', cnt == dict(n=5, not_reproduced=1, not_evaluated=1, inside_edge=3, inside_L=2, passes=2,
                                            strict=1, passes_RV_YT1=0)))
    # strict ranges of the complex card record |vt| and arg vt (finding 6)
    e6 = _fake(5, 9, 0.5, sgn=0)
    e6['thvt'] = 2.9
    s6 = L.strict_ranges([e6], 1e12, 'C')
    checks.append(('complex card records |vt| and arg vt', s6['vt'] is None and s6['thvt'] == (2.9, 2.9) and
                   abs(s6['avt'][0] - e6['avt']) == 0))
    bad = [c[0] for c in checks if not c[1]]
    ok = not bad
    say('C5 (b) label logic on hand-made records (%d cases: EW-DOMINATED, CEILING, MARGINAL, RV-YT1 and its union, the '
        'L-II union, the doublet-content parity, F-L counts, the complex-card record): failures %s -> %s'
        % (len(checks), bad, 'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), n=len(checks), failures=bad)
