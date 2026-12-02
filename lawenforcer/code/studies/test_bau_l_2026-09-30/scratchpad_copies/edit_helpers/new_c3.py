def _probe(spec):
    """Inside a worker: the state a job installs, the card's classes, and the restore."""
    name, vi, kind, kw, sizes, sgn, cap = spec
    L.restore()
    try:
        L.install('L', 'f1', cap)
        st = L.state()
        card = B.Card('probe', kind, history='H1', **kw)
        card.classes = [c for c in card.classes if c[1] == sgn]
        return dict(name=name, kind=kind, state=st, classes=sorted(c[0] for c in card.classes),
                    signs=sorted({c[1] for c in card.classes}))
    finally:
        L.restore()


def _after(_):
    return dict(restored=L.is_restored())


def c3(pool):
    """C3 chart and ceiling (synthetic, rng seed(3))."""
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
    say('C3 (a) L-II chart: max |vt| %.10e GeV against the ceiling %.10e (reached to 1e-7: %s) ; never above ; mpmath '
        'chart = double to %.1e ; y_t^PS at the ceiling %.15f (sqrt(4 pi) %.15f) ; ceiling below vt_EW (1 - 1e-9): %s -> %s'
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
        'stays within the ceiling at %d of 40 -> %s' % (n_all, n_pts, mp_ok, 'PASS' if okb else 'FAIL'))
    out['b'] = dict(pass_=bool(okb), n=n_pts, all8=n_all, mp_ok=mp_ok)
    # (c) V-sgn (s = +1): ceiling min(the L-II ceiling, w sigma_1^2/4)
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
    say('C3 (c) V-sgn chart (s = +1): %d existing chart points, branch failures %d, above min(ceiling, w sigma_1^2/4) %d ; '
        '%d points with w sigma_1^2/4 below the ceiling, branches existing just above that limit %d -> %s'
        % (n_in, bad_in, bad_top, n_out, bad_out, 'PASS' if okc else 'FAIL'))
    out['c'] = dict(pass_=bool(okc), n_in=n_in, bad_in=bad_in, bad_top=bad_top, n_out=n_out, bad_out=bad_out)
    # (d) round trips of the doublet quantities
    worst = 0.0
    for t in range(1000):
        avt = 10 ** r.uniform(-14, math.log10(lim))
        d = L.doublet_of(avt)
        worst = max(worst, abs(d['w_L'] ** 2 / (2 * L.W_BAU) - avt) / avt, abs(d['sin2'] - d['w_L'] ** 2 / L.V246 ** 2),
                    abs(L.W_BAU * (d['w_L'] / L.W_D) ** 2 - avt) / avt,
                    abs((1 - (L.MT_MR / (L.V174 * d['y_t_PS'])) ** 2) - d['sin2']) / max(d['sin2'], 1e-3))
    y_at = L.doublet_of(L.SIN2_YT1 * L.VT_EW)['y_t_PS']
    wd = 2 * B.M_WR / B.G_R
    okd = worst <= 1e-12 and abs(y_at - 1) <= 1e-12 and abs(wd / L.W_D - 1) <= 1e-15
    say('C3 (d) round trips w_L <-> |vt| <-> sin^2 theta <-> y_t^PS and vt = -w_BAU (w_L/w_d)^2 = -w_L^2/(2 w_BAU): max '
        'dev %.1e ; y_t^PS at sin^2 = %.6f: %.15f ; w_d = 2 M_WR/g_R = sqrt2 w_BAU: %.1e -> %s'
        % (worst, L.SIN2_YT1, y_at, abs(wd / L.W_D - 1), 'PASS' if okd else 'FAIL'))
    out['d'] = dict(pass_=bool(okd), dev=worst, yt_at_threshold=y_at)
    # (e) worker plumbing
    specs = L.job_specs()
    probes = pool.map(_probe, specs)
    oke = True
    for spec, pr in zip(specs, probes):
        name, vi, kind, kw, sizes, sgn, cap = spec
        st = pr['state']
        oke &= (st['VT_HI'] == L.VT_HI_L and st['M_DELTA'] == [B.IN['mR']] and st['eps_total'] == 'eps_total_f1'
                and st['cap'] == cap and st['S_SCAN'] == L.S_SCAN_L)
        oke &= pr['classes'] == (list(range(8, 16)) if sgn > 0 else list(range(8))) and pr['signs'] == [sgn]
    aft = pool.map(_after, range(4 * L.NPROC))
    oke &= all(x['restored'] for x in aft)
    say('C3 (e) worker plumbing: each job installs the L-II chart, one M_Delta configuration with f = 1, its cap and the '
        'scan seeds, keeps the eight classes of its sign (V6-L: its eight branch classes), and restores the frozen state '
        '-> %s' % ('PASS' if oke else 'FAIL'))
    out['e'] = dict(pass_=bool(oke), probes=probes)
    # (f) V6-L chart (complex vt, Test BAU's V6 window) with the L-II ceiling: |vt| within the ceiling, arg vt in the
    #     existence window, all 8 branches exist; mpmath chart = double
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
    say('C3 (f) V6-L chart (complex vt, Test BAU V6 window, |vt| <= ceiling): all 8 branches at %d of %d synthetic points ; '
        'above the ceiling %d ; smallest window fraction %.3f ; mpmath chart = double to %.1e -> %s'
        % (n_ok, n_pts, bad_top, win_min, mpdev, 'PASS' if okf else 'FAIL'))
    out['f'] = dict(pass_=bool(okf), n=n_pts, all8=n_ok, bad_top=bad_top, window_min=win_min, mp_dev=mpdev)
    return dict(pass_=all(v['pass_'] for v in out.values()), parts=out)


