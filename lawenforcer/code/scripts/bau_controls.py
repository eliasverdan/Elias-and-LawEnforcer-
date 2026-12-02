"""bau_controls.py -- controls K0-K17 of Test BAU (frozen protocol SR/RESULTS_2026-09-29_testBAU_baryogenesis.md,
sec. 4).  Run first: python bau_controls.py --run N.  Random, synthetic or literature inputs only: no asymmetry of a
card of the test is computed (K6 and K15 use the T0 masses D without computing an asymmetry)."""
import math
import time
import itertools
import multiprocessing

import bau_common as B
from bau_common import np, mp, say, hdr

ALL_BITS = list(itertools.product((0, 1), repeat=3))
NPROC = 8


def seed(k):
    return B.S_CTRL + 10 * k


def rand_csym(rng, scale):
    A = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
    return scale * (A + A.T) / 2


# ---------------------------------------------------------------------------------------------------------------- K1
def k1():
    rng = np.random.default_rng(seed(1))
    mats = []
    M = rng.standard_normal((2000, 3, 3)) + 1j * rng.standard_normal((2000, 3, 3))
    mats.append((M + np.swapaxes(M, -1, -2)) / 2)
    mats.append(np.eye(3)[None] * (rng.standard_normal((200, 1, 1)) + 1j * rng.standard_normal((200, 1, 1))))
    for spec in ('pdeg', 'zero', 'hier'):
        X = []
        for _ in range(100):
            U = B.haar_unitary(rng)
            s = {'pdeg': [1.0, 1.0, 2.0], 'zero': [1e-14, 1.0, 2.0], 'hier': [1e-12, 1e-6, 1.0]}[spec]
            X.append(U @ np.diag(s) @ U.T)
        mats.append(np.array(X))
    M = np.concatenate(mats)
    sig, U = B.takagi(M)
    rec = np.einsum('nij,nj,nkj->nik', U, sig, U)
    res = float(np.max(np.linalg.norm(rec - M, axis=(-2, -1)) / np.linalg.norm(M, axis=(-2, -1))))
    uni = float(np.max(np.linalg.norm(np.einsum('nji,njk->nik', U.conj(), U) - np.eye(3), axis=(-2, -1))))
    worst_mp = 0.0
    with mp.workdps(40):
        for _ in range(20):
            Uh = B.haar_unitary(rng)
            Mh = Uh @ np.diag([1e-12, 1e-6, 1.0]) @ Uh.T
            Mm = B.mp_mat(Mh)
            S, Um = B.takagi_mp(Mm)
            R = Um * mp.diag(S) * Um.T - Mm
            worst_mp = max(worst_mp, float(mp.mnorm(R, 'F') / mp.mnorm(Mm, 'F')))
    ok = res <= 1e-12 and uni <= 1e-9 and worst_mp <= 1e-30
    say('K1 Takagi: double (2500 matrices incl. degenerate, partially degenerate, near-zero and cond-1e12 cases): '
        'residual %.2e, unitarity %.2e ; mpmath (20 cond-1e12): residual %.2e -> %s'
        % (res, uni, worst_mp, 'PASS' if ok else 'FAIL'))
    return dict(pass_=ok, residual=res, unitarity=uni, mp_residual=worst_mp)


# ---------------------------------------------------------------------------------------------------------------- K2
def phys_residual_mp(G, mh, V, D, vt, w):
    with mp.workdps(40):
        mD = B.dirac_mp(V, D)
        lhs = mp.mpc(complex(vt)) * G.conjugate() + mD * mp.inverse(G * mp.mpf(float(w))) * mD.T
        diff = lhs - B.mp_mat(mh)
        return float(mp.mnorm(diff, 'F') / mp.mnorm(B.mp_mat(mh), 'F'))


def newton(Y0, Z, vt, w, iters=80):
    iu = np.triu_indices(3)

    def pack(Y):
        return np.concatenate([Y[iu].real, Y[iu].imag])

    def unpack(x):
        Y = np.zeros((3, 3), complex)
        Y[iu] = x[:6] + 1j * x[6:]
        return Y + Y.T - np.diag(np.diag(Y))

    def F(x):
        Y = unpack(x)
        return pack(vt * Y.conj() + np.linalg.inv(Y) / w - Z)

    zn = np.linalg.norm(pack(Z))
    x = pack(Y0)
    for _ in range(iters):
        f = F(x)
        if np.linalg.norm(f) < 1e-13 * zn:
            break
        J = np.zeros((12, 12))
        hstep = 1e-7 * max(1.0, np.linalg.norm(x))
        for j in range(12):
            e = np.zeros(12)
            e[j] = hstep
            J[:, j] = (F(x + e) - F(x - e)) / (2 * hstep)
        try:
            x = x + np.linalg.solve(J, -f)
        except np.linalg.LinAlgError:
            return None
        if not np.all(np.isfinite(x)):
            return None
    return unpack(x) if np.linalg.norm(F(x)) < 1e-10 * zn else None


def k2():
    rng = np.random.default_rng(seed(2))
    w = B.IN['w']
    worst, nbr = 0.0, []
    for t in range(200):
        D = np.sort(10 ** rng.uniform(-3, 2, 3))
        V = B.haar_unitary(rng)
        mh = rand_csym(rng, 10 ** rng.uniform(math.log10(3e-12), -10))
        vt = 10 ** rng.uniform(-13, -9) * np.exp(2j * np.pi * rng.uniform())
        n = 0
        for bits in ALL_BITS:
            G, ok, _, _ = B.reconstruct_mp(mh, V, D, ('fixed', vt), w, bits)
            if not ok:
                continue
            n += 1
            worst = max(worst, phys_residual_mp(G, mh, V, D, vt, w))
        nbr.append(n)
    ok_a = worst <= 1e-25 and max(nbr) == 8 and set(nbr) <= {0, 8}
    say('K2(a) reconstruction: 200 random points, branches per point %s ; worst mpmath residual %.2e -> %s'
        % ({int(k): int(v) for k, v in zip(*np.unique(nbr, return_counts=True))}, worst, 'PASS' if ok_a else 'FAIL'))
    D = np.array([1e-3, 0.3, 80.0])
    V = B.haar_unitary(rng)
    mh = rand_csym(rng, 3e-11)
    G0, ok0, _, _ = B.reconstruct_mp(mh, V, D, ('fixed', 1e-20), w, (0, 0, 0))
    GI, _, _, _ = B.reconstruct_mp(mh, V, D, ('I',), w, (0, 0, 0))
    with mp.workdps(40):
        rel_b = float(mp.mnorm(G0 - GI, 'F') / mp.mnorm(GI, 'F'))
        mD = B.dirac_mp(V, D)
        Gdirect = mD.T * mp.inverse(B.mp_mat(mh)) * mD / mp.mpf(float(w))
        rel_I = float(mp.mnorm(GI - Gdirect, 'F') / mp.mnorm(Gdirect, 'F'))
    ok_b = ok0 and rel_b <= 1e-8 and rel_I <= 1e-25
    say('K2(b) type-I limit: |G_000(vt=1e-20) - G_I|/|G_I| = %.2e ; |G_I - m_D^T mhat^-1 m_D/w| = %.2e -> %s'
        % (rel_b, rel_I, 'PASS' if ok_b else 'FAIL'))
    ok_c, rows = True, []
    while len(rows) < 6:
        D = np.sort(10 ** rng.uniform(-3, 2, 3))
        V = B.haar_unitary(rng)
        mh = rand_csym(rng, 3e-11)
        vt = 10 ** rng.uniform(-12, -10) * np.exp(2j * np.pi * rng.uniform())
        Dh = np.sqrt(D)
        Z = (V @ mh @ V.T) / np.outer(Dh, Dh)
        sig, UZ = B.takagi(Z)
        if not B.roots_batch(sig[None], np.array([vt]), w, (0, 0, 0))[1][0]:
            continue
        roots = []
        for k in range(3):
            rk = []
            for b in (0, 1):
                y, okb, _ = B.roots_batch(sig[None], np.array([vt]), w, (b, b, b))
                if okb[0]:
                    rk.append(y[0, k])
            roots.append(rk)
        conv, outside, members = 0, 0, set()
        for s in range(150):
            scale = 10 ** rng.uniform(math.log10(1 / (w * sig.max())) - 1, math.log10(sig.max() / abs(vt)) + 1)
            Y = newton(rand_csym(rng, scale), Z, vt, w)
            if Y is None:
                continue
            conv += 1
            Yp = UZ.T @ Y @ UZ
            dg = np.diag(Yp)
            off = max(abs(Yp[a, b]) / math.sqrt(abs(dg[a] * dg[b])) for a in range(3) for b in range(3) if a != b)
            memb = []
            for k in range(3):
                d = [abs(dg[k] - r) / abs(r) for r in roots[k]]
                memb.append(int(np.argmin(d)) if d and min(d) <= 1e-8 else -1)
            if off > 1e-8 or -1 in memb:
                outside += 1
            else:
                members.add(tuple(memb))
        rows.append((sum(len(r) == 2 for r in roots), conv, outside, len(members)))
        ok_c &= (conv >= 100 and outside == 0)
    say('K2(c) completeness (Takagi-frame metric): (directions with two roots, converged/150, outside family, distinct '
        'members reached) = %s -> %s' % (rows, 'PASS' if ok_c else 'FAIL'))
    return dict(pass_=ok_a and ok_b and ok_c, worst_residual=worst, rel_typeI=rel_b, completeness=rows)


# ---------------------------------------------------------------------------------------------------------------- K3
def k3():
    rng = np.random.default_rng(seed(3))
    h = (rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))) * 0.01       # T0-like scale, |h| < 0.46
    M = np.array([1e7, 1e10, 1e18])
    hh = h.conj().T @ h
    i, j = 1, 2
    x = (M[j] / M[i]) ** 2
    crv = 3 / (16 * np.pi * hh[i, i].real) * (np.imag(h[:, i].conj() * h[:, j] * hh[i, j]) *
                                               B.xi_reg(np.array([x]), 0.0)[0] / math.sqrt(x)
                                               + np.imag(h[:, i].conj() * h[:, j] * hh[j, i]) * (2 / 3) / (x - 1))
    m3 = B.V_EW ** 2 * np.outer(h[:, 2], h[:, 2]) / M[2]
    _, eft = B.eps_parts(h[None], M[None], m3[None])
    r_a = float(np.max(np.abs(crv - eft[0, i])) / np.max(np.abs(crv)))
    mII = rand_csym(rng, 1e-11)
    e1a, e2a = B.eps_parts(h[None], M[None], mII[None])
    e1b, e2b = B.eps_parts(h.conj()[None], M[None], mII.conj()[None])
    r_b = float(max(np.max(np.abs(e1a + e1b)) / np.max(np.abs(e1a)), np.max(np.abs(e2a + e2b)) / np.max(np.abs(e2a))))
    x0 = np.array([1e4 * (1 - 1e-12), 1e4 * (1 + 1e-12)])
    xs = B.xi_reg(x0, 0.0)
    r_c = float(abs(xs[0] - xs[1]) / xs[1])
    M2 = np.array([1e8, 1e9, 1e10])
    e_reg, _ = B.eps_parts(h[None], M2[None])
    hh2 = h.conj().T @ h
    e_unreg = np.zeros((3, 3))
    for ii in range(3):
        for jj in range(3):
            if jj == ii:
                continue
            xx = (M2[jj] / M2[ii]) ** 2
            xi_u = (2 / 3) * xx * ((1 + xx) * math.log1p(1 / xx) - (2 - xx) / (1 - xx))
            e_unreg[ii] += (np.imag(h[:, ii].conj() * h[:, jj] * hh2[ii, jj]) * xi_u / math.sqrt(xx)
                            + np.imag(h[:, ii].conj() * h[:, jj] * hh2[jj, ii]) * (2 / 3) / (xx - 1))
        e_unreg[ii] *= 3 / (16 * np.pi * hh2[ii, ii].real)
    r_d = float(np.max(np.abs(e_reg[0] - e_unreg)) / np.max(np.abs(e_unreg)))
    f1 = abs(B.f_ak(np.array([1.0]))[0] - 2 * (1 - math.log(2)))
    fc = abs(B.f_ak(np.array([1e4 * (1 - 1e-9)]))[0] - B.f_ak(np.array([1e4 * (1 + 1e-9)]))[0])
    finf = abs(B.f_ak(np.array([1e8]))[0] - 1)
    hd = np.zeros((3, 3), complex)
    hd[:, 2] = [0.1, 0.2, 0.4]
    d_below = B.gauge_dilution(hd[None], np.array([[1e10, 1e12, 0.999 * B.M_WR]]))[0]
    d_thr = B.gauge_dilution(hd[None], np.array([[1e10, 1e12, B.M_WR * (1 + 1e-9)]]))[0]
    d_above = B.gauge_dilution(hd[None], np.array([[1e10, 1e12, 1e14]]))[0]
    r = (B.M_WR / 1e14) ** 2
    gy = 0.21 * 1e14 / (8 * np.pi)
    gg = B.G_R ** 2 * 1e14 * (1 - r) ** 2 * (1 + 2 * r) / (32 * np.pi * r)
    r_g = abs(d_above[2] - gy / (gy + gg))
    ok_g = np.all(d_below == 1.0) and abs(d_thr[2] - 1) <= 1e-12 and r_g <= 1e-12
    ok = r_a <= 1e-6 and r_b <= 1e-12 and r_c <= 1e-10 and r_d <= 1e-6 and f1 <= 1e-12 and fc <= 1e-10 and \
        finf <= 1e-8 and ok_g
    say('K3 asymmetries: EFT vs CRV %.2e ; conjugation %.2e ; xi continuity %.2e ; regulator at ratio 10 %.2e ; '
        'f_AK(1) %.1e, continuity %.1e, f_AK(1e8)-1 %.1e ; gauge dilution below/threshold/formula %s/%.1e/%.1e -> %s'
        % (r_a, r_b, r_c, r_d, f1, fc, finf, bool(np.all(d_below == 1.0)), abs(d_thr[2] - 1), r_g,
           'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), eft_vs_crv=r_a, conjugation=r_b, xi_continuity=r_c, regulator=r_d, f_ak=(f1, fc, finf),
                dilution=r_g)


# ---------------------------------------------------------------------------------------------------------------- K4
def kappa_fit_thermal(K):
    zB = 2 + 4 * K ** 0.13 * math.exp(-2.5 / K)
    return 2 / (zB * K) * (1 - math.exp(-K * zB / 2))


def k4(tabs):
    rows, ok = [], True
    for K in (0.1, 0.3, 1, 3, 10, 30, 100, 1000):
        k_num, _ = B.stage_ode(K, [1.0], [1.0], 1e-4, 'thermal')
        r = k_num[0] / kappa_fit_thermal(K)
        rows.append((K, float(k_num[0]), float(r)))
        ok &= abs(r - 1) <= 0.15
    wrows = []
    for K in (0.1, 1, 10, 100):
        _, wash = B.stage_ode(K, [1.0], [0.0], 1e-4, 'zero')
        rel = abs(math.log(wash[0]) / (-3 * math.pi * K / 8) - 1)
        wrows.append((K, rel))
        ok &= rel <= 1e-6
    rng = np.random.default_rng(seed(4))
    worst, worst_u = 0.0, 0.0
    for t in range(200):
        K = 10 ** rng.uniform(-3, 5)
        P0 = 10 ** rng.uniform(-8, 0)
        init = 'thermal' if t % 2 == 0 else 'zero'
        kap, _ = B.stage_ode(K, [P0], [1.0], 1e-4, init)
        kt = B.kappa_interp(tabs[init], np.array([K]), np.array([P0]))[0]
        worst = max(worst, abs(kt - kap[0]) / (K4_REL * abs(kap[0]) + 1e-6))
    for t in range(100):
        K = 10 ** rng.uniform(-3, 5)
        z0 = 10 ** rng.uniform(-4, math.log10(30.0))
        init = 'thermal' if t % 2 == 0 else 'zero'
        kap, _ = B.stage_ode(K, [1.0], [1.0], z0, init)
        kt = B.kappa_interp_U(tabs[init + '_Ucs'], np.array([K]), np.array([z0]))[0]
        worst_u = max(worst_u, abs(kt - kap[0]) / (K4_REL * abs(kap[0]) + 1e-6))
    worst_om = 0.0
    for t in range(50):
        z0 = 10 ** rng.uniform(-4, math.log10(30.0))
        worst_om = max(worst_om, abs(B.omega_interp(tabs['omega_cs'], np.array([z0]))[0] / B.omega(z0) - 1))
    ok &= worst <= 1.0 and worst_u <= 1.0 and worst_om <= 1e-6
    say('K4 stages: thermal kappa/fit %s ; washout |ln w/(-3 pi K/8) - 1| %s ; (K, P0) table vs ODE worst '
        '|dk|/(%.2f |k| + 1e-6) %.3f ; (K, z0) table %.3f ; omega table rel %.1e -> %s'
        % ([round(r[2], 3) for r in rows], ['%.1e' % r[1] for r in wrows], K4_REL, worst, worst_u, worst_om,
           'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), thermal_fit=rows, washout=wrows, table_worst=worst, table_U_worst=worst_u,
                omega_worst=worst_om)


K4_REL = 0.05


# ---------------------------------------------------------------------------------------------------------------- K5
BENCH = dict(
    tau_A=((33.44, 8.61, 43.12, -62.4), (0.31, 0.92), (9.46, 0.16, 0.0445), (0.35, 0.49, 1.59), 2.6e-12),
    tau_B=((30.9, 8.2, 41.5, -34.59), (0.952, 0.920), (9.90, 0.035, 0.86), (0.66, 0.99, 1.99), 39e-12),
    mu=((33.03, 8.41, 42.81, 103.4), (0.016, 0.54), (3.23, 0.12, 2.29), (1.01, 1.10, 1.91), 45e-12))


def bench_point(name):
    ang, maj, angL, phL, m1 = BENCH[name]
    t12, t13, t23, dl = [math.radians(a) for a in ang]
    U = B.pdg(t12, t13, t23, dl) @ np.diag([np.exp(1j * maj[0] * math.pi), 1, np.exp(1j * maj[1] * math.pi)])
    VL = B.pdg(math.radians(angL[0]), math.radians(angL[1]), math.radians(angL[2]), phL[2] * math.pi) @ \
        np.diag([np.exp(1j * phL[0] * math.pi), 1, np.exp(1j * phL[1] * math.pi)])
    m = np.array([m1, math.sqrt(m1 ** 2 + 8.65e-12 ** 2), math.sqrt(m1 ** 2 + 50.1e-12 ** 2)])
    return U @ np.diag(m) @ U.T, VL, np.array([1e-3, 2.0, 100.0])


def k5():
    # the literature texture is m_D = V_L^dag D (U_R free): with V = V_L the P-form V^dag D V differs only by a
    # right-handed basis change, which drops out of the type-I seesaw
    mh, VL, D = bench_point('tau_A')
    out = B.exact_from_mhat(mh, VL, D, ('I',), (0, 0, 0), 'CTRL_ZERO', False, apply_cap=False, bands=False,
                            stage_only=(0, 1), options=False)
    ratio = out['R_c'] * B.ETA_OBS / 6.1e-10
    ok = ratio > 0 and (1 / 1.5) <= ratio <= 1.5
    full = B.exact_from_mhat(mh, VL, D, ('I',), (0, 0, 0), 'CTRL_ZERO', False, apply_cap=False, bands=False,
                             stage_only=(0, 1), options=True)
    rep = {}
    for nm in ('tau_B', 'mu'):
        mh2, VL2, D2 = bench_point(nm)
        o2 = B.exact_from_mhat(mh2, VL2, D2, ('I',), (0, 0, 0), 'CTRL_ZERO', False, apply_cap=False, bands=False,
                               stage_only=(0, 1), options=False)
        rep[nm] = (o2['R_c'] * B.ETA_OBS / 6.1e-10, o2['M'])
    say('K5 benchmark tau_A (N2 two-flavour, N1 three-flavour, N3 in the loops only): eta_B/6.1e-10 = %.3f ; M = %s ; '
        'with phantom/coupling options [%.3f, %.3f] ; reported tau_B %.3f, mu %.3f -> %s'
        % (ratio, np.array2string(np.array(out['M']), precision=3), full['R_lo'] * B.ETA_OBS / 6.1e-10,
           full['R_hi'] * B.ETA_OBS / 6.1e-10, rep['tau_B'][0], rep['mu'][0], 'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), ratio=ratio, M=out['M'], options=(full['R_lo'], full['R_hi']), reported=rep)


# ---------------------------------------------------------------------------------------------------------------- K6
def dip_pmns(a21, a31):
    P = B.OSC['NO']
    U = B.pdg(math.asin(math.sqrt(P['s12'])), math.asin(math.sqrt(P['s13'])), math.asin(math.sqrt(P['s23'])),
              math.radians(P['delta_deg']))
    return U @ np.diag([1, np.exp(1j * a21 / 2), np.exp(1j * a31 / 2)])


def light_eV(m1):
    P = B.OSC['NO']
    return np.array([m1, math.sqrt(m1 ** 2 + P['dm21']), math.sqrt(m1 ** 2 + P['dm31'])])


def k6():
    rng = np.random.default_rng(seed(6))
    ck = B.ckm()
    D = B.IN['MD']
    eta = B.IN['eta']
    MDW = ck.conj().T @ np.diag(D) @ ck                     # DIP: M_D = V_CKM^dag D V_CKM (Weyl-convention seesaw)
    lit_rel, phys_rel = [], []
    for t in range(20):
        m1 = 10 ** rng.uniform(-3, math.log10(2e-2))
        a21, a31 = rng.uniform(0, 2 * np.pi, 2)
        U = dip_pmns(a21, a31)
        m = light_eV(m1) * 1e-9 / eta
        MR_dip = -MDW.T @ (U @ np.diag(1 / m) @ U.T) @ MDW
        s_dip = np.linalg.svd(MR_dip, compute_uv=False)
        mhat = U @ np.diag(m) @ U.T
        for VL, store in ((ck.conj(), lit_rel), (ck, phys_rel)):
            mD = VL.conj().T @ np.diag(D) @ VL
            s = np.linalg.svd(mD.T @ np.linalg.inv(mhat) @ mD, compute_uv=False)
            store.append(float(np.max(np.abs(s / s_dip - 1))))
    ok_a = max(lit_rel) <= 1e-6 and sum(r > 1e-3 for r in phys_rel) >= 18

    def min_smax(m1, VL, n=90):
        a = np.linspace(0, 2 * np.pi, n, endpoint=False)
        A, Bb = np.meshgrid(a, a, indexing='ij')
        m = light_eV(m1) * 1e-9 / eta
        mD = VL.conj().T @ np.diag(D) @ VL
        Us = np.array([dip_pmns(x, y) for x, y in zip(A.ravel(), Bb.ravel())])
        minv = np.einsum('nij,j,nkj->nik', Us.conj(), 1.0 / m, Us.conj())
        M = np.einsum('ji,njk,kl->nil', mD, minv, mD)
        sv = np.linalg.svd(M, compute_uv=False)[:, 0]
        best = np.argsort(sv)[:5]

        def f(x):
            Ux = dip_pmns(x[0], x[1])
            return np.linalg.svd(mD.T @ (Ux.conj() @ np.diag(1 / m) @ Ux.conj().T) @ mD, compute_uv=False)[0]
        out = sv[best[0]]
        for i in best:
            r = B.minimize(f, [A.ravel()[i], Bb.ravel()[i]], method='Nelder-Mead',
                           options=dict(xatol=1e-7, fatol=1e-3, maxiter=2000))
            out = min(out, r.fun)
        return out

    def m1min(VL):
        g = lambda lx: math.log(min_smax(10 ** lx, VL) / B.IN['cap'])
        return 10 ** B.brentq(g, math.log10(1e-3), math.log10(1e-2), xtol=1e-5)

    lit, phys, one = m1min(ck.conj()), m1min(ck), m1min(np.eye(3))
    rel = abs(lit / B.K6_TARGET - 1)
    ok_b = rel <= 5e-4
    ok = ok_a and ok_b
    say('K6 mapping and cap: (a) fixed-phase spectra vs DIP (20 points): DIP-literal max rel %.1e ; physical min/max '
        'rel %.1e/%.1e (%d of 20 > 1e-3) ; (b) m_1,min DIP-literal %.7e eV (target %.7e, rel %.1e) ; physical %.7e ; '
        'V_L = 1 %.7e -> %s' % (max(lit_rel), min(phys_rel), max(phys_rel), sum(r > 1e-3 for r in phys_rel), lit,
                                B.K6_TARGET, rel, phys, one, 'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), lit_rel=max(lit_rel), phys_rel=phys_rel, dip_literal=lit, physical=phys, VL1=one)


# ---------------------------------------------------------------------------------------------------------------- K7
def k7():
    rng = np.random.default_rng(seed(7))
    h = (rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))) * np.array([1e-6, 1e-3, 0.3])[None, :]
    M = np.array([1e7, 1e10, 1e15])
    K = B.K_batch((h * B.V_EW)[None], M[None])[0]
    e1, _ = B.eps_parts(h[None], M[None])
    eps = e1[0]
    T = 1e12
    staged = B.staged_of(M, T)
    res = {}
    for init in ('zero', 'thermal'):
        sols = {(1, '2F'): B.stage_solutions(K, 1, '2F', max(1e-4, M[1] / T), init, B.z_end_of(K[1].sum(), M[1])),
                (1, '3F'): B.stage_solutions(K, 1, '3F', max(1e-4, M[1] / T), init, B.z_end_of(K[1].sum(), M[1])),
                (0, '3F'): B.stage_solutions(K, 0, '3F', max(1e-4, M[0] / T), init, B.z_end_of(K[0].sum(), M[0]))}
        s2, s23, s1 = sols[(1, '2F')], sols[(1, '3F')], sols[(0, '3F')]
        Kp = K[1, 0] + K[1, 1]
        ep = eps[1, 0] + eps[1, 1]
        prod1 = float(np.sum(eps[0] * s1['k3']))
        N27 = sum((K[1, a] / Kp) * ep * s2['k2'][1] * s1['w3'][a] for a in (0, 1)) + eps[1, 2] * s2['k2'][0] * \
            s1['w3'][2] + prod1
        Nph = N27 + sum((eps[1, a] - K[1, a] / Kp * ep) * s2['k2ph'] * s1['w3'][a] for a in (0, 1))
        N33 = float(np.sum(eps[1] * s23['k3'] * s1['w3'])) + prod1
        res[init] = (abs(B.scheme_run(h, K, eps, staged, {1: '2F', 0: '3F'}, sols) / N27 - 1),
                     abs(B.scheme_run(h, K, eps, staged, {1: '3F', 0: '3F'}, sols) / N33 - 1),
                     abs(B.scheme_run(h, K, eps, staged, {1: '2F', 0: '3F'}, sols, phantom=True) / Nph - 1))
    # (d) U regime: an asymmetry along l3 with l2 orthogonal is untouched; with l2 = l3 it is multiplied by w
    l3 = np.array([1, 1j, 0.5]) / np.linalg.norm([1, 1j, 0.5])
    o = np.array([1j, 1, 0]) / math.sqrt(2)
    o = o - (l3.conj() @ o) * l3
    o = o / np.linalg.norm(o)
    A0 = np.outer(l3, l3.conj())
    hU = np.zeros((3, 3), complex)
    for col, vec in ((1, o), (0, np.array([0.3, 0.2, 0.1]))):
        hU[:, col] = 1e-3 * vec
    MU = np.array([1e5, 1e13, 1e15])
    KU = B.K_batch((hU * B.V_EW)[None], MU[None])[0]
    sU = {(1, 'U'): B.stage_solutions(KU, 1, 'U', 1e-4, 'zero', 100.0)}
    Nperp = B.scheme_run(hU, KU, np.zeros((3, 3)), [1], {1: 'U'}, sU, A0=A0)
    hU[:, 1] = 1e-3 * l3
    KU = B.K_batch((hU * B.V_EW)[None], MU[None])[0]
    sU = {(1, 'U'): B.stage_solutions(KU, 1, 'U', 1e-4, 'zero', 100.0)}
    Npar = B.scheme_run(hU, KU, np.zeros((3, 3)), [1], {1: 'U'}, sU, A0=A0)
    r_d = max(abs(Nperp - 1), abs(Npar / sU[(1, 'U')]['wU'] - 1))
    # (e) staging identity (fast rule vs exact rule) on random spectra, both histories
    mism = 0
    for t in range(100):
        Mr = np.sort(10 ** rng.uniform(3, math.log10(2e14), 3))
        for hname, hist in (('H1', B.HISTORIES['H1']), ('H2', B.HISTORIES['H2'])):
            fast = [i for i in (2, 1, 0) if Mr[i] / hist['T_c'] <= B.ZMAX_STAGE]
            mism += int(fast != B.staged_of(Mr, hist['T_c']))
    worst = max(max(v) for v in res.values())
    ok = worst <= 1e-12 and r_d <= 1e-12 and mism == 0
    say('K7 bookkeeping: zero init (2F->3F vs eq. 27 + N1 production, 3F->3F, phantom bracket) %s ; thermal init %s ; '
        'U regime orthogonal/parallel %.1e ; staging mismatches %d -> %s'
        % (['%.1e' % x for x in res['zero']], ['%.1e' % x for x in res['thermal']], r_d, mism, 'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), zero=res['zero'], thermal=res['thermal'], U=r_d, staging_mismatch=mism)


# ---------------------------------------------------------------------------------------------------------------- K8
def _flip(x, y, sc):
    """Deviation of x + y from 0 (conjugation flips a bracket edge onto the other); unbounded edges must flip too."""
    if math.isinf(x) or math.isinf(y):
        return 0.0 if (math.isinf(x) and math.isinf(y) and x == -y) else 1.0
    return abs(x + y) / sc


def k8():
    rng = np.random.default_rng(seed(8))
    worst_e, n, n_inf = 0.0, 0, 0
    kinds = [('fixed_real', b) for b in ALL_BITS] + [('fixed_cplx', b) for b in ALL_BITS] + [('I', (0, 0, 0))]
    for kind, bits in kinds:
        done = 0
        while done < 1:
            D = np.sort(10 ** rng.uniform(-3, 2, 3))
            V = B.haar_unitary(rng)
            U = B.haar_unitary(rng)
            m = np.sort(10 ** rng.uniform(-12.5, -10.5, 3))
            mh = U @ np.diag(m) @ U.T
            if kind == 'I':
                sp, spc = ('I',), ('I',)
            else:
                vt = 10 ** rng.uniform(-13, -10) * (rng.choice([-1, 1]) if kind == 'fixed_real'
                                                     else np.exp(2j * np.pi * rng.uniform()))
                sp, spc = ('fixed', vt), ('fixed', np.conj(vt))
            for hist in ('H1', 'H2'):
                a = B.exact_from_mhat(mh, V, D, sp, bits, hist, kind != 'I', apply_cap=False)
                if not a['exists'] or (a['R_seq_hi'] == 0 and a['R_seq_lo'] == 0):
                    break
                b = B.exact_from_mhat(mh.conj(), V.conj(), D, spc, bits, hist, kind != 'I', apply_cap=False)
                sc = max(abs(a['R_seq_lo']), abs(a['R_seq_hi']), 1e-300)
                worst_e = max(worst_e, _flip(a['R_lo'], b['R_hi'], sc), _flip(a['R_hi'], b['R_lo'], sc),
                              _flip(a['R_seq_lo'], b['R_seq_hi'], sc), abs(a['R_c'] + b['R_c']) / sc)
                n_inf += int(not (math.isfinite(a['R_lo']) and math.isfinite(a['R_hi'])))
            else:
                done += 1
                n += 1
    # fast scheme: conjugated couplings and negated asymmetries give -N
    h = (rng.standard_normal((50, 3, 3)) + 1j * rng.standard_normal((50, 3, 3))) * 1e-3
    M = np.sort(10 ** rng.uniform(5, 13, (50, 3)), axis=-1)
    K = B.K_batch(h * B.V_EW, M)
    e1, _ = B.eps_parts(h, M)
    worst_f = 0.0
    for hist in ('H1', 'H2'):
        hh = B.HISTORIES[hist]
        pm = np.ones((50, 3), bool)
        a = B.scheme_fast(h, M, K, e1, hh['T_c'], hh['init'], TABS, pm)
        b = B.scheme_fast(h.conj(), M, K, -e1, hh['T_c'], hh['init'], TABS, pm)
        worst_f = max(worst_f, float(np.max(np.abs(a + b) / np.maximum(np.abs(a), 1e-300))))
    ok = worst_e <= 1e-9 and worst_f <= 1e-9 and n == len(kinds)
    say('K8 conjugation: exact, %d configurations (every branch, real and complex vt, type I; both histories; %d with '
        'an unbounded edge) worst %.2e ; fast scheme (50 random points, both histories) worst %.2e -> %s'
        % (n, n_inf, worst_e, worst_f, 'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), exact_worst=worst_e, fast_worst=worst_f, n=n, n_unbounded=n_inf)


# ---------------------------------------------------------------------------------------------------------------- K9
def k9():
    rng = np.random.default_rng(seed(9))
    w = B.IN['w']
    P = B.OSC['NO']
    bad = dict(C_in=0, C_out=0, R_in=0, R_out=0, Rm_in=0)
    cnt = dict(C_in=0, C_out=0, R_in=0, R_out=0, Rm_in=0)
    mp_pts = []
    for t in range(20):
        D = np.sort(10 ** rng.uniform(-3.5, 2, 3))
        V = B.haar_unitary(rng)
        n = 100
        ml = 10 ** rng.uniform(math.log10(B.ML_MIN), math.log10(B.ML_MAX['NO']), n)
        rho, sg = rng.uniform(0, np.pi, (2, n))
        mh, _, _ = B.mhat_batch('NO', ml, rho, sg, np.full(n, P['s23']), np.full(n, math.radians(P['delta_deg'])), P,
                                B.IN['eta'])
        sig, UZ = B.z_takagi_batch(mh, V, D)
        uvt, uth = rng.uniform(0, 1, (2, n))
        vtC, exC, winC, _ = B.vt_chart('C', 0, uvt, uth, sig[:, 0], w)
        avt = np.abs(vtC)
        tmin = B.theta_min(sig[:, 0], avt, w)
        out = tmin > 1e-3
        vto = avt[out] * np.exp(1j * tmin[out] * (1 - 1e-6))
        vtR, exR, _, vmax = B.vt_chart('R', 1, uvt, uth, sig[:, 0], w)
        vtRo = (w * sig[:, 0] ** 2 / 4) * (1 + 1e-6)
        vtRm, exRm, _, _ = B.vt_chart('R', -1, uvt, uth, sig[:, 0], w)
        for bits in ALL_BITS:
            _, ok, _ = B.roots_batch(sig, vtC, w, bits)
            bad['C_in'] += int((~ok).sum())
            cnt['C_in'] += n
            _, oko, _ = B.roots_batch(sig[out], vto, w, bits)
            bad['C_out'] += int(oko.sum())
            cnt['C_out'] += int(out.sum())
            _, okR, _ = B.roots_batch(sig[exR], vtR[exR], w, bits)
            bad['R_in'] += int((~okR).sum())
            cnt['R_in'] += int(exR.sum())
            _, okRo, _ = B.roots_batch(sig, vtRo + 0j, w, bits)
            bad['R_out'] += int(okRo.sum())
            cnt['R_out'] += n
            _, okRm, _ = B.roots_batch(sig, vtRm, w, bits)
            bad['Rm_in'] += int((~okRm).sum())
            cnt['Rm_in'] += n
        if t < 10:
            for k in range(3):
                mp_pts.append((mh[k], V, D, bool(exR[k])))
    mp_fail = mp_n = 0
    for mhk, V, D, exRk in mp_pts:
        for uu in (0.0, 0.5, 1.0):
            for spec in (('C', 0.7, uu), ('R', 1, uu), ('R', -1, uu)):
                expect = exRk if spec[:2] == ('R', 1) else True
                for bits in ((0, 0, 0), (1, 1, 1), (0, 1, 0)):
                    G, ok, _, _ = B.reconstruct_mp(mhk, V, D, spec, w, bits)
                    mp_n += 1
                    mp_fail += int(ok != expect)
    ok = all(v == 0 for v in bad.values()) and mp_fail == 0 and cnt['C_out'] >= 1000 and cnt['R_in'] >= 1000
    say('K9 charts: complex window inside %d/%d fail, just outside %d/%d exist ; real vt > 0 inside %d/%d fail, above '
        'the limit %d/%d exist ; real vt < 0 %d/%d fail ; mpmath at the chart edges and centre %d/%d fail -> %s'
        % (bad['C_in'], cnt['C_in'], bad['C_out'], cnt['C_out'], bad['R_in'], cnt['R_in'], bad['R_out'], cnt['R_out'],
           bad['Rm_in'], cnt['Rm_in'], mp_fail, mp_n, 'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), bad=bad, counts=cnt, mp_fail=mp_fail, mp_n=mp_n)


# ---------------------------------------------------------------------------------------------------------------- K10
def k10():
    """sqrt(w) coherence rule against the density-matrix ODE (physics referee's counter-example, item 6c)."""
    rows, worst = [], 0.0
    for K2 in (1e-3, 0.3, 3.0, 30.0):
        h = np.zeros((3, 3), complex)
        h[0, 0] = 1.0
        l2 = np.array([1, 1, 0]) / math.sqrt(2)
        h[:, 1] = l2
        h[:, 2] = [0, 0, 1.0]
        M = np.array([1e5, 1e7, 1e9])
        K = np.zeros((3, 3))
        K[0] = [30.0, 0.0, 0.0]
        K[1] = K2 * np.abs(l2) ** 2
        K[2] = [0.0, 0.0, 1.0]
        sols = {(1, 'U'): B.stage_solutions(K, 1, 'U', 1e-4, 'zero', B.z_end_of(K2)),
                (0, '3F'): B.stage_solutions(K, 0, '3F', 1e-4, 'zero', B.z_end_of(30.0))}
        A0 = np.diag([1.0, 0.0, 0.0]).astype(complex)
        N = B.scheme_run(h, K, np.zeros((3, 3)), [1, 0], {1: 'U', 0: '3F'}, sols, A0=A0)
        P = np.outer(l2, l2)
        ze = B.z_end_of(K2)

        def rhs(z, y):
            A = y.reshape(3, 3)
            W = 0.25 * K2 * z ** 3 * B.kv(1, z)
            return (-0.5 * W * (P @ A + A @ P)).ravel()
        sol = B.solve_ivp(rhs, (1e-4, ze), A0.real.ravel(), method='Radau', rtol=1e-11, atol=1e-15)
        A1 = sol.y[:, -1].reshape(3, 3)
        Nref = float(np.sum(np.diag(A1) * sols[(0, '3F')]['w3']))
        rel = abs(N - Nref) / (abs(Nref) + 1e-12)
        worst = max(worst, rel)
        rows.append((K2, N, Nref))
    ok = worst <= 1e-6
    say('K10 coherences (sqrt(w) rule vs density-matrix ODE; N3 leaves |e><e|, N2 unflavoured along (e+mu)/sqrt2, N1 '
        'washes e): %s ; worst rel %.1e -> %s' % (['K2=%g: %.4e vs %.4e' % r for r in rows], worst,
                                                  'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), rows=rows, worst=worst)


# ---------------------------------------------------------------------------------------------------------------- K11
def _neq(z):
    return 0.5 * z * z * B.kv(2, z)


def _D(K, z):
    return K * z * B.kve(1, z) / B.kve(2, z)


def _W(K, z):
    return 0.25 * K * z ** 3 * B.kv(1, z)


def overlap_case(r, K2, K1a, init, z0=1e-4, P0=1.0):
    """Two states, one flavour component: N2 (mass ratio r to N1, total washout K2) produces with unit eps and washes
    the component with P0 K2; N1 washes it with K1a.  Returns (sequential, coupled, envelope lo, envelope hi)."""
    ze2 = B.z_end_of(K2)
    zend = max(200.0, ze2 / r)

    def rhs(z, y):
        z2 = r * z
        d2 = _D(K2, z2) * (y[0] - _neq(z2)) * r
        return [-d2, d2 - (r * P0 * _W(K2, z2) + _W(K1a, z)) * y[1]]
    y0 = [_neq(r * z0) if init == 'thermal' else 0.0, 0.0]
    cpl = B.solve_ivp(rhs, (z0, zend), y0, method='Radau', rtol=1e-10, atol=1e-18).y[1, -1]
    st = B.stage_multi(K2, r * z0, init, ze2, P0u=[P0])
    w1 = math.exp(-K1a * B.omega(z0))
    kp, kn = float(st['kap_p'][0]), float(st['kap_n'][0])
    seq = (kp + kn) * w1
    gf = [lambda T: np.power(w1, np.asarray(T, float))[:, None]]
    if kp == 0.0 or kn == 0.0:
        lo, hi = min(seq, kp + kn), max(seq, kp + kn)
    else:
        lo, hi = B.ordered_extremes(gf, np.array([1.0]), kp, kn)
        lo, hi = min(lo, seq, kp + kn), max(hi, seq, kp + kn)
    return seq, cpl, lo, hi


def heavier_case(r, Ki, Kja, init, z0=1e-4):
    """Producer N_i (one component, own washout K_i) and a heavier N_j at mass ratio r washing the same component with
    K_ja during stage i (coupled common-z equations in z = z_i).  Returns (sequential = the stage solver's kappa,
    coupled, kappa_p, kappa_n)."""
    ze = B.z_end_of(Ki)

    def rhs(z, y):
        d = _D(Ki, z) * (y[0] - _neq(z))
        return [-d, d - (_W(Ki, z) + r * _W(Kja, r * z)) * y[1]]
    y0 = [_neq(z0) if init == 'thermal' else 0.0, 0.0]
    cpl = B.solve_ivp(rhs, (z0, ze), y0, method='Radau', rtol=1e-10, atol=1e-18).y[1, -1]
    st = B.stage_multi(Ki, z0, init, ze, P0u=[1.0])
    return float(st['kap'][0]), float(cpl), float(st['kap_p'][0]), float(st['kap_n'][0])


def k11():
    """Sequential stages against the coupled two-state equations (sec. 3): (a, b) lighter partner: where the envelope
    applies (P0 K2 < K_OVL, or mass ratio < max(10, 30/sqrt(P0 K2))) it must contain the coupled value; elsewhere the
    sequential value must lie within [0.5, 1.01] of it; (c) heavier partner: coupled/sequential >= 0.9 at mass ratio
    >= 10, every zero-initial ratio above 1.2 inside the heavier-state rule, and the coupled value inside that rule's
    finite bound [kappa_n, kappa_p]."""
    rows = []
    ok = True
    n_env = n_seq = bad_env = bad_seq = 0
    for init in ('zero', 'thermal'):
        for r in (3.0, 10.0, 15.0, 30.0, 100.0):
            for K2 in (0.003, 0.01, 0.1, 1.0, 3.0, 10.0):
                for K1a in (0.3, 3.0, 10.0):
                    seq, cpl, lo, hi = overlap_case(r, K2, K1a, init)
                    env = (K2 < B.K_OVL) or (r < max(B.OVERLAP_RATIO, B.OVERLAP_C / math.sqrt(K2)))
                    if env:
                        tol = 1e-3 * max(abs(lo), abs(hi), abs(cpl))
                        good = lo - tol <= cpl <= hi + tol
                        n_env += 1
                        bad_env += int(not good)
                    else:
                        good = 0.5 * cpl <= seq <= 1.01 * cpl if cpl > 0 else abs(seq - cpl) <= 0.5 * abs(cpl)
                        n_seq += 1
                        bad_seq += int(not good)
                    rows.append((init, r, K2, K1a, seq, cpl, lo, hi, env, good))
                    ok &= good
    worst_seq = min((x[4] / x[5] for x in rows if not x[8] and x[5] > 0), default=float('nan'))
    # (b) weakly self-washed flavour components of strongly coupled producers (own washout P0 K2 < K_OVL: envelope)
    rows_f = []
    bad_f = 0
    for init in ('zero', 'thermal'):
        for K2 in (3.0, 10.0):
            for P0 in (0.1, 0.01, 0.001):
                for r in (10.0, 30.0, 100.0):
                    for K1a in (1.0, 3.0, 10.0):
                        seq, cpl, lo, hi = overlap_case(r, K2, K1a, init, P0=P0)
                        tol = 1e-3 * max(abs(lo), abs(hi), abs(cpl))
                        good = (P0 * K2 < B.K_OVL) and (lo - tol <= cpl <= hi + tol)
                        bad_f += int(not good)
                        rows_f.append((init, K2, P0, r, K1a, seq, cpl, lo, hi, good))
                        ok &= good
    # (c) a HEAVIER state washing the producer's component during its production (sec. 3, heavier-state rule)
    rows_h = []
    bad_h = 0
    for init in ('zero', 'thermal'):
        for Ki in (0.01, 0.1, 1.0, 3.0):
            for Kja in (1e2, 1e3, 1e4):
                for r in (3.0, 5.0, 10.0, 30.0):
                    seq, cpl, kp, kn = heavier_case(r, Ki, Kja, init)
                    q = cpl / seq
                    inside = (0.0 < Ki < B.K_OVL) and (r < max(B.OVERLAP_RATIO, B.OVERLAP_C / math.sqrt(Ki)))
                    tolb = 1e-6 * max(abs(kp), abs(kn))
                    good = min(kn, 0.0) - tolb <= cpl <= max(kp, 0.0) + tolb
                    if r >= B.HIER_HEAVY:
                        good &= q >= 0.9
                    if init == 'zero' and q > 1.2:
                        good &= inside
                    bad_h += int(not good)
                    rows_h.append((init, Ki, Kja, r, seq, cpl, q, inside, good))
                    ok &= good
    say('K11 stage overlap (a) one component, P0 = 1 (180 cases: r = 3, 10, 15, 30, 100; K2 = 0.003-10; K1a = 0.3-10; '
        'both initial abundances): envelope contains the coupled value in %d/%d ; sequential within [0.5, 1.01] of it '
        'in %d/%d (min sequential/coupled %.3f) ; (b) components with P0 = 0.1-0.001 of producers with K2 = 3, 10 '
        '(108 cases: r = 10, 30, 100; K1a = 1-10): envelope contains the coupled value in %d/108 (min '
        'sequential/coupled %.3f) ; (c) heavier partner (96 cases: K_i = 0.01-3, K_ja = 1e2-1e4, r = 3-30): '
        'coupled/sequential >= 0.9 at r >= 10, every zero-initial ratio > 1.2 inside the rule, and k_n <= coupled '
        '<= k_p, %d/96 ; zero-initial '
        'ratio range %.3g-%.3g, thermal %.3g-%.3g -> %s'
        % (n_env - bad_env, n_env, n_seq - bad_seq, n_seq, worst_seq, 108 - bad_f,
           min(x[5] / x[6] for x in rows_f if x[6] > 0), 96 - bad_h,
           min(x[6] for x in rows_h if x[0] == 'zero'), max(x[6] for x in rows_h if x[0] == 'zero'),
           min(x[6] for x in rows_h if x[0] == 'thermal'), max(x[6] for x in rows_h if x[0] == 'thermal'),
           'PASS' if ok else 'FAIL'))
    for x in rows_h:
        if not x[8]:
            say('   failed (c): %s K_i=%g K_ja=%g r=%g seq %.3e cpl %.3e ratio %.3f inside %s' % x[:8])
    for x in rows:
        if not x[9]:
            say('   failed: %s r=%g K2=%g K1a=%g seq %.3e cpl %.3e env [%.3e, %.3e] envelope %s' % x[:9])
    for x in rows_f:
        if not x[9]:
            say('   failed: %s K2=%g P0=%g r=%g K1a=%g seq %.3e cpl %.3e env [%.3e, %.3e]' % x[:9])
    return dict(pass_=bool(ok), rows=[x[:9] for x in rows], rows_flavour=[x[:9] for x in rows_f],
                rows_heavier=[x[:8] for x in rows_h], n_env=n_env, n_seq=n_seq, bad_env=bad_env, bad_seq=bad_seq,
                bad_flavour=bad_f, bad_heavier=bad_h)


# ---------------------------------------------------------------------------------------------------------------- K12
def k12():
    P0 = np.array([0.2, 0.3, 0.5])
    s = B.stage_multi(5.0, 1e-4, 'zero', 100.0, P0u=P0, blocks=[(P0, np.eye(3)), (P0, B.C3)])
    r_a = float(np.max(np.abs(np.diag(s['Kc'][0]) / s['kap'] - 1)) + np.max(np.abs(s['Kc'][0] - np.diag(np.diag(s['Kc'][0])))))
    om = s['Kw'] / 5.0
    Wexp = B.expm(-om * np.diag(5.0 * P0) @ B.C3)

    def rhs(z, y):
        Y = y.reshape(3, 3)
        return (-B._coef(z, 5.0)[1] * (np.diag(P0) @ B.C3 @ Y)).ravel()
    sol = B.solve_ivp(rhs, (1e-4, 100.0), np.eye(3).ravel(), method='Radau', rtol=1e-11, atol=1e-15)
    r_b = float(np.max(np.abs(sol.y[:, -1].reshape(3, 3) - Wexp)))
    typed = abs(B.C3[0, 0] - 188 / 179) + abs(B.C3[1, 2] - 142 / 537) + abs(B.C2[1, 0] - 194 / 589)
    ok = r_a <= 1e-7 and r_b <= 1e-6 and typed == 0
    say('K12 flavour coupling: coupled block at C = 1 vs uncoupled %.1e ; expm washout vs ODE %.1e ; C matrices as '
        'typed %s -> %s' % (r_a, r_b, typed == 0, 'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), identity=r_a, washout=r_b)


# ---------------------------------------------------------------------------------------------------------------- K13
def k13(tabs):
    ipz = np.argmin(np.abs(B.TAB_LOGP - 0.0))
    node_min = float(np.min(tabs['zero'][:, ipz]))
    rel = []
    for K in (1e-5, 1e-4):
        kz = B.stage_ode(K, [1.0], [1.0], 1e-4, 'zero')[0][0]
        rel.append(abs(kz / (9 * math.pi ** 2 * K ** 2 / 64) - 1))
    kth = B.stage_ode(1e-4, [1.0], [1.0], 1e-4, 'thermal')[0][0]
    ok = node_min > 0 and max(rel) <= 0.01 and kth >= 0.999
    say('K13 stage completeness: zero-initial kappa at every P0 = 1 node > 0 (min asinh %.3f) ; kappa/(9 pi^2 K^2/64) '
        '- 1 at K = 1e-5, 1e-4: %s ; thermal kappa(1e-4) %.5f -> %s' % (node_min, ['%.1e' % x for x in rel], kth,
                                                                       'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), node_min=node_min, weak=rel, thermal=kth)


# ---------------------------------------------------------------------------------------------------------------- K14
def jarlskog(V):
    return float(np.imag(V[0, 1] * V[1, 2] * np.conj(V[0, 2]) * np.conj(V[1, 1])))


def k14():
    rng = np.random.default_rng(seed(14))
    worst, sign_ok = 0.0, True
    for t in range(20):
        s12, s13, s23 = rng.uniform(0.05, 0.5, 3)
        dl = rng.uniform(0, 2 * np.pi)
        Vp = B.pdg(math.asin(s12), math.asin(s13), math.asin(s23), dl)
        Du = np.sort(10 ** rng.uniform(-3, 2, 3))
        Mu = Vp.conj().T @ np.diag(Du) @ Vp                  # up-quark mass matrix in the basis where M_d is diagonal
        ev, UuL = np.linalg.eigh(Mu)                        # barred convention: -ubar_L M_u u_R, M_u = U_uL D U_uR^dag
        Vx = UuL.conj().T @ np.eye(3)                        # V_CKM = U_uL^dag U_dL, U_dL = 1
        worst = max(worst, float(np.max(np.abs(np.abs(Vx) - np.abs(Vp)))), abs(jarlskog(Vx) - jarlskog(Vp)))
        sign_ok &= abs(jarlskog(Vp)) < 1e-12 or np.sign(jarlskog(Vx)) == np.sign(jarlskog(Vp))
    ok = worst <= 1e-9 and sign_ok
    say('K14 quark-sector convention (M_u = V^dag D_u V in the d-diagonal basis gives back |V| and J(V), not J(V^*)): '
        'worst %.1e, Jarlskog sign %s -> %s' % (worst, sign_ok, 'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), worst=worst)


# ---------------------------------------------------------------------------------------------------------------- K15
def k15():
    """Forward round trip at the card's hierarchy: G -> mhat -> the reconstruction family contains G."""
    rng = np.random.default_rng(seed(15))
    w = B.IN['w']
    D = B.IN['MD']
    worst, fails = 0.0, 0
    for t in range(20):
        Ug = B.haar_unitary(rng)
        sv = np.sort(10 ** rng.uniform(-10, math.log10(B.IN['fmax']), 3))
        G = Ug @ np.diag(sv) @ Ug.T
        V = B.ckm() @ B.phase_diag(rng.uniform(0, 2 * np.pi), rng.uniform(0, 2 * np.pi))
        for kind in ('pos', 'neg', 'cplx'):
            avt = 10 ** rng.uniform(B.VT_LO, B.VT_HI)
            vt = {'pos': avt, 'neg': -avt, 'cplx': avt * np.exp(2j * np.pi * rng.uniform())}[kind]
            with mp.workdps(40):
                Gm = B.mp_mat(G)
                Gm = (Gm + Gm.T) / 2                         # exactly symmetric at the working precision
                mD = B.dirac_mp(V, D)
                mh_m = mp.mpc(complex(vt)) * Gm.conjugate() + mD * mp.inverse(Gm * mp.mpf(w)) * mD.T
            best = np.inf
            for bits in ALL_BITS:
                with mp.workdps(40):
                    Gr, ok, _, _ = B.reconstruct_mp(mh_m, V, D, ('fixed', vt), w, bits)
                    if not ok:
                        continue
                    s_r, _ = B.takagi_mp(Gr)
                    s_t, _ = B.takagi_mp(Gm)
                    dev = max(float(abs(a / b - 1)) for a, b in zip(s_r, s_t))
                    best = min(best, max(dev, float(mp.mnorm(Gr - Gm, 'F') / mp.mnorm(Gm, 'F'))))
            worst = max(worst, best)
            fails += int(not best <= 1e-20)
    ok = fails == 0
    say('K15 forward round trip (20 random G with singular values in [1e-10, f_max], T0 masses, V_CKM with random '
        'phases; vt > 0, < 0, complex): worst %.1e ; failures %d -> %s' % (worst, fails, 'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), worst=worst, fails=fails)


# ---------------------------------------------------------------------------------------------------------------- K16
def k16():
    """End-to-end type-I limit on synthetic textures: vt = -1e-20, branch (0,0,0) equals the type-I evaluation."""
    rng = np.random.default_rng(seed(16))
    worst = 0.0
    n = 0
    while n < 5:
        D = np.sort(10 ** rng.uniform(-3, 2, 3))
        V = B.haar_unitary(rng)
        U = B.haar_unitary(rng)
        m = np.sort(10 ** rng.uniform(-12.5, -10.5, 3))
        mh = U @ np.diag(m) @ U.T
        ok_pt = True
        for hist in ('H1', 'H2'):
            a = B.exact_from_mhat(mh, V, D, ('fixed', -1e-20), (0, 0, 0), hist, True, apply_cap=False)
            b = B.exact_from_mhat(mh, V, D, ('I',), (0, 0, 0), hist, False, apply_cap=False)
            if b['R_seq_hi'] == 0:
                ok_pt = False
                break
            for key in ('R_lo', 'R_hi', 'R_seq_lo', 'R_seq_hi'):
                x, y = a[key], b[key]
                worst = max(worst, (0.0 if x == y else 1.0) if (math.isinf(x) or math.isinf(y)) else abs(x / y - 1))
        n += int(ok_pt)
    ok = worst <= 1e-6
    say('K16 type-I limit end to end (5 synthetic points, both histories, full option bracket): worst rel %.1e -> %s'
        % (worst, 'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), worst=worst)


# ---------------------------------------------------------------------------------------------------------------- K17
def _fake_solution(rng, Ka, r):
    """A synthetic stage solution (random kappa entries; washouts from K and a random omega) for the scheme algebra."""
    om = float(rng.uniform(0.05, 3.0))
    Ki = float(Ka.sum())
    s = {}
    if r == 'U':
        s['wU'] = math.exp(-Ki * om)
        for suf in ('', '_p', '_n'):
            s['kU' + suf], s['kUph' + suf] = float(rng.normal()), float(rng.normal())
    elif r == '2F':
        Kt, Kp = float(Ka[2]), float(Ka[0] + Ka[1])
        G2 = -om * np.diag([Kp, Kt]) @ B.C2
        s.update(w2=(math.exp(-Kt * om), math.exp(-Kp * om)), W2c=B.expm(G2), G2c=G2)
        for suf in ('', '_p', '_n'):
            s['k2' + suf] = tuple(float(x) for x in rng.normal(size=2))
            s['k2ph' + suf] = float(rng.normal())
            s['K2c' + suf] = rng.normal(size=(2, 2))
    else:
        G3 = -om * np.diag(Ka) @ B.C3
        s.update(w3=np.exp(-Ka * om), W3c=B.expm(G3), G3c=G3)
        for suf in ('', '_p', '_n'):
            s['k3' + suf] = rng.normal(size=3)
            s['K3c' + suf] = rng.normal(size=(3, 3))
    return s


def k17():
    """Overlap envelope (sec. 3) on synthetic stages: (a) the component assembly of a unit entry's response equals the
    scheme with fractional partner washouts at random fractions; (b) its ends equal the sequential and no-washout
    runs; (c) the grid extremes contain those of a fine scan; (d) an interfering U -> U -> U geometry has an interior
    minimum below both ends, which stage_envelope finds."""
    rng = np.random.default_rng(seed(17))
    order = {'U': 0, '2F': 1, '3F': 2}
    wa = wb = wc1 = wc2 = 0.0
    na = nc1 = nc2 = 0
    cover = set()
    for trial in range(150):
        rl = sorted([str(x) for x in rng.choice(['U', '2F', '3F'], 3)], key=order.get)
        regs = {2: rl[0], 1: rl[1], 0: rl[2]}
        staged = [2, 1, 0]
        h = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        K = 10 ** rng.uniform(-1.5, 2.0, (3, 1)) * rng.dirichlet(np.ones(3), 3)
        eps = rng.normal(size=(3, 3))
        sols = {(i, regs[i]): _fake_solution(rng, K[i], regs[i]) for i in staged}
        phantom, coupled = bool(rng.integers(2)), bool(rng.integers(2))
        i = 2 if trial % 3 else 1
        parts = [j for j in staged if j < i]
        s0 = sols[(i, regs[i])]
        for field, idx in B.kappa_entries(regs[i], phantom, coupled):
            su = dict(sols)
            su[(i, regs[i])] = B.unit_solution(s0, field, idx)
            Fk, gfs = B.envelope_components(h, K, eps, staged, regs, su, phantom, coupled, i, parts)
            for j in parts:
                cover.add((regs[j], coupled))
            for _ in range(3):
                t = rng.uniform(0.0, 1.0, len(parts))
                val, scale = B.envelope_value(gfs, Fk, t)
                ref = B.scheme_run(h, K, eps, staged, regs, su, phantom, coupled, prod_on={i},
                                   frac=dict(zip(parts, t)))
                wa = max(wa, abs(val - ref) / max(scale, 1e-300))
                na += 1
            for tv, kw in ((1.0, {}), (0.0, dict(nowash=set(parts)))):
                val, scale = B.envelope_value(gfs, Fk, [tv] * len(parts))
                ref = B.scheme_run(h, K, eps, staged, regs, su, phantom, coupled, prod_on={i}, **kw)
                wb = max(wb, abs(val - ref) / max(scale, 1e-300))
            lo, hi = B._box_extremes(gfs, Fk)
            if len(parts) == 1:
                Tf = np.unique(np.concatenate([np.linspace(0.0, 1.0, 20001), np.logspace(-12.0, 0.0, 4001)]))
                f = B._box_eval(gfs, Fk, [Tf])
                sc = max(float(np.max(np.abs(f))), 1e-300)
                wc1 = max(wc1, (lo - float(f.min())) / sc, (float(f.max()) - hi) / sc)
                nc1 += 1
            else:
                Tf = np.unique(np.concatenate([np.linspace(0.0, 1.0, 401), np.logspace(-10.0, 0.0, 401)]))
                f = B._box_eval(gfs, Fk, [Tf, Tf])
                sc = max(float(np.max(np.abs(f))), 1e-300)
                wc2 = max(wc2, (lo - float(f.min())) / sc, (float(f.max()) - hi) / sc)
                nc2 += 1
    full_cover = all((r, c) in cover for r in ('U', '2F', '3F') for c in (False, True))
    # (d) the producer along e, a strongly washing unflavoured partner along (e + mu)/sqrt2 and a strongly washing
    # later state along (cos phi, sin phi, 0), phi = -15 deg: F(s) = (k_perp . u(s))^2 vanishes at s = 0.577 < 1
    phi = -math.radians(15.0)
    hd = np.zeros((3, 3), complex)
    hd[:, 2] = [1.0, 0.0, 0.0]
    hd[:, 1] = np.array([1.0, 1.0, 0.0]) / math.sqrt(2.0)
    hd[:, 0] = [math.cos(phi), math.sin(phi), 0.0]
    Kd = np.ones((3, 3))
    epsd = np.zeros((3, 3))
    epsd[2] = [1.0, 0.0, 0.0]
    regd = {2: 'U', 1: 'U', 0: 'U'}

    def mk(w):
        return dict(wU=w, kU=1.0, kUph=0.0, kU_p=1.0, kUph_p=0.0, kU_n=0.0, kUph_n=0.0)
    solsd = {(2, 'U'): mk(0.5), (1, 'U'): mk(math.exp(-20.0)), (0, 'U'): mk(math.exp(-40.0))}
    Fk, gfs = B.envelope_components(hd, Kd, epsd, [2, 1, 0], regd, solsd, False, False, 2, [1])
    f1 = B.envelope_value(gfs, Fk, [1.0])[0]
    f0 = B.envelope_value(gfs, Fk, [0.0])[0]
    lo_d, hi_d = B._box_extremes(gfs, Fk)
    Md = np.array([1.0, 10.0, 100.0])
    lo_e, hi_e, nfb, dev, _ = B.stage_envelope(hd, Kd, epsd, [2, 1, 0], regd, solsd, False, False, 2, Md)
    ok_d = (lo_d <= 1e-9 and lo_d < min(f0, f1) - 0.1 * max(f0, f1) and abs(lo_e - lo_d) <= 1e-12
            and abs(hi_e - max(f0, f1)) <= 1e-9 and nfb == 0 and dev <= 1e-12)
    # (f) the ordered envelope: inside the independent one, containing both ends, and stable on a finer grid
    wf = wf_in = 0.0
    nf = 0
    for trial in range(40):
        rl = sorted([str(x) for x in rng.choice(['U', '2F', '3F'], 3)], key=order.get)
        regs = {2: rl[0], 1: rl[1], 0: rl[2]}
        h = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        K = 10 ** rng.uniform(-1.5, 2.0, (3, 1)) * rng.dirichlet(np.ones(3), 3)
        eps = rng.normal(size=(3, 3))
        sols = {(q, regs[q]): _fake_solution(rng, K[q], regs[q]) for q in (2, 1, 0)}
        coupled = bool(rng.integers(2))
        i = 2 if trial % 2 else 1
        parts = [j for j in (2, 1, 0) if j < i]
        field, idx = B.kappa_entries(regs[i], False, coupled)[0]
        su = dict(sols)
        su[(i, regs[i])] = B.unit_solution(sols[(i, regs[i])], field, idx)
        Fk, gfs = B.envelope_components(h, K, eps, [2, 1, 0], regs, su, False, coupled, i, parts)
        vp, vn = float(rng.uniform(0.5, 2.0)), -float(rng.uniform(0.5, 2.0))
        lo, hi = B.ordered_extremes(gfs, Fk, vp, vn)
        a, b = B._box_extremes(gfs, Fk)
        ilo, ihi = min(a * vp, b * vp) + min(a * vn, b * vn), max(a * vp, b * vp) + max(a * vn, b * vn)
        e1 = B.envelope_value(gfs, Fk, [1.0] * len(parts))[0] * (vp + vn)
        e0 = B.envelope_value(gfs, Fk, [0.0] * len(parts))[0] * (vp + vn)
        n = len(parts)
        Tf = (np.unique(np.concatenate([np.linspace(0.0, 1.0, 8001), np.logspace(-10.0, 0.0, 8001)])) if n == 1 else
              np.unique(np.concatenate([np.linspace(0.0, 1.0, 513), np.logspace(-8.0, 0.0, 513)])))
        f = B._box_eval(gfs, Fk, [Tf] * n)
        flo = float(np.min(B._cum(vp * f, np.minimum, False) + B._cum(vn * f, np.minimum, True)))
        fhi = float(np.max(B._cum(vp * f, np.maximum, False) + B._cum(vn * f, np.maximum, True)))
        sc = max(float(np.max(np.abs(f))) * (vp - vn), 1e-300)
        wf = max(wf, (lo - flo) / sc, (fhi - hi) / sc)
        wf_in = max(wf_in, (ilo - lo) / sc, (hi - ihi) / sc, (lo - min(e0, e1)) / sc, (max(e0, e1) - hi) / sc)
        nf += 1
    ok_f = wf <= 1e-4 and wf_in <= 1e-9
    # (e) the own washout of each entry (the overlap rule's K_ia) and the partner rule
    Ke = np.array([[0.5, 1.5, 4.0], [2.0, 0.25, 0.25], [1.0, 2.0, 4.0]])
    exp_e = {('U', 'kU', None): 7.0, ('U', 'kUph', None): 3.5, ('2F', 'k2', 0): 4.0, ('2F', 'k2', 1): 3.0,
             ('2F', 'k2ph', None): 1.5, ('2F', 'K2c', (0, 1)): 3.0 * min(1.0, 581 / 589),
             ('2F', 'K2c', (1, 0)): 4.0, ('3F', 'k3', 2): 4.0, ('3F', 'K3c', (0, 2)): 1.0,
             ('3F', 'K3c', (1, 1)): 2.0 * 500 / 537}
    bad_e = sum(abs(B.entry_washout(Ke, 2, r, f, x) - v) > 1e-15 for (r, f, x), v in exp_e.items())
    Mp = np.array([1.0, 12.0, 120.0])
    rule = [B.overlap_partners(Mp, [1, 0], 2, k) for k in (2.9, 3.0, 5.0, 9.5)]
    ok_e = bad_e == 0 and rule == [[1, 0], [1], [1], []]
    ok = (wa <= 1e-9 and wb <= 1e-9 and wc1 <= 1e-6 and wc2 <= 1e-4 and full_cover and ok_d and ok_e and ok_f)
    say('K17 overlap envelope (150 synthetic configurations; %d random-fraction checks; %d one-partner and %d '
        'two-partner entries): assembly vs fractional scheme worst %.1e ; ends vs sequential/no-washout %.1e ; fine '
        'scan beyond the grid extremes %.1e (one partner), %.1e (two) ; partner regimes x coupling covered %s ; '
        'interfering U -> U -> U: ends %.4f, %.4f, envelope minimum %.1e (stage_envelope [%.1e, %.4f]) ; entry '
        'washouts %d/%d as typed, partner rule %s ; ordered envelope (%d entries): finer grid beyond it %.1e, outside the '
        'independent envelope or not containing the ends %.1e -> %s'
        % (na, nc1, nc2, wa, wb, wc1, wc2, full_cover, f1, f0, lo_d, lo_e, hi_e, len(exp_e) - bad_e, len(exp_e),
           rule, nf, wf, wf_in, 'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), assembly=wa, ends=wb, scan1=wc1, scan2=wc2, n_frac=na, n1=nc1, n2=nc2,
                ordered_finer=wf, ordered_inside=wf_in,
                cover=sorted(cover), interfering=dict(ends=(f1, f0), minimum=lo_d, stage=(lo_e, hi_e)))


TABS = None


def main():
    global TABS
    ctx = B.startup('controls')
    res = {}
    hdr('K0')
    res['K0'] = dict(pass_=ctx.k0['pass'])
    hdr('kappa tables (worker pool of %d)' % NPROC)
    with multiprocessing.get_context('spawn').Pool(NPROC) as pool:
        TABS = B.build_tables(pool)
    for name, fn in (('K1', k1), ('K2', k2), ('K3', k3), ('K4', lambda: k4(TABS)), ('K5', k5), ('K6', k6),
                     ('K7', k7), ('K8', k8), ('K9', k9), ('K10', k10), ('K11', k11), ('K12', k12),
                     ('K13', lambda: k13(TABS)), ('K14', k14), ('K15', k15), ('K16', k16), ('K17', k17)):
        hdr(name)
        t0 = time.time()
        res[name] = fn()
        say('[%.0f s]' % (time.time() - t0))
    controls = {k: dict(v, **{'pass': bool(v.pop('pass_'))}) for k, v in res.items()}
    allp = all(v['pass'] for v in controls.values())
    hdr('controls: %s' % ('ALL PASS' if allp else 'FAILED: ' + ', '.join(k for k, v in controls.items() if not v['pass'])
                          + ' -> Test BAU: BROKEN'))
    ctx.save(dict(controls=controls, all_pass=allp))


if __name__ == '__main__':
    main()
