"""deriv_checks.py -- Test BAU-L, builder's independent derivation checks (pre-freeze, SYNTHETIC inputs only).

No T0 Dirac mass, no V_CKM, no asymmetry, no R value.  Checks the design brief's secs. 2 and 3:
  D1  operator route: two-component (holomorphic) dimension-five Majorana operators with P-type parity -> barred block
      form; the light masses of the full 6x6 against Test BAU's mhat with vt = -w_BAU (w_L/w_d)^2 (and the alternatives)
  D2  reconstruction route (frozen bau_common.reconstruct_mp): Schur complement with m_L = rho M_R^* reproduces mhat
  D3  vt < 0: every branch exists and the cancellation measure is >= 1 (type I and doublet type II always oppose)
  D4  the phase of w_L: P-invariant tadpole (any P phase convention), theta-bar, dimension-five scalar operators,
      fermion-loop holomorphic mass
  D5  normalisations and the EW edge
  D6  the P-type singlet-fermion completion: Schur complement, B Hermitian, S1's form iff real y, Jacobian rank
  D7  the mixed operator c_M is Hermitian under P and is what the singlet completion generates
  D8  static audit of the frozen code: every use of M_Delta, the vertex, the vt chart and the cap
Run: python deriv_checks.py > deriv_checks_run1_output.txt (the Codex CPython 3.12 runtime)."""
import sys
import os
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
SR = HERE.parent.parent
sys.path.insert(0, str(SR / 'scripts'))
import bau_common as B          # noqa: E402  (sets _deps and the BLAS pins before numpy)

np = B.np
mp = B.mp
W = B.IN['w']                                  # w_BAU (M_WR = g_R w/sqrt2)
WD = math.sqrt(2.0) * W                        # w_d (M_WR = g_R w_d/2)
V174 = B.V_EW
V246 = math.sqrt(2.0) * V174
VT_EW = V246 ** 2 / (2 * W)
rng = np.random.default_rng(20260930960 + 7)   # builder scratch seed (not a protocol seed)


def say(*a):
    print(*a, flush=True)


def haar(r):
    Z = (r.standard_normal((3, 3)) + 1j * r.standard_normal((3, 3))) / math.sqrt(2)
    Q, R = np.linalg.qr(Z)
    d = np.diag(R)
    return Q * (d / np.abs(d))[None, :]


def csym(r, scale=1.0):
    X = r.standard_normal((3, 3)) + 1j * r.standard_normal((3, 3))
    return scale * (X + X.T) / 2


def herm_pos(r):
    V = haar(r)
    D = np.array([1e-3, 0.3, 80.0]) * np.exp(0.3 * r.standard_normal(3))
    return V, D, V.conj().T @ np.diag(D) @ V


def mpm(A):
    return mp.matrix([[mp.mpc(complex(A[i][j])) for j in range(A.shape[1])] for i in range(A.shape[0])])


def light_svals_mp(Mfull, n_light=3, dps=100):
    """The n_light smallest singular values of a complex matrix (mpmath eigenvalues of M M^dag)."""
    with mp.workdps(dps):
        Mm = mpm(Mfull)
        E = mp.eighe(Mm * Mm.transpose_conj())[0]
        ev = sorted(abs(mp.re(e)) for e in E)
        return [float(mp.sqrt(x)) for x in ev[:n_light]]


def svals(A):
    return np.sort(np.linalg.svd(A, compute_uv=False))


def mhat_bau(vt, G, mD):
    """Test BAU sec. 1.3: mhat = vt G^* + m_D (w G)^{-1} m_D^T (barred, Di Bari's dropped sign)."""
    return vt * G.conj() + mD @ np.linalg.inv(W * G) @ mD.T


# ==================================================================================================================
def d1():
    say('\n=== D1 operator route: holomorphic dimension-five operators with P -> barred block form -> light masses ===')
    # holomorphic (two-component, left-handed Weyl) masses in the basis (nu, nu^c):
    #   L = -c_R (F^c X_R)(F^c X_R) - c_L (F X_L^*)(F X_L^*) - y F^c Phi F + h.c.
    #   -> m_L^W = 2 c_L (w_L^*)^2, M_R^W = 2 c_R w^2 (common factor 2 and 1/Lambda dropped), m_D^W Hermitian (P-type)
    #   P (convention beta): F <-> (F^c)^dag, X_L -> e^{i beta} X_R, X_R -> e^{-i beta} X_L  =>  c_L = c_R^* e^{2 i beta}
    # barred (Test BAU) matrices are the complex conjugates: M6 = (M^W)^*
    rows = {'real': [], 'complex': [], 'beta': []}
    swap_dev = 0.0
    for t in range(300):
        cR = csym(rng)
        V, D, mDW = herm_pos(rng)
        # scale c_R so that M_R ~ 1e12-1e14 GeV with w_d
        scale = 10 ** rng.uniform(12, 14) / (np.max(svals(cR)) * WD ** 2)
        cR = cR * scale
        # P-symmetry of the mass matrix at the P-symmetric vacuum (canonical beta = 0, w_L = w_d)
        cL0 = cR.conj()
        MW_sym = np.block([[cL0 * WD ** 2, mDW], [mDW.T, cR * WD ** 2]])
        S = np.block([[np.zeros((3, 3)), np.eye(3)], [np.eye(3), np.zeros((3, 3))]])
        swap_dev = max(swap_dev, np.max(np.abs(MW_sym - S @ MW_sym.conj() @ S)) / np.max(np.abs(MW_sym)))
        kind = ('real', 'complex', 'beta')[t % 3]
        beta = 0.0
        sin2 = rng.uniform(0.05, 0.95)
        wLabs = math.sqrt(sin2) * V246
        if kind == 'real':
            wL = wLabs * (1 if rng.uniform() < 0.5 else -1)
        elif kind == 'complex':
            wL = wLabs * np.exp(1j * rng.uniform(0.3, 1.2))
        else:
            beta = rng.uniform(0, 2 * math.pi)
            wL = wLabs * np.exp(1j * beta) * (1 if rng.uniform() < 0.5 else -1)      # P-aligned vev in convention beta
        cL = cR.conj() * np.exp(2j * beta)
        mLW = cL * np.conj(wL) ** 2
        MRW = cR * WD ** 2
        MW = np.block([[mLW, mDW], [mDW.T, MRW]])
        # barred quantities
        M_R = MRW.conj()
        mD = mDW.conj()
        G = M_R / W
        phys = light_svals_mp(MW)
        cand = {'A: vt = -w (w_L/w_d)^2 e^{-2i beta}': -W * (wL / WD) ** 2 * np.exp(-2j * beta),
                'B: vt = -w (w_L^*/w_d^*)^2 (brief, conj.)': -W * (np.conj(wL) / WD) ** 2,
                'C: vt = +w (w_L/w_d)^2 (S2 sign)': +W * (wL / WD) ** 2 * np.exp(-2j * beta)}
        mI = mD @ np.linalg.inv(M_R) @ mD.T
        share = np.linalg.norm(W * abs(wL / WD) ** 2 * G) / max(np.linalg.norm(mI), 1e-300)
        rec = dict(share=share)
        for k, vt in cand.items():
            s = svals(mhat_bau(vt, G, mD))
            rec[k] = float(np.max(np.abs(s - np.array(phys)) / np.array(phys)))
        rec['vt_A'] = complex(cand['A: vt = -w (w_L/w_d)^2 e^{-2i beta}'])
        rows[kind].append(rec)
    say('P-symmetric vacuum (beta = 0, w_L = w_d): |M^W - S (M^W)^* S| / |M^W| = %.1e  (m_L = M_R^* at the P point)'
        % swap_dev)
    for kind, rr in rows.items():
        good = [r for r in rr if 0.1 <= r['share'] <= 10]
        say('  %-8s draws %3d (type-II/type-I norm ratio in [0.1, 10]: %3d)' % (kind, len(rr), len(good)))
        for k in rr[0]:
            if k in ('share', 'vt_A'):
                continue
            v = [r[k] for r in good]
            say('     %-44s max rel dev of the light singular values: %.2e   min: %.2e' % (k, max(v), min(v)))
        vts = [r['vt_A'] for r in rr]
        if kind != 'complex':
            say('     vt_A: max |Im/Re| %.1e ; all Re < 0: %s' % (max(abs(v.imag / v.real) for v in vts),
                                                                 all(v.real < 0 for v in vts)))
    return rows


# ==================================================================================================================
def d2():
    say('\n=== D2 reconstruction route (frozen reconstruct_mp): Schur complement with m_L = rho M_R^* ===')
    n, worst, alt_min, tried = 0, 0.0, np.inf, 0
    while n < 60 and tried < 3000:
        tried += 1
        V, D, _ = herm_pos(rng)
        ml = 10 ** rng.uniform(-3, math.log10(0.023))
        mh, U, m = B.mhat_batch('NO', np.array([ml]), np.array([rng.uniform(0, math.pi)]),
                                np.array([rng.uniform(0, math.pi)]), np.array([0.47]), np.array([math.radians(212)]),
                                B.OSC['NO'], 0.77)
        avt = 10 ** rng.uniform(-12, math.log10(VT_EW))
        bits = tuple(int(x) for x in rng.integers(0, 2, 3))
        G, ok, vtu, cm = B.reconstruct_mp(mh[0], V, D, ('fixed', -avt), W, bits)
        if not ok:
            say('  reconstruction failed for vt < 0 (should never happen)')
            continue
        with mp.workdps(40):
            mD = B.dirac_mp(V, D)
            rho = mp.mpf(avt) / mp.mpf(W)
            MR = G * mp.mpf(W)
            mL = rho * MR.conjugate()
            light = mL - mD * mp.inverse(MR) * mD.T
            target = B.mp_mat(mh[0])
            dev = float(mp.mnorm(-light - target, 'F') / mp.mnorm(target, 'F'))
            light_alt = -mL - mD * mp.inverse(MR) * mD.T
            dev_alt = float(mp.mnorm(-light_alt - target, 'F') / mp.mnorm(target, 'F'))
            share = float(mp.mnorm(mL, 'F') / mp.mnorm(target, 'F'))
        if share < 0.1:
            continue
        n += 1
        worst = max(worst, dev)
        alt_min = min(alt_min, dev_alt)
    say('  %d draws with type-II share >= 0.1 (of %d tried): Schur(m_L = +rho M_R^*) vs mhat(vt = -rho w): max rel dev '
        '%.2e ; alternative m_L = -rho M_R^* misses by >= %.3f' % (n, tried, worst, alt_min))
    return dict(n=n, worst=worst, alt_min=alt_min)


# ==================================================================================================================
def d3():
    say('\n=== D3 vt < 0: all 8 branches exist; the cancellation measure c_k >= 1 (type I and type II oppose) ===')
    n_pts, n_all8, cmin, frac_tuned = 0, 0, np.inf, []
    for t in range(4000):
        V, D, _ = herm_pos(rng)
        ml = 10 ** rng.uniform(-7, math.log10(0.023))
        mh, U, m = B.mhat_batch('NO', np.array([ml]), np.array([rng.uniform(0, math.pi)]),
                                np.array([rng.uniform(0, math.pi)]), np.array([0.47]), np.array([math.radians(212)]),
                                B.OSC['NO'], 0.77)
        sig, UZ = B.z_takagi_batch(mh, V, D)
        avt = 10 ** rng.uniform(-14, math.log10(VT_EW))
        oks = []
        for bits in ((0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1), (1, 0, 0), (1, 0, 1), (1, 1, 0), (1, 1, 1)):
            y, ok, cm = B.roots_batch(sig, np.array([-avt]), W, bits)
            oks.append(bool(ok[0]))
            if ok[0]:
                cmin = min(cmin, float(np.min(cm)))
                frac_tuned.append(float(np.max(cm)) > 10)
        n_pts += 1
        n_all8 += all(oks)
    say('  %d random points (m_1 in [1e-7, 0.023] eV, |vt| log-uniform in [1e-14, vt_EW]): all 8 branches exist at %d ; '
        'min c_k %.12f (>= 1) ; fraction of branch-points with Delta > 10: %.3f' % (n_pts, n_all8, cmin,
                                                                                    np.mean(frac_tuned)))
    # one flavour: m_light = rho M^* - d^2/M = e^{-i alpha} (rho |M| - d^2/|M|): destructive for every phase alpha
    worst = 0.0
    for t in range(1000):
        d, Mabs, al, rho = 10 ** rng.uniform(-3, 2), 10 ** rng.uniform(9, 14), rng.uniform(0, 2 * math.pi), 10 ** rng.uniform(-30, -24)
        Mc = Mabs * np.exp(1j * al)
        ml = rho * np.conj(Mc) - d * d / Mc
        worst = max(worst, abs(abs(ml) - abs(rho * Mabs - d * d / Mabs)) / abs(ml))
    say('  one flavour: |rho M^* - d^2/M| = |rho |M| - d^2/|M|| for every phase of M: max rel dev %.1e' % worst)


# ==================================================================================================================
def tadpole_min(m2, t):
    """Minimise V(x) = m2 |x|^2 + 2 Re(x^* t) numerically over complex x (Nelder-Mead from a random start, then one
    Newton step on the analytic gradient); returns the minimiser."""
    from scipy.optimize import minimize
    sc = abs(t) / m2

    def f(p):
        x = (p[0] + 1j * p[1]) * sc
        return (m2 * abs(x) ** 2 + 2 * (np.conj(x) * t).real) / (m2 * sc * sc)
    r = minimize(f, rng.standard_normal(2), method='Nelder-Mead', options=dict(xatol=1e-12, fatol=1e-15, maxiter=4000))
    x = (r.x[0] + 1j * r.x[1]) * sc
    grad = 2 * (m2 * x + t)                     # dV/dx^* (Wirtinger) ; Hessian 2 m2
    return x - grad / (2 * m2)


def d4():
    say('\n=== D4 the phase of w_L ===')
    # neutral components; <x_R> = w (real by a B-L/T3R rotation), bidoublet (kappa, kappa'), P convention beta:
    # V ⊃ m_chi^2 |x_L|^2 + [x_L^* (mu1 kappa + mu2 kappa'^*) w + c.c.]; P-invariance of mu_i X_L^dag Phi(~) X_R forces
    # mu_i e^{-i beta} real (X_L -> e^{i beta} X_R, Phi -> Phi^dag).  rho = e^{-2 i beta} (w_L/w)^2 (D1).
    res = {}
    for label, cplx_kp in (('theta-bar = 0 (kappa, kappa\' relatively real)', False),
                           ('spontaneous phase arg(kappa\'/kappa) != 0', True)):
        worst_im, all_pos, n = 0.0, True, 0
        for t in range(400):
            beta = rng.uniform(0, 2 * math.pi)
            mu1 = rng.standard_normal() * np.exp(1j * beta)
            mu2 = rng.standard_normal() * np.exp(1j * beta)
            kap = abs(rng.standard_normal())
            kp = rng.standard_normal() * (np.exp(1j * rng.uniform(0.2, 1.0)) if cplx_kp else 1.0)
            w = 1.0
            m2 = 10 ** rng.uniform(-0.5, 1.0)
            tcoef = (mu1 * kap + mu2 * np.conj(kp)) * w
            xL = tadpole_min(m2, tcoef)
            xL_closed = -tcoef / m2
            assert abs(xL - xL_closed) <= 1e-6 * abs(xL_closed)
            rho = np.exp(-2j * beta) * (xL / w) ** 2
            worst_im = max(worst_im, abs(rho.imag) / abs(rho))
            all_pos &= rho.real > 0
            n += 1
        res[label] = (worst_im, all_pos)
        say('  %-52s %d draws, random P convention beta: max |Im rho|/|rho| %.1e ; Re rho > 0 at all: %s'
            % (label, n, worst_im, all_pos))
    # dimension-five scalar operator linear in X_L: lam1 (X_L^dag Phi X_R)(X_R^dag X_R)/Lambda + P image
    # lam1 (X_R^dag Phi^dag X_L)(X_L^dag X_L)/Lambda + h.c.: P relates it to a DIFFERENT operator, so lam1 may be
    # complex; it shifts the effective trilinear mu -> mu + lam1 |x_R|^2/Lambda.
    say('  dimension-five scalar operator (P-allowed complex lam1): arg(vt) - pi = 2 arg(mu_eff) with |lam1| = 1, '
        'arg lam1 = pi/2 (worst case):')
    xR = WD / math.sqrt(2)
    for kL in (0.1, 1.0):
        mchi2 = kL * xR ** 2
        for sin2 in (0.3, 0.75):
            xLabs = math.sqrt(sin2) * V246 / math.sqrt(2)
            kap = math.sqrt(1 - sin2) * V246 / math.sqrt(2)
            mu = xLabs * mchi2 / (kap * xR)
            for Lam in (4 * math.pi * WD ** 2 / B.IN['cap'], 2.435e18):
                dmu = xR ** 2 / Lam
                ph = math.atan2(dmu, mu)
                say('     kappa_L %.1f (m_chi %.2e GeV) sin^2 %.2f: mu %.2e GeV ; Lambda %.2e: |d mu| %.2e GeV -> '
                    '|arg vt - pi| up to %.3f rad' % (kL, math.sqrt(mchi2), sin2, mu, Lam, dmu, 2 * ph))
    # fermion-loop holomorphic mass: V_F ⊃ -4 w c_eff T_b vt (BAU-S) with vt = -w (w_L/w_d)^2 -> ~ 2 c_eff T_b w_L^2
    for Tb in (1e3, 2e4):
        B_hol = 2 * 0.06 * Tb
        say('  fermion loop: holomorphic w_L^2 term ~ 2 c_eff T_b = %.1e GeV^2 (c_eff 0.06, T_b %.0e GeV^2) against '
            'm_chi^2 ~ %.1e GeV^2: phase shift <~ %.1e rad' % (B_hol, Tb, xR ** 2, B_hol / xR ** 2))
    return res


# ==================================================================================================================
def d5():
    say('\n=== D5 normalisations and the EW edge ===')
    gR = B.G_R
    say('  g_R = sqrt2 M_WR/w_BAU = %.10f ; w_BAU = %.16e ; w_d = 2 M_WR/g_R = %.16e ; sqrt2 w_BAU = %.16e'
        % (gR, W, 2 * B.M_WR / gR, WD))
    say('  v = sqrt2 x 174 = %.6f GeV ; vt_EW = v^2/(2 w_BAU) = 174^2/w_BAU = %.10e GeV' % (V246, VT_EW))
    say('  (brief: 2.5654e-10 GeV "v = 246.07"; v = 246.22 GeV would give %.4e ; v = 246.07 gives %.4e)'
        % (246.22 ** 2 / (2 * W), 246.07 ** 2 / (2 * W)))
    mt = float(B.IN['MD'][2])
    s2max = 1 - (mt / V174) ** 2
    say('  RV-YT1: y_t^PS = m_t(m_R)/(174 cos theta) <= 1  <=>  sin^2 theta <= 1 - (%.6f/174)^2 = %.6f  (|vt| <= %.4e GeV)'
        % (mt, s2max, s2max * VT_EW))
    for vt in (3.3e-11, 1.45e-10, 1.9e-10, VT_EW / 2):
        wL = math.sqrt(2 * W * vt)
        say('  |vt| %.3e GeV -> w_L = sqrt(2 w_BAU |vt|) = %.2f GeV, sin^2 = %.3f, y_t^PS = %.3f'
            % (vt, wL, wL ** 2 / V246 ** 2, mt / (V174 * math.sqrt(max(1 - wL ** 2 / V246 ** 2, 1e-300)))))
    say('  cap M_3 <= f_max w_BAU = %.6e GeV ; doubled %.6e GeV' % (B.IN['cap'], 2 * B.IN['cap']))
    # L = -(c/Lambda)(F^c X_R)(F^c X_R) + h.c., <x_R^0> = w_d/sqrt2  ->  M_R = 2 c (w_d^2/2)/Lambda = c w_d^2/Lambda
    for cap in (B.IN['cap'], 2 * B.IN['cap']):
        say('  dimension-five scale at M_3 = %.3e GeV: M_R = c w_d^2/Lambda -> Lambda = c x %.3e GeV (= c x %.2f w_d); '
            'c <= 4 pi gives Lambda <= %.2e GeV' % (cap, WD ** 2 / cap, WD / cap, 4 * math.pi * WD ** 2 / cap))


# ==================================================================================================================
def d6():
    say('\n=== D6 the P-type singlet-fermion completion ===')
    # holomorphic couplings: y (F^c X_R) S + y^* (F X_L^*) S + (1/2) M_S S S, M_S real symmetric (P: S -> S^dag)
    # physical-regime proportions in O(1) units: w = 1, eps = w_L/w = 1e-3, y ~ 1, M_S ~ 30 (so M_S >> y w), m_D ~ 1e-4:
    # then type I (m_D^2/A), linear (eps m_D) and eps^2 A are all comparable, as at the physical point
    w, wL = 1.0, 1e-3
    eps = np.conj(wL) / w
    worst_id, worst_herm, worst_cancel, worst_omega, worst_s1_real, s1_cplx, worst_full = 0., 0., 0., 0., 0., [], 0.
    for t in range(300):
        y = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
        yr = rng.standard_normal((3, 3)) + 0j
        X = rng.standard_normal((3, 3))
        MS = 10.0 * (X + X.T) / 2 + 30.0 * np.eye(3) * np.sign(rng.standard_normal())
        mDW = (lambda A: (A + A.conj().T) / 2)(1e-4 * (rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))))
        for yy, tag in ((y, 'complex'), (yr, 'real')):
            a = yy.conj() * np.conj(wL)          # nu-S coupling y^* times <X_L^*> (P-type)
            b = yy * w                           # nu^c-S coupling y times <X_R>
            M9 = np.block([[np.zeros((3, 3)), mDW, a], [mDW.T, np.zeros((3, 3)), b], [a.T, b.T, MS]])
            MSi = np.linalg.inv(MS)
            A = -w ** 2 * yy @ MSi @ yy.T
            Bm = -w ** 2 * yy.conj() @ MSi @ yy.T
            eff = np.block([[np.zeros((3, 3)), mDW], [mDW.T, np.zeros((3, 3))]]) - np.vstack([a, b]) @ MSi @ \
                np.hstack([a.T, b.T])
            d_id = max(np.max(np.abs(eff[3:, 3:] - A)) / np.max(np.abs(A)),
                       np.max(np.abs(eff[:3, 3:] - (mDW + eps * Bm))) / np.max(np.abs(eff[:3, 3:])),
                       np.max(np.abs(eff[:3, :3] - eps ** 2 * A.conj())) / np.max(np.abs(eff[:3, :3])))
            worst_id = max(worst_id, d_id)
            worst_herm = max(worst_herm, np.max(np.abs(Bm - Bm.conj().T)) / np.max(np.abs(Bm)))
            Ai = np.linalg.inv(A)
            # three singlets: B A^-1 B^T = A^* exactly (the eps^2 type-II piece cancels for every complex y)
            worst_cancel = max(worst_cancel, np.max(np.abs(Bm @ Ai @ Bm.T - A.conj())) / np.max(np.abs(A)))
            Om = yy.conj() @ np.linalg.inv(yy)
            worst_omega = max(worst_omega, np.max(np.abs(Bm @ Ai - Om)) / np.max(np.abs(Om)),
                              np.max(np.abs(Om @ Om.conj() - np.eye(3))))
            light = eff[:3, :3] - eff[:3, 3:] @ np.linalg.inv(eff[3:, 3:]) @ eff[:3, 3:].T
            formula = -mDW @ Ai @ mDW.T - eps * (mDW @ Om.T + Om @ mDW.T)
            worst_id = max(worst_id, np.max(np.abs(light - formula)) / np.max(np.abs(light)))
            s1 = -mDW @ Ai @ mDW.T - eps * (mDW + mDW.T)
            rel = np.max(np.abs(light - s1)) / np.max(np.abs(light))
            if tag == 'real':
                worst_s1_real = max(worst_s1_real, rel)
            else:
                s1_cplx.append(rel)
            if t < 20:
                ph = light_svals_mp(M9, 3, dps=80)
                worst_full = max(worst_full, float(np.max(np.abs(np.array(ph) - svals(light)) / svals(light))))
    say('  integrating S out exactly: M_cc = A = -w^2 y M_S^-1 y^T, M_Lc = m_D + eps B, M_LL = eps^2 A^*, and the light '
        'matrix = -m_D A^-1 m_D^T - eps (m_D Om^T + Om m_D^T), Om = y^* y^-1: max rel dev %.1e' % worst_id)
    say('  B = -w^2 y^* M_S^-1 y^T Hermitian: max |B - B^dag|/|B| %.1e' % worst_herm)
    say('  three singlets: B A^-1 B^T = A^* (the eps^2 type-II piece cancels for EVERY complex y): max rel dev %.1e'
        % worst_cancel)
    say('  B A^-1 = Om = y^* y^-1 with Om Om^* = 1: max dev %.1e' % worst_omega)
    say('  S1 form -m_D A^-1 m_D^T - eps (m_D + m_D^T) (Om = 1): real y max rel dev %.1e ; complex y min/median rel dev '
        '%.3f / %.3f' % (worst_s1_real, min(s1_cplx), float(np.median(s1_cplx))))
    say('  full 9x9 light singular values vs the light formula (20 draws): max rel dev %.1e (seesaw corrections)'
        % worst_full)

    # parameter counting: rank of (y, M_S) -> (A, B) for n_S singlets; GL(3,R) redundancy for n_S = 3
    def outputs(p, nS):
        ny = 3 * nS
        y = (p[:ny] + 1j * p[ny:2 * ny]).reshape(3, nS)
        ius = np.triu_indices(nS)
        MS = np.zeros((nS, nS))
        MS[ius] = p[2 * ny:]
        MS = MS + MS.T - np.diag(np.diag(MS))
        MSi = np.linalg.inv(MS)
        A = -y @ MSi @ y.T
        Bm = -y.conj() @ MSi @ y.T
        iu, iu1 = np.triu_indices(3), np.triu_indices(3, 1)
        return np.concatenate([A[iu].real, A[iu].imag, Bm[iu].real, Bm[iu1].imag])

    def jac(p, nS, nout=21):
        J = np.zeros((nout, len(p)))
        h = 1e-6
        for k in range(len(p)):
            e = np.zeros(len(p))
            e[k] = h
            J[:, k] = (outputs(p + e, nS)[:nout] - outputs(p - e, nS)[:nout]) / (2 * h)
        return J

    for nS in (3, 4, 5, 6):
        ranks, ranksA = [], []
        npar = 6 * nS + nS * (nS + 1) // 2
        for t in range(30):
            p = rng.standard_normal(npar)
            diag_idx = [k for k, (i, j) in enumerate(zip(*np.triu_indices(nS))) if i == j]
            p[6 * nS + np.array(diag_idx)] += 3.0
            s = np.linalg.svd(jac(p, nS), compute_uv=False)
            ranks.append(int(np.sum(s > 1e-7 * s[0])))
            sA = np.linalg.svd(jac(p, nS, 12), compute_uv=False)
            ranksA.append(int(np.sum(sA > 1e-7 * sA[0])))
        say('  n_S = %d singlets: %2d parameters ; rank of (y, M_S) -> (A, B): %s ; rank of -> A alone: %s ; fibre over A: %s'
            % (nS, npar, sorted(set(ranks)), sorted(set(ranksA)), sorted(set(r - ra for r, ra in zip(ranks, ranksA)))))
    # GL(3,R) redundancy: y -> y T, M_S -> T^T M_S T leaves A and B unchanged (not only T in O(3))
    y = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
    X = rng.standard_normal((3, 3))
    MS = X + X.T + 5 * np.eye(3)
    T = rng.standard_normal((3, 3)) + 2 * np.eye(3)
    A0, B0 = -y @ np.linalg.inv(MS) @ y.T, -y.conj() @ np.linalg.inv(MS) @ y.T
    y2, MS2 = y @ T, T.T @ MS @ T
    A1, B1 = -y2 @ np.linalg.inv(MS2) @ y2.T, -y2.conj() @ np.linalg.inv(MS2) @ y2.T
    say('  GL(3,R) redundancy (T generic real, not orthogonal): |dA|/|A| %.1e, |dB|/|B| %.1e -> the light sector sees '
        '24 - 9 = 15 combinations, not 24 - 3 = 21' % (np.max(np.abs(A1 - A0)) / np.max(np.abs(A0)),
                                                       np.max(np.abs(B1 - B0)) / np.max(np.abs(B0))))
    # n_S = 4: the type-II piece no longer cancels
    y = rng.standard_normal((3, 4)) + 1j * rng.standard_normal((3, 4))
    X = rng.standard_normal((4, 4))
    MS = X + X.T + 6 * np.eye(4)
    A = -y @ np.linalg.inv(MS) @ y.T
    Bm = -y.conj() @ np.linalg.inv(MS) @ y.T
    say('  n_S = 4: |B A^-1 B^T - A^*|/|A| = %.3f (the eps^2 piece survives)'
        % (np.max(np.abs(Bm @ np.linalg.inv(A) @ Bm.T - A.conj())) / np.max(np.abs(A))))
    say('  C-type (same holomorphic y for nu^c-S and nu-S): B = A identically, Om = 1: S1 one-parameter card')


# ==================================================================================================================
def d7():
    say('\n=== D7 the mixed operator c_M (F X_L^*)(F^c X_R): Hermitian under P; generated by the singlet completion ===')
    # P (canonical): (chi_i eta_j) x_L^* x_R -> (eta_i^dag chi_j^dag) x_R^* x_L = [(chi_j eta_i) x_L^* x_R]^dag
    # so c_M,ij -> must equal c_M,ji^*: c_M Hermitian.  Numerical: random c_M, apply the map, check invariance iff Hermitian
    cM = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
    img = cM.conj().T               # coefficient of (chi_i eta_j) x_L^* x_R in P(L)
    say('  generic c_M: |P(c_M) - c_M| = %.3f (not invariant) ; Hermitian part: |P(H) - H| = %.1e'
        % (np.max(np.abs(img - cM)), np.max(np.abs(((cM + cM.conj().T) / 2).conj().T - (cM + cM.conj().T) / 2))))
    y = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
    X = rng.standard_normal((3, 3))
    MS = X + X.T + 4 * np.eye(3)
    induced = -y.conj() @ np.linalg.inv(MS) @ y.T          # coefficient of (nu_i nu^c_j) <x_L^*><x_R> from S exchange
    say('  S exchange induces c_M = -y^* M_S^-1 y^T: Hermitian to %.1e' % (np.max(np.abs(induced - induced.conj().T))))
    say('  Z2^L x Z2^R (X_L -> -X_L, X_R -> -X_R): (F X_L^*)^2 and (F^c X_R)^2 even/even; c_M odd/odd; mu_Phi odd/odd; '
        'the singlet couplings y F^c X_R S and y^* F X_L^* S cannot both be invariant for any S parity.')


# ==================================================================================================================
def d8():
    say('\n=== D8 static audit of the frozen bau_common.py (every use of M_Delta, the vertex, the vt chart, the cap) ===')
    src = (SR / 'scripts' / 'bau_common.py').read_text(encoding='utf-8').splitlines()
    keys = ('M_DELTA', 'MDelta', 'f_ak(', 'eps_total(', 'VT_HI', "IN['cap']")
    for i, line in enumerate(src, 1):
        if any(k in line for k in keys):
            say('  %5d  %s' % (i, line.strip()[:110]))


if __name__ == '__main__':
    say('Test BAU-L builder derivation checks -- %s -- python %s -- bau_common sha256 %s'
        % (__import__('time').strftime('%Y-%m-%d %H:%M:%S'), sys.version.split()[0],
           B.sha256_file(SR / 'scripts' / 'bau_common.py')))
    say('SYNTHETIC inputs only (random Dirac matrices near (1e-3, 0.3, 80) GeV, Haar unitaries); no T0 mass, no V_CKM, '
        'no asymmetry.')
    d5()
    d1()
    d2()
    d3()
    d4()
    d6()
    d7()
    d8()
    say('\ndone')
