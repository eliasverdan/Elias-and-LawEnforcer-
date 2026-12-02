"""fsk_run.py -- the frozen protocol RESULTS_2026-09-27_flux_stabilisation.md (frozen at creation on 27 Sep 2026,
prefix sha256 3a6c1f75...1a50): flux stabilisation of the null-direction space S^5 x S^3.

F0 controls (the option (i) extremum against the closed form; the 12D Einstein equations per block), F1 option (i)
(the radius ratio, the homogeneous moduli), F2 option (ii) (Freund-Rubin: the forced ratio, the BF bound), F3 option
(iii) (no flux: no Minkowski critical point), F4 fermions (the 64 x 64 Killing-sector model with flux Pauli
couplings), F5 the Higgs (so(5) and so(3) branching; the physical-mode count).
"""
import sys, pathlib, hashlib, json, time, math, itertools, traceback
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
RESULTS = ROOT / 'results'
PROTO = ROOT / 'RESULTS_2026-09-27_flux_stabilisation.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '3a6c1f7592ccc44d7aa10c2b656c1865e239c7854f6d401a60e6f9dbaff41a50'
NDK_JSON = RESULTS / 'ndk_run.json'
REC = dict(tests={}, status={}, labels={})
T0 = time.time()
RNG = np.random.default_rng(20260927)
D = 12
BF = -9.0 / 4.0
TOL_NEWTON, TOL_CLOSED, TOL_EINSTEIN, TOL_FD, TOL_ZERO = 1e-12, 1e-10, 1e-12, 1e-6, 1e-10


def say(*a):
    print(*a, flush=True)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def startup():
    data = PROTO.read_bytes()
    h = hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest()
    say('protocol', PROTO.name)
    say('frozen_prefix_sha256 =', h)
    if h != EXPECTED_SHA:
        say('ABORT: frozen prefix hash differs from', EXPECTED_SHA)
        sys.exit(2)
    say('frozen_prefix_check = PASS')
    say('input ndk_run.json sha256 =', sha_file(NDK_JSON))
    say('source_sha256 fsk_run.py =', sha_file(__file__))
    say('python', sys.version.split()[0], 'numpy', np.__version__)


def guarded(name):
    def deco(fn):
        def run():
            say('\n' + '=' * 100 + '\n' + name + '\n' + '=' * 100)
            try:
                ok = fn()
                REC['status'][name] = ok if isinstance(ok, str) else ('PASS' if ok else 'FAIL')
            except Exception:
                say(traceback.format_exc())
                REC['status'][name] = 'INCONCLUSIVE (crash)'
                ok = None
            say('-> %s: %s' % (name, REC['status'][name]))
            return ok
        run.__name__ = fn.__name__
        return run
    return deco


def check(label, cond, detail=''):
    say('  [%s] %s   %s' % ('PASS' if cond else 'FAIL', label, detail))
    return bool(cond)


# ----------------------------------------------------------------------------------------------------------------
# The 4D potential of the homogeneous moduli (s5, s3) = (ln a, ln b), protocol 0.2, as a sum of exponentials:
#   U = 2 kappa4^2 V = e^{-5 s5 - 3 s3} [-20 e^{-2 s5} - 6 e^{-2 s3} + 2 Lambda + fluxes] = sum_k c_k exp(-e_k . s)
# fluxes: (i) n5^2/2 e^{-10 s5} + n3^2/2 e^{-6 s3}; (ii) n8^2/2 e^{-10 s5 - 6 s3}; (iii) none.
# ----------------------------------------------------------------------------------------------------------------
NVEC = np.array([5.0, 3.0])
KIN = np.diag(NVEC) + 0.5 * np.outer(NVEC, NVEC)          # K_ij = n_i delta_ij + n_i n_j / 2 (units 1/kappa4^2)


def terms(option, n5=0.0, n3=0.0, n8=0.0, lam=0.0):
    T = [(-20.0, (7, 3)), (-6.0, (5, 5)), (2.0 * lam, (5, 3))]
    if option == 'i':
        T += [(0.5 * n5 ** 2, (15, 3)), (0.5 * n3 ** 2, (5, 9))]
    elif option == 'ii':
        T += [(0.5 * n8 ** 2, (15, 9))]
    return [(float(c), np.array(e, float)) for c, e in T]


def U(T, s):
    return sum(c * math.exp(-(e @ s)) for c, e in T)


def grad(T, s):
    return sum(-c * e * math.exp(-(e @ s)) for c, e in T)


def hess(T, s):
    return sum(c * np.outer(e, e) * math.exp(-(e @ s)) for c, e in T)


def size_u(T, s):
    return sum(abs(c) * math.exp(-(e @ s)) for c, e in T)


def size_g(T, s):
    return sum(abs(c) * np.max(e) * math.exp(-(e @ s)) for c, e in T)


def fd_rel(T, s, h=1e-4):
    """Central differences (h = 1e-4) of the analytic gradient against the analytic Hessian, max-norm relative."""
    Hf = np.zeros((2, 2))
    for j in range(2):
        d = np.zeros(2); d[j] = h
        Hf[:, j] = (grad(T, s + d) - grad(T, s - d)) / (2 * h)
    Hf = 0.5 * (Hf + Hf.T)
    Ha = hess(T, s)
    return float(np.max(np.abs(Hf - Ha)) / np.max(np.abs(Ha)))


def newton_crit(T, s0, itmax=100):
    """Critical point of U at fixed Lambda: Newton on the analytic gradient with the analytic Hessian."""
    s = np.array(s0, float)
    res = float('inf')
    for it in range(1, itmax + 1):
        step = np.linalg.solve(hess(T, s), -grad(T, s))
        m = np.max(np.abs(step))
        if m > 0.5:
            step *= 0.5 / m
        s = s + step
        res = float(np.max(np.abs(grad(T, s))) / size_g(T, s))
        if res < 1e-15 or (res < TOL_NEWTON and m < 1e-12):
            break
    return s, it, res


def newton_mink(n5, n3, s0, lam0, itmax=100):
    """Option (i) Minkowski extremum: Newton on (dU/ds5, dU/ds3, U) = 0 in (s5, s3, Lambda)."""
    x = np.array([s0[0], s0[1], lam0], float)
    res = float('inf')
    for it in range(1, itmax + 1):
        T = terms('i', n5=n5, n3=n3, lam=x[2]); s = x[:2]
        w = math.exp(-5 * s[0] - 3 * s[1])
        F = np.array([*grad(T, s), U(T, s)])
        J = np.zeros((3, 3)); J[:2, :2] = hess(T, s); J[2, :2] = grad(T, s)
        J[:, 2] = [-10.0 * w, -6.0 * w, 2.0 * w]
        step = np.linalg.solve(J, -F)
        m = np.max(np.abs(step[:2]))
        if m > 0.5:
            step *= 0.5 / m
        x = x + step
        T = terms('i', n5=n5, n3=n3, lam=x[2]); s = x[:2]
        res = max(float(np.max(np.abs(grad(T, s))) / size_g(T, s)), abs(U(T, s)) / size_u(T, s))
        if res < 1e-15 or (res < TOL_NEWTON and m < 1e-12):
            break
    return x[:2], float(x[2]), it, res


def moduli(T, s):
    """m^2 = eig(K^{-1} Hess U_ref)/2, Einstein-frame reference at the vacuum: U_ref = e^{5 s5 + 3 s3} U."""
    w = math.exp(5 * s[0] + 3 * s[1])
    Hr = w * hess(T, s); Ur = w * U(T, s)
    ev, vec = np.linalg.eig(np.linalg.solve(KIN, Hr))
    order = np.argsort(ev.real)
    return ev.real[order] / 2, vec.real[:, order], Ur, Hr


# ----------------------------------------------------------------------------------------------------------------
# 12D field equations: R_MN = 2 Lambda/(D-2) g_MN + sum_p 1/(2(p-1)!) [F_{M A} F_N^{A} - (p-1)/(p(D-2)) g_MN F^2]
# orthonormal frame, indices 0..3 M^4, 4..8 S^5, 9..11 S^3; sphere Ricci from the conformally flat formula
# ----------------------------------------------------------------------------------------------------------------
ETA = np.diag([-1.0] + [1.0] * 11)
I4, I5, I3 = list(range(0, 4)), list(range(4, 9)), list(range(9, 12))
BLOCKS = {'M4': slice(0, 4), 'S5': slice(4, 9), 'S3': slice(9, 12)}


def perm_sign(p):
    p = list(p); s = 1
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]; p[i], p[j] = p[j], p[i]; s = -s
    return s


def vol_form(idx, q, dim):
    p = len(idx)
    F = np.zeros((dim,) * p)
    for perm in itertools.permutations(range(p)):
        F[tuple(idx[k] for k in perm)] = q * perm_sign(perm)
    return F


def contractions(F, eta_diag):
    """F_{M A} F_N^{A} and F_{A} F^{A} for a dense p-form F (all indices down), metric diag(eta_diag)."""
    p = F.ndim; n = F.shape[0]
    if np.all(eta_diag == 1.0):                             # Euclidean block: no index raising needed
        Fm = F.reshape(n, -1)
        return Fm @ Fm.T, float(np.sum(Fm * Fm))
    Ft = F.copy()
    for ax in range(1, p):
        sh = [1] * p; sh[ax] = n
        Ft = Ft * eta_diag.reshape(sh)
    FF = F.reshape(n, -1) @ Ft.reshape(n, -1).T
    sh = [1] * p; sh[0] = n
    F2 = float(np.sum(F * Ft * eta_diag.reshape(sh)))
    return FF, F2


def ricci_term(FF12, F2, p):
    return (FF12 - (p - 1) / (p * (D - 2)) * ETA * F2) / (2 * math.factorial(p - 1))


def sphere_ricci(n, rad, x):
    """Ricci of S^n(rad) at the stereographic point x, orthonormal frame, from g = e^{2 phi} delta with
    phi = log(2 rad/(1+|x|^2)): R_ij = -(n-2)(d_i d_j phi - d_i phi d_j phi) - (lap phi + (n-2)|d phi|^2) delta_ij."""
    r2 = float(x @ x)
    dphi = -2 * x / (1 + r2)
    ddphi = -2 * np.eye(n) / (1 + r2) + 4 * np.outer(x, x) / (1 + r2) ** 2
    Ric = -(n - 2) * (ddphi - np.outer(dphi, dphi)) - (np.trace(ddphi) + (n - 2) * (dphi @ dphi)) * np.eye(n)
    return Ric * (1 + r2) ** 2 / (4 * rad ** 2)


def einstein_residuals(L, terms_list):
    R = sum(terms_list)
    scale = max([np.max(np.abs(L))] + [np.max(np.abs(t)) for t in terms_list])
    res = {k: float(np.max(np.abs((L - R)[sl, sl])) / scale) for k, sl in BLOCKS.items()}
    off = 0.0
    for k1, s1 in BLOCKS.items():
        for k2, s2 in BLOCKS.items():
            if k1 != k2:
                off = max(off, float(np.max(np.abs((L - R)[s1, s2])) / scale))
    res['off-diagonal'] = off
    return res


def einstein_i(a, b, lam, q5, q3):
    L = np.zeros((D, D))
    L[4:9, 4:9] = sphere_ricci(5, a, RNG.normal(size=5) * 0.7)
    L[9:12, 9:12] = sphere_ricci(3, b, RNG.normal(size=3) * 0.7)
    FF5, F25 = contractions(vol_form(I5, q5, D), np.diag(ETA))
    FF3, F23 = contractions(vol_form(I3, q3, D), np.diag(ETA))
    return einstein_residuals(L, [2 * lam / (D - 2) * ETA, ricci_term(FF5, F25, 5), ricci_term(FF3, F23, 3)])


def einstein_ii(a, b, q8, Ur):
    """F8 = q8 vol(S^5 x S^3), Lambda = 0; the 4D block is R_mn = (U_ref/2) eta_mn from the reduced action."""
    L = np.zeros((D, D))
    L[0:4, 0:4] = 0.5 * Ur * ETA[0:4, 0:4]
    L[4:9, 4:9] = sphere_ricci(5, a, RNG.normal(size=5) * 0.7)
    L[9:12, 9:12] = sphere_ricci(3, b, RNG.normal(size=3) * 0.7)
    F8 = vol_form(list(range(8)), q8, 8)                    # internal components only (all others vanish)
    FF8, F28 = contractions(F8, np.ones(8))
    FF12 = np.zeros((D, D)); FF12[4:12, 4:12] = FF8
    return einstein_residuals(L, [ricci_term(FF12, F28, 8)])


# ----------------------------------------------------------------------------------------------------------------
# F0 controls
# ----------------------------------------------------------------------------------------------------------------
@guarded('F0 controls: option (i) extremum vs closed form; 12D Einstein equations per block')
def F0():
    ok = True
    # the sphere Ricci formula itself
    rr = max(float(np.max(np.abs(sphere_ricci(n, rad, RNG.normal(size=n)) - (n - 1) / rad ** 2 * np.eye(n))))
             * rad ** 2 for n, rad in ((5, 1.3), (3, 0.8), (5, 2.1), (3, 1.7)))
    ok &= check('conformally flat Ricci of S^n(a) = (n-1)/a^2 (n = 5, 3)', rr < TOL_EINSTEIN, 'residual %.1e' % rr)
    rows = []
    for k in range(5):
        n5, n3 = RNG.uniform(0.5, 8.0, size=2)
        a0 = (n5 ** 2 / 8) ** 0.125; b0 = (n3 / 2) ** 0.5
        lam0 = 8 / a0 ** 2 + 2 / b0 ** 2
        s0 = np.log([a0, b0]) * (1 + RNG.uniform(-0.1, 0.1, size=2)) + RNG.uniform(-0.1, 0.1, size=2)
        s, lam, it, res = newton_mink(n5, n3, s0, lam0 * (1 + RNG.uniform(-0.2, 0.2)))
        a, b = math.exp(s[0]), math.exp(s[1])
        q5, q3 = n5 * math.exp(-5 * s[0]), n3 * math.exp(-3 * s[1])
        dev = max(abs(a ** 2 * q5 ** 2 / 8 - 1), abs(b ** 2 * q3 ** 2 / 4 - 1), abs(lam / (q5 ** 2 + q3 ** 2 / 2) - 1))
        ein = einstein_i(a, b, lam, q5, q3)
        fd = fd_rel(terms('i', n5=n5, n3=n3, lam=lam), s)
        good = res < TOL_NEWTON and dev < TOL_CLOSED and max(ein.values()) < TOL_EINSTEIN and fd < TOL_FD
        rows.append(dict(n5=n5, n3=n3, a=a, b=b, Lambda=lam, q5=q5, q3=q3, newton_its=it, newton_res=res,
                         closed_form_dev=dev, einstein=ein, fd_rel=fd, ok=bool(good)))
        say('    draw %d: n5 %.4f n3 %.4f -> a %.6f b %.6f Lambda %.6f (%d its, res %.1e); closed-form dev %.1e; '
            'Einstein %s; FD %.1e' % (k, n5, n3, a, b, lam, it, res, dev,
                                      ', '.join('%s %.1e' % kv for kv in ein.items()), fd))
        ok &= good
    ok &= check('(a) a^2 = 8/q5^2, b^2 = 4/q3^2, Lambda = q5^2 + q3^2/2 at the Newton extremum (5 random draws), '
                'to 1e-10', all(r['closed_form_dev'] < TOL_CLOSED and r['newton_res'] < TOL_NEWTON for r in rows))
    ok &= check('(b) 12D Einstein equations per block (M4, S5, S3, off-diagonal) to 1e-12',
                all(max(r['einstein'].values()) < TOL_EINSTEIN for r in rows),
                'max %.1e' % max(max(r['einstein'].values()) for r in rows))
    ok &= check('(c) analytic Hessian vs central differences (h = 1e-4) to 1e-6 relative',
                all(r['fd_rel'] < TOL_FD for r in rows), 'max %.1e' % max(r['fd_rel'] for r in rows))
    REC['tests']['F0'] = dict(sphere_ricci_residual=rr, draws=rows)
    return ok


# ----------------------------------------------------------------------------------------------------------------
# F1 option (i): magnetic F5 on S^5 and F3 on S^3, Lambda tuned to flat M^4
# ----------------------------------------------------------------------------------------------------------------
@guarded('F1 option (i): R5/R3 against q3/q5; the homogeneous moduli')
def F1():
    ok = True
    ndk = json.loads(NDK_JSON.read_text(encoding='utf-8'))
    r_obs = float(ndk['tests']['T1']['free']['R5_over_R3'])
    rho_obs = r_obs / math.sqrt(2)
    say('    observed ratio (ndk free fit) R5/R3 = %.7f -> required q3/q5 = %.6f' % (r_obs, rho_obs))
    rows = []
    n5 = 2.0
    for lab, rho in (('0.5', 0.5), ('observed', rho_obs), ('equal densities', 1.0), ('1.5', 1.5), ('2.0', 2.0)):
        a0 = (n5 ** 2 / 8) ** 0.125
        b0 = a0 / (rho * math.sqrt(2)); n3 = 2 * b0 ** 2
        s0 = np.log([a0, b0]) + RNG.uniform(-0.08, 0.08, size=2)
        s, lam, it, res = newton_mink(n5, n3, s0, (8 / a0 ** 2 + 2 / b0 ** 2) * 1.1)
        a, b = math.exp(s[0]), math.exp(s[1])
        q5, q3 = n5 * math.exp(-5 * s[0]), n3 * math.exp(-3 * s[1])
        ratio = a / b; claim = math.sqrt(2) * q3 / q5
        T = terms('i', n5=n5, n3=n3, lam=lam)
        m2, vec, Ur, Hr = moduli(T, s)
        hb = np.diag([320 / a ** 2, 48 / b ** 2])
        hdev = float(np.max(np.abs(Hr - hb)) / np.max(np.abs(hb)))
        fd = fd_rel(T, s)
        rows.append(dict(label=lab, rho=q3 / q5, n5=n5, n3=n3, a=a, b=b, Lambda=lam, ratio=ratio, claim=claim,
                         ratio_dev=abs(ratio / claim - 1), U_ref=Ur, hess_vs_claim=hdev, m2=list(m2),
                         m2_a2=list(m2 * a ** 2), newton_res=res, fd_rel=fd))
        say('    %-16s q3/q5 %.6f: a %.6f b %.6f Lambda %.5f; R5/R3 %.7f vs sqrt2 q3/q5 %.7f (dev %.1e); '
            'U_ref %.1e; Hess vs diag(320/a^2, 48/b^2) %.1e; m^2 a^2 = %s; FD %.1e'
            % (lab, q3 / q5, a, b, lam, ratio, claim, abs(ratio / claim - 1), Ur, hdev,
               ', '.join('%.4f' % v for v in m2 * a ** 2), fd))
    good_ratio = all(r['ratio_dev'] < TOL_CLOSED and r['newton_res'] < TOL_NEWTON for r in rows)
    ok &= check('(a) R5/R3 = sqrt2 q3/q5 at every extremum (a free parameter set by the flux densities)', good_ratio)
    eq = [r for r in rows if r['label'] == 'equal densities'][0]
    ob = [r for r in rows if r['label'] == 'observed'][0]
    ok &= check('(b) equal densities give sqrt2; the observed %.4f needs q3/q5 = %.4f' % (r_obs, ob['rho']),
                abs(eq['ratio'] / math.sqrt(2) - 1) < TOL_CLOSED and abs(ob['ratio'] / r_obs - 1) < TOL_CLOSED,
                'equal: %.10f; observed: %.10f' % (eq['ratio'], ob['ratio']))
    ok &= check('(c) Hess(U_ref) = diag(320/a^2, 48/b^2) at the extremum (claim 0.3(a))',
                all(r['hess_vs_claim'] < TOL_CLOSED for r in rows), 'max %.1e' % max(r['hess_vs_claim'] for r in rows))
    ok &= check('(d) analytic Hessian vs central differences to 1e-6', all(r['fd_rel'] < TOL_FD for r in rows),
                'max %.1e' % max(r['fd_rel'] for r in rows))
    stable = all(min(r['m2']) > 0 for r in rows)
    say('    both homogeneous moduli massive at every point: %s (min m^2 a^2 %.4f)'
        % (stable, min(min(r['m2_a2']) for r in rows)))
    REC['labels']['R (i)'] = 'FREE' if good_ratio else 'UNDETERMINED'
    REC['labels']['S (i)'] = 'STABLE' if stable else 'UNSTABLE'
    REC['tests']['F1'] = dict(r_obs=r_obs, rho_obs=rho_obs, rows=rows, stable=stable)
    return ok


# ----------------------------------------------------------------------------------------------------------------
# F2 option (ii): Freund-Rubin, F8 = q vol(S^5 x S^3), Lambda = 0
# ----------------------------------------------------------------------------------------------------------------
@guarded('F2 option (ii): the Freund-Rubin ratio and the Breitenlohner-Freedman bound')
def F2():
    ok = True
    rows = []
    for k, a0 in enumerate((1.0, 0.7, 1.9)):
        b0 = a0 / math.sqrt(2)
        n8 = math.sqrt(80 / 3) / a0 * a0 ** 5 * b0 ** 3          # q = sqrt(80/3)/a and q = n8 / (a^5 b^3)
        T = terms('ii', n8=n8)
        s, it, res = newton_crit(T, np.log([a0, b0]) + RNG.uniform(-0.1, 0.1, size=2))
        a, b = math.exp(s[0]), math.exp(s[1])
        q8 = n8 * math.exp(-5 * s[0] - 3 * s[1])
        m2, vec, Ur, Hr = moduli(T, s)
        L2 = -6.0 / Ur
        mL = m2 * L2
        ein = einstein_ii(a, b, q8, Ur)
        fd = fd_rel(T, s)
        # the eigenvector directions: (1,1) ~ overall volume (u), (3,-5) ~ relative at fixed volume (w)
        dirs = []
        for j in range(2):
            v = vec[:, j] / np.linalg.norm(vec[:, j])
            dirs.append('volume' if abs(abs(v @ np.array([1, 1]) / math.sqrt(2)) - 1) < 1e-8 else
                        ('relative' if abs(abs(v @ np.array([3, -5]) / math.sqrt(34)) - 1) < 1e-8 else 'mixed'))
        rows.append(dict(a=a, b=b, ratio=a / b, q8=q8, U_ref=Ur, L_over_a=math.sqrt(L2) / a, m2L2=list(mL),
                         directions=dirs, einstein=ein, fd_rel=fd, newton_its=it, newton_res=res))
        say('    start a %.2f: a %.6f b %.6f a/b %.12f; U_ref %.6f (AdS: L/a = %.6f); m^2 L^2 = %s (%s); '
            'Einstein %s; FD %.1e; %d its res %.1e'
            % (a0, a, b, a / b, Ur, math.sqrt(L2) / a, ', '.join('%.9f' % v for v in mL), '/'.join(dirs),
               ', '.join('%s %.1e' % kv for kv in ein.items()), fd, it, res))
    ok &= check('(a) the extremum has R5/R3 = sqrt2 (the internal space is Einstein)',
                all(abs(r['ratio'] / math.sqrt(2) - 1) < TOL_CLOSED and r['newton_res'] < TOL_NEWTON for r in rows))
    ok &= check('(b) M^4 is anti-de Sitter (U_ref < 0) and the 12D Einstein equations hold per block to 1e-12',
                all(r['U_ref'] < 0 and max(r['einstein'].values()) < TOL_EINSTEIN for r in rows),
                'max residual %.1e' % max(max(r['einstein'].values()) for r in rows))
    ok &= check('(c) analytic Hessian vs central differences to 1e-6', all(r['fd_rel'] < TOL_FD for r in rows),
                'max %.1e' % max(r['fd_rel'] for r in rows))
    mL = np.array(rows[0]['m2L2'])
    spread = max(float(np.max(np.abs(np.array(r['m2L2']) - mL))) for r in rows)
    above = bool(np.all(mL >= BF - 1e-9))
    say('    m^2 L^2 = %s against the BF bound %.4f (spread over starts %.1e): %s'
        % (', '.join('%.6f' % v for v in mL), BF, spread, 'both above' if above else 'BELOW THE BOUND'))
    say('    recorded (closed forms derived after the freeze, before the run): volume mode 18, relative mode '
        '-18/(q-1) = -18/7 = %.6f for q = 8 internal dimensions (stable only for q >= 9; cf. DeWolfe et al. 2002)'
        % (-18 / 7))
    REC['labels']['R (ii)'] = 'FIXED sqrt2' if all(abs(r['ratio'] / math.sqrt(2) - 1) < TOL_CLOSED for r in rows) \
        else 'UNDETERMINED'
    REC['labels']['S (ii)'] = 'STABLE' if above else 'UNSTABLE'
    REC['tests']['F2'] = dict(rows=rows, m2L2=list(mL), BF=BF, above_BF=above,
                              closed_form=dict(volume=18.0, relative=-18 / 7))
    return ok


# ----------------------------------------------------------------------------------------------------------------
# F3 option (iii): no flux
# ----------------------------------------------------------------------------------------------------------------
@guarded('F3 option (iii): no flux -- no Minkowski critical point')
def F3():
    ok = True
    S = RNG.uniform(-3, 3, size=(10000, 2))
    vals = []
    for s in S:
        lam = (20 * math.exp(-2 * s[0]) + 6 * math.exp(-2 * s[1])) / 2        # puts the point on V = 0
        T = terms('iii', lam=lam)
        g = grad(T, s)
        vals.append((g[0] * math.exp(7 * s[0] + 3 * s[1]), abs(U(T, s)) / size_u(T, s)))
    vals = np.array(vals)
    ok &= check('(a) on the surface V = 0, dV/ds5 = 40 e^{-7 s5 - 3 s3} > 0: no critical point with V = 0 '
                '(10^4 random points)', np.min(vals[:, 0]) > 0,
                'dV/ds5 e^{7 s5 + 3 s3}: min %.12f max %.12f' % (np.min(vals[:, 0]), np.max(vals[:, 0])))
    # (b) recorded: the de Sitter critical point for Lambda = 1 (the Einstein product dS4 x S5 x S3)
    T = terms('iii', lam=1.0)
    s, it, res = newton_crit(T, np.log([math.sqrt(20), math.sqrt(10)]) + RNG.uniform(-0.1, 0.1, size=2))
    a, b = math.exp(s[0]), math.exp(s[1])
    m2, vec, Ur, Hr = moduli(T, s)
    l2 = 6.0 / Ur
    fd = fd_rel(T, s)
    dev = max(abs(a ** 2 / 20 - 1), abs(b ** 2 / 10 - 1))
    say('    recorded (b): Lambda = 1 critical point a^2 %.10f b^2 %.10f (dev from 20, 10: %.1e); U_ref %.6f > 0 (dS, '
        'l/a = %.6f); m^2 l^2 = %s; FD %.1e' % (a ** 2, b ** 2, dev, Ur, math.sqrt(l2) / a,
                                               ', '.join('%.9f' % v for v in m2 * l2), fd))
    # (c) recorded: for Lambda <= 0 every term of dU/ds5 is positive, so there is no critical point at all
    neg = []
    for lam in (0.0, -1.0):
        T = terms('iii', lam=lam)
        neg.append(float(min(grad(T, s)[0] / size_g(T, s) for s in S[:2000])))
    say('    recorded (c): Lambda = 0, -1: min over 2000 points of (dU/ds5)/size = %s (> 0: no critical point)'
        % ', '.join('%.4f' % v for v in neg))
    say('    recorded (b) numerics valid (Newton 1e-12, closed form 1e-10, FD 1e-6): %s'
        % (res < TOL_NEWTON and dev < TOL_CLOSED and fd < TOL_FD))
    REC['labels']['R (iii)'] = 'NO MINKOWSKI VACUUM' if np.min(vals[:, 0]) > 0 else 'MINKOWSKI VACUUM FOUND'
    REC['labels']['S (iii) dS point'] = 'UNSTABLE' if np.any(m2 < 0) else 'STABLE'
    REC['tests']['F3'] = dict(min_dV=float(np.min(vals[:, 0])), max_dV=float(np.max(vals[:, 0])),
                              dS_point=dict(a2=a ** 2, b2=b ** 2, dev=dev, U_ref=Ur, m2l2=list(m2 * l2), fd_rel=fd,
                                            newton_res=res), no_crit_negative_lambda=neg)
    return ok


# ----------------------------------------------------------------------------------------------------------------
# F4 fermions: the Killing sector (ambient constant spinors of R^6 x R^4) tensor C^2, 64 x 64
# ----------------------------------------------------------------------------------------------------------------
SX = np.array([[0, 1], [1, 0]], complex); SY = np.array([[0, -1j], [1j, 0]], complex)
SZ = np.array([[1, 0], [0, -1]], complex); I2 = np.eye(2, dtype=complex)


def kron_list(ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def cl_euclid(n):                     # as in ndk_run.py: 5 Pauli factors, generators Hermitian, square +1
    k = n // 2
    G = []
    for i in range(k):
        pre = [SZ] * i; post = [I2] * (k - i - 1)
        G.append(kron_list(pre + [SX] + post)); G.append(kron_list(pre + [SY] + post))
    return G


def prod(ms):
    out = np.eye(ms[0].shape[0], dtype=complex)
    for m in ms:
        out = out @ m
    return out


G10 = cl_euclid(10)
G6 = prod(G10[0:6]); G4 = prod(G10[6:10]); OMEGA = prod(G10)
I32 = np.eye(32, dtype=complex)
# Killing signs: s5 = eigenvalue of -i G6 (+1 <-> G6 = +i <-> the 4, ndk convention); s3 = eigenvalue of G4 (+1 <-> (2,1))
PS_NAMES = {(1, 1): '(4,2,1)', (1, -1): '(4,1,2)', (-1, 1): '(4bar,2,1)', (-1, -1): '(4bar,1,2)'}
GINT = np.kron(I32, SZ)
P_TWIST = np.kron((I32 + (-1j) * OMEGA) / 2, I2)       # eps = -i: the twisted Z2 acts as eps*omega on the ambient label


def P6(s5):
    return (I32 + s5 * (-1j) * G6) / 2


def P4(s3):
    return (I32 + s3 * G4) / 2


def dirac_model(a, b, c5, c3, c8=0.0):
    D5 = -(5.0 / (2 * a)) * (-1j * G6)
    D3 = -(3.0 / (2 * b)) * G4
    return np.kron(D5 + c5 * I32, SX) + np.kron(D3 + c3 * I32, SY) + c8 * GINT


def kernel(M):
    w, V = np.linalg.eigh(M)
    return V[:, np.abs(w) < TOL_ZERO], w


def sector_counts(K, extra=None):
    """Multiplicities of (PS sector, Gamma_int = +-1) on the kernel K (optionally times a commuting projector)."""
    PK = K @ K.conj().T
    if extra is not None:
        PK = PK @ extra
    out = {}
    for (s5, s3), nm in PS_NAMES.items():
        for g in (1, -1):
            P = np.kron(P6(s5) @ P4(s3), (I2 + g * SZ) / 2)
            out['%s %s' % (nm, 'L' if g == 1 else 'R')] = float(np.trace(PK @ P).real)
    return out


@guarded('F4 fermions: the 64 x 64 Killing-sector model with flux Pauli couplings (a = sqrt2, b = 1)')
def F4():
    ok = True
    a, b = math.sqrt(2.0), 1.0
    t5, t3 = 5 / (2 * a), 3 / (2 * b)
    # model checks: M Hermitian, anticommutes with Gamma_int (c8 = 0), M^2 = (D5+c5)^2 + (D3+c3)^2
    M = dirac_model(a, b, 0.3, -0.7)
    herm = float(np.max(np.abs(M - M.conj().T)))
    anti = float(np.max(np.abs(M @ GINT + GINT @ M)))
    D5 = -(5.0 / (2 * a)) * (-1j * G6); D3 = -(3.0 / (2 * b)) * G4
    sq = float(np.max(np.abs(M @ M - np.kron((D5 + 0.3 * I32) @ (D5 + 0.3 * I32) + (D3 - 0.7 * I32) @ (D3 - 0.7 * I32), I2))))
    comm = float(np.max(np.abs(OMEGA - G6 @ G4)))
    ok &= check('model: M Hermitian, {M, Gamma_int} = 0, M^2 = (D5+c5)^2 + (D3+c3)^2, omega = G6 G4',
                max(herm, anti, sq, comm) < 1e-12, 'residuals %.1e %.1e %.1e %.1e' % (herm, anti, sq, comm))
    # (i) the 41 x 41 grid (range +-2 x the tuned values, so the tuned points are grid nodes)
    C5 = np.linspace(-2 * t5, 2 * t5, 41); C3 = np.linspace(-2 * t3, 2 * t3, 41)
    dims = np.zeros((41, 41), int); gap = float('inf')
    for i, c5 in enumerate(C5):
        for j, c3 in enumerate(C3):
            w = np.linalg.eigvalsh(dirac_model(a, b, c5, c3))
            nz = np.abs(w) < TOL_ZERO
            dims[i, j] = int(nz.sum())
            if (~nz).any():
                gap = min(gap, float(np.min(np.abs(w[~nz]))))
    where = [(int(i), int(j), int(dims[i, j])) for i, j in zip(*np.nonzero(dims))]
    say('    grid: zero modes at nodes %s; smallest non-zero |eigenvalue| on the grid %.4f' % (where, gap))
    expected = sorted([(10, 10, 16), (10, 30, 16), (30, 10, 16), (30, 30, 16)])
    ok &= check('(i) zero modes only at the four tuned nodes (c5, c3) = (5 s5/2a, 3 s3/2b), each 16-dimensional',
                sorted(where) == expected, 'nodes %s' % where)
    # (ii) at each tuned point: PS content and Gamma_int signature; the twisted-quotient projection
    tuned = {}
    vectorlike = True; both_halves = False
    for s5 in (1, -1):
        for s3 in (1, -1):
            K, w = kernel(dirac_model(a, b, s5 * t5, s3 * t3))
            cnt = sector_counts(K)
            nz = {k: round(v, 10) for k, v in cnt.items() if abs(v) > 1e-8}
            integral = all(abs(v - round(v)) < 1e-8 for v in cnt.values())
            sig = np.linalg.eigvalsh(K.conj().T @ GINT @ K) if K.shape[1] else np.array([])
            npos, nneg = int(np.sum(sig > 0.5)), int(np.sum(sig < -0.5))
            index = {nm: cnt['%s L' % nm] - cnt['%s R' % nm] for nm in PS_NAMES.values()}
            vectorlike &= all(abs(v) < 1e-8 for v in index.values()) and integral
            present = {nm for nm in PS_NAMES.values() if cnt['%s L' % nm] + cnt['%s R' % nm] > 0.5}
            both_halves |= ('(4,2,1)' in present and '(4bar,1,2)' in present)
            tw = sector_counts(K, P_TWIST)
            twnz = {k: round(v, 10) for k, v in tw.items() if abs(v) > 1e-8}
            tuned['(%+d,%+d)' % (s5, s3)] = dict(dim=int(K.shape[1]), content=nz, gamma_int=(npos, nneg),
                                                  index=index, twisted=twnz)
            say('    tuned (s5,s3) = (%+d,%+d), (c5,c3) = (%+.4f,%+.4f): kernel %d; content %s; Gamma_int (+,-) = '
                '(%d,%d); per-sector index %s; on the twisted quotient: %s'
                % (s5, s3, s5 * t5, s3 * t3, K.shape[1], nz, npos, nneg,
                   {k: round(v, 10) for k, v in index.items() if abs(v) > 1e-12} or 0, twnz or 'none'))
    single = all(len({k.rsplit(' ', 1)[0] for k in v['content']}) == 1 and v['gamma_int'] == (8, 8)
                 for v in tuned.values())
    ok &= check('(ii) each tuned kernel is one Pati-Salam sector with Gamma_int signature (8,8): vectorlike, index 0',
                single and vectorlike)
    ok &= check('(ii) no tuned point carries both halves of a family, (4,2,1) and (4bar,1,2)', not both_halves)
    # also over the grid: every kernel vectorlike, never both halves
    grid_vec = True; grid_both = False
    for i, j, _ in where:
        K, w = kernel(dirac_model(a, b, C5[i], C3[j]))
        cnt = sector_counts(K)
        grid_vec &= all(abs(cnt['%s L' % nm] - cnt['%s R' % nm]) < 1e-8 for nm in PS_NAMES.values())
        pres = {nm for nm in PS_NAMES.values() if cnt['%s L' % nm] + cnt['%s R' % nm] > 0.5}
        grid_both |= ('(4,2,1)' in pres and '(4bar,1,2)' in pres)
    ok &= check('(ii) every kernel on the grid is vectorlike and none has both halves', grid_vec and not grid_both)
    # (iii) c8 != 0 lifts everything
    c8 = 0.37
    m8 = min(float(np.min(np.abs(np.linalg.eigvalsh(dirac_model(a, b, s5 * t5, s3 * t3, c8)))))
             for s5 in (1, -1) for s3 in (1, -1))
    m8g = min(float(np.min(np.abs(np.linalg.eigvalsh(dirac_model(a, b, c5, c3, c8)))))
              for c5 in C5[::4] for c3 in C3[::4])
    ok &= check('(iii) with c8 = %.2f there are no zero modes (min |eigenvalue| = |c8| at the tuned points)' % c8,
                abs(m8 - c8) < 1e-12 and m8g >= c8 - 1e-12, 'min at tuned %.12f, on the 11 x 11 subgrid %.6f' % (m8, m8g))
    # (iv) recorded: the index from A-hat
    say('    recorded (iv): S^5 x S^3 is stably parallelisable (trivial normal bundle in R^6 x R^4), so p1 = p2 = 0, '
        'A-hat_2 = (7 p1^2 - 4 p2)/5760 = 0 and the index of the Dirac operator plus any zeroth-order (flux) term '
        'is 0; the equivariant index vanishes as well (Atiyah-Hirzebruch, the isometries act non-trivially)')
    REC['labels']['C'] = ('NO CHIRAL ZERO MODES' if (vectorlike and grid_vec and not (both_halves or grid_both))
                          else 'CHIRAL')
    REC['tests']['F4'] = dict(a=a, b=b, tuned_values=(t5, t3), grid_nodes=where, grid_gap=gap, tuned=tuned,
                              c8=c8, c8_min=m8, c8_min_grid=m8g, model_residuals=(herm, anti, sq, comm))
    return ok


# ----------------------------------------------------------------------------------------------------------------
# F5 the Higgs: branching and the physical-mode count
# ----------------------------------------------------------------------------------------------------------------
def rot(n, i, j):
    X = np.zeros((n, n)); X[i, j] = -1.0; X[j, i] = 1.0
    return X


def form_rep(n, p, X):                # as in ndk_run.py
    idx = list(itertools.combinations(range(n), p)); pos = {I: k for k, I in enumerate(idx)}
    R = np.zeros((len(idx), len(idx)))
    for k, I in enumerate(idx):
        for slot in range(p):
            a = I[slot]
            for b in range(n):
                if X[b, a] == 0:
                    continue
                J = list(I); J[slot] = b
                if len(set(J)) < p:
                    continue
                perm = np.argsort(J); sgn = np.linalg.det(np.eye(p)[perm])
                R[pos[tuple(sorted(J))], k] += X[b, a] * sgn
    return R, idx


def hodge(n, p):                      # as in ndk_run.py
    idx = list(itertools.combinations(range(n), p)); comp = list(itertools.combinations(range(n), n - p))
    pos = {I: k for k, I in enumerate(comp)}
    H = np.zeros((len(comp), len(idx)))
    for k, I in enumerate(idx):
        Jc = tuple(sorted(set(range(n)) - set(I)))
        sgn = np.linalg.det(np.eye(n)[list(I) + list(Jc)])
        H[pos[Jc], k] = sgn
    return H


def eig_space(M, val, tol=1e-8):
    w, V = np.linalg.eig(M)
    idx = np.abs(w - val) < tol
    if not idx.any():
        return np.zeros((M.shape[0], 0), complex)
    Q, _ = np.linalg.qr(V[:, idx])
    return Q


def restricted_casimir(gens, V):
    C = -sum(R @ R for R in gens)
    Cr = V.conj().T @ C @ V if V is not None else C
    return np.round(np.sort(np.linalg.eigvals(Cr).real), 8)


@guarded('F5 the Higgs: branching, and the physical-mode count of the flux potentials')
def F5():
    ok = True
    g5_on = lambda n, p: [form_rep(n, p, rot(n, i, j))[0] for i in range(5) for j in range(i + 1, 5)]
    g3_on = lambda n, p: [form_rep(n, p, rot(n, i, j))[0] for i in range(3) for j in range(i + 1, 3)]
    # reference Casimirs of Lambda^p R^5 under so(5) and Lambda^q R^3 under so(3)
    cas5 = {0: 0.0}
    for p in range(1, 6):
        ev = restricted_casimir(g5_on(5, p), None)
        cas5[p] = float(ev[0]) if np.allclose(ev, ev[0]) else None
    cas3 = {0: 0.0}
    for q in range(1, 4):
        ev = restricted_casimir(g3_on(3, q), None)
        cas3[q] = float(ev[0]) if np.allclose(ev, ev[0]) else None
    dim5 = {p: math.comb(5, p) for p in range(6)}; dim3 = {q: math.comb(3, q) for q in range(4)}
    say('    so(5) Casimirs of Lambda^p R^5: %s; so(3) of Lambda^q R^3: %s' % (cas5, cas3))
    # (i) the 10 of su(4): self-dual 3-forms on R^6, restricted to so(5) (rotations of axes 0..4)
    V10 = eig_space(hodge(6, 3).astype(complex), 1j)
    ev10 = restricted_casimir(g5_on(6, 3), V10)
    ok &= check('(i) 10 of su(4) restricted to so(5) = Lambda^2 R^5 (Casimir %.1f), dim 10' % cas5[2],
                V10.shape[1] == 10 and np.allclose(ev10, cas5[2]), 'Casimirs %s' % sorted(set(ev10)))
    # (ii) (3,1) and (1,3): the two Hodge eigenspaces of Lambda^2 R^4, restricted to so(3) (rotations of axes 0..2)
    H4 = hodge(4, 2).astype(complex)
    Vp = eig_space(H4, 1.0); Vm = eig_space(H4, -1.0)
    evp = restricted_casimir(g3_on(4, 2), Vp); evm = restricted_casimir(g3_on(4, 2), Vm)
    ok &= check('(ii) each of (3,1), (1,3) restricted to so(3) = 3 (Casimir 2)',
                Vp.shape[1] == 3 and Vm.shape[1] == 3 and np.allclose(evp, 2) and np.allclose(evm, 2),
                'self-dual %s, anti-self-dual %s' % (list(evp), list(evm)))
    # (iii) (2,2) = the vector of so(4), restricted to so(3)
    ev22 = restricted_casimir([rot(4, i, j) for i in range(3) for j in range(i + 1, 3)], None)
    ok &= check('(iii) (2,2) restricted to so(3) = 1 + 3', list(ev22) == [0.0, 2.0, 2.0, 2.0], str(list(ev22)))

    # recorded (after the freeze): the physical-mode count by Frobenius reciprocity and the Hodge decomposition.
    # multiplicity of R6 (x) R4 in Omega^k(S^5 x S^3) = sum_{p+q=k} m5(p; R6) m3(q; R4), with m5(p) = mult of
    # Lambda^p R^5 in R6|so(5) and m3(q) = mult of Lambda^q R^3 in R4|so(3); co-exact k-forms (the physical scalars
    # of a k-form potential with k internal legs) by coexact_k = Omega_k - coexact_{k-1} - H_k, H_k = 0 for non-trivial reps.
    def mult(ev, cas, dims, deg):
        out = {}
        for d in range(deg + 1):
            n = int(np.sum(np.abs(ev - cas[d]) < 1e-6)) if cas[d] is not None else 0
            out[d] = n // dims[d] if n % dims[d] == 0 else None
        return out
    ev1 = np.array([0.0])
    m5 = {'1': mult(ev1, cas5, dim5, 5), '10': mult(ev10, cas5, dim5, 5)}
    m3 = {'(1,3)': mult(evm, cas3, dim3, 3), '(3,1)': mult(evp, cas3, dim3, 3), '(2,2)': mult(ev22, cas3, dim3, 3)}
    counts = {}
    for R6, R4, pot in (('10', '(1,3)', 4), ('10', '(3,1)', 4), ('1', '(2,2)', 2)):
        om = [sum(m5[R6][p] * m3[R4][k - p] for p in range(6) if 0 <= k - p <= 3) for k in range(9)]
        co = []
        for k in range(9):
            co.append(om[k] - (co[k - 1] if k else 0))
        counts['(%s,%s)' % (R6, R4[1:-1])] = dict(potential='C%d' % pot, omega=om, coexact=co, physical=co[pot])
        say('    (%s,%s): Omega^k multiplicities %s; co-exact %s -> physical scalars from C%d: %d'
            % (R6, R4[1:-1], om, co, pot, co[pot]))
    consistent = all(c['coexact'][8] == 0 and min(c['coexact']) >= 0 for c in counts.values())
    say('    recorded: recursion consistent (co-exact 8-forms 0, no negative counts): %s' % consistent)
    REC['labels']['H'] = 'YES' if ok else 'NO'
    REC['tests']['F5'] = dict(cas5=cas5, cas3=cas3, ten=list(ev10), sd=list(evp), asd=list(evm), vec22=list(ev22),
                              m5=m5, m3=m3, counts=counts, recursion_consistent=consistent)
    return ok


startup()
res = {}
for part in (F0, F1, F2, F3, F4, F5):
    res[part.__name__] = part()

say('\n' + '=' * 100 + '\nVERDICT\n' + '=' * 100)
for k, v in REC['status'].items():
    say('  %-100s %s' % (k, v))
for k, v in REC['labels'].items():
    say('  label %-20s %s' % (k, v))
C = REC['labels'].get('C')
# 'R fixed near 1.32': only option (ii) fixes the ratio (at sqrt2); near = the ndk PASS band (|r/r_c - 1| <= 0.10)
ein = json.loads(NDK_JSON.read_text(encoding='utf-8'))['tests']['T1']['Ein (Einstein product)']
near = abs(ein['r'] / ein['r_c'] - 1) <= 0.10
say('  ratio fixed at sqrt2 (option (ii)): r = %.4f against the Kaluza-Klein 0.75, deviation %.3f -> near 1.32: %s'
    % (ein['r'], abs(ein['r'] / ein['r_c'] - 1), near))
if res['F0'] is not True or res['F4'] is None:
    overall = 'INCONCLUSIVE'
elif C == 'NO CHIRAL ZERO MODES':
    overall = 'NO CHIRAL MATTER'
elif (C == 'CHIRAL' and REC['labels'].get('R (ii)') == 'FIXED sqrt2' and near
      and REC['labels'].get('S (ii)') == 'STABLE'):
    overall = 'SURVIVES'
else:
    overall = 'INCONCLUSIVE'
say('  OVERALL: %s' % overall)
REC['verdict'] = overall
REC['seconds'] = round(time.time() - T0, 1)
(RESULTS / 'fsk_run.json').write_text(json.dumps(REC, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist')
                                                 else (float(o) if isinstance(o, np.floating) else str(o))),
                                      encoding='utf-8')
say('record written: fsk_run.json; %.0f s' % (time.time() - T0))
