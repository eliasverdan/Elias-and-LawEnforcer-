"""hyb_run.py -- the frozen protocol RESULTS_2026-09-27_hybrid_kk_finite.md (frozen at creation on 27 Sep 2026,
prefix sha256 89c7f9ee...f8bf): Kaluza-Klein force fields on finite matter.

H0 control (Test M's central trajectory); G the gauge coupling (stereographic spin connection, Killing spinors, the
Kosmann representation, T_vec/T_fund); C chirality and anomalies; Y the Yukawa channels (Cl(8) bilinears, the coupling
table, the scalar bilinears of the family on N, the nu^c nu^c pair); L light Higgs fields (Laplacian and Casimirs,
branching spectra of functions and co-exact 3-forms, the data ratio on three trajectories).
"""
import sys, pathlib, hashlib, json, time, math, itertools, traceback
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np

ROOT = HERE.parent
RESULTS = ROOT / 'results'
PROTO = ROOT / 'RESULTS_2026-09-27_hybrid_kk_finite.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '89c7f9ee7631688a57a919035bd9a89d6ad223a23b665f23c029b9ac359df8bf'
ENGINE_HASHES = {
    'pt_engine.py': '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777',
    'pl_common.py': 'd3e794ce46bf3b920f6d3d2dbb8b891ccca57f5fdb1ef1b2c3b527a592e27c3e',
    'jl_common.py': '125ebbf0065c57283b935c1b1613e6a5cdab6dbb6f788fd99631cb7404654a69',
    'mp_common.py': '9b357228fe8521b7fd066431e2d898de19f60b84f6a6e32d402fcdead0acc5f0',
}
REC = dict(tests={}, status={}, labels={})
T0 = time.time()
RNG = np.random.default_rng(20260927)
TOL_FD, TOL_LAP, TOL_ALG, TOL_FIT = 1e-7, 1e-5, 1e-10, 1e-10
H1, H2 = 1e-5, 1e-4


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
    ok = True
    for name, exp in ENGINE_HASHES.items():
        s = sha_file(HERE / name)
        say('%s sha256 = %s -> %s' % (name, s, 'PASS' if s == exp else 'FAIL'))
        ok = ok and s == exp
    if not ok:
        sys.exit(3)
    say('source_sha256 hyb_run.py =', sha_file(__file__))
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
# Clifford helpers (as in ndk_run.py)
# ----------------------------------------------------------------------------------------------------------------
SX = np.array([[0, 1], [1, 0]], complex); SY = np.array([[0, -1j], [1j, 0]], complex)
SZ = np.array([[1, 0], [0, -1]], complex); I2 = np.eye(2, dtype=complex)


def kron_list(ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def cl_euclid(n):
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


def eig_space(M, val, tol=1e-8):
    w, V = np.linalg.eig(M)
    idx = np.abs(w - val) < tol
    if not idx.any():
        return np.zeros((M.shape[0], 0), complex)
    Q, _ = np.linalg.qr(V[:, idx])
    return Q


def null_space(A, rtol=1e-10):
    u, s, vt = np.linalg.svd(A, full_matrices=True)
    r = int(np.sum(s > rtol * (s[0] if len(s) else 1.0)))
    return vt[r:].conj().T


def charge_conj(G, eta=1.0):
    """C with C G_m C^-1 = eta G_m^T for all m (column-major vec)."""
    d = G[0].shape[0]
    rows = [np.kron(g.T, np.eye(d)) - eta * np.kron(np.eye(d), g.T) for g in G]
    N = null_space(np.vstack(rows))
    if N.shape[1] != 1:
        raise RuntimeError('charge conjugation: null space dimension %d' % N.shape[1])
    C = N[:, 0].reshape(d, d, order='F')
    return C / np.max(np.abs(C))


def rot(n, i, j):
    X = np.zeros((n, n)); X[i, j] = -1.0; X[j, i] = 1.0
    return X


# ----------------------------------------------------------------------------------------------------------------
# Spheres in stereographic coordinates: metric Omega^2 delta, Omega = 2a/(1+|u|^2); ambient X from the north pole
# ----------------------------------------------------------------------------------------------------------------
def gammas(n):
    if n == 5:
        g = cl_euclid(4)
        return g + [prod(g)]                 # gamma_5 = g1 g2 g3 g4: Hermitian, square +1, anticommuting
    if n == 3:
        return [SX, SY, SZ]
    raise ValueError(n)


def Omega(u, a):
    return 2.0 * a / (1.0 + u @ u)


def ambient(u, a):
    r2 = u @ u
    return np.concatenate([2 * a * u, [a * (r2 - 1.0)]]) / (1.0 + r2)


def conn(u, G):
    """A_k(u) = 1/4 sum_j [g_k, g_j] d_j phi, phi = ln Omega (the spin connection in the frame e_i = Omega^-1 d_i)."""
    dp = -2.0 * u / (1.0 + u @ u)
    n = len(G)
    return [0.25 * sum((G[k] @ G[j] - G[j] @ G[k]) * dp[j] for j in range(n)) for k in range(n)]


def kmat(u, G, s):
    """M_s(u) = (1+|u|^2)^(-1/2) (1 + s i u.gamma): its columns are the Killing spinors psi_s(u; e_alpha)."""
    d = G[0].shape[0]
    return (np.eye(d) + 1j * s * sum(u[k] * G[k] for k in range(len(G)))) / math.sqrt(1.0 + u @ u)


def dfd(fun, u, k, h=H1):
    e = np.zeros_like(u); e[k] = h
    return (fun(u + e) - fun(u - e)) / (2 * h)


def kvec(u, A, B):
    """Components K^k(u) of E_AB = X_A d_B - X_B d_A (A < B); B = n is the (n+1)-th ambient axis."""
    n = len(u)
    if B < n:
        K = np.zeros(n); K[B] += u[A]; K[A] -= u[B]
        return K
    K = u[A] * u.copy()
    K[A] += 0.5 * (1.0 - u @ u)
    return K


def kosmann(u, a, G, s, A, B):
    """rho(u) = M_s(u)^-1 L_K M_s(u), L_K = K^k (d_k + A_k) + 1/4 sum_ij (nabla K)_ij g_i g_j (frame indices)."""
    n = len(G)
    M = kmat(u, G, s)
    Ak = conn(u, G)
    K = kvec(u, A, B)
    L = sum(K[k] * (dfd(lambda v: kmat(v, G, s), u, k) + Ak[k] @ M) for k in range(n))
    Kl = lambda v: Omega(v, a) ** 2 * kvec(v, A, B)            # lowered coordinate components
    dK = np.array([dfd(Kl, u, i) for i in range(n)])          # dK[i, j] = d_i K_j
    nab = 0.5 * (dK - dK.T) / Omega(u, a) ** 2                # frame components of nabla K (antisymmetric)
    L = L + 0.25 * sum(nab[i, j] * G[i] @ G[j] @ M for i in range(n) for j in range(n))
    return np.linalg.solve(M, L)


def gens_list(n):
    return [(A, B) for A in range(n + 1) for B in range(A + 1, n + 1)]


def rho_expected(G, s, A, B):
    n = len(G)
    if B < n:
        return 0.5 * G[A] @ G[B]
    return 0.5j * s * G[A]


def struct(rho, A, B, C, D):
    """rho([E_AB, E_CD]) = d_BC rho(E_AD) + d_AD rho(E_BC) - d_BD rho(E_AC) - d_AC rho(E_BD)."""
    def r(X, Y):
        if X == Y:
            return 0.0
        return rho[(X, Y)] if X < Y else -rho[(Y, X)]
    return (B == C) * r(A, D) + (A == D) * r(B, C) - (B == D) * r(A, C) - (A == C) * r(B, D)


SPH = {}          # n -> dict(G, a, rho={s: {(A,B): matrix}}, L={s: scalar}, cartan={s: scalar})


# ----------------------------------------------------------------------------------------------------------------
# H0 control and the engine trajectories
# ----------------------------------------------------------------------------------------------------------------
TRAJ = {}


def solve_traj(content, n, kw):
    import mp_common as M
    E, J = M.E, M.J
    u0, Mt0 = M.content_guess(content, say)
    state = dict(u=np.array(u0, float), Mt=Mt0, s=None)
    with J.swap_content(M.CONTENTS[content]):
        s = M.q_at(n, kw, state, (np.array(u0, float), Mt0))
    return s, E


def solve_scale(tr, E, which, c, MPLR):
    from scipy.optimize import brentq
    idx = {'g4': 0, 'gL': 1}[which]
    lo, hi = tr.tm + 1e-6, tr.t_start - 1e-6
    f = lambda t: E.ps_state(tr, t)[0][idx] - c * math.exp(t) / MPLR
    if f(lo) * f(hi) > 0:
        return None
    return math.exp(brentq(f, lo, hi, xtol=1e-10))


@guarded('H0 control: Test M central trajectory')
def H0():
    s, E = solve_traj('LRT', 1.5583386, {})
    pt = s['point']; tr = pt['tr']
    TRAJ['central'] = (tr, E, pt)
    yk = pt['y_ktr']
    ok = check('Test M central reproduced (M_t, g4 and gL at k_tr to 1e-5)',
               abs(pt['Mt'] - 173.527657) < 1e-5 and abs(yk[0] - 0.471958) < 1e-5 and abs(yk[1] - 0.521331) < 1e-5,
               'M_t %.6f, M_h %.5f, (g4, gL, gR)(k_tr) = (%.6f, %.6f, %.6f)' % (pt['Mt'], pt['Mh'], yk[0], yk[1], yk[2]))
    REC['tests']['H0'] = dict(Mt=pt['Mt'], Mh=pt['Mh'], y_ktr=yk)
    return ok


# ----------------------------------------------------------------------------------------------------------------
# G the gauge coupling
# ----------------------------------------------------------------------------------------------------------------
@guarded('G the gauge coupling: spin connection, Killing spinors, Kosmann representation, T_vec/T_fund')
def G_test():
    ok = True
    out = {}
    for n, a in ((5, math.sqrt(2.0)), (3, 1.0)):
        G = gammas(n)
        d = G[0].shape[0]
        alg = max(np.max(np.abs(G[i] @ G[j] + G[j] @ G[i] - 2 * (i == j) * np.eye(d))) for i in range(n) for j in range(n))
        pts = [RNG.normal(size=n) * 0.8 for _ in range(12)]
        # (i) curvature of the connection
        curv = 0.0
        for u in pts[:6]:
            Ak = conn(u, G)
            for k in range(n):
                for l in range(n):
                    dA_l = dfd(lambda v: conn(v, G)[l], u, k)
                    dA_k = dfd(lambda v: conn(v, G)[k], u, l)
                    R = dA_l - dA_k + Ak[k] @ Ak[l] - Ak[l] @ Ak[k]
                    Rexp = Omega(u, a) ** 2 / (4 * a * a) * (G[k] @ G[l] - G[l] @ G[k])
                    curv = max(curv, float(np.max(np.abs(R - Rexp))) / max(1e-300, float(np.max(np.abs(Rexp))) + 1e-12))
        # (ii) Killing equation
        kil = 0.0
        for s in (1, -1):
            for u in pts[:6]:
                M = kmat(u, G, s); Ak = conn(u, G)
                for k in range(n):
                    lhs = dfd(lambda v: kmat(v, G, s), u, k) + Ak[k] @ M
                    rhs = s * 0.5j / a * Omega(u, a) * G[k] @ M
                    kil = max(kil, float(np.max(np.abs(lhs - rhs)) / np.max(np.abs(rhs))))
        # (iii) Kosmann representation
        rho = {}; const = 0.0; dev_exp = 0.0
        for s in (1, -1):
            rho[s] = {}
            for (A, B) in gens_list(n):
                vals = [kosmann(u, a, G, s, A, B) for u in pts]
                mean = sum(vals) / len(vals)
                const = max(const, max(float(np.max(np.abs(v - mean))) for v in vals))
                rho[s][(A, B)] = mean
                dev_exp = max(dev_exp, float(np.max(np.abs(mean - rho_expected(G, s, A, B)))))
        clos = 0.0
        for s in (1, -1):
            gl = gens_list(n)
            for (A, B) in gl:
                for (C, D) in gl:
                    lhs = rho[s][(A, B)] @ rho[s][(C, D)] - rho[s][(C, D)] @ rho[s][(A, B)]
                    clos = max(clos, float(np.max(np.abs(lhs - struct(rho[s], A, B, C, D)))))
        cas = {s: -sum(rho[s][g] @ rho[s][g] for g in gens_list(n)) for s in (1, -1)}
        cas_dev = max(float(np.max(np.abs(cas[s] - n * (n + 1) / 8.0 * np.eye(d)))) for s in (1, -1))
        planes = [(2 * k, 2 * k + 1) for k in range((n + 1) // 2)]
        cart = {s: prod([rho[s][p] for p in planes]) for s in (1, -1)}
        Lift = {}
        for s in (1, -1):
            X = sum(rho[s][p] for p in planes)
            w, V = np.linalg.eig(X)
            Lift[s] = V @ np.diag(np.exp(math.pi * w)) @ np.linalg.inv(V)
        cart_sc = {s: complex(cart[s][0, 0]) for s in (1, -1)}
        lift_sc = {s: complex(Lift[s][0, 0]) for s in (1, -1)}
        scal = max(max(float(np.max(np.abs(cart[s] - cart_sc[s] * np.eye(d)))),
                       float(np.max(np.abs(Lift[s] - lift_sc[s] * np.eye(d))))) for s in (1, -1))
        opp = abs(cart_sc[1] + cart_sc[-1]) < TOL_FD and abs(cart_sc[1]) > 0.1      # run 2: FD-derived -> TOL_FD
        say('    S^%d (a = %.4f, module dim %d; Clifford residual %.1e):' % (n, a, d, alg))
        say('      (i) curvature R_kl vs (Omega^2/4a^2)[g_k,g_l]: max rel dev %.2e' % curv)
        say('      (ii) Killing equation: max rel dev %.2e' % kil)
        say('      (iii) Kosmann rho constant over 12 points to %.2e; vs claim %.2e; closure %.2e; Casimir - n(n+1)/8 %.2e'
            % (const, dev_exp, clos, cas_dev))
        say('           Cartan products: s=+1: %s, s=-1: %s; lifts of -1: s=+1: %s, s=-1: %s (scalar to %.1e)'
            % (cart_sc[1], cart_sc[-1], lift_sc[1], lift_sc[-1], scal))
        ok &= check('S^%d: (i) curvature of S^n(a)' % n, curv < TOL_FD, '%.1e' % curv)
        ok &= check('S^%d: (ii) Killing spinors psi_s satisfy nabla psi = s(i/2a) Omega gamma psi' % n, kil < TOL_FD,
                    '%.1e' % kil)
        ok &= check('S^%d: (iii) Kosmann derivative preserves the Killing spinors; rho_s as claimed; so(%d) closure; '
                    'Casimir %.4f; Cartan products opposite' % (n, n + 1, n * (n + 1) / 8.0),
                    const < TOL_FD and dev_exp < TOL_FD and clos < TOL_FD and cas_dev < TOL_FD and opp and scal < TOL_FD,
                    'const %.1e, claim %.1e, closure %.1e, Casimir %.1e' % (const, dev_exp, clos, cas_dev))
        SPH[n] = dict(G=G, a=a, rho=rho, cart=cart_sc, lift=lift_sc)
        out['S%d' % n] = dict(curvature=curv, killing=kil, rho_const=const, rho_vs_claim=dev_exp, closure=clos,
                              casimir_dev=cas_dev, cartan={str(k): str(v) for k, v in cart_sc.items()},
                              lift={str(k): str(v) for k, v in lift_sc.items()})
    # (iv) T_vec / T_fund
    r6 = []
    for (A, B) in gens_list(5):
        Xv = rot(6, A, B)
        for s in (1, -1):
            r6.append(np.trace(Xv @ Xv).real / np.trace(SPH[5]['rho'][s][(A, B)] @ SPH[5]['rho'][s][(A, B)]).real)
    rho3 = SPH[3]['rho']
    def r3(s, pairs):
        return sum(c * rho3[s][p] for c, p in pairs)
    def v3(pairs):
        return sum(c * rot(4, *p) for c, p in pairs)
    SD = [[(1, (0, 1)), (1, (2, 3))], [(1, (0, 2)), (-1, (1, 3))], [(1, (0, 3)), (1, (1, 2))]]
    ASD = [[(1, (0, 1)), (-1, (2, 3))], [(1, (0, 2)), (1, (1, 3))], [(1, (0, 3)), (-1, (1, 2))]]
    acts = {}
    ratios2 = []
    for lab, basis in (('self-dual', SD), ('anti-self-dual', ASD)):
        for s in (1, -1):
            norms = [float(np.max(np.abs(r3(s, P)))) for P in basis]
            acts[(lab, s)] = max(norms) > 1e-9
            if acts[(lab, s)]:
                for P in basis:
                    ratios2.append(np.trace(v3(P) @ v3(P)).real / np.trace(r3(s, P) @ r3(s, P)).real)
    exclusive = all(acts[('self-dual', s)] != acts[('anti-self-dual', s)] for s in (1, -1)) and \
        acts[('self-dual', 1)] != acts[('self-dual', -1)]
    s21 = 1 if abs(SPH[3]['lift'][1] - 1) < 1e-9 else -1         # the (2,1): lift of -1 = +1 (ndk: G4 = +1)
    Lset = 'self-dual' if acts[('self-dual', s21)] else 'anti-self-dual'
    say('    (iv) T_vec/T_fund: su(4) %s; su(2) %s; each so(4) Weyl rep is acted on by exactly one of the two su(2): %s; '
        'su(2)_L := the %s set (acts on the (2,1), s3 = %+d)'
        % (sorted(set(np.round(r6, 12))), sorted(set(np.round(ratios2, 12))), exclusive, Lset, s21))
    # run 2: rho is obtained by finite differences, so rule 4's FD tolerance applies (run 1 applied TOL_ALG)
    ok &= check('(iv) T_vec/T_fund = 2 for su(4), su(2)_L and su(2)_R (charge universality)',
                max(abs(v - 2) for v in r6 + ratios2) < TOL_FD and exclusive and len(ratios2) == 6,
                'max |ratio - 2| = %.1e' % max(abs(v - 2) for v in r6 + ratios2))
    REC['tests']['G'] = dict(out, T_ratios_su4=sorted(set(np.round(r6, 12))), T_ratios_su2=sorted(set(np.round(ratios2, 12))),
                             su2_exclusive=exclusive, su2L_set=Lset, s_21=s21)
    SPH['su2'] = dict(SD=SD, ASD=ASD, Lset=Lset, s21=s21)
    return ok


# ----------------------------------------------------------------------------------------------------------------
# the family: sectors with lift_5 * lift_3 = +i; labels 4 <-> lift_5 = +i, (2,1) <-> lift_3 = +1 (ndk conventions)
# ----------------------------------------------------------------------------------------------------------------
def family_sectors():
    L5, L3 = SPH[5]['lift'], SPH[3]['lift']
    sec = []
    for s5 in (1, -1):
        for s3 in (1, -1):
            w = L5[s5] * L3[s3]
            name = ('(4' if abs(L5[s5] - 1j) < 1e-9 else '(4bar') + (',2,1)' if abs(L3[s3] - 1) < 1e-9 else ',1,2)')
            sec.append(dict(s5=s5, s3=s3, omega=w, name=name, family=abs(w - 1j) < 1e-9))
    return sec


def su2_mats(s3, which):
    su = SPH['su2']
    basis = su['SD'] if (which == 'L') == (su['Lset'] == 'self-dual') else su['ASD']
    rho3 = SPH[3]['rho'][s3]
    return [sum(c * rho3[p] for c, p in P) for P in basis]


def family_generators(sectors):
    """so(6), su(2)_L, su(2)_R generators on the direct sum of the given sectors (each 4 x 2)."""
    I4 = np.eye(4); gens = {'so6': [], 'L': [], 'R': []}
    for (A, B) in gens_list(5):
        gens['so6'].append(block_diag([np.kron(SPH[5]['rho'][sc['s5']][(A, B)], I2) for sc in sectors]))
    for which in ('L', 'R'):
        for k in range(3):
            gens[which].append(block_diag([np.kron(I4, su2_mats(sc['s3'], which)[k]) for sc in sectors]))
    return gens


def block_diag(ms):
    n = sum(m.shape[0] for m in ms)
    out = np.zeros((n, n), complex); i = 0
    for m in ms:
        k = m.shape[0]; out[i:i + k, i:i + k] = m; i += k
    return out


# ----------------------------------------------------------------------------------------------------------------
# C chirality and anomalies
# ----------------------------------------------------------------------------------------------------------------
@guarded('C chirality and anomalies of the family')
def C_test():
    ok = True
    secs = family_sectors()
    fam = [s for s in secs if s['family']]
    names = sorted(s['name'] for s in fam)
    say('    sectors: %s' % ['%s s5=%+d s3=%+d omega=%s%s' % (s['name'], s['s5'], s['s3'], s['omega'],
                                                             ' [family]' if s['family'] else '') for s in secs])
    ok &= check('content of the family (omega = +i) is (4,2,1) + (4bar,1,2)', names == ['(4,2,1)', '(4bar,1,2)'],
                str(names))
    gens = family_generators(fam)
    allg = gens['so6'] + gens['L'] + gens['R']
    def inv_forms(gl, d):
        rows = [np.kron(g.T, np.eye(d)) + np.kron(np.eye(d), g.T) for g in gl]      # vec(g^T B + B g) = 0
        return null_space(np.vstack(rows), rtol=TOL_FD).shape[1]                     # run 2: FD-derived generators
    nb = inv_forms(allg, 16)
    gens_all = family_generators(secs)
    nb_all = inv_forms(gens_all['so6'] + gens_all['L'] + gens_all['R'], 32)
    ok &= check('no invariant bilinear form on the family (complex, chiral); the full 16 + 16bar has one',
                nb == 0 and nb_all >= 1, 'family: %d, all four sectors: %d' % (nb, nb_all))
    T = [1j * g for g in gens['so6']]
    dmax = max(abs(np.trace(T[a] @ (T[b] @ T[c] + T[c] @ T[b]))) for a in range(15) for b in range(15) for c in range(15))
    one = [s for s in fam if s['name'] == '(4,2,1)']
    T1 = [1j * g for g in family_generators(one)['so6']]
    d1 = max(abs(np.trace(T1[a] @ (T1[b] @ T1[c] + T1[c] @ T1[b]))) for a in range(15) for b in range(15) for c in range(15))
    ok &= check('SU(4)^3 anomaly d_abc = 0 on the family (and non-zero on (4,2,1) alone)', dmax < TOL_FD and d1 > 0.1,
                'family %.1e, (4,2,1) alone %.4f' % (dmax, d1))
    dbl = {}
    for which in ('L', 'R'):
        C2 = -sum(g @ g for g in gens[which])
        nontriv = int(np.sum(np.abs(np.linalg.eigvalsh((C2 + C2.conj().T) / 2)) > TOL_FD))
        dbl[which] = nontriv // 2
    ok &= check('SU(2)_L and SU(2)_R doublets even (4 each): no global anomaly', dbl == {'L': 4, 'R': 4}, str(dbl))
    REC['tests']['C'] = dict(family=names, inv_forms_family=nb, inv_forms_all=nb_all, anomaly_family=float(dmax),
                             anomaly_421=float(d1), doublets=dbl)
    return ok


# ----------------------------------------------------------------------------------------------------------------
# Y the Yukawa channels
# ----------------------------------------------------------------------------------------------------------------
def bilinear_ranks(G, Vp, C):
    """For k = 0..8: ranks of Sym^2(S+) -> Lambda^k and Lambda^2(S+) -> Lambda^k under psi^T C G_[M] psi'."""
    n = len(G); d = Vp.shape[1]
    symb = [(i, j) for i in range(d) for j in range(i, d)]
    asyb = [(i, j) for i in range(d) for j in range(i + 1, d)]
    out = {}
    for k in range(n + 1):
        rows_s, rows_a = [], []
        for M in itertools.combinations(range(n), k):
            GM = prod([G[m] for m in M]) if k else np.eye(G[0].shape[0])
            b = Vp.T @ C @ GM @ Vp
            bs = 0.5 * (b + b.T); ba = 0.5 * (b - b.T)
            rows_s.append([bs[i, j] for i, j in symb]); rows_a.append([ba[i, j] for i, j in asyb])
        rs = np.linalg.matrix_rank(np.array(rows_s), tol=1e-9) if rows_s else 0
        ra = np.linalg.matrix_rank(np.array(rows_a), tol=1e-9) if rows_a else 0
        out[k] = (int(rs), int(ra))
    return out


def product_clifford():
    G5, G3 = SPH[5]['G'], SPH[3]['G']
    I4 = np.eye(4)
    Gam = [np.kron(np.kron(g, I2), SX) for g in G5] + [np.kron(np.kron(I4, t), SY) for t in G3]
    G9 = prod(Gam)
    return Gam, G9


def family_fields(u5, u3, vplus, sectors):
    """16 x 16 matrix: columns = the family Killing spinors (sector blocks of 4 x 2 basis vectors) at (u5, u3)."""
    G5, G3 = SPH[5]['G'], SPH[3]['G']
    cols = []
    for sc in sectors:
        M5 = kmat(u5, G5, sc['s5']); M3 = kmat(u3, G3, sc['s3'])
        for al in range(4):
            for be in range(2):
                cols.append(np.kron(np.kron(M5[:, al], M3[:, be]), vplus))
    return np.array(cols).T


@guarded('Y the Yukawa channels: Cl(8) bilinears, the coupling table, the family bilinears on N')
def Y_test():
    ok = True
    # (i) abstract Cl(8)
    G8 = cl_euclid(8)
    G9 = prod(G8)
    Vp = eig_space(G9, 1.0)
    C8 = charge_conj(G8, 1.0)
    cres = max(float(np.max(np.abs(C8 @ g @ np.linalg.inv(C8) - g.T))) for g in G8)
    ranks = bilinear_ranks(G8, Vp, C8)
    say('    Cl(8): Gamma_9^2 = 1 to %.1e, dim S+ = %d, C Gamma C^-1 = Gamma^T to %.1e, C symmetric: %s'
        % (float(np.max(np.abs(G9 @ G9 - np.eye(16)))), Vp.shape[1], cres, bool(np.allclose(C8, C8.T))))
    say('    ranks (Sym^2 S+ -> Lambda^k, Lambda^2 S+ -> Lambda^k): %s' % ranks)
    exp_r = {0: (1, 0), 1: (0, 0), 2: (0, 28), 3: (0, 0), 4: (35, 0), 5: (0, 0), 6: (0, 28), 7: (0, 0), 8: (1, 0)}
    ok &= check('(i) Sym^2 S+ = Lambda^0 + Lambda^4_+ (1 + 35), Lambda^2 S+ = Lambda^2 (28), odd k: nothing',
                ranks == exp_r and Vp.shape[1] == 8 and cres < TOL_ALG, str(ranks))
    # (ii) coupling table
    table = {'scalar Phi': 0}
    for p in range(1, 8):
        table['C_%d (F_%d)' % (p, p + 1)] = p + 1
    rows = {}
    for f, k in table.items():
        sy, an = ranks[k]
        rows[f] = 'symmetric (all Yukawas)' if sy else ('antisymmetric only (flavour-antisymmetric)' if an else 'none')
    rows['metric'] = 'none (no non-derivative coupling without an internal Dirac operator)'
    for f, v in rows.items():
        say('      %-12s %s' % (f, v))
    decoupled = rows['C_2 (F_3)'] == 'none' and rows['C_4 (F_5)'] == 'none'
    ok &= check('(ii) the stabilising fluxes\' potentials C_4 (F_5) and C_2 (F_3) have no Yukawa channel; C_3 and '
                'the scalar have the symmetric one', decoupled and rows['C_3 (F_4)'].startswith('symmetric')
                and rows['scalar Phi'].startswith('symmetric'))
    REC['labels']['Y'] = 'FLUX POTENTIALS DECOUPLED' if decoupled else 'FLUX POTENTIALS COUPLE'
    # (iii) the family's scalar bilinears on N
    Gam, G9p = product_clifford()
    sgn = G9p[0, 0].real
    g9res = float(np.max(np.abs(G9p - sgn * np.kron(np.eye(8), SZ))))
    vplus = np.array([1, 0], complex) if sgn > 0 else np.array([0, 1], complex)
    Cp = charge_conj(Gam, 1.0)
    secs = [s for s in family_sectors() if s['family']]
    a, b = SPH[5]['a'], SPH[3]['a']
    P = 200
    U5 = [RNG.normal(size=5) * 0.9 for _ in range(P)]; U3 = [RNG.normal(size=3) * 0.9 for _ in range(P)]
    data = []; design = []
    for u5, u3 in zip(U5, U3):
        F = family_fields(u5, u3, vplus, secs)
        B0 = F.T @ Cp @ F
        data.append(B0)
        X = ambient(u5, a) / a; Y = ambient(u3, b) / b
        design.append(np.concatenate([[1.0], X, Y, np.outer(X, Y).ravel()]))
    D = np.array(design); Bs = np.array(data)                       # (P, 16, 16)
    symres = float(np.max(np.abs(Bs - np.transpose(Bs, (0, 2, 1)))))
    coef, *_ = np.linalg.lstsq(D, Bs.reshape(P, -1), rcond=None)
    resid = float(np.max(np.abs(D @ coef - Bs.reshape(P, -1))) / np.max(np.abs(Bs)))
    coef = coef.reshape(35, 16, 16)
    c1 = float(np.max(np.abs(coef[0]))); cX = coef[1:7]; cY = coef[7:11]; cXY = float(np.max(np.abs(coef[11:])))
    same = np.zeros((16, 16), bool); same[:8, :8] = True; same[8:, 8:] = True
    X_cross = float(np.max(np.abs(cX[:, ~same]))); X_same = float(np.max(np.abs(cX[:, same])))
    Y_same = float(np.max(np.abs(cY[:, same]))); Y_cross = float(np.max(np.abs(cY[:, ~same])))
    # direct oddness at antipodal points u -> -u/|u|^2
    odd = 0.0
    for u5, u3 in list(zip(U5, U3))[:20]:
        F1 = family_fields(u5, u3, vplus, secs); F2 = family_fields(-u5 / (u5 @ u5), -u3 / (u3 @ u3), vplus, secs)
        B1 = F1.T @ Cp @ F1; B2 = F2.T @ Cp @ F2
        odd = max(odd, float(np.max(np.abs(B2 + B1)) / np.max(np.abs(B1))))
    say('    product Cl(8): Gamma_9 = %+d (1 x 1 x sigma_3) to %.1e; fits at %d points: residual %.1e; constant %.1e, '
        'X_A Y_B %.1e; X_A: same-sector %.3f, cross %.1e; Y_B: cross %.3f, same-sector %.1e; symmetric to %.1e; '
        'B(antipode) + B = %.1e' % (sgn, g9res, P, resid, c1, cXY, X_same, X_cross, Y_cross, Y_same, symres, odd))
    ok &= check('(iii) the scalar bilinears of the family are exactly the first harmonics: X_A (6,1,1) within sectors, '
                'Y_B (1,2,2) across; no constant, no X_A Y_B; odd',
                resid < TOL_FIT and c1 < 1e-9 and cXY < 1e-9 and X_cross < 1e-9 and Y_same < 1e-9 and X_same > 0.05
                and Y_cross > 0.05 and symres < 1e-9 and odd < 1e-9)
    # (iv) the nu^c nu^c pair: lepton (SU(3) singlet) of the 4bar sector, one SU(2)_R weight
    fb = [s for s in secs if s['name'] == '(4bar,1,2)'][0]
    rho5 = SPH[5]['rho'][fb['s5']]
    Jc = rho5[(0, 1)] + rho5[(2, 3)] + rho5[(4, 5)]
    w, V = np.linalg.eig(Jc)
    ext = int(np.argmax(np.abs(w.imag)))
    lep = V[:, ext] / np.linalg.norm(V[:, ext])
    T3R = su2_mats(fb['s3'], 'R')[0]
    w3, V3 = np.linalg.eig(T3R)
    res_nu = {}
    for kk in range(2):
        y = V3[:, kk] / np.linalg.norm(V3[:, kk])
        s0 = 0.0; s4 = 0.0
        for u5, u3 in list(zip(U5, U3))[:20]:
            psi = np.kron(np.kron(kmat(u5, SPH[5]['G'], fb['s5']) @ lep, kmat(u3, SPH[3]['G'], fb['s3']) @ y), vplus)
            nrm = float(np.vdot(psi, psi).real)
            s0 = max(s0, abs(psi @ Cp @ psi) / nrm)
            comps = [psi @ Cp @ prod([Gam[m] for m in M]) @ psi for M in itertools.combinations(range(8), 4)]
            s4 = max(s4, float(np.linalg.norm(comps)) / nrm)
        res_nu['T3R %s' % np.round(w3[kk], 6)] = (s0, s4)
    say('    nu^c: J-eigenvalue of the chosen 4bar weight %s; (scalar, 4-form) bilinears per SU(2)_R weight: %s'
        % (np.round(w[ext], 6), {k: ('%.1e' % v[0], '%.3f' % v[1]) for k, v in res_nu.items()}))
    ok &= check('(iv) the nu^c nu^c-type pairs have zero scalar bilinear and non-zero 4-form bilinear (the Majorana '
                'channel is Lambda^4_+ only)', abs(abs(w[ext].imag) - 1.5) < TOL_FD
                and all(v[0] < TOL_FD and v[1] > 0.1 for v in res_nu.values()))
    REC['tests']['Y'] = dict(ranks={str(k): v for k, v in ranks.items()}, table=rows, fit_residual=resid,
                             const=c1, XY=cXY, X_same=X_same, X_cross=X_cross, Y_cross=Y_cross, Y_same=Y_same,
                             odd=odd, nu=res_nu)
    return ok


# ----------------------------------------------------------------------------------------------------------------
# L light Higgs fields
# ----------------------------------------------------------------------------------------------------------------
def cas_so(lam):
    N = 2 * len(lam)
    return sum(l * (l + N - 2 * (i + 1)) for i, l in enumerate(lam))


def branch_so6(lam):
    """Gelfand-Tsetlin: SO(6) (l1, l2, l3) -> SO(5) (m1, m2): l1 >= m1 >= l2 >= m2 >= |l3|."""
    l1, l2, l3 = lam
    return [(m1, m2) for m1 in range(l2, l1 + 1) for m2 in range(abs(l3), l2 + 1)]


def branch_so4(lam):
    l1, l2 = lam
    return list(range(abs(l2), l1 + 1))


P5 = {0: (0, 0), 1: (1, 0), 2: (1, 1), 3: (1, 1), 4: (1, 0), 5: (0, 0)}
P3 = {0: 0, 1: 1, 2: 1, 3: 0}


def so6_name(lam):
    names = {(0, 0, 0): '1', (1, 0, 0): '6', (1, 1, 0): '15', (1, 1, 1): '10', (1, 1, -1): '10bar', (2, 0, 0): "20'",
             (2, 1, 0): '64', (2, 1, 1): '45', (2, 1, -1): '45bar', (2, 2, 0): "84", (3, 0, 0): '50'}
    return names.get(tuple(lam), str(tuple(lam)))


def so4_name(lam):
    jl, jr = (lam[0] + lam[1]) / 2, (lam[0] - lam[1]) / 2
    return '%d,%d' % (int(2 * jl + 1), int(2 * jr + 1))


def coexact(lam6, lam4, k):
    m5 = [sum(1 for m in branch_so6(lam6) if m == P5[p]) for p in range(6)]
    m3 = [sum(1 for m in branch_so4(lam4) if m == P3[q]) for q in range(4)]
    om = [sum(m5[p] * m3[kk - p] for p in range(6) if 0 <= kk - p <= 3) for kk in range(9)]
    triv = (tuple(lam6) == (0, 0, 0) and tuple(lam4) == (0, 0))
    H = [1 if triv and kk in (0, 3, 5, 8) else 0 for kk in range(9)]
    co = []
    for kk in range(9):
        co.append(om[kk] - (co[kk - 1] if kk else 0) - H[kk])
    return co[k], om, co


def irreps6(maxl=3):
    out = []
    for l1 in range(maxl + 1):
        for l2 in range(l1 + 1):
            for l3 in range(-l2, l2 + 1):
                out.append((l1, l2, l3))
    return out


def irreps4(maxl=3):
    return [(l1, l2) for l1 in range(maxl + 1) for l2 in range(-l1, l1 + 1)]


def spectrum(k, a, b):
    rows = []
    for l6 in irreps6():
        for l4 in irreps4():
            c, om, co = coexact(l6, l4, k)
            if c > 0 and not (k == 0 and l6 == (0, 0, 0) and l4 == (0, 0)):
                par = (-1) ** (sum(l6) + sum(l4))
                rows.append(dict(rep='(%s,%s)' % (so6_name(l6), so4_name(l4)), l6=l6, l4=l4, mult=c, parity=par,
                                 c6=cas_so(l6), c4=cas_so(l4), m2=cas_so(l6) / a ** 2 + cas_so(l4) / b ** 2))
    return sorted(rows, key=lambda r: r['m2'])


@guarded('L light Higgs fields: Laplacian and Casimirs, spectra, the data ratio, the labels')
def L_test():
    ok = True
    # (i) scalar Laplacian of the first harmonics by finite differences
    lap = 0.0
    for n, a in ((5, 1.3), (3, 0.9)):
        for _ in range(4):
            u = RNG.normal(size=n) * 0.7
            w = lambda v: Omega(v, a) ** (n - 2)
            for A in range(n + 1):
                f = lambda v: ambient(v, a)[A] / a
                acc = 0.0
                for kk in range(n):
                    e = np.zeros(n); e[kk] = H2
                    acc += (w(u + e / 2) * (f(u + e) - f(u)) - w(u - e / 2) * (f(u) - f(u - e))) / H2 ** 2
                lapf = acc / Omega(u, a) ** n
                lap = max(lap, abs(lapf + n / a ** 2 * f(u)) / (n / a ** 2))
    ok &= check('(i) Laplacian of X_A on S^5 and Y_B on S^3: eigenvalues 5/a^2 and 3/b^2', lap < TOL_LAP, '%.1e' % lap)
    # Casimirs from explicit matrices against the Gelfand-Tsetlin formula
    def form_rep(n, p, X):
        idx = list(itertools.combinations(range(n), p)); pos = {I: kk for kk, I in enumerate(idx)}
        R = np.zeros((len(idx), len(idx)))
        for kk, I in enumerate(idx):
            for slot in range(p):
                aa = I[slot]
                for bb in range(n):
                    if X[bb, aa] == 0:
                        continue
                    J = list(I); J[slot] = bb
                    if len(set(J)) < p:
                        continue
                    perm = np.argsort(J); sg = np.linalg.det(np.eye(p)[perm])
                    R[pos[tuple(sorted(J))], kk] += X[bb, aa] * sg
        return R
    def hodge(n, p):
        idx = list(itertools.combinations(range(n), p)); comp = list(itertools.combinations(range(n), n - p))
        pos = {I: kk for kk, I in enumerate(comp)}
        H = np.zeros((len(comp), len(idx)))
        for kk, I in enumerate(idx):
            Jc = tuple(sorted(set(range(n)) - set(I)))
            H[pos[Jc], kk] = np.linalg.det(np.eye(n)[list(I) + list(Jc)])
        return H
    def casv(gens, V=None):
        Cm = -sum(R @ R for R in gens)
        if V is not None:
            Cm = V.conj().T @ Cm @ V
        return sorted(set(np.round(np.linalg.eigvals(Cm).real, 8)))
    g6 = lambda p: [form_rep(6, p, rot(6, i, j)) for i in range(6) for j in range(i + 1, 6)]
    g4 = lambda p: [form_rep(4, p, rot(4, i, j)) for i in range(4) for j in range(i + 1, 4)]
    V10 = eig_space(hodge(6, 3).astype(complex), 1j)
    Vp = eig_space(hodge(4, 2).astype(complex), 1.0); Vm = eig_space(hodge(4, 2).astype(complex), -1.0)
    sym6 = []
    for i in range(6):
        for j in range(i + 1, 6):
            X = rot(6, i, j)
            basis = []
            for p in range(6):
                for q in range(p, 6):
                    E = np.zeros((6, 6)); E[p, q] = E[q, p] = 1.0; basis.append(E)
            Bm = np.array([bb.ravel() for bb in basis]).T
            sym6.append(np.array([np.linalg.lstsq(Bm, (X @ bb - bb @ X).ravel(), rcond=None)[0] for bb in basis]).T)
    got = {'6': casv(g6(1)), '15': casv(g6(2)), '10': casv(g6(3), V10), "1+20'": casv(sym6),
           '(2,2)': casv(g4(1)), '(3,1)/(1,3)': casv(g4(2), Vp) + casv(g4(2), Vm)}
    want = {'6': [cas_so((1, 0, 0))], '15': [cas_so((1, 1, 0))], '10': [cas_so((1, 1, 1))],
            "1+20'": [0.0, cas_so((2, 0, 0))], '(2,2)': [cas_so((1, 0))], '(3,1)/(1,3)': [cas_so((1, 1)), cas_so((1, -1))]}
    cas_ok = all(np.allclose(sorted(got[kk]), sorted(want[kk])) for kk in want)
    say('    Casimirs (explicit matrices): %s; Gelfand-Tsetlin: %s' % (got, want))
    # branching cross-check against explicit so(5)/so(3) restrictions
    def restr_cas(gens_full, keep, V=None):
        sub = [gens_full[kk] for kk in keep]
        Cm = -sum(R @ R for R in sub)
        if V is not None:
            Cm = V.conj().T @ Cm @ V
        return sorted(np.round(np.linalg.eigvals(Cm).real, 8))
    keep6 = [kk for kk, (i, j) in enumerate([(i, j) for i in range(6) for j in range(i + 1, 6)]) if j < 5]
    keep4 = [kk for kk, (i, j) in enumerate([(i, j) for i in range(4) for j in range(i + 1, 4)]) if j < 3]
    def gt_multiset5(lam):
        out = []
        for m in branch_so6(lam):
            dim = {(0, 0): 1, (1, 0): 5, (1, 1): 10, (2, 0): 14, (2, 1): 35, (2, 2): 35}[m]
            out += [float(m[0] * (m[0] + 3) + m[1] * (m[1] + 1))] * dim
        return sorted(out)
    def gt_multiset3(lam):
        out = []
        for m in branch_so4(lam):
            out += [float(m * (m + 1))] * (2 * m + 1)
        return sorted(out)
    br = {'6': (restr_cas(g6(1), keep6), gt_multiset5((1, 0, 0))),
          '15': (restr_cas(g6(2), keep6), gt_multiset5((1, 1, 0))),
          '10': (restr_cas(g6(3), keep6, V10), gt_multiset5((1, 1, 1))),
          '(2,2)': (restr_cas(g4(1), keep4), gt_multiset3((1, 0))),
          '(1,3)': (restr_cas(g4(2), keep4, Vm), gt_multiset3((1, -1)))}
    br_ok = all(np.allclose(x, y) for x, y in br.values())
    c1013 = coexact((1, 1, 1), (1, -1), 4); c122 = coexact((0, 0, 0), (1, 0), 2)
    rec_ok = (c1013[1] == [0, 0, 0, 1, 2, 1, 0, 0, 0] and c1013[2] == [0, 0, 0, 1, 1, 0, 0, 0, 0]
              and c122[1] == [1, 1, 1, 1, 0, 1, 1, 1, 1] and c122[2] == [1, 0, 1, 0, 0, 1, 0, 1, 0])
    ok &= check('(i) Casimirs, branchings and the Hodge recursion agree with explicit matrices and the flux test',
                cas_ok and br_ok and rec_ok, 'Casimirs %s, branchings %s, recursion %s' % (cas_ok, br_ok, rec_ok))
    # (iii) the data ratio on three trajectories
    import mp_common as M
    MPLR = M.E.MPL_RED
    ratios = {}
    runs = [('central (LRT, Test M)', None), ('composite (sibling)', ('composite', 1.46204, {})),
            ('LRT, one-loop PS gauge (W2)', ('LRT', 1.5500, dict(ps_gl=1)))]
    for lab, spec in runs:
        try:
            if spec is None:
                tr, E, pt = TRAJ['central']
            else:
                s2, E = solve_traj(*spec)
                tr, pt = s2['point']['tr'], s2['point']
            mu5 = solve_scale(tr, E, 'g4', math.sqrt(12.0), MPLR)
            mu3 = solve_scale(tr, E, 'gL', math.sqrt(8.0), MPLR)
            ratios[lab] = dict(mu5=mu5, mu3=mu3, ratio=mu3 / mu5, Mt=pt['Mt'], Mh=pt['Mh'])
            say('    %-30s M_t %.3f M_h %.3f: 1/R5 = %.4e, 1/R3 = %.4e GeV, a/b = R5/R3 = %.5f'
                % (lab, pt['Mt'], pt['Mh'], mu5, mu3, mu3 / mu5))
        except Exception as ex:
            say('    %s failed: %s' % (lab, ex))
            ratios[lab] = dict(error=str(ex))
    good = [v['ratio'] for v in ratios.values() if 'ratio' in v]
    crit = math.sqrt(5.0 / 3.0)
    # (ii) spectra at the central radii
    cen = ratios.get('central (LRT, Test M)', {})
    if 'ratio' in cen:
        a_, b_ = 1.0 / cen['mu5'], 1.0 / cen['mu3']
    else:
        a_, b_ = 1.3219, 1.0
    sp0 = spectrum(0, a_, b_); sp3 = spectrum(3, a_, b_)
    odd0 = [r for r in sp0 if r['parity'] < 0]; odd3 = [r for r in sp3 if r['parity'] < 0]
    GeV = lambda r: math.sqrt(r['m2']) if 'ratio' in cen else float('nan')
    say('    lowest odd modes of a scalar-channel field (functions), mass in GeV at the central radii:')
    for r in odd0[:6]:
        say('      %-12s mult %d  C6 %2d  C4 %2d  m = %.3e' % (r['rep'], r['mult'], r['c6'], r['c4'], GeV(r)))
    say('    lowest odd modes of C_3 (co-exact 3-forms):')
    for r in odd3[:8]:
        say('      %-12s mult %d  C6 %2d  C4 %2d  m = %.3e' % (r['rep'], r['mult'], r['c6'], r['c4'], GeV(r)))
    maj = [r for r in odd3 if r['l6'] in ((1, 1, 1), (1, 1, -1)) and r['l4'] in ((1, 1), (1, -1))]
    lightest3 = odd3[0] if odd3 else None
    maj_lightest = bool(maj) and lightest3 is not None and abs(maj[0]['m2'] - lightest3['m2']) < 1e-12 * lightest3['m2']
    lighter_than_maj = [r['rep'] for r in odd3 if maj and r['m2'] < maj[0]['m2'] * (1 - 1e-12)]
    bid = [r for r in odd0 if r['l6'] == (0, 0, 0) and r['l4'] == (1, 0)]
    trip = [r for r in odd0 if r['l6'] == (1, 0, 0) and r['l4'] == (0, 0)]
    say('    Majorana (10,1,3) in C_3: present %s, m = %.3e GeV; odd irreps below it: %s'
        % (bool(maj), GeV(maj[0]) if maj else float('nan'), lighter_than_maj))
    if bid and trip:
        say('    bidoublet (1,2,2): m^2 = 3/b^2; colour triplet (6,1,1): m^2 = 5/a^2; ratio m^2(6)/m^2(2,2) = %.4f at the '
            'central radii' % (trip[0]['m2'] / bid[0]['m2']))
    # (iv) labels
    if len(good) == 3 and REC['status'].get('H0 control: Test M central trajectory') == 'PASS':
        if all(r < 0.97 * crit for r in good):
            Lb = 'PASS'
        elif all(r > 1.03 * crit for r in good):
            Lb = 'FAIL'
        else:
            Lb = 'INCONCLUSIVE'
    else:
        Lb = 'INCONCLUSIVE'
    LM = 'PASS' if maj_lightest else 'FAIL'
    say('    data ratios %s against sqrt(5/3) = %.5f (band 0.97-1.03: %.5f-%.5f): deviations %s -> L-bidoublet %s'
        % (['%.5f' % r for r in good], crit, 0.97 * crit, 1.03 * crit, ['%+.2f %%' % (100 * (r / crit - 1)) for r in good],
           Lb))
    say('    L-Majorana: the (10,1,3) is the lightest odd irrep of C_3: %s -> %s' % (maj_lightest, LM))
    REC['labels']['L-bidoublet'] = Lb
    REC['labels']['L-Majorana'] = LM
    REC['tests']['L'] = dict(laplacian=lap, casimirs=got, branch=br, ratios=ratios, crit=crit,
                             spectrum0=[{k: v for k, v in r.items()} for r in odd0[:8]],
                             spectrum3=[{k: v for k, v in r.items()} for r in odd3[:10]],
                             majorana_mass=GeV(maj[0]) if maj else None, lighter_than_majorana=lighter_than_maj)
    return ok


startup()
res = {}
for part in (H0, G_test, C_test, Y_test, L_test):
    res[part.__name__] = part()

say('\n' + '=' * 100 + '\nVERDICT\n' + '=' * 100)
for k, v in REC['status'].items():
    say('  %-100s %s' % (k, v))
Gk = res['G_test'] is True
Ck = res['C_test'] is True
REC['labels']['G'] = 'PASS' if Gk else 'FAIL'
REC['labels']['C'] = 'PASS' if Ck else 'FAIL'
for k, v in REC['labels'].items():
    say('  label %-14s %s' % (k, v))
Lb, LM = REC['labels'].get('L-bidoublet'), REC['labels'].get('L-Majorana')
if not (Gk and Ck):
    overall = 'HYBRID INCONSISTENT'
elif LM == 'FAIL' or Lb == 'FAIL':
    overall = 'GEOMETRIC HIGGS OBSTRUCTED'
elif LM == 'PASS' and Lb == 'PASS':
    overall = 'HYBRID VIABLE'
else:
    overall = 'INCONCLUSIVE'
say('  OVERALL: %s' % overall)
REC['verdict'] = overall
REC['seconds'] = round(time.time() - T0, 1)
(RESULTS / 'hyb_run.json').write_text(json.dumps(REC, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist')
                                                 else (float(o) if isinstance(o, (np.floating,)) else str(o))),
                                      encoding='utf-8')
say('record written: hyb_run.json; %.0f s' % (time.time() - T0))
