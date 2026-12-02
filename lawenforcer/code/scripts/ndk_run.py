"""ndk_run.py -- the frozen protocol RESULTS_2026-09-27_null_direction_kk.md (frozen at creation on 27 Sep 2026,
prefix sha256 56160255...a517): Kaluza-Klein on the fibre's space of null directions, (S^5 x S^3)/Z2.

C0 controls (Test M's central trajectory), T1 gauge couplings (KK normalisation, the two natural radius choices, the
free ratio), T2 fermions (the Cl(10) module, the lift of -1, the twisted quotient), T3 Higgs representations
(so(5) and so(3) branching).
"""
import sys, pathlib, hashlib, json, time, math, itertools, traceback
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np

ROOT = HERE.parent
RESULTS = ROOT / 'results'
PROTO = ROOT / 'RESULTS_2026-09-27_null_direction_kk.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '56160255e22d40a6d0e8cc3fa90cca34c229e04e0ff4d3ec51a715c13798a517'
ENGINE_HASHES = {
    'pt_engine.py': '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777',
    'pl_common.py': 'd3e794ce46bf3b920f6d3d2dbb8b891ccca57f5fdb1ef1b2c3b527a592e27c3e',
    'jl_common.py': '125ebbf0065c57283b935c1b1613e6a5cdab6dbb6f788fd99631cb7404654a69',
    'mp_common.py': '9b357228fe8521b7fd066431e2d898de19f60b84f6a6e32d402fcdead0acc5f0',
}
W_EXP = (16.117, 17.774)
REC = dict(tests={}, status={})
T0 = time.time()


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
    say('source_sha256 ndk_run.py =', sha_file(__file__))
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
# Euclidean Cl(10) module (the majorant on V = R^6 + R^4): 5 Pauli factors, all generators square +1, Hermitian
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


G10 = cl_euclid(10)                       # indices 0..5: V_+ (R^6), 6..9: V_- (R^4)
OMEGA = prod(G10)
G6 = prod(G10[0:6]); G4 = prod(G10[6:10])


def spin_gen(i, j):
    return 0.5 * G10[i] @ G10[j]          # S_ij = 1/4 [G_i, G_j] for i != j


def rot(n, i, j):
    X = np.zeros((n, n)); X[i, j] = -1.0; X[j, i] = 1.0
    return X


# ----------------------------------------------------------------------------------------------------------------
# C0 and T1 (engine)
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


@guarded('C0 controls: Test M central trajectory')
def C0():
    s, E = solve_traj('LRT', 1.5583386, {})
    pt = s['point']; tr = pt['tr']
    TRAJ['LRT'] = (tr, E)
    yk = pt['y_ktr']
    ok = check('Test M central reproduced (M_t, g4 and gL at k_tr to 1e-5)',
               abs(pt['Mt'] - 173.527657) < 1e-5 and abs(yk[0] - 0.471958) < 1e-5 and abs(yk[1] - 0.521331) < 1e-5,
               'M_t %.6f, M_h %.5f, (g4, gL, gR)(k_tr) = (%.6f, %.6f, %.6f)' % (pt['Mt'], pt['Mh'], yk[0], yk[1], yk[2]))
    tm, ts = tr.tm, tr.t_start
    tt = np.linspace(tm + 1e-6, ts - 1e-6, 400)
    dev = max(abs(E.ps_state(tr, t)[0][1] - E.ps_state(tr, t)[0][2]) for t in tt)
    ok &= check('gL = gR along the trajectory (to 1e-9)', dev < 1e-9, 'max |gL - gR| = %.1e on [%.3e, %.3e] GeV'
                % (dev, math.exp(tm), math.exp(ts)))
    REC['tests']['C0'] = dict(Mt=pt['Mt'], Mh=pt['Mh'], y_ktr=yk, gLgR_dev=dev, mR=pt['mR'], Lambda=pt['Lambda'])
    return ok


def couplings(tr, E, mu):
    y = E.ps_state(tr, math.log(mu))[0]
    return float(y[0]), float(y[1]), float(y[2])


def solve_scale(tr, E, which, c, MPLR):
    """mu with g_which(mu) = c mu / Mbar_Pl on the trajectory's PS range."""
    from scipy.optimize import brentq
    idx = {'g4': 0, 'gL': 1}[which]
    lo, hi = tr.tm + 1e-6, tr.t_start - 1e-6
    f = lambda t: E.ps_state(tr, t)[0][idx] - c * math.exp(t) / MPLR
    if f(lo) * f(hi) > 0:
        return None
    t = brentq(f, lo, hi, xtol=1e-10)
    return math.exp(t)


def label_ratio(r, rc):
    d = abs(r / rc - 1.0)
    return ('PASS' if d <= 0.10 else ('FAIL' if d > 0.25 else 'INCONCLUSIVE')), d


@guarded('T1 gauge couplings: KK normalisation, the two natural radius choices, the free ratio')
def T1():
    ok = True
    out = {}
    # (i) sphere averages <g(K_ij, K_kl)> = 2 delta delta/(n+1): exact moments and a 1e6-point check
    rng = np.random.default_rng(20260927)
    for n in (5, 3):
        N = n + 1
        pairs = [(i, j) for i in range(N) for j in range(i + 1, N)]
        yy_exact = np.eye(N) / N
        def gram(yy):
            M = np.zeros((len(pairs), len(pairs)))
            for a, (i, j) in enumerate(pairs):
                for b, (k, l) in enumerate(pairs):
                    M[a, b] = (yy[i, k] * (j == l) - yy[i, l] * (j == k) - yy[j, k] * (i == l) + yy[j, l] * (i == k))
            return M
        Kex = gram(yy_exact)
        y = rng.normal(size=(1_000_000, N)); y /= np.linalg.norm(y, axis=1, keepdims=True)
        Kmc = gram(y.T @ y / len(y))
        ok &= check('S^%d: <g(K_ij,K_kl)> = 2 delta delta/%d exactly; Monte Carlo within 1e-3' % (n, N),
                    np.allclose(Kex, 2.0 / N * np.eye(len(pairs))) and np.max(np.abs(Kmc - Kex)) < 1e-3,
                    'MC max dev %.1e' % np.max(np.abs(Kmc - Kex)))
    # (ii) T_vec/T_fund on su(4), su(2)_L, su(2)_R from the Cl(10) module
    V6 = eig_space(G6, 1j)                 # 16-dim: 4 copies of the 4
    Vp = eig_space(G4, 1.0); Vm = eig_space(G4, -1.0)
    def S_of(X):                            # spinor image of the vector-rep generator X (so(10), 10x10)
        S = np.zeros((32, 32), complex)
        for i in range(10):
            for j in range(10):
                if X[i, j] != 0:
                    S += 0.25 * X[i, j] * G10[i] @ G10[j]
        return S
    X6 = rot(10, 0, 1)
    r6 = np.trace(X6 @ X6).real / (np.trace(V6.conj().T @ S_of(X6) @ S_of(X6) @ V6).real / (V6.shape[1] / 4))
    XL = rot(10, 6, 7) + rot(10, 8, 9); XR = rot(10, 6, 7) - rot(10, 8, 9)
    rs = []
    for Xs in (XL, XR):
        S = S_of(Xs)
        tp = np.trace(Vp.conj().T @ S @ S @ Vp).real / (Vp.shape[1] / 2)
        tm_ = np.trace(Vm.conj().T @ S @ S @ Vm).real / (Vm.shape[1] / 2)
        rs.append(np.trace(Xs @ Xs).real / (tp if abs(tp) > abs(tm_) else tm_))
    ok &= check('T_vec/T_fund = 2 on su(4), su(2)_L, su(2)_R', max(abs(v - 2.0) for v in [r6] + rs) < 1e-12,
                'ratios %.12f, %.12f, %.12f' % (r6, rs[0], rs[1]))
    # the canonical couplings g^2 = 2(n+1)/(Mbar R)^2 follow
    import mp_common as M
    MPLR = M.E.MPL_RED
    tr, E = TRAJ['LRT']
    res = {}
    for lab, c, rc in (('E (equal radii)', math.sqrt(8.0), 1.5), ('Ein (Einstein product)', 4.0, 0.75)):
        mu = solve_scale(tr, E, 'gL', c, MPLR)
        g4, gL, gR = couplings(tr, E, mu)
        r = (g4 / gL) ** 2
        verdict, d = label_ratio(r, rc)
        say('    %-24s mu_* = %.4e GeV (log10 %.3f): g4 = %.5f, gL = gR = %.5f, r = g4^2/gL^2 = %.4f against %.2f '
            '(deviation %.1f %%) -> %s' % (lab, mu, math.log10(mu), g4, gL, r, rc, 100 * d, verdict))
        res[lab] = dict(mu=mu, log10mu=math.log10(mu), g4=g4, gL=gL, gR=gR, r=r, r_c=rc, deviation=d, label=verdict,
                        in_window=W_EXP[0] <= math.log10(mu) <= W_EXP[1])
    # the free ratio
    mu5 = solve_scale(tr, E, 'g4', math.sqrt(12.0), MPLR)
    mu3 = solve_scale(tr, E, 'gL', math.sqrt(8.0), MPLR)
    ratio = mu3 / mu5
    say('    free ratio: mu5 = 1/R5 = %.4e GeV (log10 %.3f), mu3 = 1/R3 = %.4e GeV (log10 %.3f), R5/R3 = %.4f; '
        'both in W_exp: %s' % (mu5, math.log10(mu5), mu3, math.log10(mu3), ratio,
                              all(W_EXP[0] <= math.log10(m) <= W_EXP[1] for m in (mu5, mu3))))
    res['free'] = dict(mu5=mu5, mu3=mu3, R5_over_R3=ratio,
                       in_window=all(W_EXP[0] <= math.log10(m) <= W_EXP[1] for m in (mu5, mu3)))
    # variants (recorded): composite content (sibling), one-loop PS gauge running (W2)
    var = {}
    for vlab, content, n, kw in (('composite (sibling)', 'composite', 1.46204, {}),
                                 ('LRT, one-loop PS gauge (W2)', 'LRT', 1.5500, dict(ps_gl=1))):
        try:
            s2, E2 = solve_traj(content, n, kw)
            tr2 = s2['point']['tr']
            row = {}
            for lab, c, rc in (('E', math.sqrt(8.0), 1.5), ('Ein', 4.0, 0.75)):
                mu = solve_scale(tr2, E2, 'gL', c, MPLR)
                g4, gL, gR = couplings(tr2, E2, mu)
                row[lab] = dict(mu=mu, r=(g4 / gL) ** 2, r_c=rc, gLgR_rel=abs(gL - gR) / gL,
                                label=label_ratio((g4 / gL) ** 2, rc)[0])
            say('    variant %-28s M_h %.3f M_t %.3f; E: r = %.4f (%s); Ein: r = %.4f (%s); |gL-gR|/gL at mu_*(E) = %.2e'
                % (vlab, s2['point']['Mh'], s2['point']['Mt'], row['E']['r'], row['E']['label'], row['Ein']['r'],
                   row['Ein']['label'], row['E']['gLgR_rel']))
            var[vlab] = row
        except Exception as ex:
            say('    variant %s failed: %s' % (vlab, ex))
            var[vlab] = dict(error=str(ex))
    res['variants'] = var
    REC['tests']['T1'] = res
    return ok


# ----------------------------------------------------------------------------------------------------------------
# T2 fermions
# ----------------------------------------------------------------------------------------------------------------
@guarded('T2 fermions: the Cl(10) module, the lift of -1, the twisted quotient')
def T2():
    ok = True
    out = {}
    w2 = np.max(np.abs(OMEGA @ OMEGA + np.eye(32)))
    Vi = eig_space(OMEGA, 1j); Vmi = eig_space(OMEGA, -1j)
    ok &= check('(i) omega^2 = -1; +-i eigenspaces 16-dimensional', w2 < 1e-12 and Vi.shape[1] == 16 and Vmi.shape[1] == 16,
                '|omega^2 + 1| = %.1e, dims %d/%d' % (w2, Vi.shape[1], Vmi.shape[1]))
    joint = {}
    for lab, V in (('omega=+i', Vi), ('omega=-i', Vmi)):
        g6 = V.conj().T @ G6 @ V; g4 = V.conj().T @ G4 @ V
        comm = np.max(np.abs(g6 @ g4 - g4 @ g6))
        counts = {}
        for v4 in (1.0, -1.0):
            W = eig_space(g4, v4)
            if W.shape[1] == 0:
                continue
            ev = np.linalg.eigvals(W.conj().T @ g6 @ W)
            for v6, nm in ((1j, '+i'), (-1j, '-i')):
                counts['(G6 %s, G4 %+d)' % (nm, int(v4))] = int(np.sum(np.abs(ev - v6) < 1e-8))
        joint[lab] = counts
        say('    %s: %s (commutator %.1e)' % (lab, counts, comm))
    good = (joint['omega=+i'].get('(G6 +i, G4 +1)') == 8 and joint['omega=+i'].get('(G6 -i, G4 -1)') == 8
            and joint['omega=-i'].get('(G6 +i, G4 -1)') == 8 and joint['omega=-i'].get('(G6 -i, G4 +1)') == 8)
    ok &= check('(ii) omega=+i is the correlated pair (4,2,1)+(4bar,1,2) (8+8); omega=-i the anti-correlated pair', good)
    # (iii) the lifts of -1 in SO(10): s with s G_A = -G_A s for all A
    rows = []
    for A in range(10):
        # vec(s G + G s) = (G^T (x) 1 + 1 (x) G) vec(s)
        rows.append(np.kron(G10[A].T, np.eye(32)) + np.kron(np.eye(32), G10[A]))
    Mx = np.vstack(rows)
    u, sv, vt = np.linalg.svd(Mx, full_matrices=True)
    null = vt[np.sum(sv > 1e-10 * sv[0]):].conj().T
    s = null[:, 0].reshape(32, 32, order='F') if null.shape[1] == 1 else None
    prop = None
    if s is not None:
        c = np.trace(OMEGA.conj().T @ s) / 32
        prop = np.max(np.abs(s - c * OMEGA))
    ok &= check('(iii) the elements implementing -1 form a line spanned by omega; the Spin(10) lifts are +-omega, '
                'with square -1', null.shape[1] == 1 and prop is not None and prop < 1e-10,
                'null dimension %d, |s - c omega| = %s' % (null.shape[1], ('%.1e' % prop) if prop is not None else '-'))
    # (iv) the twisted invariant modes
    dims = {}
    for eps, nm in ((1, '+1'), (-1, '-1'), (1j, '+i'), (-1j, '-i')):
        Ms = eps * OMEGA
        dims[nm] = eig_space(Ms, 1.0).shape[1]
    same = eig_space(-1j * OMEGA, 1.0)
    overlap = np.linalg.norm(same - Vi @ (Vi.conj().T @ same)) if same.shape[1] else float('nan')
    ok &= check('(iv) invariant modes of eps*omega: none for eps = +-1, one 16 for eps = +-i (eps = -i: the omega=+i 16)',
                dims == {'+1': 0, '-1': 0, '+i': 16, '-i': 16} and overlap < 1e-10,
                'dims %s; overlap residual %.1e' % (dims, overlap))
    # (v) recorded: omega = omega6 omega4, central in Spin(6) and Spin(4)
    c6 = max(np.max(np.abs(G6 @ spin_gen(i, j) - spin_gen(i, j) @ G6)) for i in range(6) for j in range(i + 1, 6))
    c4 = max(np.max(np.abs(G4 @ spin_gen(i, j) - spin_gen(i, j) @ G4)) for i in range(6, 10) for j in range(i + 1, 10))
    say('    recorded (v): omega = G6 G4 to %.1e; G6 central in Spin(6) (%.1e), G4 central in Spin(4) (%.1e)'
        % (np.max(np.abs(OMEGA - G6 @ G4)), c6, c4))
    REC['tests']['T2'] = dict(joint=joint, lift_null_dim=int(null.shape[1]), twisted_dims=dims, central=(c6, c4))
    return ok


# ----------------------------------------------------------------------------------------------------------------
# T3 Higgs representations
# ----------------------------------------------------------------------------------------------------------------
def form_rep(n, p, X):
    """Action of the vector-rep generator X (n x n) on Lambda^p R^n in the basis e_I (I increasing)."""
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


def hodge(n, p):
    idx = list(itertools.combinations(range(n), p)); comp = list(itertools.combinations(range(n), n - p))
    pos = {I: k for k, I in enumerate(comp)}
    H = np.zeros((len(comp), len(idx)))
    for k, I in enumerate(idx):
        Jc = tuple(sorted(set(range(n)) - set(I)))
        perm = list(I) + list(Jc)
        sgn = np.linalg.det(np.eye(n)[perm])
        H[pos[Jc], k] = sgn
    return H


def casimir_spectrum(reps):
    C = -sum(R @ R for R in reps)
    return np.round(np.sort(np.linalg.eigvals(C).real), 8)


@guarded('T3 Higgs representations: so(5) and so(3) branching')
def T3():
    ok = True
    # reference so(5) Casimirs on 1, 5, 10, 14
    g5 = [rot(5, i, j) for i in range(5) for j in range(i + 1, 5)]
    c_vec = casimir_spectrum(g5)
    c_adj = casimir_spectrum([form_rep(5, 2, X)[0] for X in g5])
    sym = []
    for X in g5:            # Sym^2_0 R^5: X acts as h -> X h - h X on symmetric traceless matrices
        basis = []
        for i in range(5):
            for j in range(i, 5):
                E = np.zeros((5, 5)); E[i, j] = E[j, i] = 1.0
                basis.append(E)
        B = np.array([b.ravel() for b in basis]).T
        tr0 = np.array([np.trace(b) for b in basis])
        R = np.array([np.linalg.lstsq(B, (X @ b - b @ X).ravel(), rcond=None)[0] for b in basis]).T
        sym.append(R)
    c_sym_all = casimir_spectrum(sym)            # 15 = 1 + 14
    say('    so(5) Casimirs: vector %s, adjoint %s, Sym^2 %s' % (sorted(set(c_vec)), sorted(set(c_adj)), sorted(set(c_sym_all))))
    cas = dict(one=0.0, five=float(c_vec[0]), ten=float(c_adj[0]), fourteen=float(max(c_sym_all)))
    # (i) the 10 of su(4): self-dual 3-forms on R^6, restricted to so(5)
    H = hodge(6, 3)                                   # Lambda^3 -> Lambda^3
    Vsd = eig_space(H.astype(complex), 1j)            # +i eigenspace (10-dim)
    reps = [form_rep(6, 3, rot(6, i, j))[0] for i in range(5) for j in range(i + 1, 5)]
    C = -sum(R @ R for R in reps)
    Cr = Vsd.conj().T @ C @ Vsd
    ev = np.round(np.sort(np.linalg.eigvals(Cr).real), 8)
    inv = max(np.max(np.abs(Vsd @ (Vsd.conj().T @ (R @ Vsd)) - R @ Vsd)) for R in reps)
    good1 = (Vsd.shape[1] == 10 and np.allclose(ev, cas['ten']) and inv < 1e-10
             and all(abs(cas['ten'] - cas[k]) > 1e-6 for k in ('one', 'five', 'fourteen')))
    ok &= check('(i) 10 of su(4) restricted to so(5) is the adjoint (Casimir %.1f), none of 1, 5, 14' % cas['ten'],
                good1, 'dim %d, Casimir eigenvalues %s, invariance residual %.1e' % (Vsd.shape[1], sorted(set(ev)), inv))
    # (ii) so(4) vector restricted to so(3)
    g3 = [rot(4, i, j) for i in range(3) for j in range(i + 1, 3)]
    ev2 = casimir_spectrum(g3)
    ok &= check('(ii) so(4) vector -> so(3): 1 + 3', list(ev2) == [0.0, 2.0, 2.0, 2.0], str(list(ev2)))
    # (iii) self-dual 2-forms on R^4 restricted to so(3)
    H4 = hodge(4, 2)
    Vp = eig_space(H4.astype(complex), 1.0)
    reps4 = [form_rep(4, 2, rot(4, i, j))[0] for i in range(3) for j in range(i + 1, 3)]
    C4 = -sum(R @ R for R in reps4)
    ev3 = np.round(np.sort(np.linalg.eigvals(Vp.conj().T @ C4 @ Vp).real), 8)
    ok &= check('(iii) self-dual 2-forms on R^4 -> so(3): 3', Vp.shape[1] == 3 and list(ev3) == [2.0, 2.0, 2.0],
                str(list(ev3)))
    bidoublet = bool(0.0 in list(ev2))            # the singlet in 4|so(3), with the S^5 trace (SO(5) singlet)
    majorana = False if good1 else None
    say('    recorded labels: bidoublet (1,2,2) from the internal metric: %s; (10,1,3) from the internal metric: %s'
        % ('YES' if bidoublet else 'NO', 'NO' if majorana is False else 'UNDETERMINED'))
    REC['tests']['T3'] = dict(casimirs=cas, ten_casimir=list(map(float, ev)), so4_vector=list(map(float, ev2)),
                              selfdual2=list(map(float, ev3)), bidoublet=bidoublet,
                              majorana_from_metric=majorana)
    return ok


startup()
res = {}
for part in (C0, T1, T2, T3):
    res[part.__name__] = part()

say('\n' + '=' * 100 + '\nVERDICT\n' + '=' * 100)
for k, v in REC['status'].items():
    say('  %-100s %s' % (k, v))
t1 = REC['tests'].get('T1', {})
if res['C0'] is not True:
    overall = 'INCONCLUSIVE'
else:
    labs = [t1.get(k, {}).get('label') for k in ('E (equal radii)', 'Ein (Einstein product)')]
    ratio = t1.get('free', {}).get('R5_over_R3', float('nan'))
    t2ok = res['T2'] is True
    if not t2ok:
        overall = 'DEAD'
    elif 'PASS' in labs:
        overall = 'ALIVE'
    elif 0.5 <= ratio <= 2.0:
        overall = 'WEAKENED'
    elif all(l == 'FAIL' for l in labs):
        overall = 'DEAD'
    else:
        overall = 'WEAKENED' if 0.5 <= ratio <= 2.0 else 'DEAD'
say('\n  T1 labels: E %s, Ein %s; free R5/R3 = %.4f' % (t1.get('E (equal radii)', {}).get('label'),
                                                       t1.get('Ein (Einstein product)', {}).get('label'),
                                                       t1.get('free', {}).get('R5_over_R3', float('nan'))))
say('  OVERALL: %s' % overall)
REC['verdict'] = overall
REC['seconds'] = round(time.time() - T0, 1)
(RESULTS / 'ndk_run.json').write_text(json.dumps(REC, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist')
                                                 else (float(o) if isinstance(o, np.floating) else str(o))),
                                      encoding='utf-8')
say('record written: ndk_run.json; %.0f s' % (time.time() - T0))
