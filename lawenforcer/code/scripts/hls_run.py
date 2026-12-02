"""hls_run.py -- Test HLS, the frozen protocol RESULTS_2026-09-28_hls_composite_gauge_fields.md: can the Pati-Salam
gauge fields be composites (hidden local symmetry) of the observer majorant sigma model on SO(6,4)/S(O(6)xO(4))?
Part K: kinematics (so(6,4) algebra, Maurer-Cartan identities, the unbroken algebra with the programme's vevs and
the HLS mass term, spinor dressing). Part D: the compositeness criterion (E1 bubble estimator, E2 two-loop Landau
pole). Part H: minimal hidden sector. Part L: loopholes. pt_engine is imported unchanged (its startup not called).
"""
import sys, os, pathlib, hashlib, math, json, time, itertools
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pt_engine as E                      # puts scripts/_deps on sys.path
import numpy as np
import scipy
from scipy.linalg import expm, null_space

ROOT = HERE.parent
RESULTS = ROOT / 'results'
PROTO = ROOT / 'RESULTS_2026-09-28_hls_composite_gauge_fields.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '3c3749053efe37f75155eb6038210a8db72b70e0181a24d169f6c3f16de17f1c'
ENGINE_SHA = '726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777'
MPRUN_SHA = '057586de1be43d50175088250b166cc6a07283cc9ac82d6dc015781d90d8991d'
PI = math.pi
K1 = E.K1
MBAR = E.MPL_RED
REC = dict(controls={}, K={}, D={}, H={}, L={}, labels={})
T0 = time.time()
RNG = np.random.default_rng(20260928)


def say(*a):
    print(*a, flush=True)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def save():
    REC['seconds'] = round(time.time() - T0, 1)
    txt = json.dumps(REC, indent=1, default=E.json_default)
    (RESULTS / 'hls_run.json').write_text(txt, encoding='utf-8')
    tag = os.environ.get('HLS_RUN')
    if tag:
        (RESULTS / ('hls_run_%s.json' % tag)).write_text(txt, encoding='utf-8')


def ctrl(name, ok, detail=''):
    REC['controls'][name] = dict(ok=bool(ok), detail=detail)
    say('%-5s %s  %s' % (name, 'PASS' if ok else 'FAIL', detail))
    return ok


def startup():
    data = PROTO.read_bytes()
    i = data.index(MARKER)
    h = hashlib.sha256(data[:i + len(MARKER)]).hexdigest()
    say('protocol', PROTO.name)
    say('frozen_prefix_sha256 =', h)
    if EXPECTED_SHA is not None and h != EXPECTED_SHA:
        say('ABORT: frozen prefix hash differs'); sys.exit(2)
    say('frozen_prefix_check =', 'PASS' if EXPECTED_SHA is not None else 'NOT SET (draft: C0 FAILS)')
    if not sys.version.startswith('3.12'):
        say('ABORT: the Codex CPython 3.12 runtime is required'); sys.exit(4)
    se, sm = sha_file(E.__file__), sha_file(RESULTS / 'mp_run.json')
    say('pt_engine sha256 = %s -> %s' % (se, 'PASS' if se == ENGINE_SHA else 'FAIL'))
    say('mp_run.json sha256 = %s -> %s' % (sm, 'PASS' if sm == MPRUN_SHA else 'FAIL'))
    say('source_sha256 hls_run.py =', sha_file(__file__))
    say('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__)
    ok = se == ENGINE_SHA and sm == MPRUN_SHA
    ctrl('C0', ok and EXPECTED_SHA is not None and h == EXPECTED_SHA, 'prefix %s' % h)
    if not ok:
        sys.exit(3)


# ----------------------------------------------------------------------------------------------------------------
# Part K: the algebra
# ----------------------------------------------------------------------------------------------------------------
N10 = 10


def Eab(a, b):
    m = np.zeros((N10, N10)); m[a, b] = 1.0
    return m


def algebra(eta_signs):
    """Basis of so(eta) on R^10: h = antisymmetric block generators (compact), k = the rest."""
    eta = np.diag(eta_signs)
    hb, kb = [], []
    for a in range(N10):
        for b in range(a + 1, N10):
            same = (a < 6) == (b < 6)
            if same:
                hb.append(Eab(a, b) - Eab(b, a))
            else:
                X = Eab(a, b) - eta[a, a] * eta[b, b] * Eab(b, a)   # X^T eta + eta X = 0
                kb.append(X)
    return eta, hb, kb


def coords(X, basis):
    Bm = np.array([b.ravel() for b in basis]).T
    c, res, *_ = np.linalg.lstsq(Bm, X.ravel(), rcond=None)
    return c, float(np.linalg.norm(Bm @ c - X.ravel()))


def K1_algebra(eta_signs):
    eta, hb, kb = algebra(eta_signs)
    allb = hb + kb
    ok_in = all(np.max(np.abs(X.T @ eta + eta @ X)) < 1e-14 for X in allb)
    br = lambda X, Y: X @ Y - Y @ X
    e_hh = max(coords(br(X, Y), hb)[1] for X in hb for Y in hb)
    e_hk = max(coords(br(X, Y), kb)[1] for X in hb for Y in kb)
    e_kk = max(coords(br(X, Y), hb)[1] for X in kb for Y in kb)
    # Killing form via ad matrices in the 45-basis, compared with 8 tr(XY)
    ad = [np.array([coords(br(X, Y), allb)[0] for Y in allb]).T for X in allb]
    Bk = np.array([[np.trace(ad[i] @ ad[j]) for j in range(45)] for i in range(45)])
    Bt = np.array([[8 * np.trace(allb[i] @ allb[j]) for j in range(45)] for i in range(45)])
    ev = np.linalg.eigvalsh(0.5 * (Bk + Bk.T))
    inertia = (int(np.sum(ev > 1e-9)), int(np.sum(ev < -1e-9)))
    # irreducibility of k under h: commutant dimension
    adk = [np.array([coords(br(X, Y), kb)[0] for Y in kb]).T for X in hb]
    nk = len(kb)
    rows = []
    for A in adk:
        rows.append(np.kron(np.eye(nk), A) - np.kron(A.T, np.eye(nk)))
    comm = null_space(np.vstack(rows))
    return dict(ok_in=ok_in, e_hh=e_hh, e_hk=e_hk, e_kk=e_kk, killing_vs_8tr=float(np.max(np.abs(Bk - Bt))),
                inertia=inertia, commutant_dim=int(comm.shape[1]), dims=(len(hb), len(kb))), hb, kb, eta


def ps_generators(hb):
    """Engine-normalised generators (<X,Y> = -tr(XY)/2, so <T,T> = 1/2): so(6) = su(4), su(2)_L, su(2)_R; J6; su(3)."""
    T6 = [(Eab(a, b) - Eab(b, a)) / math.sqrt(2.0) for a in range(6) for b in range(a + 1, 6)]
    J = lambda a, b: Eab(6 + a, 6 + b) - Eab(6 + b, 6 + a)
    L = [(J(0, 1) + J(2, 3)) / 2, (J(0, 2) - J(1, 3)) / 2, (J(0, 3) + J(1, 2)) / 2]
    R = [(J(0, 1) - J(2, 3)) / 2, (J(0, 2) + J(1, 3)) / 2, (J(0, 3) - J(1, 2)) / 2]
    J6 = sum(Eab(2 * k, 2 * k + 1) - Eab(2 * k + 1, 2 * k) for k in range(3))
    # u(3) = centraliser of J6 in so(6); su(3) = its part orthogonal to J6
    Bm = np.array([t.ravel() for t in T6]).T
    Cm = np.array([(t @ J6 - J6 @ t).ravel() for t in T6]).T
    ns = null_space(Cm)
    u3 = [sum(ns[i, j] * T6[i] for i in range(15)) for j in range(ns.shape[1])]
    su3 = []
    for X in u3:
        Y = X - (np.trace(X @ J6) / np.trace(J6 @ J6)) * J6
        if np.linalg.norm(Y) > 1e-9:
            su3.append(Y)
    su3 = [s for s in orth(su3)]
    return T6, L, R, J6, su3


def orth(mats):
    if not mats:
        return []
    Bm = np.array([m.ravel() for m in mats]).T
    q, r = np.linalg.qr(Bm)
    keep = [i for i in range(r.shape[1]) if abs(r[i, i]) > 1e-9]
    return [q[:, i].reshape(N10, N10) for i in keep]


def forms():
    """Bases of Lambda^3 R^6 and Lambda^2 R^4, the so(6) / so(4) actions on them, and the Hodge stars."""
    tri = list(itertools.combinations(range(6), 3))
    duo = list(itertools.combinations(range(4), 2))

    def act3(X6):
        M = np.zeros((20, 20))
        for j, (a, b, c) in enumerate(tri):
            w = np.zeros((6, 6, 6))
            for p in itertools.permutations(range(3)):
                idx = [(a, b, c)[q] for q in p]
                sgn = np.linalg.det(np.eye(3)[list(p)])
                w[tuple(idx)] = sgn
            Xw = np.einsum('da,dbc->abc', X6, w) + np.einsum('db,adc->abc', X6, w) + np.einsum('dc,abd->abc', X6, w)
            for i, (x, y, z) in enumerate(tri):
                M[i, j] = Xw[x, y, z]
        return M

    def act2(X4):
        M = np.zeros((6, 6))
        for j, (a, b) in enumerate(duo):
            w = np.zeros((4, 4)); w[a, b] = 1; w[b, a] = -1
            Xw = X4.T @ w + w @ X4
            for i, (x, y) in enumerate(duo):
                M[i, j] = Xw[x, y]
        return M

    def star3():
        S = np.zeros((20, 20))
        for j, (a, b, c) in enumerate(tri):
            rest = [d for d in range(6) if d not in (a, b, c)]
            perm = [a, b, c] + rest
            sgn = np.linalg.det(np.eye(6)[perm])
            S[tri.index(tuple(rest)), j] = sgn
        return S

    def star2():
        S = np.zeros((6, 6))
        for j, (a, b) in enumerate(duo):
            rest = [d for d in range(4) if d not in (a, b)]
            sgn = np.linalg.det(np.eye(4)[[a, b] + rest])
            S[duo.index(tuple(rest)), j] = sgn
        return S
    return act3, act2, star3(), star2()


def rho_tensor(X, act3, act2):
    """Action of X in h (block-diagonal) on Lambda^3 R^6 (x) Lambda^2 R^4 (120-dim)."""
    return np.kron(act3(X[:6, :6]), np.eye(6)) + np.kron(np.eye(20), act2(X[6:, 6:]))


def K3_unbroken(hb, T6, L, R, J6, su3, act3, act2, s3, s2, rotate=None):
    """Unbroken algebra for the 8 sign patterns of a. Returns the table and the certification data."""
    # (10,1,3): +-i eigenspace of star3 (x) the L-trivial eigenspace of star2; delta0 annihilated by su(3) and Y
    ev3, V3 = np.linalg.eig(s3)
    ev2, V2 = np.linalg.eig(s2)
    ev2 = ev2.real
    Lact = [act2(Lk[6:, 6:]) for Lk in L]
    best = None
    for sgn3 in (+1, -1):
        P3 = V3[:, np.abs(ev3 - sgn3 * 1j) < 1e-9]
        for sgn2 in (+1, -1):
            P2 = V2[:, np.abs(ev2 - sgn2) < 1e-9]
            if max(np.max(np.abs(A @ P2)) for A in Lact) > 1e-9:
                continue                          # not su(2)_L-trivial
            P = np.kron(P3, P2)                   # (10,1,3) subspace, 30 complex dims
            for sig in (+1, -1):
                Y = R[2] + sig * J6 / 3.0
                ops = [rho_tensor(S, act3, act2) for S in su3] + [rho_tensor(Y, act3, act2)]
                Mx = np.vstack([op @ P for op in ops])
                ns = null_space(Mx)
                if ns.shape[1] > 0:
                    best = (sgn3, sgn2, sig, P @ ns[:, 0], ns.shape[1])
                    break
            if best:
                break
        if best:
            break
    if best is None:
        return None
    sgn3, sgn2, sig, delta, nsol = best
    Q = L[2] + R[2] + sig * J6 / 3.0
    gens = [t for t in orth(hb)]                  # orthonormal (Frobenius) basis of h
    n = len(gens)

    def form_from(vecs_fn):
        K = np.zeros((n, n))
        v = [vecs_fn(G) for G in gens]
        for i in range(n):
            for j in range(n):
                K[i, j] = np.real(np.vdot(v[i], v[j]))
        return K
    Kd = form_from(lambda G: rho_tensor(G, act3, act2) @ delta)
    # EW vev: the (1,2,2) = R^4 vector annihilated by Q (B-L acts trivially on R^4)
    QR4 = Q[6:, 6:]
    nsv = null_space(QR4)
    ew = np.zeros(N10); ew[6:] = nsv[:, 0]
    Ke = form_from(lambda G: G @ ew)
    # factor projectors in the generator basis
    blocks = {'4': [t for t in T6], 'L': L, 'R': R}

    def proj(fac):
        Bf = orth(blocks[fac])
        K = np.zeros((n, n))
        for i in range(n):
            for j in range(n):
                K[i, j] = sum(np.sum(gens[i] * b) * np.sum(gens[j] * b) for b in Bf)
        return K
    Pf = {f: proj(f) for f in blocks}

    def unbroken(K):
        ns_ = null_space(K, rcond=1e-10)
        return [sum(ns_[i, j] * gens[i] for i in range(n)) for j in range(ns_.shape[1])]

    def contains(space, X):
        if not space:
            return False
        c, res = coords(X, space)
        return res < 1e-8 * max(1.0, np.linalg.norm(X))

    out = {}
    d_only = unbroken(Kd)
    d_ew = unbroken(Kd + Ke)
    for pat in itertools.product((0, 1), repeat=3):
        K = Kd + Ke + sum(p * Pf[f] for p, f in zip(pat, ('4', 'L', 'R')))
        ub = unbroken(K)
        out[''.join('+' if p else '0' for p in pat)] = dict(
            dim=len(ub), su3=all(contains(ub, S) for S in su3), Q=contains(ub, Q))
    cert = dict(delta_solutions=int(nsol), signs=(sgn3, sgn2, sig), dim_delta_only=len(d_only),
                delta_only_has=dict(su3=all(contains(d_only, S) for S in su3),
                                    suL=all(contains(d_only, Lk) for Lk in L),
                                    Y=contains(d_only, R[2] + sig * J6 / 3.0)),
                dim_delta_ew=len(d_ew), delta_ew_has=dict(su3=all(contains(d_ew, S) for S in su3),
                                                          Q=contains(d_ew, Q)))
    return out, cert, Q


def K2_identities(eta, hb, kb, n_dir=4):
    A = [sum(RNG.normal() * b for b in (hb + kb)) for _ in range(n_dir)]
    x = RNG.normal(size=n_dir) * 0.3
    Ej = [expm(x[j] * A[j]) for j in range(n_dir)]

    def W(nu):
        m = np.eye(N10)
        for j in range(nu + 1, n_dir):
            m = m @ Ej[j]
        return m
    alpha = [np.linalg.solve(W(nu), A[nu] @ W(nu)) for nu in range(n_dir)]
    g = np.eye(N10)
    for j in range(n_dir):
        g = g @ Ej[j]
    br = lambda X, Y: X @ Y - Y @ X
    # d_mu alpha_nu = [alpha_nu, alpha_mu] for mu > nu, else 0 (analytic)
    dA = [[br(alpha[nu], alpha[mu]) if mu > nu else np.zeros((N10, N10)) for nu in range(n_dir)] for mu in range(n_dir)]

    def hpart(X):
        c, _ = coords(X, hb)
        return sum(ci * b for ci, b in zip(c, hb))
    ah = [hpart(a) for a in alpha]
    ak = [a - h for a, h in zip(alpha, ah)]
    # (i) tr (M^-1 dM)^2 = 4 tr alpha_k^2 with M = g eta g^T eta-convention: use M = g g^T for the symmetric space
    e1 = 0.0
    M = g @ g.T
    Minv = np.linalg.inv(M)
    for mu in range(n_dir):
        dg = np.zeros((N10, N10))
        dg = g @ alpha[mu]
        dM = dg @ g.T + g @ dg.T
        lhs = np.trace(Minv @ dM @ Minv @ dM)
        rhs = 4 * np.trace(ak[mu] @ ak[mu].T) if False else 4 * np.trace(ak[mu] @ ak[mu])
        e1 = max(e1, abs(lhs - rhs) / max(1.0, abs(lhs)))
    # (ii) F(alpha_h) = -[alpha_k, alpha_k]_h
    e2 = 0.0
    for mu in range(n_dir):
        for nu in range(n_dir):
            F = hpart(dA[mu][nu]) - hpart(dA[nu][mu]) + br(ah[mu], ah[nu])
            rhs = -hpart(br(ak[mu], ak[nu]))
            e2 = max(e2, float(np.max(np.abs(F - rhs))))
    return e1, e2


def clifford_64():
    sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]], complex)
    sz = np.array([[1, 0], [0, -1]], complex); i2 = np.eye(2, dtype=complex)

    def kron(ms):
        out = ms[0]
        for m in ms[1:]:
            out = np.kron(out, m)
        return out
    gam = []
    for k in range(5):
        pre = [sz] * k
        post = [i2] * (4 - k)
        gam.append(kron(pre + [sx] + post))
        gam.append(kron(pre + [sy] + post))
    # gam: 10 Hermitian, square +1 (Euclidean Cl(10)); make the last four square -1
    g = [gam[a] if a < 6 else 1j * gam[a] for a in range(10)]
    chi = np.eye(32, dtype=complex)
    for a in range(10):
        chi = chi @ gam[a]
    chi = chi * (1j ** 5)                        # Euclidean chirality; square +1
    return g, chi


def K4_spinors(eta, hb, kb, T6, L, R):
    g, chi = clifford_64()
    eta_d = np.diag(eta)
    e_cl = max(np.max(np.abs(g[a] @ g[b] + g[b] @ g[a] - 2 * eta[a, b] * np.eye(32))) for a in range(10) for b in range(10))

    def Sig(X):
        Xl = np.diag(eta_d) @ X                  # X_ab = eta_ac X^c_b
        S = np.zeros((32, 32), complex)
        for a in range(10):
            for b in range(10):
                if Xl[a, b] != 0:
                    S += 0.25 * Xl[a, b] * (g[a] @ g[b])
        return S
    allb = hb + kb
    br = lambda X, Y: X @ Y - Y @ X
    e_hom = max(np.max(np.abs(Sig(br(X, Y)) - br(Sig(X), Sig(Y)))) for X in allb for Y in allb)
    # the spin lift intertwines the vector representation: [Sig(X), g^c] = sgn X^d_c g^d with upper-index gammas
    # g^a = eta_aa g_a (one fixed overall sign; convention)
    gu = [eta_d[a] * g[a] for a in range(10)]
    e_int = min(max(np.max(np.abs(br(Sig(X), gu[c]) - sgn * sum(X[d, c] * gu[d] for d in range(10))))
                    for X in allb for c in range(10)) for sgn in (+1.0, -1.0))
    ev, V = np.linalg.eigh(0.5 * (chi + chi.conj().T))
    P16 = V[:, ev > 0.5]
    res = {}
    C4 = -sum(P16.conj().T @ Sig(T) @ Sig(T) @ P16 for T in T6)
    CL = -sum(P16.conj().T @ Sig(T) @ Sig(T) @ P16 for T in L)
    CR = -sum(P16.conj().T @ Sig(T) @ Sig(T) @ P16 for T in R)
    res['C4'] = sorted(np.round(np.linalg.eigvalsh(0.5 * (C4 + C4.conj().T)), 10).tolist())
    res['CL'] = sorted(np.round(np.linalg.eigvalsh(0.5 * (CL + CL.conj().T)), 10).tolist())
    res['CR'] = sorted(np.round(np.linalg.eigvalsh(0.5 * (CR + CR.conj().T)), 10).tolist())
    commLR = np.max(np.abs(CL @ CR))
    # normalisation: -tr_16(Sig(T)^2)/4 = 1/2 (four copies of the fundamental / doublet in the 16)
    nrm4 = [float(np.real(-np.trace(P16.conj().T @ Sig(T) @ Sig(T) @ P16)) / 4) for T in T6]
    nrmL = [float(np.real(-np.trace(P16.conj().T @ Sig(T) @ Sig(T) @ P16)) / 4) for T in L]
    nrmR = [float(np.real(-np.trace(P16.conj().T @ Sig(T) @ Sig(T) @ P16)) / 4) for T in R]
    # group-level lift (separate RNG): S(A) g^c S(A)^-1 = sgn-convention-consistent vector action; S(h) unitary
    rng2 = np.random.default_rng(97)
    Aa = sum(rng2.normal() * b for b in allb) * 0.3
    Gm = expm(Aa)
    SA = expm(Sig(Aa))
    lift = min(max(np.max(np.abs(SA @ gu[c] @ np.linalg.inv(SA) - sum(Gm[d, c] * gu[d] for d in range(10))))
                   for c in range(10)),
               max(np.max(np.abs(SA @ gu[c] @ np.linalg.inv(SA) - sum(np.linalg.inv(Gm)[c, d] * gu[d] for d in range(10))))
                   for c in range(10)))
    Ahh = sum(rng2.normal() * b for b in hb) * 0.3
    Akk = sum(rng2.normal() * b for b in kb) * 0.3
    Sh, Sk = expm(Sig(Ahh)), expm(Sig(Akk))
    unit_h = float(np.max(np.abs(Sh.conj().T @ Sh - np.eye(32))))
    unit_k = float(np.max(np.abs(Sk.conj().T @ Sk - np.eye(32))))
    chi_h = float(np.max(np.abs(Sh @ chi - chi @ Sh)))
    # dressing: psi~ = S(g)^-1 Psi, G_global invariance and H_local covariance (identities, recorded)
    Ag = sum(RNG.normal() * b for b in allb) * 0.3
    A0 = sum(RNG.normal() * b for b in allb) * 0.3
    Ah = sum(RNG.normal() * b for b in hb) * 0.3
    S = lambda A: expm(Sig(A))
    Psi = RNG.normal(size=32) + 1j * RNG.normal(size=32)
    psi = np.linalg.solve(S(Ag), Psi)
    psi_G = np.linalg.solve(S(A0) @ S(Ag), S(A0) @ Psi)           # g -> g0 g, Psi -> S(g0) Psi
    psi_H = np.linalg.solve(S(Ag) @ S(Ah), Psi)                   # g -> g h
    eG = float(np.max(np.abs(psi_G - psi)))
    eH = float(np.max(np.abs(psi_H - np.linalg.solve(S(Ah), psi))))
    return dict(e_clifford=float(e_cl), e_hom=float(e_hom), e_intertwine=float(e_int), casimirs=res,
                group_lift=float(lift), unitary_h=unit_h, unitary_boost_dev=unit_k, chi_commutes_h=chi_h,
                LR_disjoint=float(commLR), norm4=nrm4, normL=nrmL, normR=nrmR, dress_G=eG, dress_H=eH)


def part_K(label, eta_signs):
    info, hb, kb, eta = K1_algebra(eta_signs)
    T6, L, R, J6, su3 = ps_generators(hb)
    act3, act2, s3, s2 = forms()
    k3 = K3_unbroken(hb, T6, L, R, J6, su3, act3, act2, s3, s2)
    if k3 is None:
        return dict(K1=info, K3=None, K3_cert=None), (hb, kb, eta, T6, L, R, J6)
    tab, cert, Q = k3
    e1, e2 = K2_identities(eta, hb, kb)
    # Casimirs of h on k: so(6) and su(2)_L on k
    br = lambda X, Y: X @ Y - Y @ X
    adk = lambda X: np.array([coords(br(X, Y), kb)[0] for Y in kb]).T
    C6k = -sum(adk(T) @ adk(T) for T in T6)
    CLk = -sum(adk(T) @ adk(T) for T in L)
    cas = dict(C6_on_k=sorted(set(np.round(np.linalg.eigvals(C6k).real, 8).tolist())),
               CL_on_k=sorted(set(np.round(np.linalg.eigvals(CLk).real, 8).tolist())))
    struct = float(max(np.max(np.abs(br(T6[0], T6[1]))), np.max(np.abs(br(L[0], L[1])))))
    return dict(K1=info, K2=dict(e_i=e1, e_ii=e2), K3=tab, K3_cert=cert, casimirs_k=cas, su3_dim=len(su3),
                K6_structure_constant_max=struct), (hb, kb, eta, T6, L, R, J6)


# ----------------------------------------------------------------------------------------------------------------
# Part D: the compositeness criterion
# ----------------------------------------------------------------------------------------------------------------
MP = json.loads((RESULTS / 'mp_run.json').read_text(encoding='utf-8'))['central']
MR = float(MP['mR'])
YPS = [float(v) for v in MP['yps_m']]
G_MR = YPS[:3]
SC = {'LRT': [('1', '2', '2', 1), ('4', '1', '2', 1), ('4', '2', '1', 1), ('1', '1', '3', 0.5), ('1', '3', '1', 0.5)],
      'LD': [('1', '2', '2', 1), ('10', '1', '3', 1), ('10', '3', '1', 1), ('1', '1', '3', 0.5), ('1', '3', '1', 0.5)],
      'composite': [('1', '2', '2', 1), ('4', '1', '2', 1)]}
GOLD = [('6', '2', '2', 0.5)]
CA = np.array([4.0, 2.0, 2.0])
MENU = [[('1', '2', '2', 1)], [('6', '1', '1', 1)], [('1', '3', '1', 0.5), ('1', '1', '3', 0.5)],
        [('10', '1', '3', 1), ('10', '3', '1', 1)], [('15', '1', '1', 0.5)]]
MENU_NAMES = ['(1,2,2)', '(6,1,1)', '(1,3,1)+(1,1,3)', '(10,1,3)+(10,3,1)', '(15,1,1)']


def vectorlike(N):
    return [] if N == 0 else [('4', '2', '1', N), ('4b', '1', '2', N), ('4b', '2', '1', N), ('4', '1', '2', N)]


def coeffs(scalars, extra_f=()):
    return E.ps_gauge_coeffs(E.FERMIONS_PS + list(extra_f), list(scalars))


def E1(b):
    bm = np.array(b) + 11.0 / 3.0 * CA
    lam = []
    for i in range(3):
        lam.append(MR * math.exp(8 * PI ** 2 / (G_MR[i] ** 2 * bm[i])) if bm[i] > 0 else None)
    kappa = [(11.0 / 3.0) * CA[i] / bm[i] if bm[i] > 0 else float('inf') for i in range(3)]
    return lam, bm.tolist(), kappa


def E2(b, bab, gcap=100.0):
    entry = dict(E.CONTENTS['composite'])
    entry['b'], entry['bab'] = np.array(b), np.array(bab)
    P = dict(gl=2, content=entry, has_s=True, has_N=True, yuk2_f=False, scalar_loops='reduced', freeze_quartics=True)
    tk = math.log(MBAR)

    def rhs(t, y):
        out = E.ps_rhs(t, y, P)
        if t > tk:
            out[3] = out[4] = out[5] = 0.0
        return out

    def ev(t, y):
        return gcap - max(abs(y[0]), abs(y[1]), abs(y[2]))
    ev.terminal = True
    y0 = list(YPS)
    t0, t1 = math.log(MR), math.log(1e45)
    sol = E.integrate(lambda t, y: rhs(t, y), t0, t1, y0, events=ev)
    lam = [None, None, None]
    if len(sol.t_events[0]):
        tp = sol.t_events[0][0]
        yp = sol.y_events[0][0]
        x = [1.0 / yp[i] ** 2 for i in range(3)]
        first = int(np.argmax([abs(yp[i]) for i in range(3)]))
        for j in range(3):
            if j == first:
                lam[j] = math.exp(tp)
            elif b[j] > 0:
                tj = tp + 8 * PI ** 2 * x[j] / b[j]
                lam[j] = math.exp(tj) if tj < 700.0 else float('inf')
    return lam


def dlabel(lamE1, kappa, lamE2, mbar=MBAR):
    def meets(lams):
        if any(l is None for l in lams):
            return False
        if any(l > mbar for l in lams):
            return False
        return all(abs(math.log(lams[i] / lams[j])) <= 1.0 for i in range(3) for j in range(3))
    if not meets(lamE1):
        return 'D-FAIL'
    if meets(lamE2) and kappa[0] <= 0.5:
        sharp = all(10 ** 16.12 <= l <= 10 ** 17.77 for l in lamE1 + lamE2)
        return 'D-PASS-SHARP' if sharp else 'D-PASS'
    return 'D-UNCONTROLLED'


def evaluate(scalars, extra_f=(), undecided_check=False):
    b, bab = coeffs(scalars, extra_f)
    l1, bm, kappa = E1(b)
    l2 = E2(b, bab)
    lab = dlabel(l1, kappa, l2)
    und = None
    if undecided_check:
        und = dlabel(l1, kappa, E2(b, bab, gcap=30.0)) != lab
    edge = any(dlabel(l1, kappa, l2, MBAR * f) != lab for f in (math.e, 1 / math.e))
    lg = lambda ls: [None if l is None else (float('inf') if math.isinf(l) else round(math.log10(l), 3)) for l in ls]
    n_e2 = all(l is not None and not math.isinf(l) and l <= MBAR for l in l2) and \
        all(abs(math.log(l2[i] / l2[j])) <= 1.0 for i in range(3) for j in range(3))
    return dict(b=np.round(b, 6).tolist(), b_m=np.round(bm, 6).tolist(), kappa=np.round(kappa, 4).tolist(),
                E1_log10=lg(l1), E2_log10=lg(l2), label=lab, edge=bool(edge), E2_meets=bool(n_e2),
                E2_undecided=und)


def sm_pole_control():
    c = E.buttazzo_couplings(E.INPUTS['Mt'], E.INPUTS['Mh'], E.INPUTS['alphas'], E.INPUTS['MW'])
    y0 = [c['g1'], c['g2'], c['g3'], c['yt'], c['lam']]

    def ev(t, y, *a):
        return 100.0 - max(abs(y[0]), abs(y[1]), abs(y[2]))
    ev.terminal = True
    sol = E.integrate(E.sm_rhs, math.log(E.INPUTS['Mt']), math.log(1e45), y0, args=(2, False), events=ev)
    if len(sol.t_events[0]):
        yp = sol.y_events[0][0]
        which = int(np.argmax(np.abs(yp[:3])))
        return which, math.log10(math.exp(sol.t_events[0][0])), float(sol.y[2, -1])
    return None, None, float(sol.y[2, -1])


def main():
    startup()
    say('\n================ Part K ================')
    K, objs = part_K('SO(6,4)', [1.0] * 6 + [-1.0] * 4)
    if K.get('K3') is None:
        REC['labels'].update(K='INCONCLUSIVE (no Delta_R vev found)', overall='INCONCLUSIVE')
        save(); say('K3: no delta0 found -> INCONCLUSIVE'); return
    Kc, _ = part_K('SO(10)', [1.0] * 10)
    hb, kb, eta, T6, L, R, J6 = objs
    K4 = K4_spinors(eta, hb, kb, T6, L, R)
    REC['K'] = dict(noncompact=K, compact_dual=Kc, K4=K4)
    say('K1: dims %s, brackets (hh %.1e, hk %.1e, kk %.1e), Killing = 8 tr (%.1e), inertia %s, commutant %d'
        % (K['K1']['dims'], K['K1']['e_hh'], K['K1']['e_hk'], K['K1']['e_kk'], K['K1']['killing_vs_8tr'],
           K['K1']['inertia'], K['K1']['commutant_dim']))
    say('K2: (i) %.1e  (ii) %.1e ; compact dual (ii) %.1e' % (K['K2']['e_i'], K['K2']['e_ii'], Kc['K2']['e_ii']))
    say('K3 certification: %s' % K['K3_cert'])
    for pat, v in K['K3'].items():
        say('  a = (a4, aL, aR) pattern %s: unbroken dim %d, su(3) %s, Q %s' % (pat, v['dim'], v['su3'], v['Q']))
    say('K4: %s' % {k: v for k, v in K4.items() if k != 'casimirs'})
    say('    casimirs on the 16: %s' % K4['casimirs'])
    say('casimirs on k: %s ; K6 max structure constant %.3f' % (K['casimirs_k'], K['K6_structure_constant_max']))
    # K label
    k1 = K['K1']
    k_ok = (k1['ok_in'] and max(k1['e_hh'], k1['e_hk'], k1['e_kk']) < 1e-12 and k1['killing_vs_8tr'] < 1e-9
            and tuple(k1['inertia']) == (24, 21) and k1['commutant_dim'] == 1 and k1['dims'] == (21, 24))
    cert = K['K3_cert']
    cert_ok = (cert['delta_solutions'] == 1 and cert['dim_delta_only'] == 12 and all(cert['delta_only_has'].values()) and cert['dim_delta_ew'] == 9
               and all(cert['delta_ew_has'].values()))
    k2_ok = K['K2']['e_i'] < 1e-10 and K['K2']['e_ii'] < 1e-10
    cas = K4['casimirs']
    k4_ok = (K4['e_clifford'] < 1e-12 and K4['e_hom'] < 1e-10 and K4['e_intertwine'] < 1e-10
             and all(abs(c - 15 / 8) < 1e-8 for c in cas['C4'])
             and sorted(cas['CL']) == sorted([0.0] * 8 + [0.75] * 8) and sorted(cas['CR']) == sorted([0.0] * 8 + [0.75] * 8)
             and K4['LR_disjoint'] < 1e-10 and all(abs(v - 0.5) < 1e-10 for v in K4['norm4'] + K4['normL'] + K4['normR'])
             and K4['dress_G'] < 1e-10 and K4['dress_H'] < 1e-10 and K4['group_lift'] < 1e-10
             and K4['unitary_h'] < 1e-10 and K4['unitary_boost_dev'] > 1e-3 and K4['chi_commutes_h'] < 1e-10)
    ctrl('K1', k_ok, 'algebra, Killing inertia (24+,21-), k irreducible')
    ctrl('K2', k2_ok, 'Maurer-Cartan identities')
    ctrl('K3c', cert_ok, 'Delta_R alone leaves dim 12 (su3+su2L+Y); with EW dim 9 (su3+Q)')
    ctrl('K4', k4_ok, 'spin lift, (4,2,1)+(4bar,1,2) Casimirs, engine normalisation, dressing')
    # CK1: compact dual same table, identities hold
    ck1 = all(Kc['K3'][p]['dim'] == K['K3'][p]['dim'] for p in K['K3']) and Kc['K2']['e_ii'] < 1e-10 \
        and tuple(Kc['K1']['inertia']) == (0, 45)
    ctrl('CK1', ck1, 'compact dual SO(10)/SO(6)xSO(4): same unbroken table, Killing inertia (0+,45-)')
    # CK2: rotated vacuum (HLS + EW vector part): conjugate h by g1 in SO(6,4), rotate the EW vector
    g1 = expm(sum(RNG.normal() * b for b in kb) * 0.4)
    ck2 = True
    for pat in itertools.product((0, 1), repeat=3):
        def ub_dim(conj):
            gens = orth(hb)
            if conj:
                gens = orth([g1 @ G @ np.linalg.inv(g1) for G in gens])
            n = len(gens)
            ew = np.zeros(N10); ew[8] = 1.0
            if conj:
                ew = g1 @ ew
            # the rotated vacuum's inner products: M1 = g1 g1^T on vectors, the M1-twisted trace on h
            M1 = g1 @ g1.T if conj else np.eye(N10)
            M1i = np.linalg.inv(M1)
            Kf = np.array([[float((Gi @ ew) @ M1i @ (Gj @ ew)) for Gj in gens] for Gi in gens])
            blocks = [T6, L, R]
            for p, blk in zip(pat, blocks):
                if p:
                    Bf = orth([g1 @ b @ np.linalg.inv(g1) for b in blk] if conj else blk)
                    # projector in the (possibly rotated) basis, with the M1-induced inner product on h
                    for Bv in Bf:
                        v = np.array([float(np.sum((M1i @ Gi @ M1) * Bv)) for Gi in gens])
                        Kf = Kf + np.outer(v, v)
            return int(null_space(0.5 * (Kf + Kf.T), rcond=1e-10).shape[1])
        if ub_dim(False) != ub_dim(True):
            ck2 = False
    ctrl('CK2', ck2, 'rotated vacuum M1 = g1 g1^T: same unbroken dimensions (HLS + EW part)')
    su4t, su2t = E.SU4R, E.SU2R
    ck3 = (abs(K['casimirs_k']['C6_on_k'][0] - su4t['6'][2]) < 1e-8 and abs(K['casimirs_k']['CL_on_k'][0] - su2t['2'][2]) < 1e-8
           and len(K['casimirs_k']['C6_on_k']) == 1 and len(K['casimirs_k']['CL_on_k']) == 1
           and all(abs(c - su4t['4'][2]) < 1e-8 for c in cas['C4']))
    ctrl('CK3', ck3, 'Casimirs = engine tables (6: 5/2, 2: 3/4, 4: 15/8)')
    kclosed = all((not v['su3']) or (not v['Q']) for p, v in K['K3'].items() if p != '000') \
        and K['K3']['000']['su3'] and K['K3']['000']['Q']
    Klab = 'K-BROKEN' if not (k_ok and cert_ok and k2_ok and k4_ok and ck1 and ck2 and ck3) else \
        ('K-CLOSED' if kclosed else 'K-OPEN')
    REC['labels']['K'] = Klab
    say('K label: %s' % Klab)
    save()
    say('\n================ Part D ================')
    cd2 = True
    exp_b = {'LRT': [-10, -2, -2], 'LD': [-14 / 3, 4, 4], 'composite': [-31 / 3, -3, -7 / 3]}
    for c, bb in exp_b.items():
        b, _ = coeffs(SC[c])
        cd2 = cd2 and np.max(np.abs(np.array(b) - bb)) < 1e-12
    ctrl('CD2', cd2, 'ps_gauge_coeffs reproduces the three b vectors')
    N = 10
    # Yamawaki: 1/g^2 = N/(3 (4pi)^2) ln(Lambda^2/mu^2); at g = 1 and mu = m_R this gives Lambda = m_R exp(24 pi^2/N)
    lamY = MR * math.exp(0.5 * 3 * (4 * PI) ** 2 / N)
    # E1 with constituent coefficient b^m = N/3 at g = 1: Lambda = m_R exp(8 pi^2/(g^2 b^m))
    lamE1_all, _, _ = E1(np.array([N / 3.0] * 3) - 11.0 / 3.0 * CA)     # constituent b^m = N/3 in every factor
    lamY_all = [MR * math.exp(0.5 * 3 * (4 * PI) ** 2 / (N * G_MR[i] ** 2)) for i in range(3)]
    e_cd1 = max(abs(math.log(a / b)) for a, b in zip(lamE1_all, lamY_all))
    ctrl('CD1', e_cd1 < 1e-12, "E1() with b^m = N/3 equals Yamawaki's 1/g^2 = N/(3(4pi)^2) ln(L^2/mu^2) at the m_R "
         "couplings (N = 10): max |dln| %.1e" % e_cd1)
    which, lp, g3end = sm_pole_control()
    ctrl('CD3', which == 0 and lp is not None and 39.0 <= lp <= 42.0 and g3end < 10.0,
         'SM two-loop: first pole in factor %s at 10^%s GeV (U(1)_Y expected, 10^39-10^42); g3 at the end %.3f'
         % (which, None if lp is None else round(lp, 2), g3end))
    b0, bab0 = coeffs(SC['LRT'])
    entry = dict(E.CONTENTS['composite']); entry['b'], entry['bab'] = np.array(b0), np.array(bab0)
    P0 = dict(gl=2, content=entry, has_s=True, has_N=True, yuk2_f=False, scalar_loops='reduced', freeze_quartics=True)
    solk = E.integrate(E.ps_rhs, math.log(MR), math.log(MBAR), list(YPS), args=(P0,))
    yk_ref = [float(v) for v in MP['y_ktr']]
    e_cd5 = max(abs(solk.y[i, -1] - yk_ref[i]) for i in range(6))
    ctrl('CD5', e_cd5 < 1e-6, "LRT run upward from Test M's m_R couplings reproduces mp_run's y(k_tr) (max dev %.1e)"
         % e_cd5)
    ctrl('CD4', all(abs(a - b) / b < 0.01 for a, b in zip(G_MR, (0.57, 0.54, 0.54))),
         'couplings at m_R from mp_run.json: %s' % np.round(G_MR, 5).tolist())
    Dres = {}
    for c in SC:
        for dress, extra in (('0', []), ('+G', GOLD)):
            r = evaluate(SC[c] + extra, undecided_check=True)
            Dres['%s %s' % (c, dress)] = r
            say('D %-12s b %s  b^m %s  kappa %s  E1 log10 %s  E2 log10 %s  -> %s%s'
                % ('%s %s' % (c, dress), r['b'], r['b_m'], r['kappa'], r['E1_log10'], r['E2_log10'], r['label'],
                   ' (edge)' if r['edge'] else ''))
    REC['D'] = Dres
    save()
    say('\n================ Part H ================')
    H1 = {}
    for c in SC:
        nu = npass = ne2 = None
        rows = []
        for Nv in range(0, 41):
            r = evaluate(SC[c], vectorlike(Nv))
            rows.append((Nv, r['label'], r['E1_log10'], r['E2_log10'], r['kappa']))
            if nu is None and r['label'] in ('D-UNCONTROLLED', 'D-PASS', 'D-PASS-SHARP'):
                nu = Nv
            if ne2 is None and r['E2_meets']:
                ne2 = Nv
            if npass is None and r['label'] in ('D-PASS', 'D-PASS-SHARP'):
                npass = Nv
            if npass is not None and ne2 is not None:
                break
        H1[c] = dict(N_E1=nu, N_E2=ne2, N_pass=npass, N_uncontrolled=nu, rows=rows)
        say('H1 %-9s N_min: E1 (D-UNCONTROLLED or better) = %s, E2 alone = %s, D-PASS = %s' % (c, nu, ne2, npass))
    REC['H']['H1'] = H1
    save()
    H2 = {}
    combos = [k for k in itertools.product(range(13), repeat=5) if sum(k) <= 12]
    for c in SC:
        passes = []
        for k in combos:
            extra = []
            for kk, m in zip(k, MENU):
                extra += [(r4, rl, rr, mult * kk) for (r4, rl, rr, mult) in m] if kk else []
            b, bab = coeffs(SC[c] + extra)
            l1, bm, kappa = E1(b)
            if any(l is None or l > MBAR for l in l1):
                continue
            if not all(abs(math.log(l1[i] / l1[j])) <= 1.0 for i in range(3) for j in range(3)):
                continue
            l2 = E2(b, bab)
            lab = dlabel(l1, kappa, l2)
            if lab in ('D-PASS', 'D-PASS-SHARP'):
                passes.append((sum(k), k, lab))
        if passes:
            nmin = min(p[0] for p in passes)
            best = [p for p in passes if p[0] == nmin][0]
            pool = [k for k in combos if sum(k) <= nmin + 2]
            frac = sum(1 for p in passes if p[0] <= nmin + 2) / len(pool)
            H2[c] = dict(n_min=nmin, best={MENU_NAMES[i]: best[1][i] for i in range(5)}, label=best[2],
                         look_elsewhere=frac, n_pass=len(passes))
        else:
            H2[c] = dict(n_min=None, n_pass=0)
        say('H2 %-9s %s' % (c, H2[c]))
    REC['H']['H2'] = H2
    REC['H']['supply_check'] = 'no vectorlike states in the construction (3 families, 24 Goldstones, Delta_R, Delta_L, bidoublet)'
    save()
    say('\n================ Part L ================')
    L1sc = [('1', '2', '2', 1), ('10', '1', '3', 3), ('10', '3', '1', 3), ('1', '1', '3', 0.5), ('1', '3', '1', 0.5)]
    rL1 = evaluate(L1sc)
    REC['L']['L1'] = dict(rL1, capped='EXTENSION-ONLY', post_hoc=True)
    say('L1 three carrier pairs: %s' % rL1)
    if rL1['E1_log10'][0] is not None:
        REC['L']['L1']['E1_margin_decades'] = [round(v - math.log10(MBAR), 3) for v in rL1['E1_log10']]
    REC['L']['L2'] = 'decided by the K3 pattern table'
    lnr = math.log(MBAR / MR)
    bc = [2.0 / 3.0, 1.0, 1.0]
    L3 = dict(delta_inv_g2=[bc[i] / (8 * PI ** 2) * lnr for i in range(3)],
              inv_g2_mR=[1.0 / G_MR[i] ** 2 for i in range(3)])
    L3['fraction'] = [L3['delta_inv_g2'][i] / L3['inv_g2_mR'][i] for i in range(3)]
    REC['L']['L3'] = L3
    say('L3 CM-reduction threshold: Delta(1/g^2) = %s against 1/g^2(m_R) = %s (fractions %s)'
        % (np.round(L3['delta_inv_g2'], 4).tolist(), np.round(L3['inv_g2_mR'], 4).tolist(), np.round(L3['fraction'], 4).tolist()))
    # overall
    ctrl_ok = all(v['ok'] for v in REC['controls'].values())
    chls = 'CLOSED' if Klab == 'K-CLOSED' else ('OPEN' if Klab == 'K-OPEN' else 'BROKEN')
    supplied = any(Dres['%s 0' % c]['label'] in ('D-PASS', 'D-PASS-SHARP') for c in SC)
    ext = (any(v.get('N_pass') is not None or v.get('N_uncontrolled') is not None for v in H1.values())
           or any(v.get('n_min') is not None for v in H2.values()) or rL1['label'] != 'D-FAIL')
    cind = 'SUPPLIED' if supplied else ('EXTENSION-ONLY' if ext else 'NOT-SUPPLIED')
    if not ctrl_ok or chls == 'BROKEN':
        overall = 'BROKEN'
    elif chls == 'CLOSED' and cind != 'SUPPLIED':
        overall = 'DEAD'
    elif chls == 'CLOSED' and cind == 'SUPPLIED':
        overall = 'ALIVE-INDUCED'
    elif chls == 'OPEN' and cind == 'EXTENSION-ONLY':
        overall = 'EXTENSION-ONLY'
    elif chls == 'OPEN' and cind == 'SUPPLIED':
        overall = 'ALIVE'
    elif chls == 'OPEN' and cind == 'NOT-SUPPLIED':
        overall = 'KINEMATIC-ONLY'
    else:
        overall = 'INCONCLUSIVE'
    if overall not in ('BROKEN',) and any(v.get('E2_undecided') for v in Dres.values()):
        overall = 'INCONCLUSIVE'
    REC['labels'].update(C_HLS=chls, C_IND=cind, overall=overall,
                         N_min={c: H1[c] for c in H1})
    say('\nSUMMARY HLS: controls all pass = %s; C-HLS %s; C-IND %s; overall %s; N_min(D-PASS) %s; time %.0f s'
        % (ctrl_ok, chls, cind, overall, {c: H1[c]['N_pass'] for c in H1}, time.time() - T0))
    save()


if __name__ == '__main__':
    main()
