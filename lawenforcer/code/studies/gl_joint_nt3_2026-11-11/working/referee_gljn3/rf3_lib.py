"""Referee of Test GL-JN3: own tools (written by the referee; nothing here is the builder's function).

- own_parity_matrix: left-right parity on the 248 real scalar coordinates, written from the definition
  (Delta_R <-> Delta_L, Phi -> Phi^dagger, Sigma[i,j,al,a] -> conj(Sigma[j,i,a,al])) as a signed permutation;
- derived_parity_matrix: the same map DERIVED from the fermion side alone: the unique real-linear map P on the
  scalars with M_s(P phi) = X conj(M_s(phi)) X for each Yukawa structure s, X = exchange of psi_L and psi^c;
- pq_matrix: the PQ rotation (Delta_R 0, Delta_L 2, Phi 1, Sigma 1) on the real coordinates;
- image_matrix: the matrix Pm with I_k(T phi) = sum_j Pm[k, j] I_j(phi), by least squares on sample points;
- complete: the partners of the four R-type entries with a sign (+1 the test's completion, -1 the other CP-even one);
- newton_own: an own damped Newton on (a, y, s) with a full finite-difference Jacobian at every step.
"""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
import numpy as np

NN = 83
SRC = (84, 85, 86, 93)
PART = (125, 127, 128, 136)
HERE = pathlib.Path(__file__).resolve().parent
J3 = HERE.parents[1]
NOTES = HERE.parents[2]


def tr2(k):
    al, a = divmod(k, 2)
    return 2 * a + al


def own_parity_matrix(C):
    n = C.n; P = np.zeros((n, n))
    oR, oL, oP = C.off['R'], C.off['L'], C.off['P']
    nR = 2 * C.nc['R']
    assert C.nc['R'] == C.nc['L'] == 30 and C.nc['P'] == 4
    for k in range(nR):                       # the two decuplets use one basis: z_R' = z_L, z_L' = z_R
        P[oR + k, oL + k] = 1.0; P[oL + k, oR + k] = 1.0
    for k in range(4):                        # Phi'[al, a] = conj(Phi[a, al]); z_k with k = 2 al + a
        P[oP + k, oP + tr2(k)] = 1.0
        P[oP + 4 + k, oP + 4 + tr2(k)] = -1.0
    if 'S' in C.nc:                           # Sigma = sum z_{A,k} sqrt2 T_A (x) E_k, T_A Hermitian
        oS = C.off['S']; nS = C.nc['S']
        assert nS == 60
        for A in range(15):
            for k in range(4):
                P[oS + 4 * A + k, oS + 4 * A + tr2(k)] = 1.0
                P[oS + nS + 4 * A + k, oS + nS + 4 * A + tr2(k)] = -1.0
    return P


def pq_matrix(C, theta, charges=None):
    q = dict(R=0, L=2, P=1, S=1) if charges is None else charges
    U = np.zeros((C.n, C.n))
    for name, nc in C.fields:
        o = C.off[name]; c, s = math.cos(q[name] * theta), math.sin(q[name] * theta)
        for k in range(nc):                   # z -> e^{i q theta} z : x' = c x - s y, y' = s x + c y
            U[o + k, o + k] = c; U[o + k, o + nc + k] = -s
            U[o + nc + k, o + k] = s; U[o + nc + k, o + nc + k] = c
    return U


def derived_parity_matrix(M, C, phase=None):
    """P from the fermions: for each structure s the real-linear map A_s: phi -> M_s(phi) (16 x 16 complex) and the
    antilinear target T_s(phi) = F X conj(M_s(phi)) X F (F a diagonal phase matrix, default 1). P = A^+ T A, structure
    by structure, on the coordinates each structure reads. Returns P and the residual |A P - T A|."""
    n = C.n
    X = np.zeros((16, 16)); X[:8, 8:] = np.eye(8); X[8:, :8] = np.eye(8)
    F = np.eye(16) if phase is None else np.diag(phase)
    cols = []; tcols = []
    for j in range(n):
        e = np.zeros(n); e[j] = 1.0
        a = []; t = []
        for s, fn in M.ys.items():
            m = fn(e)
            a.append(m.reshape(-1)); t.append((F @ X @ m.conj() @ X @ F).reshape(-1))
        a = np.concatenate(a); t = np.concatenate(t)
        cols.append(np.concatenate([a.real, a.imag])); tcols.append(np.concatenate([t.real, t.imag]))
    A = np.array(cols).T; T = np.array(tcols).T
    rank = int(np.linalg.matrix_rank(A, tol=1e-10))
    P, res, _, _ = np.linalg.lstsq(A, T, rcond=None)
    return P, float(np.abs(A @ P - T).max()), rank


def sphere_points(n, npts, seed):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=(npts, n))
    return x / np.linalg.norm(x, axis=1, keepdims=True)


def image_matrix(V0, VT):
    """V0[p, j] = I_j(phi_p), VT[p, k] = I_k(T phi_p): Pm with VT = V0 Pm^T, and the closure residual."""
    Pm_T, *_ = np.linalg.lstsq(V0, VT, rcond=None)
    res = float(np.abs(V0 @ Pm_T - VT).max())
    return Pm_T.T, res


def complete(bhat, sign=1.0):
    b = np.array(bhat, float).copy()
    i = lambda k: k - NN
    nz = sorted(int(k) + NN for k in np.where(b != 0)[0])
    assert nz == list(SRC), nz
    b[i(125)] = sign * 0.5 * b[i(84)]
    b[i(127)] = sign * (b[i(85)] + b[i(86)])
    b[i(128)] = -sign * b[i(85)]
    b[i(136)] = sign * b[i(93)]
    return b


def load(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items() if not str(k).startswith('_')}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, np.ndarray):
        return clean(x.tolist())
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.floating):
        x = float(x)
    if isinstance(x, (complex, np.complexfloating)):
        return [float(x.real), float(x.imag)]
    if isinstance(x, float) and (x != x or x in (float('inf'), float('-inf'))):
        return repr(x)
    return x


def dump(path, obj):
    p = pathlib.Path(path)
    if p.exists():
        raise SystemExit('ABORT: %s exists' % p)
    tmp = p.with_suffix(p.suffix + '.part')
    tmp.write_text(json.dumps(clean(obj), indent=1), encoding='utf-8', newline='\n')
    tmp.rename(p)
    return p


# ------------------------------------------------------------------------------------------- the third-family fit
def fit_state(HE, R, p, b, a, y, s, sig):
    """one engine evaluation at (a, y, s) on the direction b: the light state's fit quantities, or None."""
    r = HE.evaluate(R, HE.c0_L1(R, p, a * np.asarray(b, float)), y, s, want_gw=False)
    if not r['adm']:
        return None, r
    return HE.light_fit(r['Mu'], r['Md'], r['E'], sig), r


def resid_own(HE, lf, y, s, delta=0.0):
    """the engine's three conditions, unscaled: y_fit - y, s_fit - s, RG - delta."""
    return np.array([lf['y'] - y, lf['s'] - s, lf['RG'] - delta])


def newton_own(HE, R, p, b, sig, x0, log=None, itmax=25, tol=1e-11, delta=0.0):
    """own Newton on (a, y, s) for the ENGINE'S OWN residuals (y_fit - y, s_fit - s, RG - delta; not the builder's
    smooth form), full finite-difference Jacobian at every step, step halving. Returns (x, ok, history)."""
    def f(x):
        lf, _ = fit_state(HE, R, p, b, x[0], x[1], x[2], sig)
        return None if lf is None else resid_own(HE, lf, x[1], x[2], delta)
    x = np.array(x0, float); r = f(x); hist = []
    if r is None:
        return x, False, hist
    for it in range(itmax):
        hist.append(dict(it=it, x=x.tolist(), r=r.tolist()))
        if log:
            log(f'   own newton {it}: a {x[0]:.10f} y {x[1]:.10f} s {x[2]:.10f} resid {r[0]:+.3e} {r[1]:+.3e} {r[2]:+.3e}')
        if np.abs(r).max() < tol:
            return x, True, hist
        h = np.array([1e-4 * x[0], 1e-5, 1e-6]); J = np.zeros((3, 3))
        for j in range(3):
            xp = x.copy(); xp[j] += h[j]; rp = f(xp)
            if rp is None:
                return x, False, hist
            J[:, j] = (rp - r) / h[j]
        dx = np.linalg.solve(J, -r)
        lim = np.array([0.2 * abs(x[0]), 0.1, 0.003])
        dx = dx / max(1.0, float(np.abs(dx / lim).max()))
        lam = 1.0
        for _ in range(8):
            xn = x + lam * dx; rn = f(xn)
            if rn is not None and np.abs(rn).max() < np.abs(r).max() * (1 + 1e-3):
                break
            lam *= 0.5
        else:
            return x, False, hist
        x, r = xn, rn
    return x, bool(np.abs(r).max() < 1e-8), hist
