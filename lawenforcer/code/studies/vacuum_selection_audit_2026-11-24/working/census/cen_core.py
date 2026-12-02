"""cen_core.py -- engine for the census of  F(H) = tr M^2,  M_ab = Re <T_a H, T_b H>,  |H| = 1.

Pieces:
  Engine           F, gradient, multistart maximisation, mass spectrum (complex field: sparse T_a; real field: real antisymmetric A_a = i T_a)
  spectral()       Lanczos spectral measure of a self-adjoint operator at a vector: eigenvalues and weights |P_j X|^2
  channels()       s-channel weights p_R of Psi = H (x) H and t-channel weights q_S of Phi = H (x) Hbar
  span_lp()        linear programme over the affine span of the sampled invariant vectors z = (p, q) >= 0, with dual certificate
  real_structure() the invariant symmetric bilinear form and a basis in which the generators are imaginary antisymmetric
  stabiliser()     dimension, centre, ideals (dimension, rank) of the unbroken subalgebra from the null space of M
"""
import itertools
from fractions import Fraction
import numpy as np
import scipy.sparse as sp
from scipy.optimize import minimize, linprog

# ---------------------------------------------------------------- engine


class Engine:
    def __init__(self, Ts, real=False):
        """Ts: list of Hermitian generators (sparse or dense).  real=True: Ts are imaginary antisymmetric (dense), field real."""
        self.real = real
        self.nG = len(Ts)
        self.d = Ts[0].shape[0]
        if real:
            self.A = [np.ascontiguousarray(np.real(1j * (T.toarray() if sp.issparse(T) else T))) for T in Ts]
            self.stack = np.vstack(self.A)                               # (nG d, d) real
            self.stackH = self.stack.T
            self.Ts = None
        else:
            self.Ts = [sp.csr_matrix(T) for T in Ts]
            self.TsT = [T.T.tocsr() for T in self.Ts]
            self.stack = sp.vstack(self.Ts).tocsr()
            self.stackH = self.stack.conj().T.tocsr()

    def F_grad(self, H):
        V = (self.stack @ H).reshape(self.nG, self.d)
        M = V @ V.T if self.real else np.real(V.conj() @ V.T)
        F = float(np.sum(M * M))
        W = M @ V
        g = 4 * (self.stackH @ W.ravel())
        return F, g, M

    def embed(self, H):
        return H

    def M(self, H):
        return self.F_grad(H / np.linalg.norm(H))[2]

    def F(self, H):
        return self.F_grad(H / np.linalg.norm(H))[0]

    def moment2(self, H):
        """|mu|^2 = sum_a <H, T_a H>^2 (zero for a real field)."""
        if self.real:
            return 0.0
        H = H / np.linalg.norm(H)
        V = (self.stack @ H).reshape(self.nG, self.d)
        mu = np.real(V @ H.conj())
        return float(mu @ mu)

    def maximise(self, nstart=20, seeds=(), seed=11, maxiter=4000, noise=0.05):
        rng = np.random.default_rng(seed)
        d, real = self.d, self.real

        def rnd():
            return rng.normal(size=d) + (0 if real else 1j * rng.normal(size=d))

        def f(v):
            H = v if real else v[:d] + 1j * v[d:]
            nrm = np.linalg.norm(H)
            Hn = H / nrm
            F, g, _ = self.F_grad(Hn)
            g = g - np.real(np.vdot(Hn, g)) * Hn
            g = g / nrm
            gr = np.real(g) if real else np.concatenate([np.real(g), np.imag(g)])
            return -F, -gr
        out = []
        for s in range(nstart):
            if s < len(seeds):
                r0 = rnd()
                H0 = seeds[s] + noise * r0 / np.linalg.norm(r0)
            else:
                H0 = rnd()
            H0 = H0 / np.linalg.norm(H0)
            v0 = np.real(H0) if real else np.concatenate([np.real(H0), np.imag(H0)])
            r = minimize(f, v0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter, 'gtol': 1e-11, 'ftol': 1e-15})
            H = r.x if real else r.x[:d] + 1j * r.x[d:]
            out.append((-r.fun, H / np.linalg.norm(H)))
        out.sort(key=lambda z: -z[0])
        return out

    # ---- invariant operators on V (x) V and V (x) Vbar
    def op_s(self, Psi):
        if self.real:
            out = np.zeros_like(Psi)
            for A in self.A:
                out -= A @ Psi @ A.T
            return out
        out = np.zeros_like(Psi)
        for T in self.Ts:
            out += (T @ (T @ Psi).T).T
        return out

    def op_t(self, Phi):
        out = np.zeros_like(Phi)
        for T, Tt in zip(self.Ts, self.TsT):
            out += (Tt @ (T @ Phi).T).T
        return out


class RealWrap(Engine):
    """Real field in a real representation, kept in the sparse complex basis:  H = U x, x real."""

    def __init__(self, eng_c, U):
        self.c = eng_c
        self.U = U
        self.Uh = U.conj().T
        self.real = True
        self.d, self.nG = eng_c.d, eng_c.nG

    def embed(self, x):
        return self.U @ x

    def F_grad(self, x):
        F, g, M = self.c.F_grad(self.U @ x)
        return F, np.real(self.Uh @ g), M

    def moment2(self, H):
        return 0.0

    def op_s(self, Psi):
        return self.c.op_s(Psi)


def spectrum_string(M, tol=1e-7, nd=5):
    ev = np.sort(np.linalg.eigvalsh(M))[::-1]
    thr = tol * max(ev.max(), 1e-300)
    nz = ev[ev > thr]
    vals, counts = np.unique(np.round(nz, nd), return_counts=True)
    spec = ', '.join(f'{c}x{v:g}' for v, c in sorted(zip(vals, counts), reverse=True))
    return spec, int(len(ev) - len(nz))


# ---------------------------------------------------------------- spectral measure


def spectral(op, X0, maxdim=150, tol=1e-7):
    """Eigenvalues of op on the cyclic space of X0 and the weights |P_j X0|^2 / |X0|^2 (Lanczos, full reorthogonalisation).
    Also returns (basis, U): Krylov basis (list of arrays shaped like X0) and the eigenvectors of the Lanczos matrix."""
    shape = X0.shape
    x = np.array(X0).ravel()
    x = x / np.linalg.norm(x)
    Bm = np.zeros((16, x.size), dtype=x.dtype)
    alpha, beta = [], []
    scale = 1.0
    m = 0
    y = x
    nrm = 1.0
    while m < maxdim:
        if m:
            for _rep in range(2):
                c = Bm[:m].conj() @ y
                y = y - c @ Bm[:m]
            nrm = np.linalg.norm(y)
            if nrm < tol * scale:
                break
            beta.append(nrm)
        if m == Bm.shape[0]:
            Bm = np.vstack([Bm, np.zeros_like(Bm)])
        Bm[m] = y / nrm
        y = np.asarray(op(Bm[m].reshape(shape))).ravel()
        alpha.append(float(np.real(np.vdot(Bm[m], y))))
        scale = max(scale, np.linalg.norm(y))
        m += 1
    Hm = np.diag(alpha)
    for i, bv in enumerate(beta[:m - 1]):
        Hm[i, i + 1] = Hm[i + 1, i] = bv
    w, U = np.linalg.eigh(Hm)
    return w, np.abs(U[0]) ** 2, ([Bm[i].reshape(shape) for i in range(m)], U)


def merge(vals, tol=1e-6):
    out = []
    for v in sorted(vals):
        if not out or abs(v - out[-1]) > tol * max(1.0, abs(v)):
            out.append(v)
        else:
            out[-1] = 0.5 * (out[-1] + v)
    return np.array(out)


def binned(w, wt, eigs, tol=1e-5):
    out = np.zeros(len(eigs))
    for v, x in zip(w, wt):
        j = int(np.argmin(np.abs(eigs - v)))
        if abs(eigs[j] - v) > tol * max(1.0, abs(v)):
            if x > 1e-8:
                raise RuntimeError(f'unbinned Ritz value {v} weight {x}')
            continue
        out[j] += x
    return out


def channel_raw(eng, H):
    """spectral measures of one vector: (w_s, weights_s, w_t, weights_t); the t-channel is None for a real field."""
    H = eng.embed(H / np.linalg.norm(H))
    w, wt, _ = spectral(eng.op_s, np.outer(H, H))
    if eng.real:
        return w, wt, None, None
    w2, wt2, _ = spectral(eng.op_t, np.outer(H, H.conj()))
    return w, wt, w2, wt2


def tabulate(raws, real, wtol=1e-9):
    es = merge([v for r in raws for v, x in zip(r[0], r[1]) if x > wtol])
    P = np.array([binned(r[0], r[1], es) for r in raws])
    if real:
        return es, P, None, None
    et = merge([v for r in raws for v, x in zip(r[2], r[3]) if x > wtol])
    Q = np.array([binned(r[2], r[3], et) for r in raws])
    return es, P, et, Q


def channel_samples(eng, Hs, wtol=1e-9):
    """For each H: s-channel (and for a complex field t-channel) spectral measures.  Returns es, P [, et, Q]."""
    return tabulate([channel_raw(eng, H) for H in Hs], eng.real, wtol)


def weights_of(eng, H, es, et=None):
    r = channel_raw(eng, H)
    p = binned(r[0], r[1], es)
    if eng.real or et is None:
        return p, None
    return p, binned(r[2], r[3], et)


def span_rank(Z, rtol=1e-8):
    s = np.linalg.svd(Z - Z.mean(axis=0), compute_uv=False)
    return int(np.sum(s > rtol * np.sqrt(len(Z))))


# ---------------------------------------------------------------- LP over the affine span


def span_lp(Z, c, rtol=1e-8):
    """max c.z over z >= 0 in the affine span of the rows of Z.  Returns optimum, z*, multipliers m >= 0 with
    LPmax - c.z = m.z on the span, rank of the span."""
    z0 = Z.mean(axis=0)
    U, s, Vt = np.linalg.svd(Z - z0, full_matrices=False)
    thr = rtol * np.sqrt(len(Z))
    r = int(np.sum(s > thr))
    if r == 0:
        return float(c @ z0), z0, np.zeros(len(z0)), 0, 0.0, float(s[0])
    B = Vt[:r].T                                                   # (nz, r)
    gap = (s[r] / s[0]) if r < len(s) else 0.0
    res = linprog(-(B.T @ c), A_ub=-B, b_ub=z0, bounds=[(None, None)] * r, method='highs')
    if res.status != 0:
        raise RuntimeError('LP failed: ' + res.message)
    zstar = z0 + B @ res.x
    m = -res.ineqlin.marginals
    return float(c @ zstar), zstar, m, r, float(s[r - 1] / s[0]) if r else 0.0, float(gap)


def rat(x, maxden=200000, tol=1e-8):
    f = Fraction(float(x)).limit_denominator(maxden)
    if abs(float(f) - x) > tol * max(1.0, abs(x)):
        return None
    return f


def exact_certificate(k, X, top, verbose=False):
    """Exact dual certificate for  k_top - k_R = alpha_R + sum_S beta_S X[S][R],  alpha, beta >= 0, alpha_top = 0.
    k: list of Fractions, X: list of lists of Fractions (rows S, columns R).  Returns (ok, beta, alpha, strict)."""
    ns, nt = len(k), len(X)
    allowed = [S for S in range(nt) if X[S][top] == 0]
    others = [R for R in range(ns) if R != top]
    alpha0 = [k[top] - k[R] for R in range(ns)]
    if all(a >= 0 for a in alpha0):                                # Casimir criterion: beta = 0
        return True, {}, alpha0, all(alpha0[R] > 0 for R in others)
    if not allowed:
        return False, None, None, False
    # float LP: maximise t s.t. sum_S beta_S X[S][R] + t <= k_top - k_R (R != top), 0 <= t <= 1, beta >= 0
    A = np.array([[float(X[S][R]) for S in allowed] + [1.0] for R in others])
    b = np.array([float(k[top] - k[R]) for R in others])
    cobj = np.zeros(len(allowed) + 1); cobj[-1] = -1.0
    res = linprog(cobj, A_ub=A, b_ub=b, bounds=[(0, None)] * len(allowed) + [(None, 1.0)], method='highs')
    if res.status != 0 or res.x[-1] < -1e-9:
        return False, None, None, False
    for maxden in (1, 2, 4, 8, 16, 64, 256, 1024, 10 ** 4, 10 ** 6, 10 ** 9):
        beta = {S: Fraction(float(v)).limit_denominator(maxden) for S, v in zip(allowed, res.x[:-1])}
        beta = {S: (v if v > 0 else Fraction(0)) for S, v in beta.items()}
        alpha = [k[top] - k[R] - sum(beta[S] * X[S][R] for S in allowed) for R in range(ns)]
        if all(a >= 0 for a in alpha) and alpha[top] == 0:
            strict = all(alpha[R] > 0 for R in others)
            return True, beta, alpha, strict
    return False, None, None, False


# ---------------------------------------------------------------- real structure


def real_structure(eng_c, CV):
    """For a real representation: unitary U with U^dag T_a U imaginary antisymmetric.  Returns U, S, error."""
    d = eng_c.d
    rng = np.random.default_rng(3)
    for attempt in range(5):
        X0 = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        X0 = X0 + X0.T
        w, wt, (basis, Uk) = spectral(eng_c.op_s, X0)
        j = int(np.argmin(w))
        if abs(w[j] + CV) > 1e-6 * max(1.0, CV):
            continue
        S = sum(Uk[i, j] * basis[i] for i in range(len(basis)))
        break
    else:
        raise RuntimeError('no symmetric singlet found')
    S = S / np.sqrt(np.real(np.trace(S @ S.conj().T)) / d)
    ph = np.trace(S @ S.conj().T)
    A, B = np.real(S), np.imag(S)
    t = 0.7391
    wv, O = np.linalg.eigh(np.cos(t) * A + np.sin(t) * B)
    D = np.diag(O.T @ S @ O)
    U = O * np.sqrt(D.astype(complex))[None, :]
    err = np.abs(U @ U.T - S).max() + np.abs(U.conj().T @ U - np.eye(d)).max()
    return U, S, float(err)


def real_engine(eng_c, U):
    worst = 0.0
    for T in eng_c.Ts[::max(1, len(eng_c.Ts) // 7)]:
        Tp = U.conj().T @ (T @ U)
        worst = max(worst, np.abs(np.real(Tp)).max(), np.abs(Tp + Tp.T).max())
    return RealWrap(eng_c, U), float(worst)


# ---------------------------------------------------------------- stabiliser


def _simple_names():
    tab = {}
    for r in range(1, 9):
        tab.setdefault((r * (r + 2), r), []).append(f'A{r}')
        if r >= 2:
            tab.setdefault((r * (2 * r + 1), r), []).append(f'B{r}' if r == 2 else f'B{r}/C{r}')
        if r >= 4:
            tab.setdefault((r * (2 * r - 1), r), []).append(f'D{r}')
    tab.setdefault((14, 2), []).append('G2')
    tab.setdefault((52, 4), []).append('F4')
    tab.setdefault((78, 6), []).append('E6')
    tab.setdefault((133, 7), []).append('E7')
    return tab


SIMPLE = _simple_names()


def name_ideal(dim, rank):
    if (dim, rank) in SIMPLE:
        return '|'.join(SIMPLE[(dim, rank)])
    # sums of two or three simple algebras
    keys = list(SIMPLE.keys())
    sols = []
    for a, b in itertools.combinations_with_replacement(keys, 2):
        if a[0] + b[0] == dim and a[1] + b[1] == rank:
            sols.append(SIMPLE[a][0] + '+' + SIMPLE[b][0])
    if not sols:
        for a, b, c in itertools.combinations_with_replacement(keys, 3):
            if a[0] + b[0] + c[0] == dim and a[1] + b[1] + c[1] == rank:
                sols.append('+'.join([SIMPLE[a][0], SIMPLE[b][0], SIMPLE[c][0]]))
    if sols:
        return '(' + ' or '.join(sols[:3]) + ')'
    return f'[dim {dim} rank {rank}]'


def stabiliser(M, f, tol=1e-7):
    """Structure of the unbroken subalgebra: null space of M in the generator basis with structure constants f."""
    w, U = np.linalg.eigh(M)
    null = U[:, w < tol * max(w.max(), 1e-300)]
    m = null.shape[1]
    if m == 0:
        return dict(dim=0, name='nothing', centre=0, ideals=[])
    g = np.einsum('abc,ai,bj->ijc', f, null, null, optimize=True)
    gl = np.einsum('ijc,cl->ijl', g, null)
    clos = float(np.abs(g - np.einsum('ijl,cl->ijc', gl, null)).max())
    C = np.einsum('ijm,ilm->jl', gl, gl)
    cw, cU = np.linalg.eigh(C)
    cmax = max(cw.max(), 1e-300)
    centre = int(np.sum(cw < 1e-7 * max(cmax, 1.0)))
    ideals = []
    rng = np.random.default_rng(5)
    nzw = [(v, i) for i, v in enumerate(cw) if v >= 1e-7 * max(cmax, 1.0)]
    groups = []
    for v, i in nzw:
        if groups and abs(v - groups[-1][0]) < 1e-6 * cmax:
            groups[-1][1].append(i)
        else:
            groups.append([v, [i]])
    for v, idxs in groups:
        Bi = cU[:, idxs]                                              # (m, nI)
        x = Bi @ rng.normal(size=len(idxs))
        ad = np.einsum('i,ijl->jl', x, gl)
        adI = Bi.T @ ad @ Bi
        sv = np.linalg.svd(adI, compute_uv=False)
        rank = int(np.sum(sv < 1e-7 * max(sv.max(), 1e-300)))
        ideals.append((len(idxs), rank))
    ideals.sort(reverse=True)
    parts = [name_ideal(dm, rk) for dm, rk in ideals]
    if centre:
        parts.append(f'U(1)^{centre}' if centre > 1 else 'U(1)')
    return dict(dim=m, name=' x '.join(parts) if parts else 'nothing', centre=centre, ideals=ideals, closure=clos)
