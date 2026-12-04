"""ref_lib.py -- the referee's own library for Test S2 (8 Nov 2026). It does not import s2_lib.

Record objects used (read-only import): scripts/fst_check2.py (Gam, C, chi_p, chi_m, P4, P4b, PL, PR, pi_CC, E6, E4,
g6, g4, chi6, chi4, so6, suL, suR). Everything else is written here from the definitions:
  states psiL(I, s) = e4[I] (x) e2L[s], psiR(I, t) = e4[I] (x) e2R[t] (fst_check3 l.19-24 / dt_fin conventions);
  the Dirac block (Hermitian Euclidean form, normalised as dt_fin's beta . to_menu);
  the Majorana block D_M(H) = sum_ij H_ij |J psi_i><psi_j| + h.c. (i = 2I + t), Euclidean form beta . D_M;
  the conditions; the complex algebra (BFS closure) and its structure from its CENTRE (not from the commutant);
  the commutant directly (null space against random elements); the real algebra (closure with pivoted QR).
"""
import sys
import os
import io
import pathlib
import contextlib
import itertools

sys.dont_write_bytecode = True
import numpy as np
import scipy.linalg as sla

HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = HERE.parents[2] / 'scripts'
if str(SCRIPTS) not in sys.path:
    sys.path.append(str(SCRIPTS))           # appended (not first); scripts/_deps is never added
_cwd = os.getcwd()
os.chdir(str(HERE))                         # fst_check2 writes a marker file fst_state.npy into the cwd
with contextlib.redirect_stdout(io.StringIO()):
    import fst_check2 as R2                 # record: the one-family geometry
os.chdir(_cwd)

N1 = 32
I8, I4 = np.eye(8), np.eye(4)
Cm = R2.C
Ci = np.linalg.inv(Cm)
chi_p, chi_m = R2.chi_p, R2.chi_m
gF = chi_p @ chi_m
P4, P4b, PL, PR = R2.P4, R2.P4b, R2.PL, R2.PR
beta = chi_m


def Jc(X):
    return Cm @ np.conj(X) @ Ci


def Jv(v):
    return Cm @ np.conj(v)


def opp(X):
    """X^o = J X^* J^-1."""
    return Jc(X.conj().T)


def bvec(P, k):
    idx = np.where(np.abs(np.diag(P)) > 0.5)[0]
    v = np.zeros(P.shape[0], complex)
    v[idx[k]] = 1.0
    return v


e4 = [bvec((I8 + R2.chi6) / 2, k) for k in range(4)]
e2R = [bvec((I4 - R2.chi4) / 2, k) for k in range(2)]
e2L = [bvec((I4 + R2.chi4) / 2, k) for k in range(2)]


def psiL(I, s):
    return np.kron(e4[I], e2L[s])


def psiR(I, t):
    return np.kron(e4[I], e2R[t])


PSIR = [psiR(I, t) for I in range(4) for t in range(2)]
A_PS = [R2.pi_CC(e, np.zeros((4, 4))) for e in R2.E6] + [R2.pi_CC(np.zeros((8, 8)), e) for e in R2.E4]
PS_LIE = list(R2.so6) + list(R2.suL) + list(R2.suR)        # 15 + 3 + 3 anti-Hermitian generators on H_F

# projectors onto sectors (built from the states)
def proj(vs):
    return sum(np.outer(v, v.conj()) for v in vs)


P_part = proj([psiL(I, s) for I in range(4) for s in range(2)] + [psiR(I, t) for I in range(4) for t in range(2)])
P_anti = np.eye(N1) - P_part
P_lep_anti = proj([Jv(psiL(3, s)) for s in range(2)] + [Jv(psiR(3, t)) for t in range(2)])
P_lep_part = proj([psiL(3, s) for s in range(2)] + [psiR(3, t) for t in range(2)])


# ------------------------------------------------------------------------------------------------ the Dirac operator
def yuk_from_ps(p1u, p15u, p1d, p15d):
    """(1,2,2) + (15,2,2)_{B-L}: y_q = Phi1 + Phi15, y_l = Phi1 - 3 Phi15 -> (y_u, y_nu, y_d, y_e)."""
    return p1u + p15u, p1u - 3 * p15u, p1d + p15d, p1d - 3 * p15d


def dirac_E(yu, ynu, yd, ye):
    """Hermitian Euclidean Dirac block, colour-diagonal; = beta . to_menu(sum y |psiL><psiR|) of dt_fin."""
    Y = np.zeros((N1, N1), complex)
    for I in range(4):
        up, dn = (ynu, ye) if I == 3 else (yu, yd)
        Y += up * np.outer(psiL(I, 0), psiR(I, 0).conj()) + dn * np.outer(psiL(I, 1), psiR(I, 1).conj())
    X = Y + Y.conj().T
    return (X + Jc(X)) / 4


def majorana_L(H):
    """sum_ij H_ij |J psi_i><psi_j| + h.c. (Krein form; J-real and Hermitian for symmetric H)."""
    X = np.zeros((N1, N1), complex)
    for i in range(8):
        for j in range(8):
            if H[i, j] != 0:
                X += H[i, j] * np.outer(Jv(PSIR[i]), PSIR[j].conj())
    return X + X.conj().T


def D_full(H, f, yuk):
    D = dirac_E(*yuk)
    if H is not None and f != 0:
        D = D + f * (beta @ majorana_L(H / np.linalg.norm(H)))
    return D


# ------------------------------------------------------------------------------------------------ three families
N3 = 96
C3 = np.kron(Cm, np.eye(3))
C3i = np.linalg.inv(C3)


def Jc3(X):
    return C3 @ np.conj(X) @ C3i


def dirac_E3(Yu, Ynu, Yd, Ye):
    Y = np.zeros((N3, N3), complex)
    for I in range(4):
        up, dn = (Ynu, Ye) if I == 3 else (Yu, Yd)
        Y += np.kron(np.outer(psiL(I, 0), psiR(I, 0).conj()), up) + np.kron(np.outer(psiL(I, 1), psiR(I, 1).conj()), dn)
    X = Y + Y.conj().T
    return (X + Jc3(X)) / 4


def majorana_L3(H, F):
    X = np.zeros((N3, N3), complex)
    for i in range(8):
        for j in range(8):
            if H[i, j] != 0:
                X += H[i, j] * np.kron(np.outer(Jv(PSIR[i]), PSIR[j].conj()), F)
    return X + X.conj().T


def D_full3(H, f, F, Ys):
    D = dirac_E3(*Ys)
    if H is not None and f != 0:
        D = D + f * (np.kron(beta, np.eye(3)) @ majorana_L3(H / np.linalg.norm(H), F))
    return D


# ------------------------------------------------------------------------------------------------ orbit representatives
def ev8(I, t):
    v = np.zeros(8, complex)
    v[2 * I + t] = 1.0
    return v


def sym_split(H):
    """(10,1,3) and (6,1,1) parts: symmetric-symmetric and antisymmetric-antisymmetric in (colour, SU(2)_R)."""
    T = H.reshape(4, 2, 4, 2)
    S = (T + T.transpose(2, 1, 0, 3)) / 2
    S = (S + S.transpose(0, 3, 2, 1)) / 2
    A = (T - T.transpose(2, 1, 0, 3)) / 2
    A = (A - A.transpose(0, 3, 2, 1)) / 2
    return S.reshape(8, 8), A.reshape(8, 8)


def orbits14():
    """the 14 representatives of PROTOCOL sec. 3, written from the protocol's text (not from s2_lib)."""
    o = {}
    o['D5'] = np.outer(ev8(3, 0), ev8(3, 0))
    v = (ev8(3, 0) + ev8(2, 1)) / np.sqrt(2)
    o['E'] = np.outer(v, v)
    for lab, th in (('R1(pi/16)', np.pi / 16), ('R1(pi/8)', np.pi / 8), ('R1(3pi/16)', 3 * np.pi / 16)):
        v = np.cos(th) * ev8(3, 0) + np.sin(th) * ev8(2, 1)
        o[lab] = np.outer(v, v)
    o['CB'] = np.outer(ev8(3, 0), ev8(3, 0)) + np.outer(ev8(3, 1), ev8(3, 1))
    o['CB(1/2)'] = np.outer(ev8(3, 0), ev8(3, 0)) + 0.5 * np.outer(ev8(3, 1), ev8(3, 1))
    o['T(01)'] = np.outer(ev8(0, 0), ev8(0, 0)) + np.outer(ev8(1, 0), ev8(1, 0))
    o['T(23)'] = np.outer(ev8(2, 0), ev8(2, 0)) + np.outer(ev8(3, 0), ev8(3, 0))
    o['KB'] = sum(np.outer(ev8(I, 0), ev8(I, 0)) for I in range(4))
    o['S8'] = np.eye(8, dtype=complex)
    o['LK'] = sym_split(o['E'])[0]
    a = np.zeros((4, 4)); a[0, 1], a[1, 0] = 1, -1
    o['S6'] = np.kron(a, np.array([[0, 1], [-1, 0]])).astype(complex)
    v1 = (ev8(0, 0) + ev8(1, 1)) / np.sqrt(2)
    v2 = (ev8(2, 0) + ev8(3, 1)) / np.sqrt(2)
    o['ED'] = (np.outer(v1, v1) + np.outer(v2, v2)) / np.sqrt(2)
    return o


# ------------------------------------------------------------------------------------------------ real linear algebra
def vr(X):
    return np.concatenate([X.real.ravel(), X.imag.ravel()])


def unvr(v, n):
    return v[:n * n].reshape(n, n) + 1j * v[n * n:].reshape(n, n)


def real_null(cols, tol=1e-9):
    """null space (columns) of the real matrix whose columns are given."""
    M = np.array(cols).T
    m, k = M.shape
    if m >= k:
        u, s, vt = np.linalg.svd(M, full_matrices=False)
    else:
        u, s, vt = np.linalg.svd(M, full_matrices=True)
    r = int(np.sum(s > tol * max(1.0, s[0]))) if s.size else 0
    return vt[r:].T, s


def commutant_in_A(X, basis, tol=1e-9):
    """{a in span_R(basis): [X, a] = 0} as a list of matrices."""
    Nn, s = real_null([vr(X @ a - a @ X) for a in basis], tol)
    return [sum(c[k] * basis[k] for k in range(len(basis))) for c in Nn.T]


def first_order_equalizer(D, basis, Bbasis, tol=1e-9):
    """{a in span_R(basis): [[D, a], b^o] = 0 for all b in Bbasis} (the record's one-sided equalizer)."""
    bos = [opp(b) for b in Bbasis]
    cols = []
    for a in basis:
        Da = D @ a - a @ D
        cols.append(np.concatenate([vr(Da @ bo - bo @ Da) for bo in bos]))
    Nn, s = real_null(cols, tol)
    return [sum(c[k] * basis[k] for k in range(len(basis))) for c in Nn.T]


def stab_dim(DM, gens=None, tol=1e-9):
    gens = PS_LIE if gens is None else gens
    Nn, s = real_null([vr(X @ DM - DM @ X) for X in gens], tol)
    return Nn.shape[1]


# ------------------------------------------------------------------------------------------------ complex algebra
def _orth_new(N, Q, tol):
    """rows of N projected off span(Q) (orthonormal rows), returned as new orthonormal rows (rank decided by tol)."""
    if Q is not None and Q.shape[0]:
        N = N - (N @ Q.conj().T) @ Q
        N = N - (N @ Q.conj().T) @ Q
    if N.shape[0] == 0:
        return N, np.zeros(0)
    u, s, vt = np.linalg.svd(N, full_matrices=False)
    k = int(np.sum(s > tol))
    return vt[:k], s


def complex_closure(gens, n, tol=1e-9):
    """orthonormal rows (vec of n x n) spanning the unital complex algebra generated by gens (left-multiplication BFS,
    one generator at a time). Returns Q and the smallest accepted / largest rejected singular values (gap record)."""
    scale = max(1.0, max(np.linalg.norm(g) for g in gens))
    Q, s0 = _orth_new(np.array([np.eye(n).ravel()] + [g.ravel() for g in gens]), None, tol * scale)
    frontier = Q.copy()
    acc_min, rej_max = (s0[s0 > tol * scale].min() if np.any(s0 > tol * scale) else np.inf), \
        (s0[s0 <= tol * scale].max() if np.any(s0 <= tol * scale) else 0.0)
    while frontier.shape[0]:
        newF = []
        for g in gens:
            Nm = np.array([(g @ f.reshape(n, n)).ravel() for f in frontier])
            F, s = _orth_new(Nm, Q, tol * scale)
            if s.size:
                a = s[s > tol * scale]
                r = s[s <= tol * scale]
                if a.size:
                    acc_min = min(acc_min, a.min())
                if r.size:
                    rej_max = max(rej_max, r.max())
            if F.shape[0]:
                Q = np.vstack([Q, F])
                newF.append(F)
            if Q.shape[0] >= n * n:              # the full matrix algebra: nothing more to add
                return Q, dict(acc_min=float(acc_min), rej_max=float(rej_max))
        frontier = np.vstack(newF) if newF else np.zeros((0, n * n), complex)
    return Q, dict(acc_min=float(acc_min), rej_max=float(rej_max))


def rand_elem(Q, n, rng):
    c = rng.normal(size=Q.shape[0]) + 1j * rng.normal(size=Q.shape[0])
    return (c @ Q).reshape(n, n)


def commutant_dim_direct(Q, n, rng, tol=1e-9):
    """dim of {T in M_n : [T, x] = [T, y] = 0, x, x^*, y, y^* random in the algebra} (generically the commutant)."""
    xs = []
    for _ in range(2):
        x = rand_elem(Q, n, rng)
        xs += [x, x.conj().T]
    I = np.eye(n)
    # vec row-major: vec(T x - x T) = (I (x) x^T - x (x) I) vec(T)
    M = np.vstack([np.kron(I, x.T) - np.kron(x, I) for x in xs])
    s = np.linalg.svd(M, compute_uv=False)
    sc = max(1.0, s[0])
    k = int(np.sum(s < tol * sc))
    gap = float(s[-k - 1] / max(s[-k], 1e-300)) if 0 < k < len(s) else np.inf
    return k, gap


def structure_from_centre(Q, n, rng, tol=1e-8):
    """isotypic structure of the *-algebra spanned by the rows of Q, from its centre:
    centre = {z in alg : [z, x] = 0 for random x, x^*, y, y^* in alg}; minimal central projections from a random
    Hermitian central element; for each, k^2 = dim(alg p), m = rank(p) / k. Returns (dim alg, dim alg', list (k, m), ok)."""
    d = Q.shape[0]
    xs = []
    for _ in range(2):
        x = rand_elem(Q, n, rng)
        xs += [x, x.conj().T]
    B = Q.reshape(d, n, n)
    cols = []
    for x in xs:
        cols.append(np.einsum('kij,jl->kil', B, x) - np.einsum('ij,kjl->kil', x, B))
    M = np.concatenate([c.reshape(d, n * n) for c in cols], axis=1).T      # (4 n^2) x d, tall (d <= n^2)
    u, s, vt = np.linalg.svd(M, full_matrices=False)
    sc = max(1.0, s[0])
    r = int(np.sum(s > tol * sc))
    Zc = vt[r:].conj()                                                      # coefficient rows of central elements
    Z = [(c @ Q).reshape(n, n) for c in Zc]
    if len(Z) == 0:
        return d, -1, [], False
    h = sum(rng.normal() * (z + z.conj().T) for z in Z) + sum(rng.normal() * 1j * (z - z.conj().T) for z in Z)
    h = (h + h.conj().T) / 2
    w, V = np.linalg.eigh(h)
    scale = max(1.0, np.max(np.abs(w)))
    groups = [[0]]
    for i in range(1, n):
        if abs(w[i] - w[groups[-1][-1]]) <= 1e-7 * scale:
            groups[-1].append(i)
        else:
            groups.append([i])
    comps = []
    ok = True
    tot_k2 = 0
    for g in groups:
        Pg = V[:, g] @ V[:, g].conj().T
        rk = len(g)
        # k^2 = dim span{b p : b in alg}
        BP = np.einsum('kij,jl->kil', B, Pg).reshape(d, n * n)
        sv = np.linalg.svd(BP, compute_uv=False)
        k2 = int(np.sum(sv > 1e-8 * max(1.0, sv[0])))
        if k2 == 0:
            continue                       # p is the zero summand of a non-unital piece (should not occur)
        k = int(round(np.sqrt(k2)))
        if k * k != k2 or rk % k:
            ok = False
        comps.append((k, rk // k if k else 0))
        tot_k2 += k2
    ok = ok and (tot_k2 == d) and (len(comps) == len(Z))
    dimC = sum(k * k for k, m in comps)
    dimCp = sum(m * m for k, m in comps)
    return dimC, dimCp, comps, ok


def orders(D, Abasis, Jf=Jc):
    """absolute and relative residuals of order zero, order one and the second-order identity."""
    dA = [D @ a - a @ D for a in Abasis]
    JA = [Jf(a) for a in Abasis]
    JdA = [Jf(x) for x in dA]
    sA = max(1.0, max(np.linalg.norm(a) for a in Abasis))
    sD = max(np.linalg.norm(x) for x in dA)
    r0 = max(np.linalg.norm(a @ y - y @ a) for a in Abasis for y in JA)
    r1 = max(np.linalg.norm(x @ y - y @ x) for x in dA for y in JA)
    r2 = max(np.linalg.norm(x @ y - y @ x) for x in dA for y in JdA)
    return dict(r0=r0 / sA ** 2, r1=r1 / max(sA * sD, 1e-300), r2=r2 / max(sD ** 2, 1e-300), r1abs=r1, r2abs=r2, sD=sD)


def hodge_ref(D, Abasis, n=N1, Jf=Jc, rng=None, tol_ord=1e-9):
    """the referee's Hodge test: Cl by complex closure; dim Cl' from Cl's centre and directly; (b') on generators."""
    rng = np.random.default_rng(12345) if rng is None else rng
    dA = [D @ a - a @ D for a in Abasis]
    gens = list(Abasis) + dA + [x.conj().T for x in dA]
    Q, gapinfo = complex_closure(gens, n)
    dimC, dimCp, comps, ok = structure_from_centre(Q, n, rng)
    dimCp2, gap2 = commutant_dim_direct(Q, n, rng)
    o = orders(D, Abasis, Jf)
    # (b'): generators of Cl commute with generators of Cl^o (absolute, scaled by the generator norms)
    sg = max(np.linalg.norm(g) for g in gens)
    bp = max(np.linalg.norm(g @ opp_f(h, Jf) - opp_f(h, Jf) @ g) for g in gens for h in gens) / max(sg ** 2, 1e-300)
    holds = (bp < tol_ord) and (dimC == dimCp) and ok and (dimCp == dimCp2)
    return dict(dimCl=dimC, dimClp=dimCp, dimClp_direct=dimCp2, comps=comps, ok=ok, bprime=bp, holds=holds,
                Q=Q, gens=gens, gap_closure=gapinfo, gap_comm=gap2, **o)


def opp_f(X, Jf):
    return Jf(X.conj().T)


# ------------------------------------------------------------------------------------------------ real algebra
def real_closure(gens, n, tol=1e-9, maxdim=None):
    """orthonormal rows (real vec of n x n complex) spanning the unital REAL algebra generated by gens. Products are
    taken on both sides (g f and f g); new directions from an SVD of the residual, re-orthogonalised by QR."""
    scale = max(1.0, max(np.linalg.norm(g) for g in gens))
    rows = np.array([vr(np.eye(n, dtype=complex))] + [vr(g) for g in gens])
    u, s, vt = np.linalg.svd(rows, full_matrices=False)
    Q = vt[:int(np.sum(s > tol * scale))]
    frontier = Q.copy()
    rej_max, acc_min = 0.0, np.inf
    while frontier.shape[0]:
        newF = []
        for g in gens:
            for side in (0, 1):
                Nm = np.array([vr(g @ unvr(f, n)) if side == 0 else vr(unvr(f, n) @ g) for f in frontier])
                Nm = Nm - (Nm @ Q.T) @ Q
                Nm = Nm - (Nm @ Q.T) @ Q
                if Nm.shape[0] == 0:
                    continue
                u2, s, vt2 = np.linalg.svd(Nm, full_matrices=False)
                a = s[s > tol * scale]
                r = s[s <= tol * scale]
                if r.size:
                    rej_max = max(rej_max, r.max())
                if a.size:
                    acc_min = min(acc_min, a.min())
                    F = vt2[:a.size]
                    F = F - (F @ Q.T) @ Q
                    F, _ = np.linalg.qr(F.T)
                    F = F.T
                    Q = np.vstack([Q, F])
                    newF.append(F)
            if maxdim is not None and Q.shape[0] > maxdim:
                return Q, dict(acc_min=float(acc_min), rej_max=float(rej_max), truncated=True)
        frontier = np.vstack(newF) if newF else np.zeros((0, 2 * n * n))
    return Q, dict(acc_min=float(acc_min), rej_max=float(rej_max), truncated=False)


def real_closure_in(Qc, gens, n, tol=1e-9, drop_rel=1e-8):
    """the unital REAL algebra generated by gens, computed inside the complex algebra Cl spanned by the orthonormal rows
    Qc (vec of n x n): elements are stored by the real and imaginary parts of their coordinates in Qc (a real
    2d-dimensional space with the real Hilbert-Schmidt inner product), generators are normalised to unit Frobenius
    norm (this does not change the real algebra), products on both sides; the dimension is bounded by 2 d by
    construction. Returns (orthonormal coordinate rows Qr (k x 2d), info with the rank gaps and the residual of the
    generators outside Cl)."""
    d = Qc.shape[0]
    Qcc = Qc.conj()

    def coords(X):
        c = Qcc @ X.ravel()
        return np.concatenate([c.real, c.imag])

    def mat(r):
        return ((r[:d] + 1j * r[d:]) @ Qc).reshape(n, n)

    norms = [np.linalg.norm(g) for g in gens]
    gmax = max(norms)
    # generators below drop_rel x the largest are numerically zero (e.g. [D, a] for a commuting with D): dropped, so
    # that normalisation cannot turn round-off into a direction
    gs = [g / nm for g, nm in zip(gens, norms) if nm > drop_rel * gmax]
    n_dropped = len(gens) - len(gs)
    # residual of the generators outside Cl, absolute (relative to the largest generator)
    out_res = max(np.linalg.norm(g.ravel() - (Qcc @ g.ravel()) @ Qc) for g in gens) / gmax
    rows = np.array([coords(np.eye(n, dtype=complex) / np.sqrt(n))] + [coords(g) for g in gs])
    u, s, vt = np.linalg.svd(rows, full_matrices=False)
    Q = vt[:int(np.sum(s > tol))]
    acc_min = float(s[s > tol].min())
    rej_max = float(s[s <= tol].max()) if np.any(s <= tol) else 0.0
    frontier = Q.copy()
    while frontier.shape[0] and Q.shape[0] < 2 * d:
        newF = []
        for g in gs:
            for side in (0, 1):
                Nm = np.array([coords(g @ mat(f)) if side == 0 else coords(mat(f) @ g) for f in frontier])
                Nm = Nm - (Nm @ Q.T) @ Q
                Nm = Nm - (Nm @ Q.T) @ Q
                u2, s2, vt2 = np.linalg.svd(Nm, full_matrices=False)
                a = s2[s2 > tol]
                r = s2[s2 <= tol]
                if r.size:
                    rej_max = max(rej_max, float(r.max()))
                if a.size:
                    acc_min = min(acc_min, float(a.min()))
                    F = vt2[:a.size]
                    F = F - (F @ Q.T) @ Q
                    F, _ = np.linalg.qr(F.T)
                    F = F.T
                    Q = np.vstack([Q, F])
                    newF.append(F)
                if Q.shape[0] >= 2 * d:
                    break
            if Q.shape[0] >= 2 * d:
                break
        frontier = np.vstack(newF) if newF else np.zeros((0, 2 * d))
    return Q, dict(acc_min=acc_min, rej_max=rej_max, gens_outside_Cl=float(out_res), d=d, n_dropped=n_dropped)


def dist_in_coords(X, Qc, Qr):
    """relative distance of X from the real span Qr (coordinate rows inside Cl = rows of Qc)."""
    d = Qc.shape[0]
    c = Qc.conj() @ X.ravel()
    r = np.concatenate([c.real, c.imag])
    outside_Cl = np.linalg.norm(X.ravel() - c @ Qc)
    inside = np.linalg.norm(r - Qr.T @ (Qr @ r))
    return float(np.sqrt(outside_Cl ** 2 + inside ** 2) / max(np.linalg.norm(X), 1e-300))


def dist_to_span_real(X, Qr):
    v = vr(X)
    return float(np.linalg.norm(v - Qr.T @ (Qr @ v)) / max(np.linalg.norm(v), 1e-300))


def dist_to_span_complex(X, Qc):
    v = X.ravel()
    return float(np.linalg.norm(v - Qc.T @ (Qc.conj() @ v)) / max(np.linalg.norm(v), 1e-300))


def same_complex_span(Q1, Q2, tol=1e-8):
    M = np.vstack([Q1, Q2])
    s = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(s > tol * s[0])), Q1.shape[0], Q2.shape[0]


# ------------------------------------------------------------------------------------------------ Yukawa draws
def ysm_draw_s2(k):
    """S2's Y-SM draw k (the same seeds, for comparison of numbers)."""
    rng = np.random.default_rng(20261108 + k)
    c = [complex(rng.normal(), rng.normal()) for _ in range(4)]
    return yuk_from_ps(*c)


def ysm_draw_ref(k):
    """the referee's own draws (different seeds)."""
    rng = np.random.default_rng(777000 + k)
    c = [complex(rng.normal(), rng.normal()) for _ in range(4)]
    return yuk_from_ps(*c)


def yuk_T3A(ru, rd, yu=1.0, yd=0.37):
    return (yu * (1 + ru), yu * (1 - 3 * ru), yd * (1 + rd), yd * (1 - 3 * rd))


GRID = [-1.0, -0.5, -0.3, -0.0584, 0.0, 0.2, 1 / 3, 0.6, 1.0, 1.2835, 2.0]
