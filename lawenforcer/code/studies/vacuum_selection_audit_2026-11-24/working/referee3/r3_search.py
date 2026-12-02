"""r3_search.py -- referee 3: structured attempts to beat the highest-weight orbit in 'NUMERICAL' entries.
Strategies: (a) random complex starts; (b) real tensors (real coefficients in the tensor-product basis);
(c) sparse combinations of weight vectors (restricted optimum, then released); (d) pairs/triples of extremal-weight vectors;
(e) vectors invariant under subalgebras (restricted optimum in the invariant subspace, then released)."""
import sys, time, itertools
import numpy as np
from ref_lib import *

rng = np.random.default_rng(2026)


def sub_U(T, C2=None, dim=None):
    comps = components(T)
    c = comps[-1] if C2 is None else min(comps, key=lambda x: abs(x[0] - C2))
    if dim is not None:
        assert c[1] == dim, (c[1], dim)
    U = c[2]
    R = np.array([U.conj().T @ t @ U for t in T])
    return (R + R.conj().transpose(0, 2, 1)) / 2, U


def embed_block(N, idx, mats):
    out = []
    for m in mats:
        A = np.zeros((N, N), complex)
        for a, i in enumerate(idx):
            for b, j in enumerate(idx):
                A[i, j] = m[a, b]
        out.append(A)
    return out


def so_block(N, idx):
    out = []
    for a in range(len(idx)):
        for b in range(a + 1, len(idx)):
            A = np.zeros((N, N), complex); A[idx[a], idx[b]] = 1j; A[idx[b], idx[a]] = -1j; out.append(A)
    return out


def su_block(N, idx):
    return embed_block(N, idx, list(su_fund(len(idx)))) if len(idx) > 1 else []


def sp4_block(N, idx):
    J = np.zeros((4, 4)); J[0, 1] = J[2, 3] = 1; J[1, 0] = J[3, 2] = -1
    G = su_fund(4)
    # X in su(4) with X^T J + J X = 0
    rows = np.array([(g.T @ J + J @ g).ravel() for g in G]).T
    rows = np.vstack([rows.real, rows.imag])
    u, s, vt = np.linalg.svd(rows)
    null = vt[np.sum(s > 1e-9):]
    assert len(null) == 10
    return embed_block(N, idx, [np.einsum('a,aij->ij', c, G) for c in null])


def spin_block(N, idx):
    j = (len(idx) - 1) / 2
    return embed_block(N, idx, list(su2_spin(j)))


def diag_su2(N, idx1, idx2):
    """diagonal SU(2) acting on two doublets"""
    a = su2_spin(0.5)
    return [x + y for x, y in zip(embed_block(N, idx1, list(a)), embed_block(N, idx2, list(a)))]


def rep_of(Xs, Tfund, T, nrm):
    """rep matrices of fundamental-representation elements Xs (list of N x N Hermitian) : sum_a tr(X T_a)/nrm T_a"""
    out = []
    for X in Xs:
        c = np.einsum('ij,aji->a', X, Tfund).real / nrm
        out.append(np.einsum('a,aij->ij', c, T))
    return out


def invariant_subspace(mats, tol=1e-8):
    if not mats:
        return None
    A = np.vstack(mats)
    u, s, vt = np.linalg.svd(A)
    r = int(np.sum(s > tol))
    return vt[r:].conj().T          # d x m


def run_case(name, T, Tfund, nrm, subalgs, cartan, U=None, n_rand=200, n_sparse=300, n_torus=80):
    t0 = time.time()
    d = T.shape[1]
    v = hw_vector(T)
    Fh = F(v, T)
    out = {}

    def consider(key, f):
        out[key] = max(out.get(key, 0), f / Fh)

    # (a) random complex
    cnt = 0
    for _ in range(n_rand):
        f, H = maximise(T, rng.normal(size=d) + 1j * rng.normal(size=d))
        consider('a random complex', f)
        cnt += f > Fh * (1 - 1e-7)
    out['a: fraction ending at F(hw)'] = cnt / n_rand
    # (b) real tensors
    if U is not None:
        B = U.conj().T
        for _ in range(60):
            x = rng.normal(size=B.shape[1]).astype(complex)
            f, H = maximise(T, B @ x, real=True, proj=B)
            consider('b real tensors (restricted)', f)
            f2, H2 = maximise(T, H + 1e-3 * (rng.normal(size=d) + 1j * rng.normal(size=d)))
            consider('b real tensors (released)', f2)
    # weight basis
    hc = np.einsum('k,kij->ij', rng.normal(size=len(cartan)), np.array(cartan))
    w, W = np.linalg.eigh(hc)
    wts = np.array([[np.vdot(W[:, i], c @ W[:, i]).real for c in cartan] for i in range(d)])
    # extremal weights: those with |mu|^2 maximal
    m2 = np.array([mu2(W[:, i], T) for i in range(d)])
    ext = [i for i in range(d) if m2[i] > m2.max() - 1e-7]
    out['n extremal weights'] = len(ext)
    # (d) pairs and triples of extremal weight vectors
    best_d = []
    for k in (2, 3):
        combos = list(itertools.combinations(ext, k))
        if len(combos) > 3000:
            combos = [combos[i] for i in rng.choice(len(combos), 3000, replace=False)]
        for cmb in combos:
            for trial in range(2):
                ph = np.exp(2j * np.pi * rng.random(k)) if trial else np.ones(k)
                H = sum(p * W[:, i] for p, i in zip(ph, cmb)) / np.sqrt(k)
                f = F(H, T)
                consider(f'd equal-weight {k} extremal vectors (no optimisation)', f)
                best_d.append((f, cmb))
    best_d.sort(key=lambda x: -x[0])
    for f, cmb in best_d[:40]:
        B = W[:, list(cmb)]
        f1, H1 = maximise(T, B @ np.ones(len(cmb), complex), proj=B)
        consider('d extremal vectors (restricted optimum)', f1)
        f2, H2 = maximise(T, H1 + 1e-3 * (rng.normal(size=d) + 1j * rng.normal(size=d)))
        consider('d extremal vectors (released)', f2)
    # (c) sparse weight-vector combinations
    for _ in range(n_sparse):
        k = int(rng.integers(2, 6))
        idx = rng.choice(d, k, replace=False)
        B = W[:, idx]
        c0 = rng.normal(size=k) + 1j * rng.normal(size=k)
        f1, H1 = maximise(T, B @ c0, proj=B)
        consider('c sparse weight vectors (restricted optimum)', f1)
        f2, H2 = maximise(T, H1 + 1e-3 * (rng.normal(size=d) + 1j * rng.normal(size=d)))
        consider('c sparse weight vectors (released)', f2)
    # (e) subalgebra-invariant vectors
    for sname, Xs in subalgs:
        mats = rep_of(Xs, Tfund, T, nrm)
        B = invariant_subspace(mats)
        m = 0 if B is None else B.shape[1]
        if m == 0:
            out[f'e inv[{sname}] dim 0'] = 0.0
            continue
        bestr = 0; bestf = 0
        for _ in range(6 if m > 1 else 1):
            c0 = rng.normal(size=m) + 1j * rng.normal(size=m)
            f1, H1 = maximise(T, B @ c0, proj=B)
            bestr = max(bestr, f1)
            f2, H2 = maximise(T, H1 + 1e-3 * (rng.normal(size=d) + 1j * rng.normal(size=d)))
            bestf = max(bestf, f2)
        out[f'e inv[{sname}] dim {m} restricted'] = bestr / Fh
        consider('e subalgebra-invariant (released), all', bestf)
        consider('e subalgebra-invariant (restricted), all', bestr)
    # (e') random rational U(1) directions in the Cartan: invariant = weight vectors of zero charge
    for _ in range(n_torus):
        q = rng.integers(-3, 4, size=len(cartan))
        ch = wts @ q
        idx = np.where(np.abs(ch) < 1e-7)[0]
        if len(idx) < 2 or len(idx) > d - 1:
            continue
        B = W[:, idx]
        c0 = rng.normal(size=len(idx)) + 1j * rng.normal(size=len(idx))
        f1, H1 = maximise(T, B @ c0, proj=B)
        consider("e' U(1)-invariant subspaces (restricted)", f1)
    print(f'=== {name}: dim {d}, F(hw) = {Fh:.6f}   [{time.time() - t0:.0f}s]')
    for k in sorted(out):
        val = out[k]
        print(f'    {k:60s} {val:.8f}' if isinstance(val, float) else f'    {k:60s} {val}')
    mx = max(val for k, val in out.items() if isinstance(val, float) and not k.startswith('a: fraction'))
    print(f'    >>> best ratio over everything: {mx:.10f}   ({"BEATS hw" if mx > 1 + 1e-7 else "nothing beats hw"})', flush=True)


def su_cartan(N, Tf, T):
    diag = [np.diag([1.0 if i == k else (-1.0 if i == k + 1 else 0) for i in range(N)]).astype(complex) for k in range(N - 1)]
    return rep_of(diag, Tf, T, 1.0)


which = sys.argv[1:]

if 'su5' in which:
    N = 5; f5 = su_fund(5)
    t10, U10 = sub_U(tensor(f5, f5), C2=36 / 5, dim=10)
    subalgs = [
        ('so5', so_block(N, [0, 1, 2, 3, 4])), ('so4', so_block(N, [0, 1, 2, 3])), ('so3 (3 of 5)', so_block(N, [0, 1, 2])),
        ('so3 x so2', so_block(N, [0, 1, 2]) + so_block(N, [3, 4])), ('so2 x so2', so_block(N, [0, 1]) + so_block(N, [2, 3])),
        ('su2 principal (spin 2)', spin_block(N, [0, 1, 2, 3, 4])), ('su2 spin 3/2 + 0', spin_block(N, [0, 1, 2, 3])),
        ('su2 spin 1 + 0 + 0', spin_block(N, [0, 1, 2])), ('su2 spin1 + spin 1/2', [a + b for a, b in zip(spin_block(N, [0, 1, 2]), spin_block(N, [3, 4]))]),
        ('su2 2+1+1+1', su_block(N, [0, 1])), ('su2 x su2 (2+2+1)', su_block(N, [0, 1]) + su_block(N, [2, 3])),
        ('su2 diag (2+2+1)', diag_su2(N, [0, 1], [2, 3])), ('su3', su_block(N, [0, 1, 2])),
        ('su3 x su2', su_block(N, [0, 1, 2]) + su_block(N, [3, 4])), ('su4', su_block(N, [0, 1, 2, 3])),
        ('sp4', sp4_block(N, [0, 1, 2, 3])), ('so3 x su2', so_block(N, [0, 1, 2]) + su_block(N, [3, 4])),
        ('su2 x so2', su_block(N, [0, 1]) + so_block(N, [2, 3])), ('so3 principal in su3', spin_block(N, [0, 1, 2]) + su_block(N, [3, 4])),
        ('su2 diag of su3-so3 and su2', [a + b for a, b in zip(so_block(N, [0, 1, 2])[::-1], [np.sqrt(0.5) * x for x in embed_block(N, [3, 4], list(su2_spin(0.5)))])]),
    ]
    W45 = tensor(t10, dual(f5)); t45, U45 = sub_U(W45, None, 45)
    # tensor basis of the 45 inside 5(x)5(x)5bar: U10 (25x10) (x) 1_5 then U45
    Ufull45 = np.kron(U10, np.eye(5)) @ U45
    run_case('SU5 45', t45, f5, 1.0, subalgs, su_cartan(5, f5, t45), U=Ufull45)
    W50 = tensor(t10, t10); t50, U50 = sub_U(W50, None, 50)
    Ufull50 = np.kron(U10, U10) @ U50
    run_case('SU5 50', t50, f5, 1.0, subalgs, su_cartan(5, f5, t50), U=Ufull50)

if 'su3' in which:
    N = 3; f3 = su_fund(3)
    t6, U6 = sub_U(tensor(f3, f3), None, 6)
    t15, U15 = sub_U(tensor(t6, dual(f3)), None, 15)
    subalgs = [('so3', so_block(N, [0, 1, 2])), ('su2 2+1', su_block(N, [0, 1])), ('so2', so_block(N, [0, 1])),
               ('u1 (1,1,-2)', [np.diag([1, 1, -2]).astype(complex)]), ('u1 (1,-1,0)', [np.diag([1, -1, 0]).astype(complex)]),
               ('u1 (2,-1,-1)+so2', [np.diag([2, -1, -1]).astype(complex)] + so_block(N, [1, 2]))]
    run_case('SU3 15 = (2,1)', t15, f3, 1.0, subalgs, su_cartan(3, f3, t15), U=np.kron(U6, np.eye(3)) @ U15, n_rand=400, n_sparse=600)
    t10, U10 = sub_U(tensor(t6, f3), None, 10)
    t24, U24 = sub_U(tensor(t10, dual(f3)), None, 24)
    run_case('SU3 24 = (3,1)', t24, f3, 1.0, subalgs, su_cartan(3, f3, t24), U=None, n_rand=300, n_sparse=400)

if 'su4' in which:
    N = 4; f4 = su_fund(4)
    t10, U10 = sub_U(tensor(f4, f4), None, 10)
    t36, U36 = sub_U(tensor(t10, dual(f4)), None, 36)
    subalgs = [('so4', so_block(N, [0, 1, 2, 3])), ('so3', so_block(N, [0, 1, 2])), ('sp4', sp4_block(N, [0, 1, 2, 3])),
               ('su2 principal', spin_block(N, [0, 1, 2, 3])), ('su2 spin 1 + 0', spin_block(N, [0, 1, 2])), ('su2 2+1+1', su_block(N, [0, 1])),
               ('su2 x su2', su_block(N, [0, 1]) + su_block(N, [2, 3])), ('su2 diag', diag_su2(N, [0, 1], [2, 3])), ('su3', su_block(N, [0, 1, 2])),
               ('so2 x so2', so_block(N, [0, 1]) + so_block(N, [2, 3])), ('so3 x u1', so_block(N, [0, 1, 2]) + [np.diag([1, 1, 1, -3]).astype(complex)])]
    run_case('SU4 36 = (2,0,1)', t36, f4, 1.0, subalgs, su_cartan(4, f4, t36), U=np.kron(U10, np.eye(4)) @ U36)
    t6, U6 = sub_U(tensor(f4, f4), C2=5, dim=6)
    t20, U20 = sub_U(tensor(f4, t6), None, 20)
    t45, U45 = sub_U(tensor(t20, f4), None, 45)
    run_case('SU4 45 = (2,1,0)', t45, f4, 1.0, subalgs, su_cartan(4, f4, t45), U=None)
    # control: the same machinery must find the known 0.6 % counterexample in the (1,1,0)
    run_case('CONTROL SU4 20 = (1,1,0) [claimed 1.006380]', t20, f4, 1.0, subalgs, su_cartan(4, f4, t20), U=np.kron(np.eye(4), U6) @ U20, n_rand=100, n_sparse=100)
