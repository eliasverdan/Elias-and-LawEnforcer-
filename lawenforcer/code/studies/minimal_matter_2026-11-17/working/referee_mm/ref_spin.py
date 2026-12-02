"""Referee check of (T), Test MM. Independent of the author's code and of the branching rules.

Construction: fermionic Fock space on m qubits; every gamma matrix and every generator (1/2) g_i g_j is a
monomial matrix (one nonzero entry per row), stored as (perm, phase). S = even-parity states (N even) or the whole
Fock space with the parity operator as last gamma (N odd). Block 1 = first p indices, block 2 = last q.

For each (p,q), 1 <= N <= NMAX:
  inv_sym, inv_alt : dimensions of the K-invariant symmetric / antisymmetric bilinear forms on S, computed as the
                     joint kernel of the generators on the zero-weight part of S (x) S (weights of a maximal torus
                     of K that is diagonal in a suitably chosen pairing), split by the swap operator.
  lin, cub         : Tr T_a = 0; Tr(T_a {T_b, T_c}) = 0 for ALL triples of basis generators of Lie(K) (N <= NFULL);
                     for larger N on a maximal torus of K (all monomials of degree 1 and 3).
  Witten indices   : from traces, for so(3), so(4), so(5) blocks.
Run: py -3.11 ref_spin.py > ref_spin_output.txt
"""
import itertools, sys
import numpy as np

NMAX = 18
NFULL = 12

class Mono:
    """monomial matrix: (M v)[perm[s]] = phase[s] v[s]"""
    __slots__ = ('perm', 'phase')
    def __init__(self, perm, phase):
        self.perm = perm; self.phase = phase
    def __matmul__(self, other):       # self after other
        return Mono(self.perm[other.perm], self.phase[other.perm] * other.phase)
    def dense(self):
        d = len(self.perm); M = np.zeros((d, d), complex)
        M[self.perm, np.arange(d)] = self.phase
        return M

def gammas(N):
    m = N // 2
    d = 2 ** m
    s = np.arange(d)
    G = []
    for k in range(m):
        bit = (s >> k) & 1
        jw = np.ones(d)
        for l in range(k):
            jw = jw * (1 - 2 * ((s >> l) & 1))
        flip = s ^ (1 << k)
        # a_k + a_k^dagger
        G.append(Mono(flip, jw.astype(complex)))
        # i(a_k - a_k^dagger): on |0> -> -i|1> ; on |1> -> +i|0>
        G.append(Mono(flip, jw * np.where(bit == 0, -1j, 1j)))
    par = np.ones(d)
    for l in range(m):
        par = par * (1 - 2 * ((s >> l) & 1))
    if N % 2 == 1:
        G.append(Mono(s.copy(), par.astype(complex)))
        keep = s
    else:
        keep = s[par > 0]
    return G, keep

def restrict(M, keep, index):
    """restrict a parity-preserving monomial matrix to the kept states"""
    return Mono(index[M.perm[keep]], M.phase[keep])

def analyse(p, q):
    N = p + q
    G, keep = gammas(N)
    # sanity: Clifford relations on a few pairs
    d_full = len(G[0].perm)
    index = -np.ones(d_full, int); index[keep] = np.arange(len(keep))
    d = len(keep)
    # reorder the gammas so that a maximal torus of K is diagonal: pair indices inside each block first.
    blk1 = list(range(p)); blk2 = list(range(p, N))
    # choose the assignment of Fock gammas to vector indices: within-block pairs get the Fock pairs (2k, 2k+1)
    order = []
    pairs1 = [(blk1[2 * i], blk1[2 * i + 1]) for i in range(p // 2)]
    pairs2 = [(blk2[2 * i], blk2[2 * i + 1]) for i in range(q // 2)]
    left = ([blk1[-1]] if p % 2 else []) + ([blk2[-1]] if q % 2 else [])
    assign = {}
    slot = 0
    for (i, j) in pairs1 + pairs2:
        assign[i] = slot; assign[j] = slot + 1; slot += 2
    for i in left:
        assign[i] = slot; slot += 1
    assert slot == N
    g = [G[assign[i]] for i in range(N)]
    gens = {}
    for blk in (blk1, blk2):
        for i, j in itertools.combinations(blk, 2):
            M = g[i] @ g[j]
            gens[(i, j)] = restrict(Mono(M.perm, 0.5 * M.phase), keep, index)
    if not gens:
        return dict(dim=d, inv_sym=d * (d + 1) // 2, inv_alt=d * (d - 1) // 2, lin=True, cub=True, idx=[], rankK=0)
    torus = [gens[pr] for pr in pairs1 + pairs2]
    for t in torus:
        assert np.array_equal(t.perm, np.arange(d))
    # weights (imaginary parts of the diagonal entries)
    Wt = np.array([np.round((t.phase / 1j).real * 2).astype(int) for t in torus]).T if torus else np.zeros((d, 0), int)
    # generating set: adjacent pairs inside each block
    gen_set = [gens[(blk[i], blk[i + 1])] for blk in (blk1, blk2) for i in range(len(blk) - 1)]
    # zero-weight subspace of S (x) S
    from collections import defaultdict
    byw = defaultdict(list)
    for a in range(d):
        byw[tuple(Wt[a])].append(a)
    Z = [(a, b) for a in range(d) for b in byw.get(tuple(-Wt[a]), [])]
    zi = {ab: n for n, ab in enumerate(Z)}
    nz = len(Z)
    C = np.zeros((nz, nz), complex)
    # L_X(M) = X^T M + M X on bilinear forms  <->  action of -X^T (x) 1 - 1 (x) X^T ; on basis e_a (x) e_b use X (x) 1 + 1 (x) X
    for X in gen_set:
        rows = {}
        cols_data = []
        for n, (a, b) in enumerate(Z):
            for tgt, ph in (((int(X.perm[a]), b), X.phase[a]), ((a, int(X.perm[b])), X.phase[b])):
                r = rows.setdefault(tgt, len(rows))
                cols_data.append((r, n, ph))
        L = np.zeros((len(rows), nz), complex)
        for r, n, ph in cols_data:
            L[r, n] += ph
        C += L.conj().T @ L
    if nz:
        ev, U = np.linalg.eigh(C)
        tol = 1e-9 * max(1.0, ev.max())
        ker = U[:, ev < tol]
        gap = float(ev[ev >= tol].min()) if (ev >= tol).any() else float('inf')
    else:
        ker = np.zeros((0, 0)); gap = float('inf')
    nul = ker.shape[1]
    # swap operator on Z
    P = np.zeros((nz, nz))
    for n, (a, b) in enumerate(Z):
        P[zi[(b, a)], n] = 1
    trP = np.trace(ker.conj().T @ P @ ker).real if nul else 0.0
    inv_sym = int(round((nul + trP) / 2)); inv_alt = int(round((nul - trP) / 2))
    # anomalies
    if N <= NFULL:
        D = [x.dense() for x in gens.values()]
        lin = all(abs(np.trace(x)) < 1e-12 for x in D)
        cub = True
        for a in range(len(D)):
            for b in range(a, len(D)):
                AB = D[a] @ D[b] + D[b] @ D[a]
                for c in range(b, len(D)):
                    if abs(np.sum(AB * D[c].T)) > 1e-12:
                        cub = False
        how = 'all d_abc'
    else:
        r = Wt.shape[1]
        lin = all(Wt[:, i].sum() == 0 for i in range(r))
        cub = all((Wt[:, i] * Wt[:, j] * Wt[:, k]).sum() == 0
                  for i in range(r) for j in range(i, r) for k in range(j, r))
        how = 'torus'
    idx = []
    for blk in (blk1, blk2):
        n = len(blk)
        tr2 = lambda M: float(np.sum(M.phase[M.perm[M.perm] == np.arange(d)] * M.phase[M.perm][M.perm[M.perm] == np.arange(d)]).real)
        if n == 3:
            J = gens[(blk[0], blk[1])].dense()
            idx.append(('so3', int(round(-2 * np.trace(J @ J).real))))
        if n == 4:
            for sgn, nm in ((1, 'su2a'), (-1, 'su2b')):
                J = 0.5 * (gens[(blk[0], blk[1])].dense() + sgn * gens[(blk[2], blk[3])].dense())
                idx.append((nm, int(round(-2 * np.trace(J @ J).real))))
        if n == 5:
            J = gens[(blk[0], blk[1])].dense()
            idx.append(('sp2', int(round(-np.trace(J @ J).real))))
    return dict(dim=d, inv_sym=inv_sym, inv_alt=inv_alt, lin=lin, cub=cub, idx=idx, gap=gap, how=how, nz=nz)

def theorem(p, q):
    return p % 2 == 0 and q % 2 == 0 and (p + q) % 4 == 2 and p + q >= 10

if __name__ == '__main__':
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else NMAX
    okT = True
    weak_extra = []
    mingap = float('inf')
    for N in range(1, nmax + 1):
        strong = []; weak = []
        for q in range(0, N + 1):
            p = N - q
            r = analyse(p, q)
            if p + q >= 2 and not (p <= 1 and q <= 1):
                mingap = min(mingap, r.get('gap', float('inf')))
            wit = all(v % 2 == 0 for _, v in r['idx'])
            x1_strong = (r['inv_sym'] + r['inv_alt'] == 0)
            x1_weak = (r['inv_sym'] == 0)
            ps = x1_strong and r['lin'] and r['cub'] and wit
            pw = x1_weak and r['lin'] and r['cub'] and wit
            if ps != theorem(p, q):
                okT = False
                print(f"  (T) FAILS at ({p},{q}): {r}")
            if ps: strong.append((p, q))
            if pw and not ps:
                weak.append((p, q)); weak_extra.append((p, q, r['dim'], r['inv_alt'], r['idx']))
            if N in (6, 10) or (pw and not ps):
                print(f"   ({p},{q}): dim {r['dim']} inv_sym {r['inv_sym']} inv_alt {r['inv_alt']} lin {r['lin']} cub {r['cub']} "
                      f"[{r.get('how')}] idx {r['idx']}")
        print(f"N = {N:2d}: pass (no bilinear form at all): {strong if strong else 'none'}")
        print(f"        pass additionally if 'chiral' = no SYMMETRIC invariant form (no mass term): {weak if weak else 'none'}")
        sys.stdout.flush()
    print(f"(T) as registered (strong X1) holds for all N <= {nmax}: {okT}")
    print(f"smallest nonzero eigenvalue met in the kernel computations: {mingap:.3e}")
    print("signatures that pass with the weak (mass-term) reading of chirality but not with the registered one:")
    for x in weak_extra:
        print("   ", x)
