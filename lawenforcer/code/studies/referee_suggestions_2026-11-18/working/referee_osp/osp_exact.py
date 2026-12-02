# Referee script (18 Nov 2026). Independent, exact reproduction of claims (C) and (E) of NOTE.md sections 5.1 and 6.
# Construction differs from brst_dig.py / osp_rivals.py:
#   - osp(p,q|2N) is built from explicit generators X_AB e_C = e_A g_BC - (-1)^{|A||B|} e_B g_AC (integers), not from a
#     numerical null space;
#   - graded-symmetric / graded-antisymmetric tensors are realised on monomials e_A e_B (polynomials of degree two in
#     n commuting and 2N anticommuting variables);
#   - the invariant forms are written down from g and their invariance is verified exactly; the DIMENSION of the space
#     of invariant forms is bounded above by a rank computation modulo the prime 2^31 - 1 (rank mod p <= rank over Q, so
#     nullity mod p >= true nullity; with explicit independent invariants this pins the dimension exactly);
#   - signatures are exact (rational congruence diagonalisation).
# Run: py -3.11 osp_exact.py > osp_exact_output.txt
import itertools, sys
from fractions import Fraction as Fr
import numpy as np
P = 2147483647

# ------------------------------------------------------------------ exact helpers
def rref_modp(A):
    A = np.array(A, dtype=np.int64) % P
    rows, cols = A.shape; r = 0
    for c in range(cols):
        if r == rows: break
        piv = np.nonzero(A[r:, c])[0]
        if len(piv) == 0: continue
        i = r + piv[0]
        if i != r: A[[r, i]] = A[[i, r]]
        inv = pow(int(A[r, c]), P - 2, P); A[r] = (A[r] * inv) % P
        nz = np.nonzero(A[:, c])[0]; nz = nz[nz != r]
        if len(nz): A[nz] = (A[nz] - np.outer(A[nz, c], A[r])) % P
        r += 1
    return A[:r]
def rank_modp(A):
    A = np.array(A, dtype=np.int64)
    if A.size == 0: return 0
    return rref_modp(A).shape[0]
def fr_rref(M):
    M = [[Fr(x) for x in row] for row in M]; rows = len(M); cols = len(M[0]) if rows else 0
    r = 0; pivs = []
    for c in range(cols):
        if r == rows: break
        p = next((i for i in range(r, rows) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        d = M[r][c]; M[r] = [x / d for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] != 0:
                f = M[i][c]; M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        pivs.append(c); r += 1
    return M[:r], pivs
def fr_rank(M):
    if len(M) == 0 or len(M[0]) == 0: return 0
    return len(fr_rref(M)[1])
def fr_null(M, cols):
    """basis (list of column vectors) of {x : M x = 0}"""
    if len(M) == 0: return [[Fr(int(i == j)) for i in range(cols)] for j in range(cols)]
    R, pivs = fr_rref(M); free = [c for c in range(cols) if c not in pivs]; out = []
    for f in free:
        v = [Fr(0)] * cols; v[f] = Fr(1)
        for i, pc in enumerate(pivs): v[pc] = -R[i][f]
        out.append(v)
    return out
def inertia(M):
    M = [[Fr(x) for x in row] for row in M]; n = len(M); pos = neg = 0; idx = list(range(n))
    while idx:
        piv = next((i for i in idx if M[i][i] != 0), None)
        if piv is None:
            found = next(((i, j) for i in idx for j in idx if M[i][j] != 0), None)
            if not found: break
            i, j = found
            for c in range(n): M[i][c] += M[j][c]
            for r in range(n): M[r][i] += M[r][j]
            piv = i
        d = M[piv][piv]; pos += d > 0; neg += d < 0
        for r in idx:
            if r != piv and M[r][piv] != 0:
                f = M[r][piv] / d
                for c in range(n): M[r][c] -= f * M[piv][c]
                for rr in range(n): M[rr][r] -= f * M[rr][piv]
        idx.remove(piv)
    return (int(pos), int(neg), n - int(pos) - int(neg))
def _f(x): return x if isinstance(x, Fr) else Fr(int(x))
def tofr(A): return [[_f(x) for x in row] for row in np.array(A)]
def modp_arr(R):
    if R.dtype != object: return np.array(R, dtype=np.int64) % P
    return np.array([[(x.numerator % P) * pow(x.denominator, P - 2, P) % P for x in row] for row in R], dtype=np.int64)
def matmul(A, B):
    return [[sum(a * b for a, b in zip(row, col)) for col in zip(*B)] for row in A]

# ------------------------------------------------------------------ the superalgebra
class OSp:
    def __init__(self, n, N, neg=1, scale=1):
        """R^{n-neg,neg | 2N}; eta = diag(-1,...,+1,...); odd metric = scale * eps on each pair."""
        self.n, self.N = n, N; D = n + 2 * N; self.D = D
        self.par = [0] * n + [1] * (2 * N)
        g = np.zeros((D, D), dtype=np.int64)
        for m in range(n): g[m, m] = -1 if m < neg else 1
        for j in range(N):
            g[n + 2 * j, n + 2 * j + 1] = scale; g[n + 2 * j + 1, n + 2 * j] = -scale
        self.g = g
        self.gens = {}                                   # (A,B) -> (matrix, parity)
        for A in range(D):
            for B in range(A, D):
                if A == B and self.par[A] == 0: continue
                M = np.zeros((D, D), dtype=np.int64); s = (-1) ** (self.par[A] * self.par[B])
                for C in range(D):
                    M[A, C] += g[B, C]; M[B, C] -= s * g[A, C]
                self.gens[(A, B)] = (M, (self.par[A] + self.par[B]) % 2)
        self.sig = np.diag([(-1) ** p for p in self.par]).astype(np.int64)
    def check(self):
        g, par, D = self.g, self.par, self.D; ok = True
        for (M, p) in self.gens.values():
            for a in range(D):
                for b in range(D):
                    if (M.T @ g)[a, b] + ((-1) ** (p * par[a])) * (g @ M)[a, b] != 0: ok = False
        ne = sum(1 for (M, p) in self.gens.values() if p == 0); no = len(self.gens) - ne
        vec = np.array([M.ravel() for (M, p) in self.gens.values()])
        indep = rank_modp(vec) == len(self.gens)
        # closure under the graded bracket
        closed = True
        for (X, p) in self.gens.values():
            for (Y, q) in self.gens.values():
                Z = X @ Y - ((-1) ** (p * q)) * Y @ X
                if np.any(Z) and rank_modp(np.vstack([vec, Z.ravel()])) != len(self.gens): closed = False
        # dimension of the full solution space of the osp condition (upper bound mod p)
        tot = 0
        for p in (0, 1):
            idxs = [(i, j) for i in range(D) for j in range(D) if (par[i] + par[j]) % 2 == p]
            rows = []
            for a in range(D):
                for b in range(D):
                    row = [0] * len(idxs)
                    for m, (i, j) in enumerate(idxs):
                        row[m] = (1 if j == a else 0) * int(g[i, b]) + ((-1) ** (p * par[a])) * (1 if j == b else 0) * int(g[a, i])
                    rows.append(row)
            tot += len(idxs) - rank_modp(rows)
        return ok, ne, no, indep, closed, tot
    def rho2(self, M, p):                                 # action on U (x) U with the Koszul sign
        I = np.eye(self.D, dtype=np.int64)
        return np.kron(M, I) + np.kron(np.linalg.matrix_power(self.sig, p), M)

class Mod:
    """a module given by a monomial basis inside U (x) U: E (embedding), L (left inverse), parities, rep"""
    def __init__(self, alg, kind):
        D, par = alg.D, alg.par; self.alg = alg; self.kind = kind
        if kind == 'U':
            self.par = list(par); self.d = D; self.E = None; self.labels = [(A,) for A in range(D)]
            self.rep = lambda M, p: M.copy(); return
        s0 = 1 if kind == 'sym' else -1
        mons = []
        for A in range(D):
            for B in range(A, D):
                if A == B and ((par[A] == 1) == (kind == 'sym')): continue     # theta^2 = 0 in Sym; x^2 = 0 in Lambda
                mons.append((A, B))
        E = np.zeros((D * D, len(mons)), dtype=np.int64); L = np.zeros((len(mons), D * D), dtype=np.int64)
        for m, (A, B) in enumerate(mons):
            if A == B: E[A * D + A, m] = 1
            else:
                E[A * D + B, m] = 1; E[B * D + A, m] = s0 * (-1) ** (par[A] * par[B])
            L[m, A * D + B] = 1
        assert np.array_equal(L @ E, np.eye(len(mons), dtype=np.int64))
        self.E, self.L, self.labels = E, L, mons; self.d = len(mons)
        self.par = [(par[A] + par[B]) % 2 for (A, B) in mons]
        def rep(M, p):
            R2 = alg.rho2(M, p); R = L @ R2 @ E
            assert np.array_equal(E @ R, R2 @ E), 'subspace not invariant'
            return R
        self.rep = rep
    def allreps(self): return [(self.rep(M, p), p) for (M, p) in self.alg.gens.values()]

def is_invariant_form(B, reps, par):
    for (R, p) in reps:
        S = np.diag([(-1) ** (p * q) for q in par]).astype(np.int64)
        if np.any(R.T @ B + S @ B @ R): return False
    return True
def n_inv_forms_modp(reps, par, odd_only=False):
    d = len(par); unk = [(i, j) for i in range(d) for j in range(d) if par[i] == par[j]]
    pos = {u: m for m, u in enumerate(unk)}; basis = np.zeros((0, len(unk)), dtype=np.int64)
    for (R, p) in reps:
        if odd_only and p == 0: continue
        R = modp_arr(R); rows = []
        for i in range(d):
            for j in range(d):
                if (par[i] + par[j]) % 2 != p: continue
                row = np.zeros(len(unk), dtype=np.int64)
                for a in np.nonzero(R[:, i])[0]:
                    if par[a] == par[j]: row[pos[(a, j)]] += R[a, i]
                sgn = (-1) ** (p * par[i])
                for b in np.nonzero(R[:, j])[0]:
                    if par[b] == par[i]: row[pos[(i, b)]] += sgn * R[b, j]
                if np.any(row): rows.append(row)
        if rows: basis = rref_modp(np.vstack([basis, np.array(rows)]))
    return len(unk) - basis.shape[0]
def n_inv_functionals_modp(reps, d):
    return d - rank_modp(np.vstack([R.T for (R, p) in reps]))

def forms_T2(alg):
    D, par, g = alg.D, alg.par, alg.g
    B1 = np.zeros((D * D, D * D), dtype=np.int64); s = np.zeros(D * D, dtype=np.int64)
    for A in range(D):
        for B in range(D):
            s[A * D + B] = g[A, B]
            for C in range(D):
                for E_ in range(D):
                    B1[A * D + B, C * D + E_] = ((-1) ** (par[B] * par[C])) * g[A, C] * g[B, E_]
    return B1, s

# ------------------------------------------------------------------ PART 1: lambda(n, N)
def part1(n, N, scale=1, verbose=True):
    alg = OSp(n, N, scale=scale); ok, ne, no, indep, closed, tot = alg.check()
    print(f'--- R^({n-1},1|{2*N}), odd metric = {scale} x eps: osp condition holds for the explicit generators: {ok}; dims {ne}|{no} '
          f'(expected {n*(n-1)//2 + N*(2*N+1)}|{2*n*N}); independent: {indep}; closed under the graded bracket: {closed}; '
          f'dimension of the full solution space of the osp condition (mod p bound): {tot}')
    S = Mod(alg, 'sym'); reps = S.allreps(); par = S.par
    B1, s = forms_T2(alg)
    T2reps = [(alg.rho2(M, p), p) for (M, p) in alg.gens.values()]
    par2 = [(alg.par[A] + alg.par[B]) % 2 for A in range(alg.D) for B in range(alg.D)]
    inv1 = is_invariant_form(B1, T2reps, par2); invs = all(not np.any(s @ R) for (R, p) in T2reps)
    BS = S.E.T @ B1 @ S.E; sS = s @ S.E
    ev = sum(1 for q in par if q == 0); od = len(par) - ev
    nf = n_inv_forms_modp(reps, par, odd_only=(n >= 5)) if N > 0 else n_inv_forms_modp(reps, par)
    nl = n_inv_functionals_modp(reps, S.d)
    indep2 = rank_modp(np.vstack([BS.ravel(), np.outer(sS, sS).ravel()])) == 2
    print(f'    Sym^2_gr U: {ev}|{od}. Exact: beta1 = induced form invariant: {inv1}; supertrace invariant: {invs}; beta1 and str x str independent: {indep2}')
    print(f'    invariant even forms: dimension <= {nf} (mod p), so = {nf if indep2 and nf == 2 else "?"}; invariant functionals: dimension <= {nl} (mod p), supertrace nonzero: {bool(np.any(sS))}')
    # even, sp(2N)-singlet, supertraceless vectors (h, phi(h)): h = symmetric n x n, omega = sum (g_odd^-1)^{ab} theta_a (x) theta_b
    eta = alg.g[:n, :n]
    D = alg.D
    def vec_h(h):                                   # h: n x n symmetric integer matrix -> vector in T2
        v = [Fr(0)] * (D * D)
        for a in range(n):
            for b in range(n): v[a * D + b] = Fr(int(h[a, b]))
        return v
    if N > 0:
        go = tofr(alg.g[n:, n:]); # inverse of the odd metric
        aug = [go[i] + [Fr(int(i == j)) for j in range(2 * N)] for i in range(2 * N)]
        R_, _ = fr_rref(aug); goinv = [row[2 * N:] for row in R_]
        omega = [Fr(0)] * (D * D)
        for a in range(2 * N):
            for b in range(2 * N): omega[(n + a) * D + (n + b)] = goinv[a][b]
        s_om = sum(Fr(int(s[i])) * omega[i] for i in range(D * D))
    hb = []
    for a in range(n):
        for b in range(a, n):
            h = np.zeros((n, n), dtype=np.int64); h[a, b] = 1; h[b, a] = 1; hb.append(h)
    if N == 0:
        # traceless basis: off-diagonal and differences along eta
        hb = [h for h in hb if int(np.trace(eta @ h)) == 0]
        for a in range(1, n):
            h = np.zeros((n, n), dtype=np.int64); h[0, 0] = eta[0, 0]; h[a, a] = -eta[a, a]; hb.append(h)
        vs = [vec_h(h) for h in hb]
    else:
        vs = []
        for h in hb:
            v = vec_h(h); t = Fr(int(np.trace(eta @ h))); phi = -t / s_om          # str = tr h + phi * s(omega) = 0
            vs.append([x + phi * y for x, y in zip(v, omega)])
    # checks: supertraceless, graded-symmetric (in the image of E), annihilated by the sp(2N) generators
    B1f = tofr(B1)
    strs = [sum(Fr(int(s[i])) * v[i] for i in range(D * D)) for v in vs]
    spg = [alg.rho2(M, p) for (A, B), (M, p) in alg.gens.items() if alg.par[A] == 1 and alg.par[B] == 1]
    sing = all(all(sum(int(R[i, j]) * v[j] for j in range(D * D)) == 0 for i in range(D * D)) for R in spg for v in vs)
    Gram = [[sum(v[i] * sum(B1f[i][j] * w[j] for j in range(D * D) if B1f[i][j] != 0) for i in range(D * D) if v[i] != 0) for w in vs] for v in vs]
    A1 = [[Fr(int(np.trace(eta @ h @ eta @ hp))) for hp in hb] for h in hb]
    A2 = [[Fr(int(np.trace(eta @ h)) * int(np.trace(eta @ hp))) for hp in hb] for h in hb]
    if N == 0:
        a = Gram[0][0] / A1[0][0]
        fit = all(Gram[i][j] == a * A1[i][j] for i in range(len(hb)) for j in range(len(hb)))
        print(f'    N = 0: traceless symmetric tensors, dimension {len(hb)}; form = {a} * tr(hh\') exactly: {fit}; no lambda; signature {inertia(Gram)[:2]}')
        return None
    # solve a, lambda from the entries (01,01) [tr h = 0] and (00,00)
    i01 = next(i for i, h in enumerate(hb) if h[0, 1] == 1); i00 = next(i for i, h in enumerate(hb) if h[0, 0] == 1)
    a = Gram[i01][i01] / A1[i01][i01]; lam = (Gram[i00][i00] / a - A1[i00][i00]) / A2[i00][i00]
    fit = all(Gram[i][j] == a * (A1[i][j] + lam * A2[i][j]) for i in range(len(hb)) for j in range(len(hb)))
    sgn_ = inertia([[x / a for x in row] for row in Gram])
    exp = inertia([[A1[i][j] - Fr(1, 2 * N) * A2[i][j] for j in range(len(hb))] for i in range(len(hb))])
    print(f'    the vectors (h, phi(h)): supertraceless: {all(x == 0 for x in strs)}; sp({2*N}) singlets: {sing}')
    print(f'    EXACT: form on (h, phi(h)) = a (tr hh\' + lam tr h tr h\') with a = {a}, lam = {lam}; fit exact: {fit}; -1/(2N) = {Fr(-1, 2*N)}')
    print(f'    signature (with a > 0 normalisation): {sgn_}; signature of G_(-1/(2N)) in dimension {n}: {exp}; superdimension n - 2N = {n - 2*N}')
    return lam

print('PART 1. lambda as a function of n and N (exact)')
if 'skip1' not in sys.argv:
    for n in (3, 4, 5, 6): part1(n, 1)
    part1(4, 1, scale=3); part1(4, 1, scale=-2)
    part1(4, 2); part1(6, 2); part1(5, 3); part1(4, 0)

# ------------------------------------------------------------------ PART 2: n = 4, N = 1 in detail
print('\nPART 2. R^(3,1|2) in detail')
alg = OSp(4, 1); n = 4; D = 6; g = alg.g; eta = g[:4, :4]
kup = np.array([1, 0, 0, 1], dtype=np.int64)             # k^mu (vector); k_mu = eta k
def Qop(al, kv=kup): return sum(int(kv[m]) * alg.gens[(m, 4 + al)][0] for m in range(4))
Ngh = -alg.gens[(4, 5)][0]                               # theta_1 -> +1, theta_2 -> -1
Jz = alg.gens[(1, 2)][0]
B1, s = forms_T2(alg)
print('    on U: Q_a = k^mu X_(mu,theta_a):  Q_1 theta_1, Q_1 theta_2, Q_1 e_nu =', (Qop(0) @ np.eye(6, dtype=np.int64)[:, 4]).tolist(), (Qop(0) @ np.eye(6, dtype=np.int64)[:, 5]).tolist(),
      [(Qop(0) @ np.eye(6, dtype=np.int64)[:, m]).tolist() for m in range(4)])
print('    [Ngh, Q_1] = +Q_1:', np.array_equal(Ngh @ Qop(0) - Qop(0) @ Ngh, Qop(0)), ';  [Ngh, Q_2] = -Q_2:', np.array_equal(Ngh @ Qop(1) - Qop(1) @ Ngh, -Qop(1)))
# {Q^{mu a}, Q^{nu b}} on U: decompose
anti = {}
for m in range(4):
    for a in (0, 1):
        for m2 in range(4):
            for b in (0, 1):
                X, Y = alg.gens[(m, 4 + a)][0], alg.gens[(m2, 4 + b)][0]; anti[(m, a, m2, b)] = X @ Y + Y @ X
def Sgen(a, b): return alg.gens[(4 + min(a, b), 4 + max(a, b))][0]
def Mgen(m, m2):
    if m == m2: return np.zeros((6, 6), dtype=np.int64)
    return alg.gens[(m, m2)][0] if m < m2 else -alg.gens[(m2, m)][0]
okrel = all(np.array_equal(anti[(m, a, m2, b)], -int(eta[m, m2]) * Sgen(a, b) - int(g[4 + a, 4 + b]) * Mgen(m, m2)) for m in range(4) for a in (0, 1) for m2 in range(4) for b in (0, 1))
print('    {X_(mu a), X_(nu b)} = -eta_(mu nu) X_(ab) - eps_(ab) X_(mu nu) exactly:', okrel, ' => {Q_a(k), Q_b(k)} = -<k,k> X_(ab): nilpotent and anticommuting iff k null or X_(ab) acts as zero')

def analyse(name, M, forms, extra=None):
    par = M.par; d = M.d
    R1, R2 = M.rep(Qop(0), 1), M.rep(Qop(1), 1); G = M.rep(Ngh, 0); J = M.rep(Jz, 0)
    ev = [i for i in range(d) if par[i] == 0]; od = [i for i in range(d) if par[i] == 1]
    print(f'=== {name}: {len(ev)}|{len(od)}')
    reps = M.allreps()
    nf = n_inv_forms_modp(reps, par)
    print(f'    invariant even forms: dimension <= {nf} (mod p); explicit invariant forms supplied: {len(forms)}, all exactly invariant: {all(is_invariant_form(B, reps, par) for B in forms)}')
    print('    Q_1^2 = Q_2^2 = {Q_1,Q_2} = 0 at null k:', not np.any(R1 @ R1), not np.any(R2 @ R2), not np.any(R1 @ R2 + R2 @ R1))
    assert np.array_equal(G, np.diag(np.diag(G)))
    gh = [int(G[i, i]) for i in range(d)]
    print('    ghost numbers of the even basis vectors:', sorted({x: sum(1 for i in ev if gh[i] == x) for x in set(gh[i] for i in ev)}.items()),
          '; of the odd ones:', sorted({x: sum(1 for i in od if gh[i] == x) for x in set(gh[i] for i in od)}.items()))
    B = forms[0]
    Be = [[_f(B[i, j]) for j in ev] for i in ev]
    print('    form on the even part: symmetric:', all(B[i, j] == B[j, i] for i in ev for j in ev), ' signature', inertia(Be)[:2],
          '; on the ghost-number-zero even part (dim %d):' % sum(1 for i in ev if gh[i] == 0), inertia([[_f(B[i, j]) for j in ev if gh[j] == 0] for i in ev if gh[i] == 0])[:2])
    # cohomology of Q_1 by ghost number (Q_1 raises ghost number by one)
    R1f = tofr(R1); tot = 0; reps_c = []
    for gn in sorted(set(gh)):
        cur = [i for i in range(d) if gh[i] == gn]; up = [i for i in range(d) if gh[i] == gn + 1]; dn = [i for i in range(d) if gh[i] == gn - 1]
        Mout = [[R1f[i][j] for j in cur] for i in up] if up else []
        Min = [[R1f[i][j] for j in dn] for i in cur] if dn else []
        kerv = fr_null(Mout, len(cur)); rin = fr_rank(Min) if dn else 0
        h = len(kerv) - rin; tot += h
        if h:
            # representatives: kernel vectors independent modulo the image
            imcols = [list(col) for col in zip(*Min)] if dn and Min else []
            chosen = []; base = [c for c in imcols]
            for v in kerv:
                if fr_rank(base + [v]) > fr_rank(base) if base else any(x != 0 for x in v):
                    chosen.append(v); base = base + [v]
            assert len(chosen) == h
            full = []
            for v in chosen:
                w = [Fr(0)] * d
                for x, i in zip(v, cur): w[i] = x
                full.append(w)
            pars = sorted(set(par[i] for w in full for i in range(d) if w[i] != 0))
            Bf = tofr(B); Gm = [[sum(v[i] * sum(Bf[i][j] * w[j] for j in range(d)) for i in range(d)) for w in full] for v in full]
            # helicity: J^2 on the cohomology
            Jf = tofr(J); JJ = matmul(Jf, Jf)
            # solve JJ w = sum A w' + image
            cols = [[w[i] for i in cur] for w in full]
            basisM = [list(r) for r in zip(*(cols + imcols))]
            hel2 = []
            for w in full:
                tgt = [sum(JJ[i][j] * w[j] for j in range(d)) for i in cur]
                aug = [row + [t] for row, t in zip(basisM, tgt)]
                Rr, pv = fr_rref(aug); coef = [Fr(0)] * (len(cols) + len(imcols))
                assert len(basisM[0]) not in pv
                for r_, pc in enumerate(pv): coef[pc] = Rr[r_][-1]
                hel2.append(coef[:len(cols)])
            print(f'    cohomology of Q_1 at ghost number {gn}: dimension {h}; parities {pars}; form on it: signature {inertia(Gm)[:2]}; J^2 on it = {[[str(x) for x in r] for r in hel2]} (helicity^2 = -J^2)')
            reps_c += full
    print('    total cohomology dimension:', tot)
    # image of Q_1 and Q_2 restricted to odd -> even
    def im_even(R):
        cols = [[_f(R[i, j]) for i in ev] for j in od]; return [c for c in cols if any(x != 0 for x in c)]
    I1, I2 = im_even(R1), im_even(R2)
    def gram0(cols): return all(sum(v[a] * sum(Be[a][b] * w[b] for b in range(len(ev))) for a in range(len(ev))) == 0 for v in cols for w in cols)
    print(f'    image of Q_1 in the even part: dimension {fr_rank(I1)}, totally null: {gram0(I1)}; of Q_2: dimension {fr_rank(I2)}, totally null: {gram0(I2)}; '
          f'im Q_1 + im Q_2: dimension {fr_rank(I1 + I2)}, totally null: {gram0(I1 + I2)}')
    return dict(R1=R1, R2=R2, ev=ev, od=od, gh=gh, Be=Be, I1=I1, I2=I2)

U = Mod(alg, 'U'); resU = analyse('U (vector)', U, [g.copy()])
S = Mod(alg, 'sym'); BS = S.E.T @ B1 @ S.E; sS = s @ S.E
print('=== Sym^2_gr U (not supertraceless), 11|8: the two-parameter family a*beta1 + b*str x str')
ev = [i for i in range(S.d) if S.par[i] == 0]
for (a_, b_) in ((1, 0), (2, 1), (2, -1), (2, -2), (2, -3)):
    F = a_ * BS + b_ * np.outer(sS, sS)
    hidx = [i for i in ev if S.labels[i][0] < 4]
    Fh = [[Fr(int(F[i, j])) for j in hidx] for i in hidx]
    print(f'    a = {a_}, b = {b_}: signature on the 11 even directions {inertia([[Fr(int(F[i, j])) for j in ev] for i in ev])}; restricted to phi = 0 (the block h alone): signature {inertia(Fh)}')
print('    (beta1 on monomials: e_mu e_nu norms and theta_1 theta_2 norm:', {S.labels[i]: int(BS[i, i]) for i in ev}, ')')
# supertraceless submodule: basis change. even: h-monomials corrected by phi; odd: unchanged
phi_i = next(i for i in range(S.d) if S.labels[i] == (4, 5))
Kcols = []
for i in range(S.d):
    if i == phi_i: continue
    v = [Fr(0)] * S.d; v[i] = Fr(1); v[phi_i] = -Fr(int(sS[i]), int(sS[phi_i])); Kcols.append((i, v))
class SubMod:
    pass
S0 = SubMod(); S0.alg = alg; S0.d = S.d - 1; S0.par = [S.par[i] for (i, v) in Kcols]; S0.labels = [S.labels[i] for (i, v) in Kcols]
Kmat = np.array([[v[r] for (i, v) in Kcols] for r in range(S.d)], dtype=object)
keep = [i for (i, v) in Kcols]
def rep0(M, p):
    R = S.rep(M, p).astype(object); RK = R @ Kmat
    C = RK[keep, :]
    assert not np.any(Kmat @ C - RK), 'supertraceless space not invariant'
    return C
S0.rep = rep0; S0.allreps = lambda: [(rep0(M, p), p) for (M, p) in alg.gens.values()]
B0 = Kmat.T @ BS.astype(object) @ Kmat
res0 = analyse('Sym^2_0 U (supertraceless), form = restriction of beta1', S0, [B0])
# BRST component check on a random integer tensor
rng = np.random.default_rng(5)
h = rng.integers(-4, 5, (4, 4)); h = h + h.T; C1 = rng.integers(-4, 5, 4); C2 = rng.integers(-4, 5, 4)
kl = eta @ kup
def pack(h, C1, C2, phi2):   # 2 x tensor [h^{mn} e_m(x)e_n + C_a^m (e_m(x)th_a + th_a(x)e_m) + phi (th1(x)th2 - th2(x)th1)] = 4 x polynomial (1/2) h e e + C e th + phi th1 th2
    v = np.zeros(S.d, dtype=np.int64)
    for i, (A, B) in enumerate(S.labels):
        if B < 4: v[i] = 2 * h[A, B]
        elif A < 4: v[i] = 2 * (C1[A] if B == 4 else C2[A])
        else: v[i] = phi2
    return v
tr = int(np.trace(eta @ h)); x = pack(h, C1, C2, -tr)                       # phi = -tr h / 2  (times 2)
assert sS @ x == 0
y = S.rep(Qop(0), 1) @ x
dh = np.outer(kup, C2) + np.outer(C2, kup); dC1 = -(h @ kl) + (tr * kup) // 2 if tr % 2 == 0 else None
yy = pack(dh, [0] * 4, [0] * 4, -2 * int(kl @ C2))
if tr % 2: h[0, 0] += 1; tr = int(np.trace(eta @ h)); x = pack(h, C1, C2, -tr); y = S.rep(Qop(0), 1) @ x
dC1 = -(h @ kl) + (tr // 2) * kup
yy = pack(dh, dC1, [0] * 4, -2 * int(kl @ C2))
print('    BRST components (exact, random integers): Q_1 acts as  delta h = k (.) C2,  delta C1 = -(h.k - (1/2) tr h k),  delta C2 = 0,  delta phi = -k.C2 :', np.array_equal(y, yy))
print('      so C2 is the ghost, C1 the antighost, and Q_1 is the linearised BRST operator with the de Donder condition as the image of the antighost (auxiliary field eliminated, Feynman weight).')
A = Mod(alg, 'asym'); BA = A.E.T @ B1 @ A.E
resA = analyse('Lambda^2_gr U (graded-antisymmetric), form = restriction of beta1', A, [BA])
ev = resA['ev']; lab = [A.labels[i] for i in ev]
two = [a for a, l in enumerate(lab) if l[1] < 4]; tri = [a for a, l in enumerate(lab) if l[0] >= 4]
Be = resA['Be']
print('    even part: two-form block signature', inertia([[Be[a][b] for b in two] for a in two])[:2], '; theta-theta block (labels %s) signature' % [lab[a] for a in tri], inertia([[Be[a][b] for b in tri] for a in tri])[:2],
      '; cross terms vanish:', all(Be[a][b] == 0 for a in two for b in tri), '; ghost numbers of the theta-theta block:', [resA['gh'][ev[a]] for a in tri])
print('    image of Q_1 in the even part of Lambda^2_gr U, as (two-form part | theta-theta part), rows = generators of the image:')
R, pv = fr_rref(resA['I1'])
for row in R: print('      ', {lab[a]: str(x) for a, x in enumerate(row) if x != 0})
I1 = resA['I1']
pure_two = fr_rank([[v[a] for a in tri] for v in I1]); pure_tri = fr_rank([[v[a] for a in two] for v in I1])
print(f'    im Q_1: dimension {fr_rank(I1)}; its intersection with the two-form block has dimension {fr_rank(I1) - pure_two}; with the theta-theta block: {fr_rank(I1) - pure_tri}')
