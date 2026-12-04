# (run 2: the gauge action used in control 0 had U^+ with its indices transposed in run 1; only that control line
#  was affected. K lowered from 40 to 30.)
# Referee D, item 5 (and the N = 1 part of item 3).  The 16 holomorphic-in-(R,L) quartics with X = +4:
#   R^a L^b (Sigma or Sigma~)(Sigma or Sigma~), a + b = 2.     Own code, numpy only.
# Method: all complete contractions with eps_4, delta, eps_2 (first fundamental theorem: these span the invariants),
# evaluated at random points; rank = number of independent invariants. Then the action of
#   rho : Sigma <-> Sigma~                         (the O(2) reflection of the real representation (15,2,2))
#   P_a : R <-> L, Sigma -> swap(Sigma~)           (parity when Sigma has a Yukawa of one definite form: "Sigma -> Sigma^+")
#   P_b : R <-> L, Sigma -> swap(Sigma)            (= P_a rho)
# on the 16-dimensional space, as matrices in a basis of invariants.
# Conventions: triplets as symmetric bispinors: R[p,q,a,b] (p,q SU(2)_R, a,b SU(4) upper, symmetric in each pair),
# L[m,n,a,b]; Sigma S[a,b,m,p] = S^a_b (traceless), m SU(2)_L, p SU(2)_R.  Sigma~ = eps eps conj(S^b_a) is treated as an
# independent holomorphic variable St (same transformation law: (15,2,2) is real).
import numpy as np, itertools, sys
rng = np.random.default_rng(1311)
K = 30                                   # number of random evaluation points (batch index 'Z')

def levi(n):
    e = np.zeros((n,) * n)
    for p in itertools.permutations(range(n)):
        s = 1
        for i in range(n):
            for j in range(i + 1, n):
                if p[i] > p[j]: s = -s
        e[p] = s
    return e
E4, E2 = levi(4), levi(2)

def rand_fields():
    def trip():
        T = rng.normal(size=(K, 2, 2, 4, 4)) + 1j * rng.normal(size=(K, 2, 2, 4, 4))
        T = T + T.transpose(0, 2, 1, 3, 4); T = T + T.transpose(0, 1, 2, 4, 3); return T
    def adj():
        A = rng.normal(size=(K, 4, 4, 2, 2)) + 1j * rng.normal(size=(K, 4, 4, 2, 2))
        tr = np.einsum('zaamp->zmp', A)
        return A - np.einsum('ab,zmp->zabmp', np.eye(4), tr) / 4
    return {'R': trip(), 'L': trip(), 'S': adj(), 'St': adj()}

# --- check that (15,2,2) is real: tilde is an anti-linear G-map with tilde^2 = +1
def tilde(S):   # S[...,a,b,m,p]
    return np.einsum('mn,pq,...banq->...abmp', E2, E2, S.conj())
def rsu(n):
    H = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); H = H + H.conj().T; H -= np.trace(H) / n * np.eye(n)
    w, v = np.linalg.eigh(H); return (v * np.exp(1j * w)) @ v.conj().T
def gact(S, U, gL, gR): return np.einsum('ac,bd,mn,pq,...cdnq->...abmp', U, U.conj(), gL, gR, S)   # S -> U S U^+, doublets
F0 = rand_fields(); U, gL, gR = rsu(4), rsu(2), rsu(2)
print('0. (15,2,2) IS REAL: Sigma~ = eps_L eps_R conj(Sigma^b_a)')
print('   |tilde(tilde S) - S| = %.1e ;  |tilde(g S) - g tilde(S)| = %.1e   (tilde^2 = +1, commutes with the gauge group)'
      % (np.abs(tilde(tilde(F0['S'])) - F0['S']).max(), np.abs(tilde(gact(F0['S'], U, gL, gR)) - gact(tilde(F0['S']), U, gL, gR)).max()))
print('   so a complex Sigma is two real copies; commutant O(2): phases s and the reflection rho: Sigma <-> Sigma~.')
print()

# --- contraction machinery
def matchings(idx):
    if not idx: yield []; return
    a = idx[0]
    for k in range(1, len(idx)):
        rest = idx[1:k] + idx[k + 1:]
        for m in matchings(rest): yield [(a, idx[k])] + m

def candidates(kind):
    """kind: string of two letters from 'R','L' (the two triplets); slots 3, 4 are adjoint-bidoublets A, B.
       returns a list of einsum strings over (X1, X2, A, B, eps4, eps2...)"""
    letters = iter('abcdefghijklmnopqrstuvwxy')
    ups, lows, Ls, Rs, subs = [], [], [], [], []
    for t in kind:
        s1, s2, u1, u2 = next(letters), next(letters), next(letters), next(letters)
        subs.append('Z' + s1 + s2 + u1 + u2); ups += [u1, u2]
        (Rs if t == 'R' else Ls).extend([s1, s2])
    for t in 'AB':
        u, l, m, p = next(letters), next(letters), next(letters), next(letters)
        subs.append('Z' + u + l + m + p); ups.append(u); lows.append(l); Ls.append(m); Rs.append(p)
    out = []
    for (i, j) in itertools.permutations(range(6), 2):          # lows[0] contracted with ups[i], lows[1] with ups[j]
        ren = {lows[0]: ups[i], lows[1]: ups[j]}
        rest = [ups[k] for k in range(6) if k not in (i, j)]
        for mL in matchings(Ls):
            for mR in matchings(Rs):
                s = [''.join(ren.get(c, c) for c in x) for x in subs]
                ops = s + [''.join(rest)] + [a + b for a, b in mL] + [a + b for a, b in mR]
                out.append((','.join(ops) + '->Z', 1 + len(mL) + len(mR)))
    return out

CANDS = {k: candidates(k) for k in ('RR', 'RL', 'LL')}
def evalblock(kind, A, B, F):
    X1, X2 = F[kind[0]], F[kind[1]]
    cols = []
    for s, ne in CANDS[kind]:
        cols.append(np.einsum(s, X1, X2, A, B, E4, *([E2] * (ne - 1)), optimize='greedy'))
    return np.array(cols).T                                    # K x ncand

BLOCKS = [(k, a, b) for k in ('RR', 'RL', 'LL') for (a, b) in (('S', 'S'), ('S', 'St'), ('St', 'St'))]
F = rand_fields()
basis = {}; dims = {}
print('1. COUNTS (rank of all complete contractions at %d random points)' % K)
tot = 0
for blk in BLOCKS:
    k, a, b = blk
    V = evalblock(k, F[a], F[b], F)
    u, s, vt = np.linalg.svd(V, full_matrices=False)
    r = int(np.sum(s > 1e-9 * s[0]))
    basis[blk] = vt[:r].conj().T                               # candidates -> basis functions
    dims[blk] = r; tot += r
    print('   %s %s %s : %d candidates, rank %d   (next singular value / first: %.1e)' % (k, a, b, V.shape[1], r, s[r] / s[0] if r < len(s) else 0))
print('   total X = +4: %d   (record: 16; with conjugates 32)' % tot)
print()

def allvals(Fx):
    return np.concatenate([evalblock(k, Fx[a], Fx[b], Fx) @ basis[(k, a, b)] for (k, a, b) in BLOCKS], axis=1)
V0 = allvals(F)
def swap(S): return S.transpose(0, 1, 2, 4, 3)
def matrix_of(g):
    Vg = allvals(g(F))
    M, res, rk, sv = np.linalg.lstsq(V0, Vg, rcond=None)
    err = np.abs(V0 @ M - Vg).max() / np.abs(Vg).max()
    return M, err
rho = lambda Fx: {'R': Fx['R'], 'L': Fx['L'], 'S': Fx['St'], 'St': Fx['S']}
Pa = lambda Fx: {'R': Fx['L'], 'L': Fx['R'], 'S': swap(Fx['St']), 'St': swap(Fx['S'])}
Pb = lambda Fx: {'R': Fx['L'], 'L': Fx['R'], 'S': swap(Fx['S']), 'St': swap(Fx['St'])}
offs = np.cumsum([0] + [dims[b] for b in BLOCKS])
def report(name, M, err):
    print('   %s: closure error %.1e ; |M^2 - 1| = %.1e ; eigenvalues on the 16: +1 x %d, -1 x %d'
          % (name, err, np.abs(M @ M - np.eye(len(M))).max(), int(np.sum(np.abs(np.linalg.eigvals(M) - 1) < 1e-6)),
             int(np.sum(np.abs(np.linalg.eigvals(M) + 1) < 1e-6))))
    for i, blk in enumerate(BLOCKS):
        sl = slice(offs[i], offs[i + 1])
        tgt = [BLOCKS[j] for j in range(len(BLOCKS)) if np.abs(M[offs[j]:offs[j + 1], sl]).max() > 1e-8]
        line = '      %s %s %-2s -> %s' % (blk[0], blk[1], blk[2], ' + '.join('%s %s %s' % t for t in tgt))
        if tgt == [blk]:
            ev = np.linalg.eigvals(M[sl, sl]); line += '   self-mapped, eigenvalues %s' % np.round(ev.real, 6)
        print(line)
print('2. ACTIONS on the X = +4 space (F -> F o g)')
Mr, er = matrix_of(rho); report('rho : Sigma <-> Sigma~', Mr, er)
Ma, ea = matrix_of(Pa); report('P_a : R <-> L, Sigma -> swap(Sigma~)', Ma, ea)
Mb, eb = matrix_of(Pb); report('P_b : R <-> L, Sigma -> swap(Sigma)', Mb, eb)
print('   |P_b - P_a rho| = %.1e ; |[P_a, rho]| = %.1e' % (np.abs(Mb - Ma @ Mr).max(), np.abs(Ma @ Mr - Mr @ Ma).max()))
print()

def fixdim(Ms):
    # dimension of the space of coupling vectors c with M c = c for all M
    A = np.vstack([M - np.eye(len(M)) for M in Ms])
    s = np.linalg.svd(A, compute_uv=False)
    return int(np.sum(s < 1e-8))
def zeros_forced(Ms):
    # number of the 16 basis-independent "forced zeros": 16 - dim(fixed space) counts zeros AND ties.
    # zeros proper: for each block mapped to itself by all M, the dimension lost inside it.
    A = np.vstack([M - np.eye(len(M)) for M in Ms])
    u, s, vt = np.linalg.svd(A)
    fix = vt[np.sum(s > 1e-8):].conj().T                        # 16 x dimfix
    z = 0; detail = []
    for i, blk in enumerate(BLOCKS):
        sl = slice(offs[i], offs[i + 1])
        r = np.linalg.matrix_rank(fix[sl], tol=1e-8) if fix.shape[1] else 0
        z += dims[blk] - r
        if dims[blk] - r: detail.append('%s %s %s: %d' % (blk[0], blk[1], blk[2], dims[blk] - r))
    return z, detail
print('3. FORCED ZEROS among the 16 (a "zero" = an operator direction inside one type whose coefficient must vanish;')
print('   relations between different types are ties, not zeros).  With conjugates the numbers double.')
one = np.eye(16)
cases = [('rho', [Mr]), ('P_a (ordinary parity, theta_L + theta_R = 0)', [Ma]), ('P_b', [Mb]),
         ("P_a' = P_a exp(i pi X/4) at N = 1 (theta_L + theta_R = pi): acts as -P_a on X = 4", [-Ma]),
         ("P_b' at N = 1", [-Mb]), ('P_a and rho', [Ma, Mr]), ("P_a' and rho", [-Ma, Mr])]
for name, Ms in cases:
    z, det = zeros_forced(Ms)
    print('   %-80s fixed dim %2d ; zeros %d  %s' % (name, fixdim(Ms), z, det))
print()
print('4. SIGMA PHASE NOT TIED (no Sigma Yukawa and no neutral coupling of non-zero Sigma-number): the Sigma-number U(1)')
print('   forbids the types with Sigma^2 or Sigma~^2:')
c2 = sum(dims[b] for b in BLOCKS if b[1] == b[2]); c0 = sum(dims[b] for b in BLOCKS if b[1] != b[2])
print('   types with c = +-2: %d of 16 (%d of 32) forbidden ; types with c = 0: %d of 16 (%d of 32) not.' % (c2, 2 * c2, c0, 2 * c0))
zr, det = zeros_forced([Mr])
print('   with the reflection as well (full O(2)): a further %d of the c = 0 ones (%s).' % (zr, det))
print()
print('5. COUNTS at N = 1 of the 38 that NO symmetry of the stated class can forbid:')
print('   internal, commuting with G, Sigma phase tied, no reflection        : 38')
print('   + Sigma reflection a symmetry (Sigma phase tied to +-1)             : %d' % (38 - 2 * zr))
print('   Sigma phase free (U(1)), no reflection                              : %d' % (38 - 2 * c2))
print('   Sigma phase free and reflection (O(2))                              : %d' % (38 - 2 * c2 - 2 * zr))
za, _ = zeros_forced([Ma]); zpa, _ = zeros_forced([-Ma])
print('   ordinary parity P_a as well (any N; phase tied, no reflection)      : %d' % (38 - 2 * za))
print("   generalised parity P_a' instead (N = 1, theta_L + theta_R = pi)     : %d" % (38 - 2 * zpa))
