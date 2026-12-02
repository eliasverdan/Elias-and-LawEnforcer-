"""mc_q1.py -- Test MC (the module choice): Q1 and Q3, controls C1-C5, the Lorentzian aside.

Protocol: ../PROTOCOL.txt (sha256 in ../FREEZE.txt; checked at start). numpy only. Run from this folder:
    python mc_q1.py > mc_q1_output.txt
Conventions are the record's one-family module, copied from
notes/indefinite_trace_lemma_2026-10-28/working/itl_checks.py C1-C3 (itself from scripts/fst_check*.py):
  S = C^32 = S(V+) (x) S(V-); Gam = the ten Cl(6,4) generators; chi_+ colour-block chirality (+1 on "4");
  chi_- weak-block chirality (+1 on 2_L); gamma_F = chi_+ chi_-; J = C o conj, J^2 = +1.
Sectors L = (4,2,1), R = (4,1,2), Lb, Rb. [Finite]'s blocks: W_+ = L, W_- = Rb, Wbar_+ = Lb, Wbar_- = R.
Writes mc_q1_results.json for the cross-check X1 in mc_q2.py.
"""
import hashlib
import itertools
import json
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'PROTOCOL.txt'
PROTO_SHA = '465dc1778b8e1835f04e01b323944dbba688a5a3a9b79fd74dcbde4886e733c6'
TOL = 1e-9          # relative tolerance for every rank decision (singular values below TOL * max are zero)
GAP_FLAG = 1e6      # X3: flag a rank decision whose gap (last kept / first dropped) is below this
rng = np.random.default_rng(20261101)
GAPS = []           # (tag, kept, dropped, gap)


def say(*a):
    print(*a, flush=True)


def line(tag, ok, detail):
    say(f"[{'PASS' if ok else 'FAIL'}] {tag}: {detail}")
    return ok


sha = hashlib.sha256(PROTO.read_bytes()).hexdigest()
say('protocol PROTOCOL.txt sha256 =', sha)
if sha != PROTO_SHA:
    say('ABORT: protocol hash differs from the frozen value', PROTO_SHA)
    sys.exit(2)
say('source mc_q1.py sha256 =', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
say('python', sys.version.split()[0], 'numpy', np.__version__, '; run started', time.strftime('%Y-%m-%d %H:%M:%S'))

I2 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)


def kr(*ms):
    out = ms[0]
    for m in ms[1:]:
        out = np.kron(out, m)
    return out


def close(a, b, tol=TOL):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b)))) < tol


def mx(a):
    return float(np.max(np.abs(a))) if np.size(a) else 0.0


def real_structures(G):
    """fst_check.real_structures, verbatim logic: C = product of a subset of gammas with C conj(G_a) C^-1 = eta G_a."""
    n, dim, found = len(G), G[0].shape[0], {}
    for eta_ in (+1, -1):
        for r in range(n + 1):
            for T in itertools.combinations(range(n), r):
                Cm = np.eye(dim, dtype=complex)
                for a in T:
                    Cm = Cm @ G[a]
                Cmi = np.linalg.inv(Cm)
                if all(close(Cm @ np.conj(G[a]) @ Cmi, eta_ * G[a]) for a in range(n)):
                    found[eta_] = (T, Cm)
                    break
            if eta_ in found:
                break
    return found


# ------------------------------------------------------------------ the record's module (itl_checks C1)
g6 = [kr(s1, I2, I2), kr(s2, I2, I2), kr(s3, s1, I2), kr(s3, s2, I2), kr(s3, s3, s1), kr(s3, s3, s2)]
chi6 = 1j * g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]
g4 = [1j * kr(s1, I2), 1j * kr(s2, I2), 1j * kr(s3, s1), 1j * kr(s3, s2)]
chi4 = g4[0] @ g4[1] @ g4[2] @ g4[3]
I8, I4, N = np.eye(8), np.eye(4), 32
EYE = np.eye(N, dtype=complex)
Gam = [np.kron(g, I4) for g in g6] + [np.kron(chi6, g) for g in g4]
eta = [1] * 6 + [-1] * 4
cl_ok = all(close(Gam[a] @ Gam[b] + Gam[b] @ Gam[a], (2 * eta[a] * np.eye(N)) if a == b else np.zeros((N, N)))
            for a in range(10) for b in range(10))
chi_p = np.kron(chi6, I4)
chi_m = np.kron(I8, chi4)
gF = chi_p @ chi_m
T_C, Cmat = real_structures(Gam)[+1]
Cinv = np.linalg.inv(Cmat)


def Jop(X):
    """J X J^-1 for an operator X."""
    return Cmat @ np.conj(X) @ Cinv


def Jv(v):
    return Cmat @ np.conj(v)


def opp(X):
    """the right action b^o = J b^* J^-1 of a represented element X = pi(b)."""
    return Jop(X.conj().T)


j_ok = (close(Cmat @ np.conj(Cmat), np.eye(N)) and close(Jop(gF), -gF) and close(Jop(chi_p), -chi_p)
        and close(Jop(chi_m), chi_m) and close(Cmat @ Cmat.conj().T, np.eye(N)))

so6 = [np.kron(0.5 * g6[a] @ g6[b], I4) for a in range(6) for b in range(a + 1, 6)]
eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]


def M4(a, b):
    return 0.5 * g4[a] @ g4[b] if a < b else -0.5 * g4[b] @ g4[a]


qA = [0.5 * (M4(j, k) + M4(0, i)) for (i, j, k) in eps3]
qB = [0.5 * (M4(j, k) - M4(0, i)) for (i, j, k) in eps3]
chi4L = (I4 + chi4) / 2
qL, qR = (qA, qB) if np.linalg.norm(chi4L @ qA[0] @ chi4L) > 1e-6 else (qB, qA)
suL = [np.kron(I8, q) for q in qL]
suR = [np.kron(I8, q) for q in qR]
IDEALS = {'c': so6, 'l': suL, 'r': suR}
PS = so6 + suL + suR

Pp, Pm = (EYE + chi_p) / 2, (EYE - chi_p) / 2
PLw, PRw = (EYE + chi_m) / 2, (EYE - chi_m) / 2
SECT = {'L': Pp @ PLw, 'R': Pp @ PRw, 'Lb': Pm @ PLw, 'Rb': Pm @ PRw}
SNAMES = ['L', 'R', 'Lb', 'Rb']
sect_ok = (all(close(SECT[s] @ SECT[s], SECT[s]) for s in SECT) and close(sum(SECT.values()), EYE)
           and close(Jop(SECT['R']), SECT['Rb']) and close(Jop(SECT['L']), SECT['Lb'])
           and all(close(G @ SECT[s], SECT[s] @ G) for G in PS for s in SECT)
           and all(int(round(np.trace(SECT[s]).real)) == 8 for s in SECT))
skew_ok = all(close(G.conj().T, -G) for G in PS) and all(close(Jop(G), G) for G in PS)
C1 = line('C1 conventions', cl_ok and j_ok and sect_ok and skew_ok,
          f'Clifford relations {cl_ok}; J = C o conj with C = Gam{T_C}: J^2 = +1, J gF = -gF J, J chi_+ = -chi_+ J, '
          f'J chi_- = +chi_- J, C unitary: {j_ok}; sectors rank 8, PS-invariant, J: L<->Lb, R<->Rb: {sect_ok}; '
          f'PS generators skew-Hermitian and J-commuting: {skew_ok}')


def basis_in(P):
    idx = np.where(np.abs(np.diag(P)) > 0.5)[0]
    assert close(P, np.diag(np.diag(P))), 'projector not diagonal in the standard basis'
    vs = []
    for i in idx:
        v = np.zeros(P.shape[0], complex)
        v[i] = 1.0
        vs.append(v)
    return vs


e4 = [np.asarray(v) for v in basis_in((I8 + chi6) / 2)]      # the "4" inside S(V+) (itl_checks C3)
e2R = [np.asarray(v) for v in basis_in((I4 - chi4) / 2)]     # the "2_R" inside S(V-)
assert all(close(SECT['R'] @ np.kron(e4[I], e2R[t]), np.kron(e4[I], e2R[t])) for I in range(4) for t in range(2))


def Rvec(c4, c2):
    """the vector sum_{I,t} c4[I] c2[t] e4[I] (x) e2R[t] of R, or a matrix c4 (4 x 2) of coefficients."""
    return sum(c4[I] * c2[t] * np.kron(e4[I], e2R[t]) for I in range(4) for t in range(2))


def Rmat(Z):
    return sum(Z[I, t] * np.kron(e4[I], e2R[t]) for I in range(4) for t in range(2))


def Dline(z):
    z = z / np.linalg.norm(z)
    Jz = Jv(z)
    return np.outer(Jz, z.conj()) + np.outer(z, Jz.conj())


# ------------------------------------------------------------------ real linear algebra helpers
def vecR(X):
    return np.concatenate([X.real.ravel(), X.imag.ravel()])


def matR(v):
    n2 = v.size // 2
    return (v[:n2] + 1j * v[n2:]).reshape(N, N)


ATOL = 1e-8        # every matrix fed to a rank decision is built from orthonormal (unit-norm) inputs, so the scale
                   # is O(1): a singular value counts as nonzero if it exceeds ATOL * max(1, largest)


def rank_decision(s, tag):
    """number of singular values above ATOL * max(1, s_max); records the gap for X3."""
    s = np.sort(np.abs(np.asarray(s, dtype=float)))[::-1]
    if s.size == 0:
        return 0
    thr = ATOL * max(1.0, s[0])
    k = int(np.sum(s > thr))
    kept = s[k - 1] if k > 0 else np.inf
    dropped = s[k] if k < s.size else 0.0
    gap = kept / dropped if dropped > 0 else np.inf
    GAPS.append((tag, float(kept), float(dropped), float(gap)))
    return k


def null_space(Mrows, tag):
    """orthonormal basis (columns) of the null space of a real matrix (tall or wide)."""
    nr, nc = Mrows.shape
    if nr == 0:
        return np.eye(nc)
    u, s, vt = np.linalg.svd(Mrows, full_matrices=(nr < nc))
    s_full = np.zeros(nc)
    s_full[:s.size] = s
    r = rank_decision(s_full, tag)
    return vt[r:].T


def span_rows(rows, tag):
    """orthonormal real basis (rows) of the span of the given real vectors."""
    A = np.asarray(rows)
    if A.shape[0] == 0:
        return A
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    r = rank_decision(s, tag)
    return vt[:r]


def real_dim(mats, tag):
    return span_rows([vecR(m) for m in mats], tag).shape[0]


def generate_algebra(gens, tag):
    """orthonormal real basis (as matrices) of the real unital algebra generated by gens: breadth-first closure
    (words of length k+1 = generators times the new directions of length k)."""
    Q = span_rows([vecR(EYE)] + [vecR(g) for g in gens], tag + ':start')
    frontier = Q.copy()
    while frontier.shape[0]:
        new = np.array([vecR(g @ matR(f)) for g in gens for f in frontier])
        resid = new - (new @ Q.T) @ Q
        u, s, vt = np.linalg.svd(resid, full_matrices=False)
        k = rank_decision(s, tag + ':grow')
        frontier = vt[:k]
        if k:
            frontier = frontier - (frontier @ Q.T) @ Q
            frontier, _ = np.linalg.qr(frontier.T)
            frontier = frontier.T
            Q = np.vstack([Q, frontier])
    return [matR(v) for v in Q]


# ------------------------------------------------------------------ 2.2 support splits
splits_ordered = []
for r in range(5):
    for sub in itertools.combinations(SNAMES, r):
        P = sum((SECT[s] for s in sub), np.zeros((N, N), complex))
        if close(Jop(P), EYE - P):
            splits_ordered.append(sub)
splits = []
for sub in splits_ordered:
    comp = tuple(s for s in SNAMES if s not in sub)
    key = tuple(sorted([sub, comp]))
    if key not in splits:
        splits.append(key)
say('2.2 J-odd k-invariant support projections P (as sector sums):', splits_ordered)
say('2.2 unordered support splits {P, A}:', splits)
# name them: Pi_F contains {L, Rb}; Pi_C contains {L, R}
SPLIT = {}
for a, b in splits:
    for side in (a, b):
        if set(side) == {'L', 'Rb'}:
            SPLIT['Pi_F'] = (('L', 'Rb'), ('Lb', 'R'))
        if set(side) == {'L', 'R'}:
            SPLIT['Pi_C'] = (('L', 'R'), ('Lb', 'Rb'))
split_ok = len(splits) == 2 and set(SPLIT) == {'Pi_F', 'Pi_C'}
line('2.2 support splits', split_ok, f'{len(splits)} unordered splits; Pi_F = {SPLIT.get("Pi_F")}, '
     f'Pi_C = {SPLIT.get("Pi_C")} (the commutant of k is the four sector projectors, so this is the full list)')

# the commutant of k (itl C2), recomputed here: dim of {K : [K, X] = 0 for the 21 generators}
rows = np.vstack([np.kron(np.eye(N), G) - np.kron(G.T, np.eye(N)) for G in PS])
gram = rows.conj().T @ rows
evg = np.linalg.eigvalsh(gram)
comm_dim = int(np.sum(evg < 1e-9 * evg[-1]))
line('2.2 commutant of k', comm_dim == 4, f'complex dimension {comm_dim} (the four sector projectors)')


def proj(names):
    return sum((SECT[s] for s in names), np.zeros((N, N), complex))


# ------------------------------------------------------------------ 2.3 assignments, algebras, nondegeneracy
def carrier(split_name, eps):
    """generators X_eps(s) for the assignment eps = dict ideal -> 'P'/'A' on the named split."""
    Pn, An = SPLIT[split_name]
    P = proj(Pn)
    gens = []
    for ideal in ('c', 'l', 'r'):
        for X in IDEALS[ideal]:
            XP = P @ X @ P
            gens.append(XP if eps[ideal] == 'P' else Jop(XP))
    return gens


def order_zero_resid(gens):
    worst = 0.0
    for a in gens:
        for b in gens:
            worst = max(worst, mx(a @ opp(b) - opp(b) @ a))
    return worst


def nondegenerate(basis):
    """per sector: real dimension of the restricted algebra (1 = scalar only)."""
    return {s: real_dim([SECT[s] @ a @ SECT[s] for a in basis], f'nondeg:{s}') for s in SNAMES}


ASSIGN = [dict(zip('clr', e)) for e in itertools.product('PA', repeat=3)]
TABLE = {}
for sp in ('Pi_F', 'Pi_C'):
    for eps in ASSIGN:
        tag = sp + ':' + ''.join(eps[k] for k in 'clr')
        gens = carrier(sp, eps)
        basis = generate_algebra(gens, 'alg:' + tag)
        oz = order_zero_resid(gens)
        nd = nondegenerate(basis)
        TABLE[tag] = dict(dim=len(basis), oz=oz, nd=nd, nondeg=all(v > 1 for v in nd.values()), basis=basis,
                          gens=gens)
        say(f'  {tag}: dim_R A_eps = {len(basis):3d}; order-zero residual {oz:.1e}; restricted dims per sector '
            f'{nd}; carrier-nondegenerate {TABLE[tag]["nondeg"]}')

for sp in ('Pi_F', 'Pi_C'):
    dims = sorted(TABLE[t]['dim'] for t in TABLE if t.startswith(sp))
    oz_all = all(TABLE[t]['oz'] < 1e-10 for t in TABLE if t.startswith(sp))
    nd_eq_40 = all(TABLE[t]['nondeg'] == (TABLE[t]['dim'] == 40) for t in TABLE if t.startswith(sp))
    ok = dims == [40, 40, 165, 165, 165, 165, 257, 257] and oz_all and nd_eq_40
    if sp == 'Pi_F':
        C2 = line('C2 [Finite] thm:order-zero on Pi_F', ok,
                  f'dims {dims}; all eight satisfy order zero: {oz_all}; nondegenerate exactly for the 40s: {nd_eq_40}')
    else:
        line('Q1 order-zero table on Pi_C', ok,
             f'dims {dims}; all eight satisfy order zero: {oz_all}; nondegenerate exactly for the 40s: {nd_eq_40}')

PS_CARRIERS = [t for t in TABLE if TABLE[t]['nondeg']]
say('carrier-nondegenerate carriers:', PS_CARRIERS)


# ------------------------------------------------------------------ algebra structure helpers
def center(basis, tag):
    rows_ = []
    for i, a in enumerate(basis):
        rows_.append(np.concatenate([vecR(a @ b - b @ a) for b in basis]))
    Ncols = null_space(np.array(rows_).T, tag)
    return [sum(c * a for c, a in zip(col, basis)) for col in Ncols.T]


def central_projections(basis, tag):
    """the minimal central projections pi(e_x), as matrices, with dim_R of e_x A e_x."""
    Z = center(basis, tag + ':center')
    H = [(z + z.conj().T) / 2 for z in Z]
    Hq = span_rows([vecR(h) for h in H], tag + ':herm-center')
    Hm = [matR(v) for v in Hq]
    t = rng.normal(size=len(Hm))
    h = sum(ti * hi for ti, hi in zip(t, Hm))
    w, V = np.linalg.eigh(h)
    groups = []
    for i, wi in enumerate(w):
        for g in groups:
            if abs(g[0] - wi) < 1e-7:
                g[1].append(i)
                break
        else:
            groups.append([wi, [i]])
    projs = []
    for wv, idx in groups:
        Pm_ = V[:, idx] @ V[:, idx].conj().T
        if mx(Pm_ - np.eye(N) * 0) < 1e-12:
            continue
        projs.append(Pm_)
    # drop the eigenvalue-0 group if it is not in the algebra's unit (it always is here: the algebra is unital)
    out = []
    for Pm_ in projs:
        d = real_dim([Pm_ @ a @ Pm_ for a in basis], tag + ':eAe')
        out.append((Pm_, d))
    return out, len(Z)


def element_in(basis, X, tag):
    """True if X lies in the real span of basis."""
    Q = span_rows([vecR(a) for a in basis], tag)
    v = vecR(X)
    return np.linalg.norm(v - Q.T @ (Q @ v)) < 1e-8 * max(1.0, np.linalg.norm(v))


# ------------------------------------------------------------------ 2.5 D5/D6: equalizers, A_SM, A_N
def equalizer(basis, D, tag):
    """{a in span(basis) : [[D, a], b^o] = 0 for all b in basis}, as a list of matrices."""
    ops = [opp(b) for b in basis]
    cols = []
    for a in basis:
        Da = D @ a - a @ D
        cols.append(np.concatenate([vecR(Da @ bo - bo @ Da) for bo in ops]))
    Ncols = null_space(np.array(cols).T, tag)
    return [sum(c * a for c, a in zip(col, basis)) for col in Ncols.T]


def commutant_in(basis, D, tag):
    cols = [vecR(D @ a - a @ D) for a in basis]
    return null_space(np.array(cols).T, tag).shape[1]


def stabiliser(basis, z, tag):
    """A_N: a with pi(a), pi(a^*) mapping Cz into Cz and CJz into CJz."""
    z = z / np.linalg.norm(z)
    Jz = Jv(z)
    Pz, PJz = np.outer(z, z.conj()), np.outer(Jz, Jz.conj())
    cols = []
    for a in basis:
        parts = []
        for v, Pv in ((z, Pz), (Jz, PJz)):
            parts.append((np.eye(N) - Pv) @ a @ v)
            parts.append((np.eye(N) - Pv) @ a.conj().T @ v)
        vec = np.concatenate([np.concatenate([p.real, p.imag]) for p in parts])
        cols.append(vec)
    Ncols = null_space(np.array(cols).T, tag)
    return [sum(c * a for c, a in zip(col, basis)) for col in Ncols.T]


def rand_c(n):
    return rng.normal(size=n) + 1j * rng.normal(size=n)


z_nu = np.kron(e4[3], e2R[0])
Z_RANK1 = [('nu_R line e4[3](x)e2R[0]', z_nu)] + [(f'random product {k}', Rvec(rand_c(4), rand_c(2))) for k in range(3)]
Z_RANK2 = [('(e4[3]e2R[0] + e4[2]e2R[1])/sqrt2', (np.kron(e4[3], e2R[0]) + np.kron(e4[2], e2R[1])) / np.sqrt(2)),
           ('0.8 e4[3]e2R[0] + 0.6 e4[2]e2R[1]', 0.8 * np.kron(e4[3], e2R[0]) + 0.6 * np.kron(e4[2], e2R[1]))]
Z_RANK2 += [(f'random rank-two {k}', Rmat(rand_c(8).reshape(4, 2))) for k in range(3)]

ALG = {}
for tag in PS_CARRIERS:
    basis = TABLE[tag]['basis']
    r1 = [len(equalizer(basis, Dline(z), f'Ez:{tag}:r1:{k}')) for k, (nm, z) in enumerate(Z_RANK1)]
    r2 = [len(equalizer(basis, Dline(z), f'Ez:{tag}:r2:{k}')) for k, (nm, z) in enumerate(Z_RANK2)]
    c1 = [commutant_in(basis, Dline(z), f'comm:{tag}:{k}') for k, (nm, z) in enumerate(Z_RANK1 + Z_RANK2)]
    ASM = equalizer(basis, Dline(z_nu), f'ASM:{tag}')
    ASMb = generate_algebra(ASM, f'ASM-closure:{tag}')
    AN = stabiliser(basis, z_nu, f'AN:{tag}')
    ALG[tag] = dict(r1=r1, r2=r2, comm=c1, ASM=ASMb, AN=AN, APS=basis)
    say(f'  {tag}: dim E_z rank one {r1}, rank two {r2}; dim {{a : [D_z, pi(a)] = 0}} {c1}; '
        f'A_SM closed under products: {len(ASMb) == len(ASM)} (dim {len(ASM)}); dim_R A_N = {len(AN)}')

c3_ok = all(ALG[t]['r1'] == [24] * 4 and ALG[t]['r2'] == [13] * 5 for t in ALG if t.startswith('Pi_F'))
C3 = line('C3 [Finite] thm:variational on Pi_F', c3_ok,
          'dim E_z = 24 at the nu_R line and 3 random product lines; 13 at 2 fixed and 3 random rank-two lines')
c5a = all(ALG[t]['r1'] == [24] * 4 and ALG[t]['r2'] == [13] * 5 for t in ALG if t.startswith('Pi_C'))
comm_eq = all(ALG[t]['comm'] == ALG[t]['r1'] + ALG[t]['r2'] for t in ALG)
line('2.5 equalizer = commutant ([Finite] lem:arrow-equalizer)', comm_eq,
     'dim {a : [[D_z,a],b^o] = 0 for all b} = dim {a : [D_z,a] = 0} on every carrier and line')


# ------------------------------------------------------------------ 2.6 kinematic space and first order
def kinematic_basis(gamma, tag):
    """orthonormal real basis of {D : D^* = D, D gamma = -gamma D, J D = D J} (as an array k x N x N)."""
    imgs = []
    for idx in range(2 * N * N):
        v = np.zeros(2 * N * N)
        v[idx] = 1.0
        X = matR(v)
        X = (X + X.conj().T) / 2
        X = (X - gamma @ X @ gamma) / 2
        X = (X + Jop(X)) / 2
        imgs.append(vecR(X))
    K = np.array(imgs)                      # symmetric orthogonal projector (rows = images of the unit vectors)
    w, V = np.linalg.eigh((K + K.T) / 2)
    keep = w > 0.5
    rank_decision(np.sort(np.abs(w))[::-1], tag + ':kin')
    return np.array([matR(V[:, i]) for i in np.where(keep)[0]])


def first_order_space(Dbasis, alg, tag):
    """{D in span(Dbasis) : [[D, a], b^o] = 0 for all a, b in alg} (array m x N x N)."""
    cur = Dbasis.copy()
    ops = [opp(b) for b in alg]
    for i, a in enumerate(alg):
        if cur.shape[0] == 0:
            break
        Da = cur @ a - a @ cur                         # (m, N, N)
        blocks = []
        for bo in ops:
            Y = Da @ bo - bo @ Da
            blocks.append(np.concatenate([Y.real.reshape(cur.shape[0], -1), Y.imag.reshape(cur.shape[0], -1)],
                                         axis=1))
        Mrows = np.concatenate(blocks, axis=1).T        # (rows, m)
        Nc = null_space(Mrows, f'{tag}:a{i}')
        cur = np.einsum('km,kij->mij', Nc, cur)
    return cur


def first_order_resid(Ds, alg, ntest=20):
    worst = 0.0
    for _ in range(ntest):
        ca, cb, cd = rng.normal(size=len(alg)), rng.normal(size=len(alg)), rng.normal(size=len(Ds))
        a = sum(c * x for c, x in zip(ca, alg))
        bo = opp(sum(c * x for c, x in zip(cb, alg)))
        D = np.einsum('k,kij->ij', cd, Ds) if len(Ds) else np.zeros((N, N))
        Da = D @ a - a @ D
        worst = max(worst, mx(Da @ bo - bo @ Da))
    return worst


def block_rank(Ds, X, Y, tag):
    """real dimension of {X D Y : D in span(Ds)}."""
    if len(Ds) == 0:
        return 0
    return span_rows([vecR(X @ D @ Y) for D in Ds], tag).shape[0]


GRADINGS = {'gamma_F': gF, 'chi_+': chi_p}
KIN = {g: kinematic_basis(GRADINGS[g], 'kin:' + g) for g in GRADINGS}
for g in KIN:
    say(f'  kinematic space for grading {g}: real dimension {KIN[g].shape[0]}')


def join(P1, P2):
    return P1 + P2 - P1 @ P2


def anomaly_ratio(gamma):
    Pplus = (EYE + gamma) / 2
    worst, ref = 0.0, 0.0
    for _ in range(10):
        Ts = [1j * sum(c * X for c, X in zip(rng.normal(size=15), so6)) for _ in range(3)]
        d = np.trace(Pplus @ Ts[0] @ (Ts[1] @ Ts[2] + Ts[2] @ Ts[1]))
        d4 = np.trace(SECT['L'] @ Ts[0] @ (Ts[1] @ Ts[2] + Ts[2] @ Ts[1])) / 2     # L = (4,2,1): two copies of 4
        worst, ref = max(worst, abs(d)), max(ref, abs(d4))
    return worst / ref


def ps_labels(basis, gamma, tag):
    """graded multiplicity data at the PS level: per sector (left irrep, right irrep, sign of gamma)."""
    cps, zdim = central_projections(basis, tag)
    named = {}
    for Pm_, d in cps:
        if d == 32:
            named['M4'] = Pm_
        elif d == 4:
            onL = mx((SECT['L'] + SECT['Lb']) @ Pm_) > 0.5
            named['HL' if onL else 'HR'] = Pm_
    # the central unit of M4: u in the centre, u = e4 u, u^* = -u, u^2 = -e4
    Z = center(basis, tag + ':center-u')
    cand = [named['M4'] @ (z - z.conj().T) / 2 for z in Z]
    cand = [c for c in cand if mx(c) > 1e-6]
    u = cand[0]
    u2 = u @ u
    lam = -np.trace(u2 @ named['M4']).real / np.trace(named['M4']).real
    u = u / np.sqrt(lam)
    assert close(u @ u, -named['M4'], 1e-8)
    out = {}
    for s in SNAMES:
        Q = SECT[s]
        left = [k for k, Pm_ in named.items() if close(Pm_ @ Q, Q, 1e-8)]
        right = [k for k, Pm_ in named.items() if close(Jop(Pm_) @ Q, Q, 1e-8)]
        assert len(left) == 1 and len(right) == 1, (s, left, right)
        lab_l, lab_r = left[0], right[0]
        if lab_l == 'M4':
            ev = np.trace(Q @ u).imag / 8
            lab_l = '4' if ev > 0 else '4b'
        if lab_r == 'M4':
            ev = np.trace(Q @ opp(u)).imag / 8          # right action of u; the label convention of 2.8
            lab_r = '4' if ev > 0 else '4b'
        sign = int(round(np.trace(Q @ gamma).real / 8))
        out[s] = (lab_l.replace('HL', '2L').replace('HR', '2R'), lab_r.replace('HL', '2L').replace('HR', '2R'), sign)
    return out


def canonical(data):
    """canonical form of a multiset of (left, right, sign) up to colour conjugation and gamma -> -gamma."""
    def flipc(x):
        return {'4': '4b', '4b': '4'}.get(x, x)
    forms = []
    for fc in (False, True):
        for fs in (1, -1):
            forms.append(tuple(sorted((flipc(l) if fc else l, flipc(r) if fc else r, s * fs) for (l, r, s) in data)))
    return min(forms)


KF_PS = [('2L', '4', +1), ('2R', '4', -1), ('4', '2L', -1), ('4', '2R', +1)]   # [Finite] sec. 7 lifted to A_PS (CC)
KF_CANON = canonical(KF_PS)

# ------------------------------------------------------------------ Q1 / Q3: the PS carriers with both gradings
RESULTS = {}
for tag in PS_CARRIERS:
    for gname, gamma in GRADINGS.items():
        key = f'{tag}|{gname}'
        A = ALG[tag]
        comm_ok = all(close(gamma @ a, a @ gamma, 1e-9) for a in A['APS'])
        F_SM = first_order_space(KIN[gname], A['ASM'], f'FSM:{key}')
        F_AN = first_order_space(KIN[gname], A['AN'], f'FAN:{key}')
        F_PS = first_order_space(KIN[gname], A['APS'], f'FPS:{key}')
        res_sm = first_order_resid(F_SM, A['ASM'])
        cps, zdim = central_projections(A['ASM'], f'cp:{key}')
        dims = sorted(d for _, d in cps)
        byd = {d: Pm_ for Pm_, d in cps}
        e3, eH = byd[18], byd[4]
        Pq = join(e3, Jop(e3))
        Pd = join(eH, Jop(eH))
        Pl = EYE - Pq
        Ps = EYE - Pd
        zn = z_nu / np.linalg.norm(z_nu)
        Pnu = np.outer(zn, zn.conj()) + np.outer(Jv(zn), Jv(zn).conj())
        Plep_sing = Pl @ Ps
        Pe = Plep_sing - Pnu
        crit = dict(
            Yq=block_rank(F_SM, Pq @ Ps, Pd @ Pq, f'Yq:{key}'),
            Yl=block_rank(F_SM, Pl @ Ps, Pd @ Pl, f'Yl:{key}'),
            Ynu=block_rank(F_SM, Pnu, Pd @ Pl, f'Ynu:{key}'),
            Ye=block_rank(F_SM, Pe, Pd @ Pl, f'Ye:{key}'),
            LQ=block_rank(F_SM, Pl @ Ps, Pd @ Pq, f'LQ1:{key}') + block_rank(F_SM, Pq @ Ps, Pd @ Pl, f'LQ2:{key}'),
            MAJ=block_rank(F_SM, Ps, Ps, f'MAJ:{key}'),
            LL=block_rank(F_SM, Pd, Pd, f'LL:{key}'),
        )
        # INV: smallest kernel over 5 random combinations
        kers = []
        for _ in range(5):
            if len(F_SM) == 0:
                kers.append(N)
                continue
            D = np.einsum('k,kij->ij', rng.normal(size=len(F_SM)), F_SM)
            sv = np.linalg.svd(D, compute_uv=False)
            kers.append(int(np.sum(sv < 1e-9 * max(sv[0], 1e-300))))
        crit['INV'] = (min(kers) == 0)
        crit['ker_generic'] = min(kers)
        # COL: colour-invariant subspace
        X3 = [x for x in (e3 @ a @ e3 for a in A['ASM'])]
        X3s = [(x - x.conj().T) / 2 for x in X3]
        U3 = [matR(v) for v in span_rows([vecR(x) for x in X3s], f'u3:{key}')]
        SU3 = [matR(v) for v in span_rows([vecR(x @ y - y @ x) for x in U3 for y in U3], f'su3:{key}')]
        Gc = [x + Jop(x) for x in SU3]                  # gauge generators pi(X) - pi^o(X) = pi(X) + J pi(X) J^-1
        if len(F_SM):
            cols = [np.concatenate([vecR(D @ G - G @ D) for G in Gc]) for D in F_SM]
            Nc = null_space(np.array(cols).T, f'col:{key}')
            F_col = np.einsum('km,kij->mij', Nc, F_SM)
        else:
            F_col = F_SM
        crit['COL_dim'] = len(F_col)
        crit['COL_Yq'] = block_rank(F_col, Pq @ Ps, Pd @ Pq, f'colYq:{key}')
        crit['ANOM'] = anomaly_ratio(gamma)
        plus = [s for s in SNAMES if np.trace(SECT[s] @ gamma).real > 0]
        # sector-pair blocks of F_SM (Q3)
        blocks = {}
        for s in SNAMES:
            for t in SNAMES:
                b = block_rank(F_SM, SECT[t], SECT[s], f'blk:{key}:{s}->{t}')
                if b:
                    blocks[f'{s}->{t}'] = b
        # Lorentzian aside: chi_+ D keeps first order and block support
        lor = first_order_resid(np.array([chi_p @ D for D in F_SM]), A['ASM']) if len(F_SM) else 0.0
        labels = ps_labels(A['APS'], gamma, f'lab:{key}')
        canon = canonical(list(labels.values()))
        RESULTS[key] = dict(gamma_commutes=comm_ok, F_SM=len(F_SM), F_AN=len(F_AN), F_PS=len(F_PS), resid=res_sm,
                            asm_cp_dims=dims, crit=crit, plus=plus, blocks=blocks, lorentz_resid=lor,
                            labels=labels, canon=canon, is_KF=(canon == KF_CANON), F_SM_basis=F_SM)
        say(f'\n  {key}: gamma commutes with A_PS {comm_ok}; dim_R F_SM = {len(F_SM)}, F_AN = {len(F_AN)}, '
            f'F_PS = {len(F_PS)}; first-order residual on F_SM {res_sm:.1e}; A_SM central projections e A e dims {dims}')
        say(f'     PS labels per sector (left, right, sign): {labels}; is K_F: {canon == KF_CANON}')
        say(f'     criteria: {crit}')
        say(f'     {{gamma = +1}} = {plus}; F_SM blocks (source->target: real dim): {blocks}')
        say(f'     Lorentzian aside: max first-order residual of chi_+ D over F_SM {lor:.1e}')

# ------------------------------------------------------------------ C4, C5
key4 = [k for k in RESULTS if k.startswith('Pi_F') and k.endswith('|chi_+')]
c4_ok = all(RESULTS[k]['F_AN'] == 0 and RESULTS[k]['F_SM'] == 16
            and set(RESULTS[k]['blocks']) <= {'R->Rb', 'Rb->R', 'R->R', 'Rb->Rb'} for k in key4)
C4 = line('C4 [Finite] prop:first-order-class on (Pi_F, chi_+)', c4_ok,
          f'{[(k, RESULTS[k]["F_AN"], RESULTS[k]["F_SM"], sorted(RESULTS[k]["blocks"])) for k in key4]}')

# Reading A's D_F on the pi_CC carrier (Pi_C with colour on the 4bar half, i.e. c -> A)
y = rng.normal(size=4)
D_dir = sum(1j * y[b] * np.kron(I8, g4[b]) for b in range(4))
D_RA = D_dir + Dline(z_nu)
kin_ok = close(D_RA, D_RA.conj().T) and close(D_RA @ gF + gF @ D_RA, 0 * D_RA) and close(Jop(D_RA), D_RA)
c5b = []
for tag in PS_CARRIERS:
    if tag.startswith('Pi_C'):
        Fb = RESULTS[f'{tag}|gamma_F']['F_SM_basis']
        Q = span_rows([vecR(D) for D in Fb], f'C5span:{tag}')
        v = vecR(D_RA)
        inF = np.linalg.norm(v - Q.T @ (Q @ v)) < 1e-8 * np.linalg.norm(v)
        c5b.append((tag, inF))
C5 = line('C5 Reading A prop:eq on Pi_C', c5a and kin_ok and all(f for _, f in c5b),
          f'dim E_z 24/13 on both Pi_C carriers: {c5a}; Reading A D_F kinematic (gamma_F): {kin_ok}; '
          f'D_F in F_SM: {c5b}')

# ------------------------------------------------------------------ classes and the verdict
say('\nQ1 SUMMARY (one row per carrier-nondegenerate carrier and grading)')
say(f'  {"carrier|grading":22s} {"class (canonical PS data)":78s} {"K_F":4s} {"F_SM":>4s} {"Yq":>3s} {"Yl":>3s} '
    f'{"Ye":>3s} {"Ynu":>3s} {"LQ":>3s} {"MAJ":>3s} {"LL":>3s} {"INV":>4s} {"ANOM":>5s}')
for k, r in RESULTS.items():
    c = r['crit']
    say(f'  {k:22s} {str(r["canon"]):78s} {str(r["is_KF"])[0]:4s} {r["F_SM"]:4d} {c["Yq"]:3d} {c["Yl"]:3d} '
        f'{c["Ye"]:3d} {c["Ynu"]:3d} {c["LQ"]:3d} {c["MAJ"]:3d} {c["LL"]:3d} {str(c["INV"])[0]:>4s} {c["ANOM"]:5.2f}')

classes = {}
for k, r in RESULTS.items():
    classes.setdefault(r['canon'], []).append(k)
say(f'\n  {len(classes)} classes under 2.8:')
for cn, ks in classes.items():
    say(f'    {cn}: {ks}')
consistent = all(len({(RESULTS[k]['F_SM'], tuple(sorted((x, y) for x, y in RESULTS[k]['crit'].items()
                                                              if x not in ('ANOM',)))) for k in ks}) == 1
                 for ks in classes.values())
line('2.8 invariants agree within each class', consistent,
     'F_SM dimension and every criterion except the anomaly normalisation agree on all members of a class')
d524 = {k: ALG[k.split('|')[0]]['r1'][0] == 24 for k in RESULTS}
passing = sorted({RESULTS[k]['canon'] for k in RESULTS if d524[k] and RESULTS[k]['crit']['Yq'] > 0})
controls = C1 and C2 and C3 and C4 and C5 and split_ok
say(f'\n  controls C1-C5 all pass: {controls}')
say(f'  classes with carrier nondegeneracy, D5/D6 at 24 and Y_q: {len(passing)}')
for cn in passing:
    say(f'    {cn}  (is K_F: {cn == KF_CANON})')
if not controls:
    verdict = 'NO VERDICT (a control failed)'
elif len(passing) == 1 and passing[0] == KF_CANON:
    verdict = 'MC-UNIQUE'
elif len(passing) == 0:
    verdict = 'MC-NONE'
else:
    verdict = 'MC-NOT-UNIQUE'
say(f'  VERDICT (protocol sec. 5): {verdict}')

say('\nX3 rank decisions with gap below %.0e (last kept / first dropped):' % GAP_FLAG)
flag = [g for g in GAPS if g[3] < GAP_FLAG]
for g in flag:
    say('   ', g)
say(f'  {len(GAPS)} rank decisions, {len(flag)} flagged; smallest gap {min(g[3] for g in GAPS):.2e}')

json.dump({k: dict(canon=r['canon'], is_KF=r['is_KF'], F_SM=r['F_SM'], F_AN=r['F_AN'], F_PS=r['F_PS'],
                   crit={x: (bool(y) if isinstance(y, (bool, np.bool_)) else (float(y) if isinstance(y, float) else int(y)))
                         for x, y in r['crit'].items()},
                   plus=r['plus'], blocks=r['blocks'], labels=r['labels'])
           for k, r in RESULTS.items()},
          open(HERE / 'mc_q1_results.json', 'w'), indent=1)
say('wrote mc_q1_results.json; run finished', time.strftime('%Y-%m-%d %H:%M:%S'))
