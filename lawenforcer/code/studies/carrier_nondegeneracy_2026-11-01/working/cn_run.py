"""cn_run.py -- Test CN (carrier nondegeneracy): controls C1-C5, Q1-Q3, cross-checks X1-X5, the Lorentzian aside.

Protocol: ../PROTOCOL.txt (sha256 in ../FREEZE.txt; checked at start). numpy only. Run from this folder:
    python cn_run.py > cn_run_output.txt
Conventions and helpers are copied (not imported) from notes/module_choice_2026-11-01/working/mc_q1.py
(sha256 6929d3fc...98), which copies notes/indefinite_trace_lemma_2026-10-28/working/itl_checks.py C1-C3:
  S = C^32 = S(V+) (x) S(V-); Gam = the ten Cl(6,4) generators; chi_+ colour-block chirality (+1 on "4");
  chi_- weak-block chirality (+1 on 2_L); gamma_F = chi_+ chi_-; J = C o conj, J^2 = +1.
Sectors L = (4,2,1), R = (4,1,2), Lb, Rb. [Finite]'s blocks: W_+ = L, W_- = Rb, Wbar_+ = Lb, Wbar_- = R.
Writes cn_results.json.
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
PROTO_SHA = 'cea9407a1fd98855872cf7b762c3c82e85416f112f85b138f5309aac5320f2ee'
TOL = 1e-9          # tolerance for exact-identity checks (close)
GAP_FLAG = 1e6      # X3: flag a rank decision whose gap (last kept / first dropped) is below this
rng = np.random.default_rng(20261102)
GAPS = []           # (tag, kept, dropped, gap)
T0 = time.time()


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
say('source cn_run.py sha256 =', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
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


# ------------------------------------------------------------------ the record's module (itl_checks C1; mc_q1.py)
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
    """the vector sum_{I,t} c4[I] c2[t] e4[I] (x) e2R[t] of R."""
    return sum(c4[I] * c2[t] * np.kron(e4[I], e2R[t]) for I in range(4) for t in range(2))


def Rmat(Z):
    return sum(Z[I, t] * np.kron(e4[I], e2R[t]) for I in range(4) for t in range(2))


def Dline(z):
    z = z / np.linalg.norm(z)
    Jz = Jv(z)
    return np.outer(Jz, z.conj()) + np.outer(z, Jz.conj())


# ------------------------------------------------------------------ real linear algebra helpers (mc_q1.py)
def vecR(X):
    return np.concatenate([X.real.ravel(), X.imag.ravel()])


def matR(v):
    n2 = v.size // 2
    return (v[:n2] + 1j * v[n2:]).reshape(N, N)


ATOL = 1e-8        # a singular value counts as nonzero if it exceeds ATOL * max(1, largest) (protocol sec. 8)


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
    """orthonormal basis (columns) of the null space of a real or complex matrix (tall or wide)."""
    nr, nc = Mrows.shape
    if nr == 0:
        return np.eye(nc)
    u, s, vt = np.linalg.svd(Mrows, full_matrices=(nr < nc))
    s_full = np.zeros(nc)
    s_full[:s.size] = s
    r = rank_decision(s_full, tag)
    return vt[r:].conj().T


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
    """orthonormal real basis (as matrices) of the real unital algebra generated by gens: breadth-first closure."""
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


def combine(coeffs, mats):
    """sum_k coeffs[k] mats[k] for a list or array of N x N matrices."""
    return np.tensordot(np.asarray(coeffs), np.asarray(mats), axes=(0, 0))


def rows_to_mats(Ncols, basis):
    """the matrices sum_k Ncols[k, m] basis[k], one per column m."""
    if Ncols.shape[1] == 0:
        return []
    return list(np.tensordot(Ncols.T, np.asarray(basis), axes=(1, 0)))


# ------------------------------------------------------------------ 2.2 support splits (mc_q1.py)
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
SPLIT = {}
for a, b in splits:
    for side in (a, b):
        if set(side) == {'L', 'Rb'}:
            SPLIT['Pi_F'] = (('L', 'Rb'), ('Lb', 'R'))
        if set(side) == {'L', 'R'}:
            SPLIT['Pi_C'] = (('L', 'R'), ('Lb', 'Rb'))
split_ok = len(splits) == 2 and set(SPLIT) == {'Pi_F', 'Pi_C'}
line('2.2 support splits', split_ok, f'{len(splits)} unordered splits; Pi_F = {SPLIT.get("Pi_F")}, '
     f'Pi_C = {SPLIT.get("Pi_C")}')

rows = np.vstack([np.kron(np.eye(N), G) - np.kron(G.T, np.eye(N)) for G in PS])
gram = rows.conj().T @ rows
evg = np.linalg.eigvalsh(gram)
comm_dim = int(np.sum(evg < 1e-9 * evg[-1]))
del rows, gram
line('2.2 commutant of k', comm_dim == 4, f'complex dimension {comm_dim} (the four sector projectors)')


def proj(names):
    return sum((SECT[s] for s in names), np.zeros((N, N), complex))


# ------------------------------------------------------------------ 2.2 assignments, algebras, nondegeneracy (mc_q1.py)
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


def tagof(sp, eps):
    return sp + ':' + ''.join(eps[k] for k in 'clr')


ASSIGN = [dict(zip('clr', e)) for e in itertools.product('PA', repeat=3)]
TABLE = {}
for sp in ('Pi_F', 'Pi_C'):
    for eps in ASSIGN:
        tag = tagof(sp, eps)
        gens = carrier(sp, eps)
        basis = generate_algebra(gens, 'alg:' + tag)
        oz = order_zero_resid(gens)
        nd = nondegenerate(basis)
        TABLE[tag] = dict(sp=sp, eps=eps, dim=len(basis), oz=oz, nd=nd, nondeg=all(v > 1 for v in nd.values()),
                          basis=basis, gens=gens)
        say(f'  {tag}: dim_R A_eps = {len(basis):3d}; order-zero residual {oz:.1e}; restricted dims per sector '
            f'{nd}; carrier-nondegenerate {TABLE[tag]["nondeg"]}')

c2_ok = True
for sp in ('Pi_F', 'Pi_C'):
    dims = sorted(TABLE[t]['dim'] for t in TABLE if t.startswith(sp))
    oz_all = all(TABLE[t]['oz'] < 1e-10 for t in TABLE if t.startswith(sp))
    nd_eq_40 = all(TABLE[t]['nondeg'] == (TABLE[t]['dim'] == 40) for t in TABLE if t.startswith(sp))
    ok = dims == [40, 40, 165, 165, 165, 165, 257, 257] and oz_all and nd_eq_40
    c2_ok = c2_ok and ok
    say(f'  {sp}: dims {dims}; all eight satisfy order zero: {oz_all}; nondegenerate exactly for the 40s: {nd_eq_40}')
C2 = line('C2 order-zero table on both splits ([Finite] thm:order-zero; Test MC C2)', c2_ok,
          'dims 257 x 2, 165 x 4, 40 x 2 on each split; residual 0; nondegenerate exactly for the 40s')
TAGS = list(TABLE)
DEG = [t for t in TAGS if not TABLE[t]['nondeg']]
PSC = [t for t in TAGS if TABLE[t]['nondeg']]
say(f'  test set (degenerate): {DEG}')
say(f'  controls (Pati-Salam): {PSC}')


# ------------------------------------------------------------------ 2.8 J-pairs
def jimage_assign(eps):
    return {k: ('A' if v == 'P' else 'P') for k, v in eps.items()}


def same_span(mA, mB, tag):
    QA = span_rows([vecR(a) for a in mA], tag + ':A')
    QB = span_rows([vecR(b) for b in mB], tag + ':B')
    if QA.shape[0] != QB.shape[0]:
        return False
    return mx(QA - (QA @ QB.T) @ QB) < 1e-8


JPAIR = {}
jp_ok = True
for t in TAGS:
    t2 = tagof(TABLE[t]['sp'], jimage_assign(TABLE[t]['eps']))
    ok = same_span([Jop(a) for a in TABLE[t]['basis']], TABLE[t2]['basis'], f'Jpair:{t}')
    perm = {'L': 'Lb', 'Lb': 'L', 'R': 'Rb', 'Rb': 'R'}
    ok_nd = all(TABLE[t]['nd'][s] == TABLE[t2]['nd'][perm[s]] for s in SNAMES)
    JPAIR[t] = t2
    jp_ok = jp_ok and ok and ok_nd
line('2.8 J-pairs', jp_ok, 'J A_eps J^-1 = A_eps\' for eps\' = the P<->A swap, and the per-sector dimensions are permuted '
     'L<->Lb, R<->Rb, for all sixteen carriers')


def pair_key(t):
    return tuple(sorted([t, JPAIR[t]]))


# ------------------------------------------------------------------ 2.3 gradings: joint commutant of pi(A), pi^o(A)
SIGNS = list(itertools.product([1, -1], repeat=4))
NAMED_G = {'+gamma_F': gF, '-gamma_F': -gF, '+chi_+': chi_p, '-chi_+': -chi_p}
GRADS = {}
c5_ok = True
for t in TAGS:
    gens = TABLE[t]['gens']
    # (i) the sector projectors commute with pi(A) and pi^o(A) (on generators)
    sect_comm = all(close(SECT[s] @ g, g @ SECT[s]) and close(SECT[s] @ opp(g), opp(g) @ SECT[s])
                    for s in SNAMES for g in gens)
    # (ii) rho(X) = g - opp(g) for each generator: rho(k) lies in pi(A) + pi^o(A)
    rho_in = all(close(g - opp(g), X) for g, X in zip(gens, PS))
    # (iii) a direct computation from 3 random combinations of pi- and pi^o-generators (an upper bound on the joint
    # commutant; equal to it when it has the dimension of span(sectors))
    combos = []
    for _ in range(3):
        c1_, c2_ = rng.normal(size=len(gens)), rng.normal(size=len(gens))
        combos.append(combine(c1_, gens) + combine(c2_, [opp(g) for g in gens]))
    M = np.vstack([np.kron(np.eye(N), X) - np.kron(X.T, np.eye(N)) for X in combos])
    sv = np.linalg.svd(M, compute_uv=False)
    sv_full = np.zeros(N * N)
    sv_full[:sv.size] = sv
    cdim = N * N - rank_decision(sv_full, f'jointcomm:{t}')
    del M
    found = []
    for sg in SIGNS:
        G = sum(sg[i] * SECT[s] for i, s in enumerate(SNAMES))
        if close(Jop(G), -G):
            nm = [k for k, v in NAMED_G.items() if close(v, G)]
            found.append(nm[0] if nm else str(sg))
    GRADS[t] = dict(sect_comm=sect_comm, rho_in=rho_in, comm_dim=cdim, gradings=sorted(found))
    ok = sect_comm and rho_in and cdim == 4
    say(f'  {t}: sectors commute with pi, pi^o: {sect_comm}; rho(k) = g - g^o on generators: {rho_in}; joint '
        f'commutant complex dim (3 random combinations) {cdim}; J-odd gradings {sorted(found)}')
    if t in PSC:
        c5_ok = c5_ok and ok and sorted(found) == sorted(NAMED_G)
    if not (ok and sorted(found) == sorted(NAMED_G)):
        say(f'  NOTE {t}: the gradings are not exactly +-gamma_F, +-chi_+')
C5 = line('C5 gradings of the Pati-Salam carriers', c5_ok, 'exactly +-gamma_F and +-chi_+ (joint commutant = the four '
          'sector projectors)')
grad_all = all(GRADS[t]['comm_dim'] == 4 and GRADS[t]['gradings'] == sorted(NAMED_G) for t in TAGS)
line('2.3 gradings on all sixteen carriers', grad_all, 'joint commutant = span of the sector projectors; gradings '
     '+-gamma_F, +-chi_+ on every carrier')

# ------------------------------------------------------------------ 2.4 D5/D6: equalizers on every carrier and line
z_nu = np.kron(e4[3], e2R[0])
Z_RANK1 = [('nu_R line e4[3](x)e2R[0]', z_nu)] + [(f'random product {k}', Rvec(rng.normal(size=4) + 1j * rng.normal(size=4),
                                                                                rng.normal(size=2) + 1j * rng.normal(size=2)))
                                                  for k in range(3)]
Z_RANK2 = [('(e4[3]e2R[0] + e4[2]e2R[1])/sqrt2', (np.kron(e4[3], e2R[0]) + np.kron(e4[2], e2R[1])) / np.sqrt(2)),
           ('0.8 e4[3]e2R[0] + 0.6 e4[2]e2R[1]', 0.8 * np.kron(e4[3], e2R[0]) + 0.6 * np.kron(e4[2], e2R[1]))]
Z_RANK2 += [(f'random rank-two {k}', Rmat((rng.normal(size=8) + 1j * rng.normal(size=8)).reshape(4, 2)))
            for k in range(3)]


def commutant_in(basis, D, tag):
    """E_z: {a in span(basis) : [D, a] = 0}, as a list of matrices."""
    cols = [vecR(D @ a - a @ D) for a in basis]
    Nc = null_space(np.array(cols).T, tag)
    return rows_to_mats(Nc, basis)


def linear_equalizer_dim(basis, bgens, D, tag):
    """dim {a in span(basis) : [[D, a], b^o] = 0 for b in a generating set of the algebra} (protocol 2.4, 2.6)."""
    ops = [opp(b) for b in bgens]
    cols = []
    for a in basis:
        Da = D @ a - a @ D
        cols.append(np.concatenate([vecR(Da @ bo - bo @ Da) for bo in ops]))
    return null_space(np.array(cols).T, tag).shape[1]


def d5_class(r1, r2):
    if len(set(r1)) == 1 and len(set(r2)) == 1 and r1[0] == r2[0]:
        return 'vacuous'
    if len(set(r1)) == 1 and max(r2) < r1[0]:
        return 'selects'
    return 'other'


def random_gens(basis, k):
    out = []
    for _ in range(k):
        x = combine(rng.normal(size=len(basis)), basis)
        out += [x, x.conj().T]
    return out


def generating_set(basis, tag, start=2, maxk=6):
    """a *-generating set of span(basis) (checked by closure), from k random elements and their adjoints."""
    for k in range(start, maxk + 1):
        G = random_gens(basis, k)
        if len(generate_algebra(G, f'{tag}:gen{k}')) == len(basis):
            return G, k
    raise RuntimeError(f'no generating set found for {tag}')


def center_gen(basis, G, tag):
    cols = [np.concatenate([vecR(a @ g - g @ a) for g in G]) for a in basis]
    Nc = null_space(np.array(cols).T, tag)
    return rows_to_mats(Nc, basis)


def central_projections_from(Z, basis, tag):
    """the minimal central projections, as matrices, with dim_R of e A e (mc_q1.py central_projections)."""
    H = [(z + z.conj().T) / 2 for z in Z]
    Hq = span_rows([vecR(h) for h in H], tag + ':herm-center')
    Hm = [matR(v) for v in Hq]
    h = combine(rng.normal(size=len(Hm)), Hm)
    w, V = np.linalg.eigh(h)
    groups = []
    for i, wi in enumerate(w):
        for g in groups:
            if abs(g[0] - wi) < 1e-7:
                g[1].append(i)
                break
        else:
            groups.append([wi, [i]])
    out = []
    for wv, idx in groups:
        Pm_ = V[:, idx] @ V[:, idx].conj().T
        if mx(Pm_) < 1e-12:
            continue
        out.append((Pm_, real_dim([Pm_ @ a @ Pm_ for a in basis], tag + ':eAe')))
    return out


ALG = {}
for t in TAGS:
    basis = TABLE[t]['basis']
    bg, kA = generating_set(basis, f'genA:{t}')
    r1 = [len(commutant_in(basis, Dline(z), f'Ez:{t}:r1:{k}')) for k, (nm, z) in enumerate(Z_RANK1)]
    r2 = [len(commutant_in(basis, Dline(z), f'Ez:{t}:r2:{k}')) for k, (nm, z) in enumerate(Z_RANK2)]
    lin = [linear_equalizer_dim(basis, TABLE[t]['gens'], Dline(z), f'lin:{t}:{k}')
           for k, (nm, z) in enumerate(Z_RANK1 + Z_RANK2)]
    E = commutant_in(basis, Dline(z_nu), f'E:{t}')
    QE = span_rows([vecR(x) for x in E], f'Espan:{t}')
    prods = []
    for _ in range(30):                     # closure under products and adjoints: random x, y in E
        x_, y_ = combine(rng.normal(size=len(E)), E), combine(rng.normal(size=len(E)), E)
        for p_ in (x_ @ y_, x_.conj().T):
            v_ = vecR(p_)
            prods.append(np.linalg.norm(v_ - QE.T @ (QE @ v_)) / max(1.0, np.linalg.norm(v_)))
    E_closed = max(prods) < 1e-8
    GE, kE = generating_set(E, f'genE:{t}')
    ZE = center_gen(E, GE, f'centerE:{t}')
    cpE = central_projections_from(ZE, E, f'cpE:{t}')
    ALG[t] = dict(A=basis, GA=bg, kA=kA, r1=r1, r2=r2, lin=lin, E=E, GE=GE, kE=kE, E_closed=E_closed,
                  E_center=len(ZE), E_eEe=sorted(d for _, d in cpE), E_cp=cpE, d5=d5_class(r1, r2))
    say(f'  {t}: dim E_z rank one {r1}, rank two {r2} -> D5 {ALG[t]["d5"]}; linear equalizer dims {lin}; '
        f'dim E = {len(E)} (closed under products and adjoints: {E_closed}); centre dim {len(ZE)}; e E e dims '
        f'{ALG[t]["E_eEe"]}; generating sets: A from {kA}, E from {kE} random elements (+ adjoints)   '
        f'[{time.time() - T0:.0f} s]')

x4 = {t: ALG[t]['lin'] == ALG[t]['r1'] + ALG[t]['r2'] for t in TAGS}
line('X4 linear equalizer = commutant E_z', all(x4.values()), f'on every carrier and line: {x4}')

# ------------------------------------------------------------------ 2.5-2.6 kinematic spaces and first order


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
    K = np.array(imgs)
    w, V = np.linalg.eigh((K + K.T) / 2)
    keep = w > 0.5
    rank_decision(np.sort(np.abs(w))[::-1], tag + ':kin')
    return np.array([matR(V[:, i]) for i in np.where(keep)[0]])


def first_order_space(Dbasis, alg, tag):
    """{D in span(Dbasis) : [[D, a], b^o] = 0 for all a, b in alg} (array m x N x N) (mc_q1.py)."""
    cur = Dbasis.copy()
    ops = [opp(b) for b in alg]
    for i, a in enumerate(alg):
        if cur.shape[0] == 0:
            break
        Da = cur @ a - a @ cur
        blocks = []
        for bo in ops:
            Y = Da @ bo - bo @ Da
            blocks.append(np.concatenate([Y.real.reshape(cur.shape[0], -1), Y.imag.reshape(cur.shape[0], -1)],
                                         axis=1))
        Mrows = np.concatenate(blocks, axis=1).T
        Nc = null_space(Mrows, f'{tag}:a{i}')
        cur = np.einsum('km,kij->mij', Nc, cur)
    return cur


def fo_resid_basis(Ds, alg, ntest):
    """X5(b): max over the D in Ds of |[[D, a], b^o]| for ntest random a, b in span(alg)."""
    if len(Ds) == 0:
        return 0.0
    worst = 0.0
    for _ in range(ntest):
        a = combine(rng.normal(size=len(alg)), alg)
        bo = opp(combine(rng.normal(size=len(alg)), alg))
        Da = Ds @ a - a @ Ds
        worst = max(worst, mx(Da @ bo - bo @ Da))
    return worst


def first_order_resid(Ds, alg, ntest=20):
    worst = 0.0
    for _ in range(ntest):
        a = combine(rng.normal(size=len(alg)), alg)
        bo = opp(combine(rng.normal(size=len(alg)), alg))
        D = combine(rng.normal(size=len(Ds)), Ds) if len(Ds) else np.zeros((N, N))
        Da = D @ a - a @ D
        worst = max(worst, mx(Da @ bo - bo @ Da))
    return worst


def block_rank(Ds, X, Y, tag):
    """real dimension of {X D Y : D in span(Ds)}."""
    if len(Ds) == 0:
        return 0
    return span_rows([vecR(X @ D @ Y) for D in Ds], tag).shape[0]


def generic_rank(Ds, X, Y, tries=5):
    """the largest complex rank of X D Y over `tries` random D in span(Ds) (QM)."""
    if len(Ds) == 0:
        return 0
    best = 0
    for _ in range(tries):
        Mx = X @ combine(rng.normal(size=len(Ds)), Ds) @ Y
        sv = np.linalg.svd(Mx, compute_uv=False)
        best = max(best, int(np.sum(sv > 1e-9 * max(sv[0], 1e-300))))
    return best


def join(P1, P2):
    return P1 + P2 - P1 @ P2


def anomaly_ratio(gamma):
    Pplus = (EYE + gamma) / 2
    worst, ref = 0.0, 0.0
    for _ in range(10):
        Ts = [1j * combine(rng.normal(size=15), so6) for _ in range(3)]
        d = np.trace(Pplus @ Ts[0] @ (Ts[1] @ Ts[2] + Ts[2] @ Ts[1]))
        d4 = np.trace(SECT['L'] @ Ts[0] @ (Ts[1] @ Ts[2] + Ts[2] @ Ts[1])) / 2     # L = (4,2,1): two copies of 4
        worst, ref = max(worst, abs(d)), max(ref, abs(d4))
    return worst / ref


GRADINGS = {'gamma_F': gF, 'chi_+': chi_p}       # -gamma has the same kinematic space and the same block ranks
KIN = {g: kinematic_basis(GRADINGS[g], 'kin:' + g) for g in GRADINGS}
for g in KIN:
    say(f'  kinematic space for grading {g}: real dimension {KIN[g].shape[0]}')

# ------------------------------------------------------------------ 2.7 projectors from k and the nu_R line
Pd = (EYE + chi_m) / 2
Ps = EYE - Pd
Pi4 = np.kron(np.outer(e4[3], e4[3].conj()), I4)
Plep = Pi4 + Jop(Pi4)
Pq = EYE - Plep
zn = z_nu / np.linalg.norm(z_nu)
ze = np.kron(e4[3], e2R[1])
Pnu = np.outer(zn, zn.conj()) + np.outer(Jv(zn), Jv(zn).conj())
Pe = np.outer(ze, ze.conj()) + np.outer(Jv(ze), Jv(ze).conj())
proj_ok = (close(Plep @ Plep, Plep) and int(round(np.trace(Plep).real)) == 8 and close(Pi4 @ Jop(Pi4), 0 * EYE)
           and close(Pe, Plep @ Ps - Pnu) and close(Pd, SECT['L'] + SECT['Lb'])
           and close(Jop(Pd), Pd) and close(Jop(Pq), Pq))
cs = np.array([vecR(X @ Pi4) for X in so6]).T
Nsu3 = null_space(cs, 'su3_z')
SU3 = rows_to_mats(Nsu3, so6)
line('2.7 projectors', proj_ok and len(SU3) == 8, f'P_lep rank 8, P_e = P_lep(1-P_d) - P_nu, P_d = L + Lb, J-invariant: '
     f'{proj_ok}; dim su(3)_z = {len(SU3)}')


def criteria(F, gamma, key):
    c = dict(
        Yq=block_rank(F, Pq @ Ps, Pd @ Pq, f'Yq:{key}'),
        QM=generic_rank(F, Pq @ Ps, Pd @ Pq),
        Yl=block_rank(F, Plep @ Ps, Pd @ Plep, f'Yl:{key}'),
        Ynu=block_rank(F, Pnu, Pd @ Plep, f'Ynu:{key}'),
        Ye=block_rank(F, Pe, Pd @ Plep, f'Ye:{key}'),
        LQ=block_rank(F, Plep @ Ps, Pd @ Pq, f'LQ1:{key}') + block_rank(F, Pq @ Ps, Pd @ Plep, f'LQ2:{key}'),
        MAJ=block_rank(F, Ps, Ps, f'MAJ:{key}'),
        LL=block_rank(F, Pd, Pd, f'LL:{key}'),
    )
    kers = []
    for _ in range(5):
        if len(F) == 0:
            kers.append(N)
            continue
        D = combine(rng.normal(size=len(F)), F)
        sv = np.linalg.svd(D, compute_uv=False)
        kers.append(int(np.sum(sv < 1e-9 * max(sv[0], 1e-300))))
    c['INV'] = (min(kers) == 0)
    c['ker_generic'] = min(kers)
    if len(F):
        cols = [np.concatenate([vecR(D @ G - G @ D) for G in SU3]) for D in F]
        Nc = null_space(np.array(cols).T, f'col:{key}')
        F_col = np.einsum('km,kij->mij', Nc, F)
    else:
        F_col = F
    c['COL_dim'] = len(F_col)
    c['COL_Yq'] = block_rank(F_col, Pq @ Ps, Pd @ Pq, f'colYq:{key}')
    c['ANOM'] = anomaly_ratio(gamma)
    return c


# ------------------------------------------------------------------ 2.7 Tier F: gauge algebras
PSrows = span_rows([vecR(G) for G in PS], 'span rho(k)')


def gauge_algebra(basis, tag):
    """dim u(A); orthonormal real row bases of g (images of u(A)) and g^0 (Tr_S pi(X) = 0)."""
    AH = [(a - a.conj().T) / 2 for a in basis]
    U = [matR(v) for v in span_rows([vecR(x) for x in AH], tag + ':u')]
    g = span_rows([vecR(x + Jop(x)) for x in U], tag + ':g')
    tr = np.array([[np.trace(x).imag for x in U]])
    Nc = null_space(tr, tag + ':unimod')
    U0 = rows_to_mats(Nc, U)
    g0 = span_rows([vecR(x + Jop(x)) for x in U0], tag + ':g0')
    return len(U), g, g0


def compare_spans(Qa, Qb, tag):
    s = span_rows(np.vstack([Qa, Qb]), tag)
    da, db, ds = Qa.shape[0], Qb.shape[0], s.shape[0]
    return dict(dim_a=da, dim_b=db, dim_sum=ds, dim_meet=da + db - ds, equal=(da == db == ds), b_in_a=(ds == da))


def anomaly_F(g0rows, gamma):
    Pplus = (EYE + gamma) / 2
    G = [matR(v) for v in g0rows]
    worst, ref = 0.0, 0.0
    for _ in range(10):
        Ts = [1j * combine(rng.normal(size=len(G)), G) for _ in range(3)]
        sym = Ts[1] @ Ts[2] + Ts[2] @ Ts[1]
        worst = max(worst, abs(np.trace(Pplus @ Ts[0] @ sym)))
        ref = max(ref, abs(np.trace(SECT['L'] @ Ts[0] @ sym)))
    return worst, ref


Dnu = Dline(z_nu)
cst = np.array([vecR(G @ Dnu - Dnu @ G) for G in PS]).T
STAB = rows_to_mats(null_space(cst, 'stab_k'), PS)
STABrows = span_rows([vecR(x) for x in STAB], 'stab_k rows')
say(f'  stab_k(D_z_nu): dimension {len(STAB)} (the Standard Model algebra: su(3) + su(2) + u(1))')

GAUGE = {}
for t in TAGS:
    du, g, g0 = gauge_algebra(ALG[t]['A'], f'gA:{t}')
    gc = compare_spans(g0, PSrows, f'GC:{t}')
    duE, gE, g0E = gauge_algebra(ALG[t]['E'], f'gE:{t}')
    smg = compare_spans(g0E, STABrows, f'SMG:{t}')
    GAUGE[t] = dict(dim_u=du, dim_g=g.shape[0], dim_g0=g0.shape[0], GC=gc['equal'], rho_in_g0=gc['b_in_a'],
                    meet=gc['dim_meet'], dim_uE=duE, dim_g0E=g0E.shape[0], SMG=smg['equal'], SMG_meet=smg['dim_meet'],
                    g0=g0)
    say(f'  {t}: dim u(A) {du}, dim g {g.shape[0]}, dim g^0 {g0.shape[0]}; g^0 n rho(k) {gc["dim_meet"]}, rho(k) in g^0 '
        f'{gc["b_in_a"]}; GC {gc["equal"]} | E: dim u(E) {duE}, dim g^0(E) {g0E.shape[0]}, meet with stab_k '
        f'{smg["dim_meet"]}; SMG {smg["equal"]}')
c4_ok = all(GAUGE[t]['dim_g'] == 22 and GAUGE[t]['dim_g0'] == 21 and GAUGE[t]['GC'] and GAUGE[t]['SMG']
            and GAUGE[t]['dim_g0E'] == 12 for t in PSC) and len(STAB) == 12
C4 = line('C4 GC and SMG on the Pati-Salam carriers', c4_ok,
          'dim g 22, dim g^0 21 = rho(k); SMG holds with dimension 12')

# ------------------------------------------------------------------ Q1: first order, criteria
RES = {}
for t in TAGS:
    A = ALG[t]
    for gname, gamma in GRADINGS.items():
        key = f'{t}|{gname}'
        F_E = first_order_space(KIN[gname], A['GE'], f'FE:{key}')
        F_A = first_order_space(KIN[gname], A['GA'], f'FA:{key}')
        x5b = fo_resid_basis(F_E, A['E'], 50)
        crit = criteria(F_E, gamma, key)
        Yq_A = block_rank(F_A, Pq @ Ps, Pd @ Pq, f'YqA:{key}')
        QM_A = generic_rank(F_A, Pq @ Ps, Pd @ Pq)
        blocks = {}
        for s in SNAMES:
            for u in SNAMES:
                b = block_rank(F_E, SECT[u], SECT[s], f'blk:{key}:{s}->{u}')
                if b:
                    blocks[f'{s}->{u}'] = b
        plus = [s for s in SNAMES if np.trace(SECT[s] @ gamma).real > 0]
        a_F, a_ref = anomaly_F(GAUGE[t]['g0'], gamma)
        RES[key] = dict(F_E=len(F_E), F_A=len(F_A), x5b=x5b, crit=crit, Yq_A=Yq_A, QM_A=QM_A, blocks=blocks,
                        plus=plus, ANOM_F=a_F, ANOM_F_ref=a_ref, F_E_basis=F_E)
        say(f'\n  {key}: dim_R F_E = {len(F_E)}, F_eps = {len(F_A)}; X5(b) residual {x5b:.1e}; {{gamma=+1}} = {plus}')
        say(f'     criteria on F_E: {crit}')
        say(f'     on F_eps: Y_q {Yq_A}, QM {QM_A}; F_E blocks (source->target: real dim): {blocks}')
        say(f'     ANOM_F under g^0: max |d| {a_F:.2e} (scale: one sector, {a_ref:.2e})   [{time.time() - T0:.0f} s]')

# ------------------------------------------------------------------ C3: the Pati-Salam classes reproduce Test MC
C3_EXPECT = {
    ('Pi_C', 'gamma_F'): dict(F_E=32, Yq=8, Yl=8, Ye=4, Ynu=4, LQ=0, MAJ=16, LL=0, INV=True, COL_dim=20, COL_Yq=8,
                              ANOM=0),
    ('Pi_F', 'chi_+'): dict(F_E=16, Yq=0, Yl=0, LQ=0, MAJ=16, INV=False, ANOM=4),
    ('Pi_F', 'gamma_F'): dict(F_E=32, Yq=0, Yl=4, Ye=4, LQ=12, MAJ=16, INV=False, ANOM=0),
    ('Pi_C', 'chi_+'): dict(F_E=32, Yq=0, Yl=4, Ynu=4, LQ=12, MAJ=16, INV=False, ANOM=4),
}
c3_rows = []
c3_ok = True
for t in PSC:
    for gname in GRADINGS:
        exp = C3_EXPECT[(TABLE[t]['sp'], gname)]
        r = RES[f'{t}|{gname}']
        got = {}
        for kk, vv in exp.items():
            if kk == 'F_E':
                got[kk] = r['F_E']
            elif kk == 'ANOM':
                got[kk] = round(r['crit']['ANOM'], 6)
            else:
                got[kk] = r['crit'][kk]
        ok = all((abs(got[kk] - vv) < 1e-6) if kk == 'ANOM' else (got[kk] == vv) for kk, vv in exp.items())
        ok = ok and ALG[t]['r1'] == [24] * 4 and ALG[t]['r2'] == [13] * 5
        c3_ok = c3_ok and ok
        c3_rows.append((f'{t}|{gname}', ok, got))
# the k-based projectors equal Test MC's A_SM-based ones on the Pati-Salam carriers
pq_same = True
for t in PSC:
    byd = {d: Pm_ for Pm_, d in ALG[t]['E_cp']}
    if not ({18, 4, 2} <= set(byd)):
        pq_same = False
        continue
    e3, eH = byd[18], byd[4]
    pq_same = pq_same and close(join(e3, Jop(e3)), Pq, 1e-8) and close(join(eH, Jop(eH)), Pd, 1e-8)
for row in c3_rows:
    say('  C3', row)
C3 = line('C3 Test MC Q1 table reproduced with the k-based projectors', c3_ok and pq_same,
          f'all listed criteria and dim E 24/13 match: {c3_ok}; P_q and P_d equal pi(e_3) v pi^o(e_3) and '
          f'pi(e_H) v pi^o(e_H): {pq_same}')

# ------------------------------------------------------------------ X5(a): basis method = generating-set method (40s)
x5a = True
for t in PSC:
    for gname in GRADINGS:
        Fb = first_order_space(KIN[gname], ALG[t]['E'], f'FEbasis:{t}|{gname}')
        Fg = RES[f'{t}|{gname}']['F_E_basis']
        same = len(Fb) == len(Fg) and (len(Fb) == 0 or same_span(list(Fb), list(Fg), f'x5a:{t}|{gname}'))
        x5a = x5a and same
X5 = line('X5 generating-set method', x5a and all(RES[k]['x5b'] < 1e-10 for k in RES),
          f'(a) basis = generating set on the Pati-Salam carriers: {x5a}; (b) max residual over every carrier '
          f'{max(RES[k]["x5b"] for k in RES):.1e} (bound 1e-10)')

# ------------------------------------------------------------------ X2: J-pairs agree; classes
INV_KEYS = ['Yq', 'QM', 'Yl', 'Ynu', 'Ye', 'LQ', 'MAJ', 'LL', 'INV', 'COL_dim', 'COL_Yq']


def invariants(t, gname):
    r = RES[f'{t}|{gname}']
    a = ALG[t]
    gg = GAUGE[t]
    return (r['F_E'], r['F_A'], r['Yq_A'], r['QM_A'], tuple(r['crit'][k] for k in INV_KEYS),
            round(r['crit']['ANOM'], 6), tuple(a['r1']), tuple(a['r2']), tuple(a['E_eEe']), a['d5'],
            gg['dim_u'], gg['dim_g'], gg['dim_g0'], gg['GC'], gg['dim_g0E'], gg['SMG'])


x2 = True
for t in TAGS:
    for gname in GRADINGS:
        same = invariants(t, gname) == invariants(JPAIR[t], gname)
        x2 = x2 and same
        if not same:
            say(f'  X2 mismatch: {t} vs {JPAIR[t]} with {gname}')
X2 = line('X2 the two assignments of each J-pair agree', x2, 'every invariant, both grading classes')

# ------------------------------------------------------------------ Q1 / Q2 / Q3 summary and the verdict
say('\nSUMMARY (one row per J-pair and grading class; F_E = first order for E = E_z at the nu_R line)')
hdr = (f'  {"J-pair":22s} {"grading":8s} {"dimA":>4s} {"E r1/r2":>9s} {"D5":8s} {"dimE":>4s} {"F_E":>4s} {"Yq":>3s} '
       f'{"QM":>3s} {"Yl":>3s} {"Ye":>3s} {"Ynu":>3s} {"LQ":>3s} {"MAJ":>3s} {"INV":>4s} {"ANOM":>5s} {"Yq_eps":>6s} '
       f'{"g0":>4s} {"GC":>3s} {"SMG":>4s} {"TierO":>5s}')
say(hdr)
PAIRS = []
for t in TAGS:
    pk = pair_key(t)
    if pk not in PAIRS:
        PAIRS.append(pk)
CLASS = {}
for pk in PAIRS:
    t = pk[0]
    for gname in GRADINGS:
        r = RES[f'{t}|{gname}']
        c = r['crit']
        a, gg = ALG[t], GAUGE[t]
        tierO = (c['ANOM'] < 1e-6) and c['Yq'] > 0
        CLASS[(pk, gname)] = dict(deg=t in DEG, tierO=tierO, GC=gg['GC'], SMG=gg['SMG'], QM=c['QM'], Yq=c['Yq'],
                                  Yq_A=r['Yq_A'], QM_A=r['QM_A'])
        say(f'  {pk[0] + "/" + pk[1][-3:]:22s} {gname:8s} {TABLE[t]["dim"]:4d} {str(a["r1"][0]) + "/" + str(a["r2"][0]):>9s} '
            f'{a["d5"]:8s} {len(a["E"]):4d} {r["F_E"]:4d} {c["Yq"]:3d} {c["QM"]:3d} {c["Yl"]:3d} {c["Ye"]:3d} '
            f'{c["Ynu"]:3d} {c["LQ"]:3d} {c["MAJ"]:3d} {str(c["INV"])[0]:>4s} {c["ANOM"]:5.2f} {r["Yq_A"]:6d} '
            f'{gg["dim_g0"]:4d} {str(gg["GC"])[0]:>3s} {str(gg["SMG"])[0]:>4s} {str(tierO)[0]:>5s}')

# X1: the prediction of protocol sec. 4
PRED = {
    ('Pi_C', 'PPP'): dict(r1=227, r2=227, d5='vacuous', Yq={'gamma_F': True, 'chi_+': False}, g0=127,
                          FE={'gamma_F': 144, 'chi_+': 32}, Yq_val=72, QM=12),
    ('Pi_C', 'PPA'): dict(r1=149, r2=138, d5='selects', Yq={'gamma_F': False, 'chi_+': False}, g0=82),
    ('Pi_C', 'PAP'): dict(r1=135, r2=135, d5='vacuous', Yq={'gamma_F': False, 'chi_+': False}, g0=82),
    ('Pi_F', 'PPP'): dict(r1=227, r2=227, d5='vacuous', Yq={'gamma_F': False, 'chi_+': True}, g0=127),
    ('Pi_F', 'PPA'): dict(r1=149, r2=138, d5='selects', Yq={'gamma_F': False, 'chi_+': False}, g0=82),
    ('Pi_F', 'PAP'): dict(r1=135, r2=135, d5='vacuous', Yq={'gamma_F': False, 'chi_+': False}, g0=82),
    ('Pi_F', 'PAA'): dict(r1=24, r2=13, d5='selects', g0=21),
    ('Pi_C', 'PAA'): dict(r1=24, r2=13, d5='selects', g0=21),
}
x1_rows = []
for (sp, ew), p in PRED.items():
    t = f'{sp}:{ew}'
    a, gg = ALG[t], GAUGE[t]
    mism = []
    if a['r1'][0] != p['r1'] or a['r2'][0] != p['r2']:
        mism.append(f'E_z {a["r1"][0]}/{a["r2"][0]} vs {p["r1"]}/{p["r2"]}')
    if a['d5'] != p['d5']:
        mism.append(f'D5 {a["d5"]} vs {p["d5"]}')
    if gg['dim_g0'] != p['g0']:
        mism.append(f'g0 {gg["dim_g0"]} vs {p["g0"]}')
    for gname, yes in p.get('Yq', {}).items():
        if (RES[f'{t}|{gname}']['crit']['Yq'] > 0) != yes:
            mism.append(f'Yq({gname}) {RES[f"{t}|{gname}"]["crit"]["Yq"]} vs {"yes" if yes else "no"}')
    for gname, fe in p.get('FE', {}).items():
        if RES[f'{t}|{gname}']['F_E'] != fe:
            mism.append(f'F_E({gname}) {RES[f"{t}|{gname}"]["F_E"]} vs {fe}')
    if 'Yq_val' in p and RES[f'{t}|gamma_F']['crit']['Yq'] != p['Yq_val']:
        mism.append(f'Yq value {RES[f"{t}|gamma_F"]["crit"]["Yq"]} vs {p["Yq_val"]}')
    if 'QM' in p and RES[f'{t}|gamma_F']['crit']['QM'] != p['QM']:
        mism.append(f'QM {RES[f"{t}|gamma_F"]["crit"]["QM"]} vs {p["QM"]}')
    x1_rows.append((t, mism))
    say(f'  X1 {t}: ' + ('as predicted' if not mism else 'MISMATCH ' + '; '.join(mism)))
X1 = line('X1 prediction of protocol sec. 4', all(not m for _, m in x1_rows), 'class by class (reported; the run decides)')

controls = C1 and C2 and C3 and C4 and C5 and split_ok and comm_dim == 4 and proj_ok and len(SU3) == 8
gc40 = all(GAUGE[t]['GC'] for t in PSC)
tierO_deg = [k for k, v in CLASS.items() if v['deg'] and v['tierO']]
say(f'\n  controls C1-C5 all pass: {controls}; the Pati-Salam carriers satisfy GC: {gc40}')
say(f'  degenerate graded classes passing Tier O (ANOM = 0 and Y_q > 0 on F_E): {len(tierO_deg)}')
for k in tierO_deg:
    v = CLASS[k]
    say(f'    {k[0]} with +-{k[1]}: Y_q {v["Yq"]}, QM {v["QM"]} (every quark massive: {v["QM"] == 12}); on F_eps '
        f'Y_q {v["Yq_A"]}, QM {v["QM_A"]}; GC {v["GC"]}; SMG {v["SMG"]}')
if not controls or not gc40:
    verdict = 'CN-ERROR'
elif not tierO_deg:
    verdict = 'CN-REPLACED-O'
elif all(not CLASS[k]['GC'] for k in tierO_deg):
    verdict = 'CN-REPLACED-F'
else:
    verdict = 'CN-NEEDED'
say(f'  VERDICT (protocol sec. 5): {verdict}')
gc_deg = {t: GAUGE[t]['GC'] for t in DEG}
say(f'  GC on the twelve degenerate carriers: {gc_deg}')
say(f'  SMG on the twelve degenerate carriers: {dict((t, GAUGE[t]["SMG"]) for t in DEG)}')

# ------------------------------------------------------------------ Lorentzian aside (Tier O survivors)
for k in tierO_deg:
    pk, gname = k
    for t in pk:
        Fb = RES[f'{t}|{gname}']['F_E_basis']
        lor = first_order_resid(np.array([chi_p @ D for D in Fb]), ALG[t]['E']) if len(Fb) else 0.0
        say(f'  Lorentzian aside {t}|{gname}: max first-order residual of chi_+ D over F_E {lor:.1e}')

say('\nX3 rank decisions with gap below %.0e (last kept / first dropped):' % GAP_FLAG)
flag = [g for g in GAPS if g[3] < GAP_FLAG]
for g in flag[:40]:
    say('   ', g)
say(f'  {len(GAPS)} rank decisions, {len(flag)} flagged; smallest gap {min(g[3] for g in GAPS):.2e}')


def jsonable(x):
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return float(x)
    return x


json.dump(dict(
    verdict=verdict, controls=bool(controls),
    carriers={t: dict(dim=TABLE[t]['dim'], nd=TABLE[t]['nd'], nondeg=bool(TABLE[t]['nondeg']), jpair=JPAIR[t],
                      gradings=GRADS[t]['gradings'], r1=ALG[t]['r1'], r2=ALG[t]['r2'], lin=ALG[t]['lin'],
                      d5=ALG[t]['d5'], dimE=len(ALG[t]['E']), E_eEe=ALG[t]['E_eEe'],
                      gauge={k: jsonable(v) for k, v in GAUGE[t].items() if k != 'g0'})
              for t in TAGS},
    results={k: dict(F_E=r['F_E'], F_A=r['F_A'], Yq_A=r['Yq_A'], QM_A=r['QM_A'], x5b=r['x5b'], plus=r['plus'],
                     blocks=r['blocks'], ANOM_F=float(r['ANOM_F']), ANOM_F_ref=float(r['ANOM_F_ref']),
                     crit={x: jsonable(y) for x, y in r['crit'].items()})
             for k, r in RES.items()},
    tierO=[[list(k[0]), k[1]] for k in tierO_deg],
    x1=[[t, m] for t, m in x1_rows],
    gaps=dict(n=len(GAPS), flagged=len(flag), smallest=min(g[3] for g in GAPS))),
    open(HERE / 'cn_results.json', 'w'), indent=1)
say(f'wrote cn_results.json; run finished {time.strftime("%Y-%m-%d %H:%M:%S")} ({time.time() - T0:.0f} s)')
