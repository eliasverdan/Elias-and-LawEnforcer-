"""Test TT certificate: the time-reversal twist (exact Clifford arithmetic; TT5 numerical by the record's method).

Protocol: SR/RESULTS_2026-10-12_testTT_time_reversal_twist.md. EXPECTED_SHA is 'TO_BE_FROZEN' until the protocol is
frozen; until then only dry runs (TT_DRY=1, records in notes/test_tt_2026-10-12/dry/) are allowed.

Exact parts: Clifford elements are monomial matrices over Z[i] (M e_j = i^ph[j] e_perm[j]), multiplied exactly; the
bosonic card TT1 uses Fraction. TT5 re-implements the record's finite objects (scripts/fst_check.py, fst_check2.py,
fst_check3.py) verbatim with numpy, without importing them (importing writes fst_state.npy).
"""
import hashlib, json, os, sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.dirname(HERE)
PROTOCOL = os.path.join(SR, 'RESULTS_2026-10-12_testTT_time_reversal_twist.md')
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = 'ca77fdb41250f0ae76fe517c3d604375319fe95931b027a467ffbd4dd26ed776'
DRY = os.environ.get('TT_DRY') == '1'
if not DRY and EXPECTED_SHA == 'TO_BE_FROZEN':
    print('ABORT: EXPECTED_SHA is TO_BE_FROZEN: only dry runs (TT_DRY=1) are allowed')
    sys.exit(5)

import itertools
import numpy as np

OUTDIR = os.path.join(SR, "studies/test_tt_2026-10-12/dry") if DRY else os.path.join(SR, 'results')
os.makedirs(OUTDIR, exist_ok=True)
RUN = 1
while os.path.exists(os.path.join(OUTDIR, 'tt_check_run%d_output.txt' % RUN)):
    RUN += 1
LOG = open(os.path.join(OUTDIR, 'tt_check_run%d_output.txt' % RUN), 'w', encoding='utf-8', newline='\n')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    LOG.write(s + '\n')
    LOG.flush()


# ================================================================ monomial Z[i] matrices
def m_from_dense(D):
    n = len(D)
    perm, ph = [None] * n, [None] * n
    for j in range(n):
        nz = [(r, D[r][j]) for r in range(n) if D[r][j] != 0]
        assert len(nz) == 1
        r, v = nz[0]
        perm[j], ph[j] = r, {1: 0, 1j: 1, -1: 2, -1j: 3}[complex(v)]
    return (tuple(perm), tuple(ph))


def m_mul(A, B):
    pa, fa = A
    pb, fb = B
    return (tuple(pa[pb[j]] for j in range(len(pb))), tuple((fb[j] + fa[pb[j]]) % 4 for j in range(len(pb))))


def m_eye(n):
    return (tuple(range(n)), (0,) * n)


def m_scal(A, k):
    return (A[0], tuple((x + k) % 4 for x in A[1]))


def m_neg(A):
    return m_scal(A, 2)


def m_conj(A):
    return (A[0], tuple((-x) % 4 for x in A[1]))


def m_inv(A):
    p, f = A
    n = len(p)
    q, g = [None] * n, [None] * n
    for j in range(n):
        q[p[j]], g[p[j]] = j, (-f[j]) % 4
    return (tuple(q), tuple(g))


def m_prod(*Ms):
    out = m_eye(len(Ms[0][0]))
    for M in Ms:
        out = m_mul(out, M)
    return out


def m_kron(A, B):
    pa, fa = A
    pb, fb = B
    nb = len(pb)
    perm, ph = [], []
    for ja in range(len(pa)):
        for jb in range(nb):
            perm.append(pa[ja] * nb + pb[jb])
            ph.append((fa[ja] + fb[jb]) % 4)
    return (tuple(perm), tuple(ph))


def m_kr(*ms):
    out = ms[0]
    for m in ms[1:]:
        out = m_kron(out, m)
    return out


def m_is_diag(A):
    return all(A[0][j] == j for j in range(len(A[0])))


def m_sign_to(A, B):
    """+1 if A == B, -1 if A == -B, 0 otherwise."""
    return 1 if A == B else (-1 if A == m_neg(B) else 0)


def m_diag_pm(A):
    assert m_is_diag(A)
    return [{0: 1, 2: -1}[x] for x in A[1]]


def anti_conj(LC, A):
    """O A O^-1 for the antilinear O = LC o K (LC linear monomial): LC conj(A) LC^-1."""
    return m_prod(LC, m_conj(A), m_inv(LC))


def lin_conj(L, A):
    return m_prod(L, A, m_inv(L))


def anti_sq(LC):
    """(LC K)^2 = LC conj(LC)."""
    return m_mul(LC, m_conj(LC))


def m_dense(M):
    """dense numpy matrix of a monomial matrix."""
    n = len(M[0])
    out = np.zeros((n, n), dtype=complex)
    for j in range(n):
        out[M[0][j], j] = (1, 1j, -1, -1j)[M[1][j]]
    return out


# ================================================================ exact rational linear algebra (TT1)
def fz(r, c):
    return [[Fr(0)] * c for _ in range(r)]


def feye(n):
    m = fz(n, n)
    for i in range(n):
        m[i][i] = Fr(1)
    return m


def fmul(a, b):
    bt = list(zip(*b))
    return [[sum((x * y for x, y in zip(r, c)), Fr(0)) for c in bt] for r in a]


def ftr(a):
    return [list(r) for r in zip(*a)]


def fadd(a, b, s=Fr(1)):
    return [[x + s * y for x, y in zip(r, t)] for r, t in zip(a, b)]


def fscal(c, a):
    return [[c * x for x in r] for r in a]


def finv(a):
    n = len(a)
    m = [list(r) + e for r, e in zip(a, feye(n))]
    for c in range(n):
        p = next(r for r in range(c, n) if m[r][c] != 0)
        m[c], m[p] = m[p], m[c]
        pv = m[c][c]
        m[c] = [x / pv for x in m[c]]
        for r in range(n):
            if r != c and m[r][c] != 0:
                f = m[r][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return [r[n:] for r in m]


def fdet(a):
    n = len(a)
    m = [list(r) for r in a]
    d = Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if m[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            m[c], m[p] = m[p], m[c]
            d = -d
        d *= m[c][c]
        for r in range(c + 1, n):
            if m[r][c] != 0:
                f = m[r][c] / m[c][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return d


def frank(a):
    m = [list(r) for r in a]
    rows, cols = len(m), len(m[0])
    rk = 0
    for c in range(cols):
        p = next((r for r in range(rk, rows) if m[r][c] != 0), None)
        if p is None:
            continue
        m[rk], m[p] = m[p], m[rk]
        for r in range(rows):
            if r != rk and m[r][c] != 0:
                f = m[r][c] / m[rk][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[rk])]
        rk += 1
    return rk


def finertia(S):
    """(n+, n-, n0) of a symmetric rational matrix by symmetric elimination (congruence)."""
    m = [list(r) for r in S]
    n = len(m)
    pos = neg = 0
    act = list(range(n))
    while act:
        piv = next((i for i in act if m[i][i] != 0), None)
        if piv is None:
            pair = next(((i, j) for i in act for j in act if i != j and m[i][j] != 0), None)
            if pair is None:
                break
            i, j = pair
            for k in range(n):                    # row/col i += row/col j
                m[i][k] += m[j][k]
            for k in range(n):
                m[k][i] += m[k][j]
            piv = i
            if m[i][i] == 0:                      # then use i -= j twice (i.e. i - j)
                for k in range(n):
                    m[i][k] -= 2 * m[j][k]
                for k in range(n):
                    m[k][i] -= 2 * m[k][j]
        p = m[piv][piv]
        if p > 0:
            pos += 1
        else:
            neg += 1
        for r in act:
            if r != piv and m[r][piv] != 0:
                f = m[r][piv] / p
                for k in range(n):
                    m[r][k] -= f * m[piv][k]
                for k in range(n):
                    m[k][r] -= f * m[k][piv]
        act.remove(piv)
    return (pos, neg, n - pos - neg)


# ================================================================ TT1 objects
ETA = [[Fr(1) if (i == j and i == 0) else (Fr(-1) if i == j else Fr(0)) for j in range(4)] for i in range(4)]
PAIRS = [(a, b) for a in range(4) for b in range(a, 4)]


def unit(a, b):
    m = fz(4, 4)
    m[a][b] = Fr(1)
    m[b][a] = Fr(1)
    return m


UNITS = [unit(a, b) for (a, b) in PAIRS]


def vec(h):
    return [h[a][b] for (a, b) in PAIRS]


def unvec(v):
    h = fz(4, 4)
    for x, (a, b) in zip(v, PAIRS):
        h[a][b] = x
        h[b][a] = x
    return h


def trace(a):
    return sum((a[i][i] for i in range(len(a))), Fr(0))


def G(h, k, lam=Fr(-1, 2)):
    return trace(fmul(fmul(ETA, h), fmul(ETA, k))) + lam * trace(fmul(ETA, h)) * trace(fmul(ETA, k))


def as_matrix(op):
    """10x10 matrix (columns = images of the unit basis) of a linear map on Sym^2."""
    cols = [vec(op(E)) for E in UNITS]
    return ftr(cols)


def rho(A):
    return as_matrix(lambda h: fmul(fmul(ftr(A), h), A))


def drho(X):
    return as_matrix(lambda h: fadd(fmul(ftr(X), h), fmul(h, X)))


def tracerev(h):
    return fadd(h, ETA, -Fr(1, 2) * trace(fmul(ETA, h)))


def diag4(*d):
    return [[Fr(d[i]) if i == j else Fr(0) for j in range(4)] for i in range(4)]


def restrict_det(M, B):
    """det of M restricted to the invariant subspace spanned by the columns of B (full column rank)."""
    Bt = ftr(B)
    X = fmul(finv(fmul(Bt, B)), fmul(Bt, fmul(M, B)))
    assert fmul(B, X) == fmul(M, B)
    return fdet(X)


def col_basis(M):
    """independent columns of M (exact)."""
    cols = []
    for j in range(len(M[0])):
        c = [M[i][j] for i in range(len(M))]
        if frank(ftr(cols + [c])) > len(cols):
            cols.append(c)
    return ftr(cols) if cols else []


# ================================================================ TT5: the record's finite objects (verbatim)
TOL = 1e-9
I2c = np.eye(2, dtype=complex)
s1c = np.array([[0, 1], [1, 0]], complex)
s2c = np.array([[0, -1j], [1j, 0]], complex)
s3c = np.array([[1, 0], [0, -1]], complex)


def kr(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def close(a, b, tol=TOL):
    return np.max(np.abs(a - b)) < tol


def real_structures(Gs):
    n = len(Gs)
    dim = Gs[0].shape[0]
    found = {}
    for eta in (+1, -1):
        for r in range(n + 1):
            for T in itertools.combinations(range(n), r):
                C = np.eye(dim, dtype=complex)
                for a in T:
                    C = C @ Gs[a]
                Cinv = np.linalg.inv(C)
                if all(close(C @ np.conj(Gs[a]) @ Cinv, eta * Gs[a]) for a in range(n)):
                    found[eta] = (T, C)
                    break
            if eta in found:
                break
    return found


def finite_setup():
    g6 = [kr(s1c, I2c, I2c), kr(s2c, I2c, I2c), kr(s3c, s1c, I2c), kr(s3c, s2c, I2c), kr(s3c, s3c, s1c),
          kr(s3c, s3c, s2c)]
    chi6 = 1j * g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]
    g4 = [1j * kr(s1c, I2c), 1j * kr(s2c, I2c), 1j * kr(s3c, s1c), 1j * kr(s3c, s2c)]
    chi4 = g4[0] @ g4[1] @ g4[2] @ g4[3]
    I8, I4 = np.eye(8), np.eye(4)
    Gam = [np.kron(g, I4) for g in g6] + [np.kron(chi6, g) for g in g4]
    chi_p = np.kron(chi6, I4)
    P4, P4b = (np.eye(32) + chi_p) / 2, (np.eye(32) - chi_p) / 2
    rs = real_structures(Gam)
    _, C = rs[+1]
    Cinv = np.linalg.inv(C)
    C_minus = rs[-1][1] if -1 in rs else None

    def Jvec(v):
        return C @ np.conj(v)

    def even_products(gs):
        out = []
        for r in range(0, len(gs) + 1, 2):
            for S in itertools.combinations(range(len(gs)), r):
                M = np.eye(gs[0].shape[0], dtype=complex)
                for a in S:
                    M = M @ gs[a]
                out.append(M)
        return out
    E6, E4 = even_products(g6), even_products(g4)

    def pi_CC(mhat, qhat):
        return P4b @ np.kron(mhat, I4) + P4 @ np.kron(I8, qhat)

    def opp(X):
        return C @ X.T @ Cinv
    basis_AF = [(e, np.zeros((4, 4))) for e in E6] + [(np.zeros((8, 8)), e) for e in E4]
    piA = [pi_CC(m, q) for (m, q) in basis_AF]

    def basis_vec(P, k):
        idx = np.where(np.abs(np.diag(P)) > 0.5)[0]
        v = np.zeros(P.shape[0], dtype=complex)
        v[idx[k]] = 1.0
        return v
    e4 = [basis_vec((np.eye(8) + chi6) / 2, k) for k in range(4)]
    e2R = [basis_vec((np.eye(4) - chi4) / 2, k) for k in range(2)]

    def majorana_on(l, m=1.0):
        Jl = Jvec(l)
        return m * (np.outer(Jl, l.conj()) + np.outer(l, Jl.conj()))
    l_segre = np.kron(e4[3], e2R[0])
    l_rank2 = (np.kron(e4[3], e2R[0]) + np.kron(e4[2], e2R[1])) / np.sqrt(2)
    rng = np.random.default_rng(1)
    y = rng.normal(size=4)
    D_dir = sum(1j * y[b] * np.kron(I8, g4[b]) for b in range(4))

    def equalizer_dim(D):
        rows = []
        for (m, q) in basis_AF:
            a = pi_CC(m, q)
            Da = D @ a - a @ D
            cols = []
            for b in piA:
                bo = opp(b)
                cols.append((Da @ bo - bo @ Da).ravel())
            rows.append(np.concatenate(cols))
        Mx = np.array(rows).T
        Mr = np.vstack([Mx.real, Mx.imag])
        s = np.linalg.svd(Mr, compute_uv=False)
        rank = int(np.sum(s > 1e-8 * max(1.0, s[0])))
        return 40 - rank

    def M4(a, b):
        return 0.5 * g4[a] @ g4[b] if a < b else -0.5 * g4[b] @ g4[a]
    eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]
    qA = [0.5 * (M4(j, k) + M4(0, i)) for (i, j, k) in eps3]
    qB = [0.5 * (M4(j, k) - M4(0, i)) for (i, j, k) in eps3]
    chi4L = (np.eye(4) + chi4) / 2
    qL, qR = (qA, qB) if np.linalg.norm(chi4L @ qA[0] @ chi4L) > 1e-6 else (qB, qA)
    suL = [np.kron(I8, q) for q in qL]
    suR = [np.kron(I8, q) for q in qR]
    return dict(Gam=Gam, C=C, Cinv=Cinv, C_minus=C_minus, gF=np.kron(chi6, I4) @ np.kron(I8, chi4),
                D_seg=majorana_on(l_segre), D_r2=majorana_on(l_rank2), D_dir=D_dir,
                equalizer_dim=equalizer_dim, suL=suL, suR=suR)


# ================================================================ main
def main():
    data = open(PROTOCOL, 'rb').read()
    nmark = data.count(MARKER)
    h = hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest() if nmark == 1 else None
    say('Test TT certificate, run %d (%s)' % (RUN, 'DRY' if DRY else 'REAL'))
    say('frozen_prefix_sha256 = %s ; EXPECTED_SHA = %s ; marker count = %d' % (h, EXPECTED_SHA, nmark))
    prefix_ok = h is not None and h == EXPECTED_SHA
    if not DRY and not prefix_ok:
        say('ABORT: frozen prefix hash differs from EXPECTED_SHA')
        sys.exit(2)
    rt_ok = sys.version_info[:2] == (3, 12) and 'codex-primary-runtime' in sys.executable.replace('\\', '/')
    script_sha = hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest()
    say('interpreter = %s %s ; numpy %s ; runtime_ok = %s ; script_sha256 = %s' % (
        sys.executable, sys.version.split()[0], np.__version__, rt_ok, script_sha))
    names = ['TT0', 'TT1b', 'TT1', 'TT2', 'TT3', 'TT4', 'TT5ctrl', 'TT5', 'TT7']
    res = {k: True for k in names}
    fails = []
    det = {}

    def fail(c, msg):
        res[c] = False
        fails.append('%s: %s' % (c, msg))
        say('  FAIL %s: %s' % (c, msg))

    if not DRY and not rt_ok:
        fail('TT0', 'runtime')

    # ------------------------------------------------------------ TT0: Clifford modules, gradings, real structures
    say('== TT0 integrity ==')
    s1 = m_from_dense([[0, 1], [1, 0]])
    s2 = m_from_dense([[0, -1j], [1j, 0]])
    s3 = m_from_dense([[1, 0], [0, -1]])
    I2 = m_eye(2)
    g6 = [m_kr(s1, I2, I2), m_kr(s2, I2, I2), m_kr(s3, s1, I2), m_kr(s3, s2, I2), m_kr(s3, s3, s1), m_kr(s3, s3, s2)]
    chi6 = m_scal(m_prod(*g6), 1)
    g4 = [m_scal(m_kr(s1, I2), 1), m_scal(m_kr(s2, I2), 1), m_scal(m_kr(s3, s1), 1), m_scal(m_kr(s3, s2), 1)]
    chi4 = m_prod(*g4)
    I4, I8, I32 = m_eye(4), m_eye(8), m_eye(32)
    Gam = [m_kron(g, I4) for g in g6] + [m_kron(chi6, g) for g in g4]
    eta_f = [1] * 6 + [-1] * 4
    ok = True
    for a in range(10):
        ok &= m_mul(Gam[a], Gam[a]) == (I32 if eta_f[a] > 0 else m_neg(I32))
        for b in range(a + 1, 10):
            ok &= m_mul(Gam[a], Gam[b]) == m_neg(m_mul(Gam[b], Gam[a]))
    chi_p, chi_m = m_kron(chi6, I4), m_kron(I8, chi4)
    gF32 = m_mul(chi_p, chi_m)
    for D in (chi_p, chi_m, gF32):
        ok &= m_is_diag(D) and m_mul(D, D) == I32
    if not ok:
        fail('TT0', 'fibre Cl(6,4) or its gradings')

    def cliff(sig):
        n = len(sig)
        k = n // 2
        E = []
        for j in range(k):
            E.append(m_kr(*([s3] * j + [s1] + [I2] * (k - j - 1))))
            E.append(m_kr(*([s3] * j + [s2] + [I2] * (k - j - 1))))
        return [e if sg > 0 else m_scal(e, 1) for e, sg in zip(E, sig)]
    gb = cliff([1, -1, -1, -1])
    Gb0 = m_prod(*gb)
    Gb2 = m_mul(Gb0, Gb0)
    cexp = Gb2[1][0]
    if not (Gb2[0] == tuple(range(4)) and all(x == cexp for x in Gb2[1]) and cexp % 2 == 0):
        fail('TT0', 'base volume element')
    gamb = m_scal(Gb0, (-(cexp // 2)) % 4)
    if not (m_mul(gamb, gamb) == I4 and m_is_diag(gamb)):
        fail('TT0', 'base chirality')
    G14 = [m_kron(x, I32) for x in gb] + [m_kron(gamb, y) for y in Gam]
    sig14 = [1, -1, -1, -1] + eta_f
    N = 128
    I128 = m_eye(N)
    ok = True
    for a in range(14):
        ok &= m_mul(G14[a], G14[a]) == (I128 if sig14[a] > 0 else m_neg(I128))
        for b in range(a + 1, 14):
            ok &= m_mul(G14[a], G14[b]) == m_neg(m_mul(G14[b], G14[a]))
    if not ok:
        fail('TT0', 'Cl(7,7) relations')
    Vol = m_prod(*G14)
    V2 = m_mul(Vol, Vol)
    vexp = V2[1][0]
    real_norm = V2[0] == tuple(range(N)) and all(x == vexp for x in V2[1]) and vexp == 0
    if not real_norm:
        fail('TT0', 'total volume element needs a non-real normalisation (exp %s)' % vexp)
    gtot = Vol
    gbase = m_kron(gamb, I32)
    gF = m_kron(I4, gF32)
    Cp = m_kron(I4, chi_p)
    Cm = m_kron(I4, chi_m)
    if not (m_mul(gtot, gtot) == I128 and m_sign_to(gtot, m_mul(gbase, gF)) != 0):
        fail('TT0', 'total chirality is not +-gamma_base*gamma_F')
    det['gtot_sign_vs_base_times_F'] = m_sign_to(gtot, m_mul(gbase, gF))
    reality = []
    for a in range(14):
        reality.append(1 if m_conj(G14[a]) == G14[a] else (-1 if m_conj(G14[a]) == m_neg(G14[a]) else 0))
    if 0 in reality:
        fail('TT0', 'a gamma is neither real nor imaginary')
    JC = {'C_I (imaginary gammas)': m_prod(*[G14[a] for a in range(14) if reality[a] < 0]),
          'C_R (real gammas)': m_prod(*[G14[a] for a in range(14) if reality[a] > 0])}
    det['J_classes'] = {}
    for nm, Cc in JC.items():
        epss = {m_sign_to(anti_conj(Cc, G14[a]), G14[a]) for a in range(14)}
        J2 = m_sign_to(anti_sq(Cc), I128)
        cm = anti_conj(Cc, gtot) == gtot
        fb = anti_conj(Cc, gbase) == m_neg(gbase)
        ff = anti_conj(Cc, gF) == m_neg(gF)
        det['J_classes'][nm] = dict(eps=sorted(epss), J2=J2, commutes_gtot=cm, flips_base=fb, flips_F=ff)
        say('  %s: eps %s, J^2 = %+d, [J, gamma_tot] = 0: %s, J flips gamma_base: %s, J flips gamma_F: %s' % (
            nm, sorted(epss), J2, cm, fb, ff))
        if not (len(epss) == 1 and 0 not in epss and J2 == 1 and cm and fb and ff):
            fail('TT0', 'real structure %s' % nm)
    say('  TT0 %s' % ('PASS' if res['TT0'] else 'FAIL'))

    # ------------------------------------------------------------ TT1: bosonic footprint (exact)
    say('== TT1 bosonic footprint (Fraction, n = 4) ==')
    Gm = [[G(Ei, Ej) for Ej in UNITS] for Ei in UNITS]
    inert = finertia(Gm)
    say('  (a) inertia of G_-1/2 on V: %s' % (inert,))
    if inert != (6, 4, 0):
        fail('TT1', 'inertia %s' % (inert,))
    Tn, Pm, M1 = diag4(-1, 1, 1, 1), diag4(1, -1, -1, -1), diag4(-1, -1, -1, -1)
    tau, rP, rM1 = rho(Tn), rho(Pm), rho(M1)
    ok_b = (rM1 == feye(10)) and (rP == tau)
    say('  (b) rho(-1) = 1: %s ; rho(P) = rho(T_n): %s   [record control, 22 Sep]' % (rM1 == feye(10), rP == tau))
    if not ok_b:
        fail('TT1b', 'rho(-1) or rho(P) = rho(T)')
    tr_m = as_matrix(tracerev)
    R = fmul(tau, tr_m)
    frob = [[sum(Ei[a][b] * Ej[a][b] for a in range(4) for b in range(4)) for Ej in UNITS] for Ei in UNITS]
    GR = fmul(Gm, R)
    ok_c = fmul(R, R) == feye(10) and fmul(ftr(R), fmul(Gm, R)) == Gm and GR == frob
    Rm1 = fadd(R, feye(10))
    ker_dim = 10 - frank(Rm1)
    shifts_eta = [vec(unit(0, i)) for i in (1, 2, 3)] + [vec(ETA)]
    in_minus = all(fmul(R, [[x] for x in v]) == [[-x] for x in v] for v in shifts_eta)
    ok_c &= ker_dim == 4 and in_minus and frank(ftr(shifts_eta)) == 4
    say('  (c) R^2 = 1, R in O(G), G(h, Rh) = Frobenius on the unit basis: %s ; -1 eigenspace dim %d spanned by '
        'h_0i and eta: %s' % (fmul(R, R) == feye(10) and GR == frob, ker_dim, in_minus))
    if not ok_c:
        fail('TT1', '(c)')
    Bp = col_basis(fscal(Fr(1, 2), fadd(feye(10), R)))
    Bm = col_basis(fscal(Fr(1, 2), fadd(feye(10), R, Fr(-1))))
    S = fz(4, 4)
    S[1][2], S[2][1] = Fr(1, 2), Fr(-1, 2)
    S[1][3], S[3][1] = Fr(-1, 3), Fr(1, 3)
    S[2][3], S[3][2] = Fr(1, 5), Fr(-1, 5)
    Rc = fmul(finv(fadd(feye(4), S, Fr(-1))), fadd(feye(4), S))
    R12 = feye(4)
    R12[1][1], R12[1][2], R12[2][1], R12[2][2] = Fr(3, 5), Fr(-4, 5), Fr(4, 5), Fr(3, 5)
    samples = {'rotation(1,2)': (R12, (1, 1)), 'Cayley rotation': (Rc, (1, 1)), 'P': (Pm, (1, -1)),
               'T_n': (Tn, (1, -1)), '-1': (M1, (1, 1))}
    det['TT1_dets'] = {}
    for nm, (A, expd) in samples.items():
        isom = fmul(fmul(ftr(A), ETA), A) == ETA
        rA = rho(A)
        comm = fmul(rA, R) == fmul(R, rA)
        dd = (restrict_det(rA, Bp), restrict_det(rA, Bm)) if comm else (None, None)
        det['TT1_dets'][nm] = [str(x) for x in dd]
        say('  (d) %-16s Lorentz: %s ; commutes with R: %s ; (det V+, det V-) = %s' % (nm, isom, comm,
                                                                                       tuple(str(x) for x in dd)))
        if not (isom and comm and dd == (Fr(expd[0]), Fr(expd[1]))):
            fail('TT1', '(d) %s' % nm)
    Bst = feye(4)
    Bst[0][0], Bst[0][1], Bst[1][0], Bst[1][1] = Fr(5, 4), Fr(3, 4), Fr(3, 4), Fr(5, 4)
    rB = rho(Bst)
    ok_e = fmul(fmul(ftr(Bst), ETA), Bst) == ETA and fmul(rB, R) != fmul(R, rB)
    say('  (e) the boost (cosh 5/4) is Lorentz and does not commute with R: %s' % ok_e)
    if not ok_e:
        fail('TT1', '(e)')
    gens = []
    for i, j in ((1, 2), (1, 3), (2, 3)):
        X = fz(4, 4)
        X[i][j], X[j][i] = Fr(1), Fr(-1)
        gens.append(('rotation %d%d' % (i, j), X, 1))
    for i in (1, 2, 3):
        X = fz(4, 4)
        X[0][i], X[i][0] = Fr(1), Fr(1)
        gens.append(('boost 0%d' % i, X, -1))
    ok_f = True
    for nm, X, sg in gens:
        isalg = fadd(fmul(ftr(X), ETA), fmul(ETA, X)) == fz(4, 4)
        dX = drho(X)
        lhs = fmul(R, fmul(dX, R))
        rhs = drho(fmul(Tn, fmul(X, Tn)))
        ok_f &= isalg and lhs == rhs and lhs == fscal(Fr(sg), dX)
    say('  (f) R drho(X) R = drho(T_n X T_n), +drho(X) on the rotations, -drho(X) on the boosts: %s' % ok_f)
    if not ok_f:
        fail('TT1', '(f)')
    say('  TT1b %s ; TT1 %s' % ('PASS' if res['TT1b'] else 'FAIL', 'PASS' if res['TT1'] else 'FAIL'))

    # ------------------------------------------------------------ TT2-TT4, TT7: fermionic (exact)
    gB, gP, gM, gFl = m_diag_pm(gbase), m_diag_pm(Cp), m_diag_pm(Cm), m_diag_pm(gF)
    Hk = [m_prod(G14[4 + 2 * k], G14[4 + 2 * k + 1]) for k in range(3)]
    for H in Hk:
        if not (m_is_diag(H) and all(x in (1, 3) for x in H[1])):
            fail('TT0', 'su(4) Cartan not diagonal')
    wts = [tuple({1: 1, 3: -1}[H[1][j]] for H in Hk) for j in range(N)]
    S421 = [j for j in range(N) if gB[j] == 1 and gP[j] == 1 and gM[j] == 1]

    def label(j):
        return (gB[j], gP[j], gM[j])
    F = m_prod(G14[10], G14[11], G14[12])
    T_lin = m_mul(G14[0], F)
    P_lin = m_prod(G14[1], G14[2], G14[3], F)
    Th_lin = m_prod(G14[0], G14[1], G14[2], G14[3])
    om = m_prod(*[G14[4 + a] for a in range(6)])
    say('== TT2 the geometric time reversal (exact) ==')
    PT = m_mul(P_lin, T_lin)
    sgn = m_sign_to(PT, Th_lin)
    U0 = m_mul(PT, m_inv(Th_lin))
    det['P_lin_T_lin_over_Theta_lin'] = sgn
    say('  (c) P_lin T_lin = %s Theta_lin' % ({1: '+', -1: '-', 0: 'U0 x'}[sgn]))
    if sgn == 0:
        fail('TT2', '(c) U0 = P_lin T_lin Theta_lin^-1 is not +-1 (diagonal: %s)' % m_is_diag(U0))
    s_img = {label(P_lin[0][j]) for j in S421}
    say('  (d) P_lin sends (gamma_b = +1, 4, 2_L) to %s [expected {(-1, +1, -1)}]' % s_img)
    if s_img != {(-1, 1, -1)}:
        fail('TT2', '(d) P_lin')
    det['TT2'] = {}
    o_ok = {}
    for nm, Cc in JC.items():
        TC = m_mul(T_lin, Cc)
        a_ok = anti_conj(TC, gtot) == gtot and m_mul(TC, m_conj(Cc)) == m_mul(Cc, m_conj(TC))
        b_ok = anti_conj(TC, gbase) == gbase and anti_conj(TC, gF) == gF
        imgs = {label(TC[0][j]) for j in S421}
        # Hermitian charges q_k = -i H_k have real diagonals; an antilinear O = LC o K sends q_k to the diagonal with
        # entries q_k[j] placed at perm[j], so O q_k O^-1 = -q_k iff q_k[perm j] = -q_k[j] for every j (whole module)
        w_ok = all(wts[TC[0][j]] == tuple(-x for x in wts[j]) for j in range(N))
        ThC = m_mul(Th_lin, Cc)
        th_img = {label(ThC[0][j]) for j in S421}
        o_ok[nm] = a_ok and b_ok
        det['TT2'][nm] = dict(commutes_gtot_and_J=a_ok, keeps_chiralities=b_ok, image=sorted(imgs),
                              weights_negated=w_ok, Theta_image=sorted(th_img))
        say('  %s: (a) [T, gamma_tot] = [T, J] = 0: %s ; (b) keeps gamma_base, gamma_F: %s ; '
            '(gamma_b=+1, 4, 2_L) -> %s, every Hermitian su(4) charge reversed: %s ; (d) Theta -> %s' % (
                nm, a_ok, b_ok, sorted(imgs), w_ok, sorted(th_img)))
        if not (a_ok and b_ok and imgs == {(1, -1, -1)} and w_ok and th_img == {(-1, -1, 1)}):
            fail('TT2', 'J class %s' % nm)
    say('  TT2 %s' % ('PASS' if res['TT2'] else 'FAIL'))

    say('== TT3 which antiunitary time reversals exist (exact) ==')
    det['TT3'] = {}
    for nm, Cc in JC.items():
        rows = []
        for phi_nm, Phi in [('1', I128), ('F', F)] + [('G%d' % (4 + k), G14[4 + k]) for k in range(6)] + \
                [('G%d F' % (4 + k), m_mul(G14[4 + k], F)) for k in range(6)]:
            LC = m_mul(m_mul(G14[0], Phi), Cc)
            mw = anti_conj(LC, gtot) == gtot
            kb = anti_conj(LC, gbase) == gbase
            img = sorted({label(LC[0][j]) for j in S421})
            if not mw:
                kind = 'leaves the Majorana-Weyl content'
            elif img == [(1, -1, -1)]:
                kind = 'charge-conjugating (4,2,1) -> (4bar,1,2)'
            elif img == [(1, 1, 1)]:
                kind = 'representation-preserving (4,2,1) -> (4,2,1)'
            else:
                kind = 'other %s' % img
            # per-plane behaviour of the Hermitian Cartan charges q_k: +1 kept, -1 reversed, 0 neither
            qk = []
            for k in range(3):
                if all(wts[LC[0][j]][k] == wts[j][k] for j in range(N)):
                    qk.append(1)
                elif all(wts[LC[0][j]][k] == -wts[j][k] for j in range(N)):
                    qk.append(-1)
                else:
                    qk.append(0)
            rows.append((phi_nm, mw, kb, kind, tuple(qk)))
        det['TT3'][nm] = rows
        pat = {r[0]: r[3] for r in rows}
        qpat = {r[0]: r[4] for r in rows}
        exp_ok = pat['1'].startswith('leaves') and pat['F'].startswith('charge-conj') and \
            all(pat['G%d' % (4 + k)].startswith('representation-pres') for k in range(6)) and \
            all(pat['G%d F' % (4 + k)].startswith('leaves') for k in range(6))
        say('  %s: Phi = 1: %s ; F: %s, q_k signs %s ; G4..G9: %s, q_k signs %s ; G4..G9 F: %s' % (
            nm, pat['1'], pat['F'], qpat['F'], sorted({pat['G%d' % (4 + k)] for k in range(6)}),
            sorted({qpat['G%d' % (4 + k)] for k in range(6)}), sorted({pat['G%d F' % (4 + k)] for k in range(6)})))
        # the exactly charge-preserving representative (referee M3): one V+ reflection per Cartan plane
        LC = m_mul(m_prod(G14[0], G14[4], G14[6], G14[8]), Cc)
        mw = anti_conj(LC, gtot) == gtot
        kb = anti_conj(LC, gbase) == gbase
        img = sorted({label(LC[0][j]) for j in S421})
        allq = all(wts[LC[0][j]] == wts[j] for j in range(N))
        det['TT3'][nm + ' G0G4G6G8'] = dict(mw=mw, keeps_base=kb, image=img, all_charges_kept=allq)
        say('  %s: G0 G4 G6 G8 o J: Majorana-Weyl %s, keeps gamma_base %s, (4,2,1) -> %s, every Hermitian su(4) '
            'charge kept: %s' % (nm, mw, kb, img, allq))
        if not exp_ok or qpat['F'] != (-1, -1, -1) or not (mw and kb and img == [(1, 1, 1)] and allq):
            fail('TT3', 'pattern for %s' % nm)
    say('  geometric fibre factors (lifts of rho(O(1) x O(3)) mod spin(3)): {1, F}; a factor with an odd number of '
        'V+ gammas lifts an element with det -1 on V+, excluded by TT1(d)')
    say('  TT3 %s' % ('PASS' if res['TT3'] else 'FAIL'))

    say('== TT4 Kramers signs of the chosen representatives (exact; informative; not gauge-invariant) ==')
    det['TT4'] = {}
    for nm, Cc in JC.items():
        TC = m_mul(T_lin, Cc)
        t2 = m_sign_to(anti_sq(TC), I128)
        o2 = m_sign_to(m_mul(om, om), I128)
        tw = m_mul(TC, m_conj(om)) == m_mul(om, TC)
        Tw = m_mul(TC, m_conj(om))
        tw2 = m_sign_to(anti_sq(Tw), I128)
        LC = m_mul(m_mul(G14[0], G14[4]), Cc)
        s2_ = m_sign_to(anti_sq(LC), I128)
        anti = m_mul(LC, m_conj(om)) == m_neg(m_mul(om, LC))
        LW = m_mul(LC, m_conj(om))
        sw2 = m_sign_to(anti_sq(LW), I128)
        c2_ = m_sign_to(anti_sq(m_mul(m_prod(G14[0], G14[4], G14[6], G14[8]), Cc)), I128)
        det['TT4'][nm] = dict(T2=t2, omega2=o2, T_omega_commute=tw, Tomega2=tw2, Tstd2=s2_, Tstd_omega_anti=anti,
                              Tstd_omega2=sw2, T_G0G4G6G8_sq=c2_)
        say('  %s: T^2 = %+d ; omega^2 = %+d ; T omega = omega T: %s ; (T omega)^2 = %+d ; representation-preserving '
            'T_4 = G0 G4 J: T_4^2 = %+d, T_4 omega = -omega T_4: %s, (T_4 omega)^2 = %+d ; (G0 G4 G6 G8 J)^2 = %+d' % (
                nm, t2, o2, tw, tw2, s2_, anti, sw2, c2_))
        if not (t2 == -1 and o2 == -1 and tw and tw2 == 1 and s2_ == -1 and anti and sw2 == -1):
            fail('TT4', nm)
    say('  TT4 %s (informative)' % ('as expected' if res['TT4'] else 'NOT as expected'))

    say('== TT7 the arrow of time: parities under (P, T, Theta) (exact; informative) ==')
    Qbl = [sum({1: 1, 3: -1}[H[1][j]] for H in Hk) for j in range(N)]     # -i(H0+H1+H2): real diagonal

    def lin_diag(L, d):
        out = [None] * N
        for j in range(N):
            out[L[0][j]] = d[j]
        return out

    def anti_diag(LC, d):                                                 # entries are real: conj is trivial
        out = [None] * N
        for j in range(N):
            out[LC[0][j]] = d[j]
        return out

    def par(new, old):
        return 1 if new == old else (-1 if new == [-x for x in old] else 0)
    det['TT7'] = {}
    for nm, Cc in JC.items():
        TC, ThC = m_mul(T_lin, Cc), m_mul(Th_lin, Cc)
        rowsd = {}
        for qn, d in (('Q_{B-L}', Qbl), ('chi_minus', gM), ('gamma_F', gFl)):
            # all three operators are Hermitian with real diagonals, so an antilinear conjugation only permutes them
            pP = par(lin_diag(P_lin, d), d)
            pT = par(anti_diag(TC, d), d)
            pTh = par(anti_diag(ThC, d), d)
            rowsd[qn] = (pP, pT, pTh)
        det['TT7'][nm] = rowsd
        say('  %s: (P, T, Theta) parities: %s' % (nm, rowsd))
        if rowsd != {'Q_{B-L}': (1, -1, -1), 'chi_minus': (-1, -1, 1), 'gamma_F': (-1, 1, -1)}:
            fail('TT7', nm)
    say('  TT7 %s (informative)' % ('as expected' if res['TT7'] else 'NOT as expected'))

    # ------------------------------------------------------------ TT5: D5 and the left-right bit (numerical)
    say('== TT5 D5 and the left-right bit (numerical, the record method) ==')
    FS = finite_setup()
    Pn = FS['Gam'][6] @ FS['Gam'][7] @ FS['Gam'][8]
    Pni = np.linalg.inv(Pn)
    C, Ci = FS['C'], FS['Cinv']

    def UT(D):
        return Pn @ C @ np.conj(D) @ Ci @ Pni
    eq = FS['equalizer_dim']
    dims = {}
    for nm, D in (('Segre', FS['D_seg']), ('rank2', FS['D_r2'])):
        dims[nm] = (eq(D), eq(Pn @ D @ Pni), eq(UT(D)))
    dims['Dirac'] = (eq(FS['D_dir']),)
    det['TT5_dims'] = dims
    say('  equalizer dims (D, P D P^-1, U_T D U_T^-1): Segre %s, rank 2 %s ; Dirac block %s' % (
        dims['Segre'], dims['rank2'], dims['Dirac']))
    if not (dims['Segre'][0] == 24 and dims['rank2'][0] == 13):
        fail('TT5ctrl', 'record control 24/13 not reproduced')
    if not (dims['Segre'] == (24, 24, 24) and dims['rank2'] == (13, 13, 13)):
        fail('TT5', 'dimensions change under P or U_T')
    dev = max(float(np.max(np.abs(UT(D) - Pn @ D @ Pni))) for D in (FS['D_seg'], FS['D_r2'], FS['D_dir']))
    cL = max(float(np.max(np.abs(FS['D_seg'] @ g - g @ FS['D_seg']))) for g in FS['suL'])
    img = UT(FS['D_seg'])
    cR = max(float(np.max(np.abs(img @ g - g @ img))) for g in FS['suR'])
    cRo = max(float(np.max(np.abs(FS['D_seg'] @ g - g @ FS['D_seg']))) for g in FS['suR'])
    det['TT5_resid'] = dict(UT_minus_P=dev, D_comm_suL=cL, img_comm_suR=cR, D_comm_suR=cRo)
    say('  max|U_T D U_T^-1 - P D P^-1| = %.1e ; |[D_Segre, su(2)_L]| = %.1e ; |[U_T(D_Segre), su(2)_R]| = %.1e '
        '(and |[D_Segre, su(2)_R]| = %.2f: the bit flips)' % (dev, cL, cR, cRo))
    if not (dev < 1e-12 and cL < 1e-10 and cR < 1e-10 and cRo > 1e-3):
        fail('TT5', 'residuals')
    say('  TT5ctrl %s ; TT5 %s' % ('PASS' if res['TT5ctrl'] else 'FAIL', 'PASS' if res['TT5'] else 'FAIL'))

    # ------------------------------------------------------------ TT5b: which J (referee M4; recorded)
    say('== TT5b which J: the finite pairing and the Yukawa term gamma_b (x) D (recorded) ==')
    Dops = (('Segre', FS['D_seg']), ('rank2', FS['D_r2']), ('Dirac', FS['D_dir']))
    Cm_ = FS['C_minus']
    rec5b = {}
    if Cm_ is not None:
        rel = np.max(np.abs(Cm_ - 1j * FS['gF'] @ C)), np.max(np.abs(Cm_ + 1j * FS['gF'] @ C))
        jm2 = Cm_ @ np.conj(Cm_)
        jm2s = 1 if close(jm2, np.eye(32)) else (-1 if close(jm2, -np.eye(32)) else 0)
        dm = max(float(np.max(np.abs(Pn @ Cm_ @ np.conj(D) @ np.linalg.inv(Cm_) @ Pni + Pn @ D @ Pni)))
                 for _, D in Dops)
        rec5b['rs_minus'] = dict(equals_plus_or_minus_i_gammaF_rs_plus=bool(min(rel) < 1e-12), J_minus_sq=jm2s,
                                 max_UT_minus_plus_PDP=dm)
        say('  rs[-1] = +-i gamma_F rs[+1]: %s ; (J_F^-)^2 = %+d ; with rs[-1], max|U_T D U_T^-1 + P D P^-1| = %.1e '
            '(the sign flips; dimensions and commutants do not see it)' % (min(rel) < 1e-12, jm2s, dm))
    gbd = m_dense(gamb)
    Tl, Pl, Thl = m_dense(T_lin), m_dense(P_lin), m_dense(Th_lin)
    Pli = np.linalg.inv(Pl)

    def sgn_of(X, Y):
        return 1 if close(X, Y, 1e-10) else (-1 if close(X, -Y, 1e-10) else 0)
    for nm, Cc in JC.items():
        Cd = m_dense(Cc)
        TCd = Tl @ Cd
        TCi = np.linalg.inv(TCd)
        ThCd = Thl @ Cd
        ThCi = np.linalg.inv(ThCd)
        rows5 = {}
        for dn, D in Dops:
            Y = np.kron(gbd, D)
            YP = np.kron(gbd, Pn @ D @ Pni)
            sT = sgn_of(TCd @ np.conj(Y) @ TCi, YP)
            sP = sgn_of(Pl @ Y @ Pli, YP)
            sTh = sgn_of(ThCd @ np.conj(Y) @ ThCi, Y)
            rows5[dn] = (sT, sP, sTh, sT == sTh * sP and 0 not in (sT, sP, sTh))
        rec5b[nm] = rows5
        say('  %s: (sigma_T, sigma_P, sigma_Theta, sigma_T = sigma_Theta sigma_P) on gamma_b (x) D: %s' % (nm, rows5))
    det['TT5b'] = rec5b

    # ------------------------------------------------------------ decision
    d_P = (dims['Segre'][1], dims['rank2'][1])
    d_U = (dims['Segre'][2], dims['rank2'][2])
    if not res['TT0'] or not res['TT1b'] or not res['TT5ctrl']:
        exit_ = 'INVALID'
    elif not res['TT2'] and not any(o_ok.values()):
        exit_ = 'EXIT O'
    elif not res['TT2'] and sgn == 0:
        exit_ = 'EXIT S'
    elif d_P != d_U:
        exit_ = 'EXIT D'
    elif res['TT1'] and res['TT2'] and res['TT3'] and res['TT5']:
        exit_ = 'EXIT N'
    else:
        exit_ = 'EXIT X'
    titles = {'EXIT N': 'NOTHING NEW. THE GEOMETRIC TIME REVERSAL IS PARITY TIMES CPT',
              'EXIT S': 'THE GEOMETRIC T IS A GENERALISED PARITY', 'EXIT D': 'T SEES D5',
              'EXIT O': 'OBSTRUCTED', 'EXIT X': 'FAILS AS STATED', 'INVALID': 'INVALID'}
    say('TT6 [derived]: %s' % ('holds (TT2(c) passes; P_lin T_lin = %+d Theta_lin)' % sgn if res['TT2'] and sgn != 0
                               else 'not established'))
    say('checks: ' + ' '.join('%s %s' % (k, 'PASS' if v else 'FAIL') for k, v in res.items()))
    say('VERDICT: %s -- %s%s' % (exit_, titles[exit_], ' (DRY RUN: not a verdict)' if DRY else ''))
    rec = dict(run=RUN, dry=DRY, frozen_prefix_sha256=h, expected_sha=EXPECTED_SHA, script_sha256=script_sha,
               interpreter=sys.executable, python=sys.version.split()[0], numpy=np.__version__, checks=res,
               failures=fails, detail=det, verdict=exit_, verdict_title=titles[exit_])
    with open(os.path.join(OUTDIR, 'tt_check_run%d.json' % RUN), 'w', encoding='utf-8', newline='\n') as f:
        json.dump(rec, f, indent=1, default=str)
    LOG.close()


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:                      # rule 3: a crash is INVALID; the log is kept
        import traceback
        say('EXCEPTION: ' + repr(exc))
        say(traceback.format_exc())
        say('VERDICT: INVALID -- INVALID (exception)')
        LOG.close()
        sys.exit(3)
