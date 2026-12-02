"""Test KS certificate: the null-direction space's own signature (exact Fraction arithmetic; numpy MC cross-checks).

Protocol: SR/RESULTS_2026-10-16_testKS_null_direction_signature.md. EXPECTED_SHA is 'TO_BE_FROZEN' until the protocol
is frozen; until then only dry runs (KS_DRY=1, records in notes/test_ks_2026-10-16/dry/) are allowed.

Exact parts use Fraction. sympy (scripts/_deps, appended to sys.path AFTER numpy is imported) only differentiates
explicit metric components and functions (KS3; the wave-operator evaluation of KS6(a)); all other algebra is Fraction.
Conventions: base eta = diag(1,-1,-1,-1) (mostly minus: timelike = positive); internal block c*g. Health and tachyon
signs are COMPUTED (KS3 and KS6(a)), not stipulated: a Killing field is healthy iff its norm has the sign of eta's
spatial entries.
"""
import hashlib, json, os, sys, time, platform
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.dirname(HERE)
PROTOCOL = os.path.join(SR, 'RESULTS_2026-10-16_testKS_null_direction_signature.md')
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '0e5e90b2885cf2d7447e6804ee3b9305a82619660e3691eec77cb4fb9c121201'
DRY = os.environ.get('KS_DRY') == '1'
if not DRY and EXPECTED_SHA == 'TO_BE_FROZEN':
    print('ABORT: EXPECTED_SHA is TO_BE_FROZEN: only dry runs (KS_DRY=1) are allowed')
    sys.exit(5)

import numpy as np
sys.path.append(os.path.join(HERE, '_deps'))
import sympy as sp

OUTDIR = os.path.join(SR, "studies/test_ks_2026-10-16/dry") if DRY else os.path.join(SR, 'results')
os.makedirs(OUTDIR, exist_ok=True)
RUN = 1
while os.path.exists(os.path.join(OUTDIR, 'ks_check_run%d_output.txt' % RUN)):
    RUN += 1
LOG = open(os.path.join(OUTDIR, 'ks_check_run%d_output.txt' % RUN), 'w', encoding='utf-8', newline='\n')
T_START = time.time()


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    LOG.write(s + '\n')
    LOG.flush()


RES = {}      # item -> bool
REC = {'run': RUN, 'dry': DRY}


def check(item, cond, detail=''):
    cond = bool(cond)
    RES[item] = RES.get(item, True) and cond
    say('  [%s] %s%s' % ('PASS' if cond else 'FAIL', item, (': ' + detail) if detail else ''))
    return cond


def fs(v):
    """Fraction (or nested) to a JSON-friendly string form."""
    if isinstance(v, Fr):
        return str(v)
    if isinstance(v, (list, tuple)):
        return [fs(w) for w in v]
    if isinstance(v, dict):
        return {str(k): fs(w) for k, w in v.items()}
    return v


# ================================================================ Fraction linear algebra
def zeros(r, c):
    return [[Fr(0)] * c for _ in range(r)]


def eye(n):
    return [[Fr(int(i == j)) for j in range(n)] for i in range(n)]


def matmul(A, B):
    Bt = list(zip(*B))
    return [[sum((a * b for a, b in zip(row, col)), Fr(0)) for col in Bt] for row in A]


def tp(A):
    return [list(r) for r in zip(*A)]


def matvec(A, v):
    return [sum((a * b for a, b in zip(row, v)), Fr(0)) for row in A]


def dot(u, v):
    return sum((a * b for a, b in zip(u, v)), Fr(0))


def bil(Q, u, v):
    return dot(u, matvec(Q, v))


def trace(A):
    return sum((A[i][i] for i in range(len(A))), Fr(0))


def rref(M):
    A = [row[:] for row in M]
    rows, cols = len(A), (len(A[0]) if A else 0)
    piv, r = [], 0
    for c in range(cols):
        p = next((i for i in range(r, rows) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(rows):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == rows:
            break
    return A, piv


def rank(M):
    if not M:
        return 0
    return len(rref(M)[1])


def nullspace(M, ncols):
    """Basis of {v : M v = 0} (M a list of rows of length ncols)."""
    if not M:
        return [[Fr(int(i == j)) for i in range(ncols)] for j in range(ncols)]
    A, piv = rref(M)
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        v = [Fr(0)] * ncols
        v[f] = Fr(1)
        for i, pc in enumerate(piv):
            v[pc] = -A[i][f]
        basis.append(v)
    return basis


def inv(M):
    n = len(M)
    A = [row[:] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [row[n:] for row in A]


def inertia(S):
    """(positive, negative, zero) of a symmetric Fraction matrix, by congruence diagonalisation."""
    A = [row[:] for row in S]
    n = len(A)
    pos = neg = zer = 0
    active = list(range(n))
    while active:
        p = next((i for i in active if A[i][i] != 0), None)
        if p is None:
            pair = next(((i, j) for i in active for j in active if i < j and A[i][j] != 0), None)
            if pair is None:
                zer += len(active)
                break
            i, j = pair
            for k in range(n):
                A[i][k] += A[j][k]
            for k in range(n):
                A[k][i] += A[k][j]
            p = i
        pv = A[p][p]
        if pv > 0:
            pos += 1
        else:
            neg += 1
        for r in active:
            if r != p and A[r][p] != 0:
                f = A[r][p] / pv
                for k in range(n):
                    A[r][k] -= f * A[p][k]
                for k in range(n):
                    A[k][r] -= f * A[k][p]
        active.remove(p)
    return (pos, neg, zer)


def congr(B, Q):
    """B^T Q B for B given as a list of column vectors."""
    return [[bil(Q, u, v) for v in B] for u in B]


def diagm(entries):
    n = len(entries)
    return [[(Fr(entries[i]) if i == j else Fr(0)) for j in range(n)] for i in range(n)]


# ================================================================ KS0
say('Test KS: the null-direction space\'s own signature (run %d%s)' % (RUN, ', DRY' if DRY else ''))
say('=' * 100)
say('KS0: guards and environment')
data = open(PROTOCOL, 'rb').read()
ok_marker = data.count(MARKER) == 1
idx = data.find(MARKER)
prefix = data[:idx + len(MARKER)]
sha = hashlib.sha256(prefix).hexdigest()
REC['prefix_sha256'] = sha
crlf = prefix.count(b'\r\n')
say('  protocol prefix sha256 = %s (CRLF count in prefix: %d)' % (sha, crlf))
check('KS0', ok_marker, 'marker text occurs exactly once')
check('KS0', crlf == 0, 'prefix is LF-only')
if not DRY:
    if not check('KS0', sha == EXPECTED_SHA, 'prefix hash equals EXPECTED_SHA'):
        say('ABORT: protocol prefix does not match the frozen hash')
        LOG.close()
        sys.exit(6)
else:
    say('  (dry run: prefix hash recorded, not enforced)')
env = {'python': sys.version.split()[0], 'executable': sys.executable, 'numpy': np.__version__,
       'numpy_path': os.path.dirname(np.__file__), 'sympy': sp.__version__, 'sympy_path': os.path.dirname(sp.__file__),
       'platform': platform.platform()}
REC['env'] = env
for k, v in env.items():
    say('  %s: %s' % (k, v))
check('KS0', '_deps' not in env['numpy_path'], 'numpy is the runtime\'s, not scripts/_deps')
check('KS0', '_deps' in env['sympy_path'] and sp.__version__ == '1.14.0', 'sympy 1.14.0 from scripts/_deps')

# ================================================================ KS1: the fibre
say('')
say('KS1: the fibre V = Sym^2 R^4 with G_lambda')
PAIRS = [(a, b) for a in range(4) for b in range(a, 4)]
PIDX = {p: i for i, p in enumerate(PAIRS)}


def Emat(a, b):
    M = zeros(4, 4)
    if a == b:
        M[a][a] = Fr(1)
    else:
        M[a][b] = Fr(1)
        M[b][a] = Fr(1)
    return M


EB = [Emat(a, b) for (a, b) in PAIRS]
ETA = diagm([1, -1, -1, -1])
DEL = diagm([1, 1, 1, 1])


def gram4(base, lam):
    pre = [matmul(base, E) for E in EB]
    trs = [trace(P) for P in pre]
    return [[trace(matmul(pre[i], pre[j])) + lam * trs[i] * trs[j] for j in range(10)] for i in range(10)]


def sym_coords(S):
    return [S[a][b] for (a, b) in PAIRS]


GAM = gram4(ETA, Fr(-1, 2))
VM = []
for i in (1, 2, 3):
    v = [Fr(0)] * 10
    v[PIDX[(0, i)]] = Fr(1)
    VM.append(v)
v_eta = sym_coords(ETA)   # eta = E00 - E11 - E22 - E33
VM.append(v_eta)
VP = nullspace([matvec(GAM, w) for w in VM], 10)
ine = inertia(GAM)
ine_m = inertia(congr(VM, GAM))
ine_p = inertia(congr(VP, GAM))
say('  G_-1/2 inertia %s; on V- %s; on V+ %s; dim V+ = %d; rank(V+ + V-) = %d'
    % (ine, ine_m, ine_p, len(VP), rank(VP + VM)))
check('KS1a', ine == (6, 4, 0) and ine_m == (0, 4, 0) and ine_p == (6, 0, 0) and len(VP) == 6
      and rank(VP + VM) == 10, '[control] (6,4); V- = shifts + conformal negative definite; V+ positive definite')
REC['KS1a'] = {'inertia': ine, 'V-': ine_m, 'V+': ine_p}

LAMS = [Fr(-3), Fr(-1), Fr(-1, 2), Fr(-2, 5), Fr(-1, 3), Fr(-3, 10), Fr(-1, 4), Fr(-1, 5), Fr(0), Fr(1)]
scan_L, scan_E = {}, {}
okb = True
for lam in LAMS:
    iL = inertia(gram4(ETA, lam))
    iE = inertia(gram4(DEL, lam))
    scan_L[str(lam)], scan_E[str(lam)] = iL, iE
    expL = (6, 4, 0) if lam < Fr(-1, 4) else ((6, 3, 1) if lam == Fr(-1, 4) else (7, 3, 0))
    okb &= (iL == expL)
    say('  lambda = %-6s  Lorentzian base: %s  (expected %s)   Euclidean base: %s' % (lam, iL, expL, iE))
check('KS1b', okb, 'lambda scan: (6,4,0) below -1/4, (6,3,1) at -1/4, (7,3,0) above')
REC['KS1b'] = {'lorentzian': scan_L, 'euclidean': scan_E}

# ================================================================ points of S^5 x S^3
S2Q = [(Fr(2, 3), Fr(1, 3), Fr(2, 3)), (Fr(6, 11), Fr(6, 11), Fr(7, 11)), (Fr(1, 9), Fr(4, 9), Fr(8, 9)),
       (Fr(2, 7), Fr(3, 7), Fr(6, 7)), (Fr(3, 13), Fr(4, 13), Fr(12, 13))]
S1Q = [(Fr(3, 5), Fr(4, 5)), (Fr(5, 13), Fr(12, 13)), (Fr(8, 17), Fr(15, 17)), (Fr(7, 25), Fr(24, 25))]


def sgn_apply(v, k):
    return tuple(((-1) ** ((k >> i) & 1)) * c for i, c in enumerate(v))


POINTS = []
for i in range(12):
    u, w = S2Q[i % 5], S2Q[(i + 2) % 5]
    cs = S1Q[i % 4]
    x = tuple([cs[0] * c for c in u] + [cs[1] * c for c in w])
    x = sgn_apply(x, (7 * i + 3) % 64)
    a, b = S1Q[(i + 1) % 4], S1Q[(i + 3) % 4]
    cs2 = S1Q[(i + 2) % 4]
    y = tuple([cs2[0] * c for c in a] + [cs2[1] * c for c in b])
    y = sgn_apply(y, (5 * i + 1) % 16)
    if i % 3 == 1:   # permute some coordinates for variety
        x = (x[3], x[0], x[5], x[1], x[4], x[2])
        y = (y[2], y[0], y[3], y[1])
    assert dot(x, x) == 1 and dot(y, y) == 1
    POINTS.append((list(x), list(y)))

QG = diagm([1] * 6 + [-1] * 4)
QJ = diagm([1] * 10)
Q5 = diagm([1] * 6 + [0] * 4)
Q3 = diagm([0] * 6 + [1] * 4)


def tangent_basis(x, y):
    """Columns (in R^10) spanning x-perp (+) y-perp: 5 then 3."""
    def comp(z):
        n = len(z)
        cands = []
        for k in range(n):
            w = [(Fr(int(k == j)) - z[k] * z[j]) for j in range(n)]
            if rank(cands + [w]) > len(cands):
                cands.append(w)
            if len(cands) == n - 1:
                break
        return cands
    bx = [u + [Fr(0)] * 4 for u in comp(x)]
    by = [[Fr(0)] * 6 + v for v in comp(y)]
    return bx + by


BASES = [tangent_basis(x, y) for (x, y) in POINTS]

# ================================================================ KS2: the natural structure on N
say('')
say('KS2: the natural structure on N (12 rational points of S^5 x S^3)')
q = [Fr(1, 7), Fr(-1, 9), Fr(1, 11), Fr(0), Fr(1, 13), Fr(-1, 17), Fr(1, 19), Fr(0), Fr(-1, 23), Fr(1, 29)]
oka = okb2 = okc = True
fvals = []
for (x, y), B in zip(POINTS, BASES):
    h = x + y
    gG = congr(B, QG)
    i_all = inertia(gG)
    i_x = inertia([row[:5] for row in gG[:5]])
    i_y = inertia([row[5:] for row in gG[5:]])
    cross0 = all(gG[i][j] == 0 for i in range(5) for j in range(5, 8))
    oka &= (i_all == (5, 3, 0) and i_x == (5, 0, 0) and i_y == (0, 3, 0) and cross0)
    f = 1 + dot(q, h)
    fvals.append(f)
    Bf = [[f * uu + dot(q, u) * hh for uu, hh in zip(u, h)] for u in B]
    gGf = congr(Bf, QG)
    okb2 &= (f > 0) and all(gGf[i][j] == f * f * gG[i][j] for i in range(8) for j in range(8))
    okc &= inertia(congr(B, QJ)) == (8, 0, 0)
check('KS2a', oka, 'pull-back of G to T: (5,3); x-perp (5,0), y-perp (0,3), no cross terms, at all 12 points')
check('KS2b', okb2, 'section s_f = f s: pulled-back form = f^2 g_N exactly (f in [%s, %s])'
      % (min(fvals), max(fvals)))
check('KS2c', okc, '[control] majorant pull-back positive definite (8,0)')

# ================================================================ KS3: the KK sign rule
say('')
say('KS3: the Kaluza-Klein sign rule (exact point evaluation of the Ricci scalar)')


def to_fr(v):
    v = sp.nsimplify(v)
    if not v.is_Rational:
        raise ValueError('non-rational value %s' % v)
    return Fr(int(v.p), int(v.q))


def ricci_scalar_at(gexpr, X, point):
    n = len(X)
    g = [[to_fr(gexpr[i][j].subs(point)) for j in range(n)] for i in range(n)]
    dg = [[[to_fr(sp.diff(gexpr[i][j], X[e]).subs(point)) for e in range(n)] for j in range(n)] for i in range(n)]
    ddg = [[[[to_fr(sp.diff(gexpr[i][j], X[e], X[f]).subs(point)) for f in range(n)] for e in range(n)]
            for j in range(n)] for i in range(n)]
    gi = inv(g)
    Gl = [[[(dg[d][c][b] + dg[d][b][c] - dg[b][c][d]) / 2 for c in range(n)] for b in range(n)] for d in range(n)]
    Gu = [[[sum((gi[a][d] * Gl[d][b][c] for d in range(n)), Fr(0)) for c in range(n)] for b in range(n)]
          for a in range(n)]
    dgi = [[[-sum((gi[a][f] * dg[f][h][e] * gi[h][d] for f in range(n) for h in range(n)), Fr(0))
             for e in range(n)] for d in range(n)] for a in range(n)]
    dGl = [[[[(ddg[d][c][b][e] + ddg[d][b][c][e] - ddg[b][c][d][e]) / 2 for e in range(n)] for c in range(n)]
            for b in range(n)] for d in range(n)]

    def dGu(a, b, c, e):
        return sum((dgi[a][d][e] * Gl[d][b][c] + gi[a][d] * dGl[d][b][c][e] for d in range(n)), Fr(0))

    R = Fr(0)
    for b in range(n):
        for d in range(n):
            if gi[b][d] == 0:
                continue
            ric = Fr(0)
            for a in range(n):
                ric += dGu(a, d, b, a) - dGu(a, a, b, d)
                for e in range(n):
                    ric += Gu[a][a][e] * Gu[e][d][b] - Gu[a][d][e] * Gu[e][a][b]
            R += gi[b][d] * ric
    return R


xs = sp.symbols('x0 x1 x2 x3')
eta_l = [1, -1, -1, -1]
P0 = {s: 0 for s in xs}
FIELDS = [(0, 0), (2, 0), (0, 2), (2, 1)]


def gauge(Bv, Ev):
    return [Ev * xs[1], -sp.Rational(Bv, 2) * xs[2], sp.Rational(Bv, 2) * xs[1], sp.Integer(0)]


ks3 = {'5D': [], '4+3': []}
ok5c = ok5t = ok7 = True
yv = sp.Symbol('y')
for s in (-1, 1):
    for (Bv, Ev) in FIELDS:
        A = gauge(Bv, Ev)
        e = A + [sp.Integer(1)]
        g = [[sp.sympify((eta_l[i] if (i == j and i < 4) else 0) + s * e[i] * e[j]) for j in range(5)]
             for i in range(5)]
        R = ricci_scalar_at(g, list(xs) + [yv], P0)
        F2 = Fr(2 * (Bv * Bv - Ev * Ev))
        pred = Fr(-1, 4) * s * F2
        ok = (R == pred)
        if s == -1:
            ok5c &= ok
        else:
            ok5t &= ok
        ks3['5D'].append({'s': s, 'B': Bv, 'E': Ev, 'R': str(R), 'pred': str(pred)})
        say('  5D   s=%+d (B,E)=(%d,%d): R(G) = %-6s  -(1/4) s F^2 = %-6s %s' % (s, Bv, Ev, R, pred,
                                                                             'OK' if ok else 'MISMATCH'))
tt, ph, ps = sp.symbols('t phi psi')
t0 = Fr(1, 3)
for s in (-1, 1):
    for (Bv, Ev) in FIELDS:
        A = gauge(Bv, Ev)
        n = 7
        dtv = [0, 0, 0, 0, 1, 0, 0]
        dphA = A + [0, 1, 0]
        dpsA = A + [0, 0, 1]
        w3 = [dpsA[i] + tt * dphA[i] for i in range(n)]
        g = [[sp.sympify((eta_l[i] if (i == j and i < 4) else 0)
                         + s * sp.Rational(1, 4) * (dtv[i] * dtv[j] / (1 - tt ** 2) + (1 - tt ** 2) * dphA[i] * dphA[j]
                                                    + w3[i] * w3[j])) for j in range(n)] for i in range(n)]
        pt = dict(P0)
        pt[tt] = sp.Rational(t0.numerator, t0.denominator)
        R = ricci_scalar_at(g, list(xs) + [tt, ph, ps], pt)
        RN = Fr(6 * s)
        gKK = s * (1 + t0) / 2
        F2 = Fr(2 * (Bv * Bv - Ev * Ev))
        pred = RN - Fr(1, 4) * gKK * F2
        ok = (R == pred)
        ok7 &= ok
        ks3['4+3'].append({'s': s, 'B': Bv, 'E': Ev, 'R': str(R), 'pred': str(pred)})
        say('  4+3  s=%+d (B,E)=(%d,%d): R(G) = %-6s  R_int - (1/4) g_int(K,K) F^2 = %-6s %s'
            % (s, Bv, Ev, R, pred, 'OK' if ok else 'MISMATCH'))
check('KS3ctrl', ok5c, '[control] 5D spacelike circle: R = -(1/4) g_int(K,K) F^2 (the textbook relation)')
check('KS3', ok5t and ok7, 'timelike circle and 4+3 (non-constant |K|) obey R = R_int - (1/4) g_int(K,K) F^2 for both '
      'signs')
# Health, computed from the KS3 data. With S = -(1/2k^2) int sqrt|G| R (mostly minus; the sign that makes the 4D
# graviton healthy), the 4D Lagrangian contains -(1/2) (R/F^2) F_mn F^mn per unit 1/k^2. The textbook spacelike circle
# (s = sign of eta's spatial entries) is healthy; a coefficient of the opposite sign is a ghost.
HS = 1 if ETA[1][1] > 0 else -1
r_s = {d['s']: Fr(d['R']) / Fr(2 * (d['B'] ** 2 - d['E'] ** 2)) for d in ks3['5D'] if (d['B'], d['E']) == (2, 0)}
coef_s = {s: -r_s[s] / 2 for s in r_s}
HEALTHY_COEF_SIGN = (coef_s[HS] > 0) - (coef_s[HS] < 0)


def healthy_norm_sign(sig):
    """Is a Killing field whose norm has sign sig healthy? (computed from KS3's 5D data)"""
    return ((coef_s[sig] > 0) - (coef_s[sig] < 0)) == HEALTHY_COEF_SIGN


say('  computed: L4 coefficient of F_mn F^mn per unit 1/k^2: norm sign %+d (spacelike): %s (textbook healthy); '
    'norm sign %+d: %s -> %s' % (HS, coef_s[HS], -HS, coef_s[-HS], 'healthy' if healthy_norm_sign(-HS) else 'GHOST'))
REC['KS3'] = ks3
REC['KS3_coef'] = {str(s): str(v) for s, v in coef_s.items()}

# ================================================================ KS4: kinetic matrix on N
say('')
say('KS4: the gauge kinetic matrix on N, computed from the forms G and G_J')


def so_basis(n):
    gens, labels = [], []
    for i in range(n):
        for j in range(i + 1, n):
            X = zeros(n, n)
            X[j][i] = Fr(1)
            X[i][j] = Fr(-1)
            gens.append(X)
            labels.append((i, j))
    return gens, labels


SO6, L6 = so_basis(6)
SO4, L4 = so_basis(4)


def embed(X, off, ntot=10):
    M = zeros(ntot, ntot)
    k = len(X)
    for i in range(k):
        for j in range(k):
            M[off + i][off + j] = X[i][j]
    return M


K_GENS = [embed(X, 0) for X in SO6] + [embed(X, 6) for X in SO4]
HH = diagm([Fr(1, 6)] * 6 + [Fr(1, 4)] * 4)     # <h h^T> on the unit section S


def kin_matrix(Q, gens):
    """<(X_I h)^T Q (X_J h)> over S = tr(X_I^T Q X_J <h h^T>)."""
    QX = [matmul(Q, B) for B in gens]
    return [[trace(matmul(matmul(tp(A), QXB), HH)) for QXB in QX] for A in gens]


def sgn(v):
    return (v > 0) - (v < 0)


def scale(M, c):
    return [[c * v for v in row] for row in M]


KG = kin_matrix(QG, K_GENS)                 # the c = +1 matrix; c = -1 is its negative
KJ = kin_matrix(scale(QJ, HS), K_GENS)      # majorant control: internal metric with the spatial sign
offd_zero = all(KG[i][j] == 0 for i in range(21) for j in range(21) if i != j)
d6 = sorted(set(KG[i][i] for i in range(15)))
d4 = sorted(set(KG[i][i] for i in range(15, 21)))
say('  M(c=+1) off-diagonal entries all zero: %s; so(6) diagonal values %s; so(4) diagonal values %s'
    % (offd_zero, [str(v) for v in d6], [str(v) for v in d4]))
pw_ok, nz6, nz4 = True, False, False
for (x, y) in POINTS:
    h = x + y
    for I, X in enumerate(K_GENS):
        v = matvec(X, h)
        val = bil(QG, v, v)
        if I < 15:
            pw_ok &= val >= 0
            nz6 |= val != 0
        else:
            pw_ok &= val <= 0
            nz4 |= val != 0
say('  pointwise (K h)^T Q_G (K h): >= 0 on so(6), <= 0 on so(4) at all 12 points: %s; nonzero on both: %s'
    % (pw_ok, nz6 and nz4))


def eps3(a, b, c):
    return Fr(((a - b) * (b - c) * (c - a)) // 2)


def gen4(i, j):
    return SO4[L4.index((i, j))] if i < j else [[-v for v in row] for row in SO4[L4.index((j, i))]]


LR = []
for sg in (1, -1):
    for a in (1, 2, 3):
        M = zeros(4, 4)
        for r in range(4):
            for cc in range(4):
                M[r][cc] += Fr(1, 2) * gen4(0, a)[r][cc]
        for b in (1, 2, 3):
            for c2 in (1, 2, 3):
                if b != c2 and eps3(a, b, c2) != 0:
                    Gm = gen4(b, c2)
                    for r in range(4):
                        for cc in range(4):
                            M[r][cc] += sg * Fr(1, 4) * eps3(a, b, c2) * Gm[r][cc]
        LR.append(M)
KLR = kin_matrix(QG, [embed(M, 6) for M in LR])
lr_diag = all(KLR[i][j] == 0 for i in range(6) for j in range(6) if i != j)
lr_vals = sorted(set(KLR[i][i] for i in range(6)))
comm_ok = True
for i in range(3):
    for j in range(3, 6):
        C = [[a - b for a, b in zip(r1, r2)] for r1, r2 in zip(matmul(LR[i], LR[j]), matmul(LR[j], LR[i]))]
        comm_ok &= all(v == 0 for row in C for v in row)
say('  su(2)_L + su(2)_R basis: diagonal %s, values %s, [L,R] = 0: %s' % (lr_diag, [str(v) for v in lr_vals], comm_ok))

rng = np.random.default_rng(20261016)
NMC = 200000
xg = rng.standard_normal((NMC, 6))
xg /= np.linalg.norm(xg, axis=1, keepdims=True)
yg = rng.standard_normal((NMC, 4))
yg /= np.linalg.norm(yg, axis=1, keepdims=True)
hg = np.hstack([xg, yg])
QGn = np.diag([1.0] * 6 + [-1.0] * 4)
Vk = [hg @ np.array([[float(v) for v in row] for row in X]).T for X in K_GENS]
mcK = np.array([[np.mean(np.sum((a @ QGn) * b, axis=1)) for b in Vk] for a in Vk])
exK = np.array([[float(v) for v in row] for row in KG])
mcdev = float(np.max(np.abs(mcK - exK)))
say('  Monte Carlo (%d points): max |MC - exact| = %.2e' % (NMC, mcdev))

ks4 = {}
for c in (1, -1):
    e6 = [c * KG[i][i] for i in range(15)]
    e4 = [c * KG[i][i] for i in range(15, 21)]
    st6 = 'healthy' if all(healthy_norm_sign(sgn(v)) for v in e6) else (
        'GHOST' if all(not healthy_norm_sign(sgn(v)) for v in e6) else 'mixed')
    st4 = 'healthy' if all(healthy_norm_sign(sgn(v)) for v in e4) else (
        'GHOST' if all(not healthy_norm_sign(sgn(v)) for v in e4) else 'mixed')
    ghost = [nm for nm, st in (('so(6)=SU(4)', st6), ('so(4)=SU(2)LxSU(2)R', st4)) if st != 'healthy']
    ks4[c] = {'so6_entry': str(e6[0]), 'so4_entry': str(e4[0]), 'so6': st6, 'so4': st4, 'ghost': ghost}
    say('  c = %+d: so(6) entries %s (%s), so(4) entries %s (%s) -> non-healthy block(s): %s'
        % (c, e6[0], st6, e4[0], st4, ', '.join(ghost) or 'none'))
one_ghost_each = all(len(ks4[c]['ghost']) == 1 for c in (1, -1))
su4_at_plus = ks4[1]['ghost'] == ['so(6)=SU(4)'] and ks4[-1]['ghost'] == ['so(4)=SU(2)LxSU(2)R']
check('KS4', offd_zero and d6 == [Fr(1, 3)] and d4 == [Fr(-1, 2)] and pw_ok and nz6 and nz4 and lr_diag
      and len(lr_vals) == 1 and comm_ok and mcdev < 2e-2 and one_ghost_each and su4_at_plus,
      'block-diagonal, so(6) entries c/3, so(4) entries -c/2 (computed from Q_G); pointwise signs; exactly one ghost '
      'block per convention: SU(4) at c=+1, SU(2)LxSU(2)R at c=-1')
ctrl_ok = (all(KJ[i][j] == 0 for i in range(21) for j in range(21) if i != j)
           and all(healthy_norm_sign(sgn(KJ[i][i])) for i in range(21))
           and sorted(set(abs(KJ[i][i]) for i in range(21))) == [Fr(1, 3), Fr(1, 2)])
check('KS4ctrl', ctrl_ok, '[control] majorant with the spatial sign: all 21 entries healthy, magnitudes 1/3 and 1/2 '
      '= 2/(n+1) (computed from Q_J)')
say('  recorded: natural class -> equal radii; |g4^2/gL^2| = (2*6)/(2*4) = 3/2 with opposite signs; equal radii is the '
    '27 Sep choice (E), which FAILED T1 (r = 0.85 against 3/2)')
REC['KS4'] = {'conventions': ks4, 'mc_maxdev': mcdev, 'lr_value': [str(v) for v in lr_vals]}

# ================================================================ KS5: closure among PS-invariant metrics
say('')
say('KS5: closure among Pati-Salam-invariant metrics')
P_GENS, P_LAB = [], []
for i in range(6):
    for j in range(4):
        M = zeros(10, 10)
        M[i][6 + j] = Fr(1)
        M[6 + j][i] = Fr(1)
        P_GENS.append(M)
        P_LAB.append((i, j))


def coords_in(B, v):
    BtB = congr(B, QJ)
    rhs = [dot(u, v) for u in B]
    return matvec(inv(BtB), rhs)


oka5 = okb5 = True
iso_dims = []
sym_idx = [(i, j) for i in range(8) for j in range(i, 8)]
for (x, y), B in zip(POINTS, BASES):
    h = x + y
    kv = [matvec(M, h) for M in K_GENS]
    oka5 &= rank(kv) == 8
    A = [[kv[I][r] for I in range(21)] for r in range(10)]
    iso = nullspace(A, 21)
    iso_dims.append(len(iso))
    eqs = []
    for cvec in iso:
        Y = zeros(10, 10)
        for I, cI in enumerate(cvec):
            if cI != 0:
                for r in range(10):
                    for cc in range(10):
                        Y[r][cc] += cI * K_GENS[I][r][cc]
        AY = [coords_in(B, matvec(Y, u)) for u in B]
        Amat = [[AY[k][r] for k in range(8)] for r in range(8)]
        for r in range(8):
            for cc in range(r, 8):
                row = [Fr(0)] * len(sym_idx)
                for k in range(8):
                    row[sym_idx.index((min(k, cc), max(k, cc)))] += Amat[k][r]
                    row[sym_idx.index((min(r, k), max(r, k)))] += Amat[k][cc]
                eqs.append(row)
    sols = nullspace(eqs, len(sym_idx))
    g5 = congr(B, Q5)
    g3 = congr(B, Q3)
    v5 = [g5[i][j] for (i, j) in sym_idx]
    v3 = [g3[i][j] for (i, j) in sym_idx]
    okb5 &= (len(sols) == 2 and rank(sols + [v5, v3]) == 2 and rank([v5, v3]) == 2)
check('KS5a', oka5, 'the 21 Killing fields span T (rank 8) at all 12 points')
check('KS5b', okb5 and all(d == 13 for d in iso_dims),
      'isotropy dimension 13 = so(5)+so(3); invariant symmetric forms on T: exactly 2, spanned by g_S5, g_S3')
say('  KS5(c) [derived]: e^{2w} g_N PS-invariant iff w constant (transitivity): class meets family at beta/alpha = -1')
say('  KS5(d) [derived]: all 21 healthy iff alpha, beta both have the spatial sign: Riemannian; beta/alpha free')

LOR = []
for i in (1, 2, 3):
    L = zeros(4, 4)
    L[0][i] = Fr(1)
    L[i][0] = Fr(1)
    LOR.append(('boost0%d' % i, L))
for (i, j) in ((1, 2), (1, 3), (2, 3)):
    L = zeros(4, 4)
    L[i][j] = Fr(1)
    L[j][i] = Fr(-1)
    LOR.append(('rot%d%d' % (i, j), L))


def rho_star(L):
    cols = []
    for E in EB:
        S = [[a + b for a, b in zip(r1, r2)] for r1, r2 in zip(matmul(tp(L), E), matmul(E, L))]
        cols.append(sym_coords(S))
    return [[cols[c][r] for c in range(10)] for r in range(10)]


oke_lor = True
rho_rec = {}
for name, L in LOR:
    lor_ok = all(v == 0 for row in [[a + b for a, b in zip(r1, r2)]
                                    for r1, r2 in zip(matmul(tp(L), ETA), matmul(ETA, L))] for v in row)
    M = rho_star(L)
    inv_ok = all(v == 0 for row in [[a + b for a, b in zip(r1, r2)]
                                    for r1, r2 in zip(matmul(tp(M), GAM), matmul(GAM, M))] for v in row)
    to_m = all(dot(matvec(M, v), matvec(GAM, w)) == 0 for v in VP for w in VP)
    to_p = all(dot(matvec(M, v), matvec(GAM, w)) == 0 for v in VM for w in VM)
    pres_p = all(dot(matvec(M, v), matvec(GAM, w)) == 0 for v in VP for w in VM)
    pres_m = all(dot(matvec(M, v), matvec(GAM, w)) == 0 for v in VM for w in VP)
    tr2 = trace(matmul(M, M))
    if name.startswith('boost'):
        ok = lor_ok and inv_ok and to_m and to_p
        kind = 'p (exchanges V+ and V-)' if (to_m and to_p) else '??'
        rho_rec[name] = {'in_p': to_m and to_p, 'b2': str(tr2 / 2)}
    else:
        ok = lor_ok and inv_ok and pres_p and pres_m
        kind = 'k (preserves V+ and V-)' if (pres_p and pres_m) else '??'
        rho_rec[name] = {'in_k': pres_p and pres_m, 'tr_M2': str(tr2)}
    oke_lor &= ok
    say('  rho_*(%s): in so(G) %s; lands in %s; tr(M^2) = %s%s' % (name, inv_ok, kind, tr2,
                                                                   ('  -> |b|_F^2 = %s' % (tr2 / 2))
                                                                   if name.startswith('boost') else ''))


def lie_Q(X, Q, h, u, v):
    """(L_xi Q)(u,v) from the ambient derivative of xi = Xh - m h, m = x^T b y = h^T Q5 X h."""
    Xh = matvec(X, h)
    m = bil(Q5, h, Xh)

    def Dxi(w):
        dm = bil(Q5, w, Xh) + bil(Q5, h, matvec(X, w))
        Xw = matvec(X, w)
        return [Xw[k] - dm * h[k] - m * w[k] for k in range(10)]

    return bil(Q, Dxi(u), v) + bil(Q, u, Dxi(v)), m


oke_ckv = oke_kill = indep_ok = True
m_nonzero = {lab: False for lab in P_LAB}
for (x, y), B in zip(POINTS, BASES):
    h = x + y
    for X, lab in zip(P_GENS, P_LAB):
        L5 = [[None] * 8 for _ in range(8)]
        L3 = [[None] * 8 for _ in range(8)]
        for a in range(8):
            for b in range(8):
                lG, m = lie_Q(X, QG, h, B[a], B[b])
                oke_ckv &= (lG == -2 * m * bil(QG, B[a], B[b]))
                L5[a][b] = lie_Q(X, Q5, h, B[a], B[b])[0]
                L3[a][b] = lie_Q(X, Q3, h, B[a], B[b])[0]
                if m != 0:
                    m_nonzero[lab] = True
        indep_ok &= rank([[v for row in L5 for v in row], [v for row in L3 for v in row]]) == 2
    for X in K_GENS:
        for a in range(8):
            for b in range(a, 8):
                l5, m = lie_Q(X, Q5, h, B[a], B[b])
                l3, _ = lie_Q(X, Q3, h, B[a], B[b])
                oke_kill &= (l5 == 0 and l3 == 0 and m == 0)
# general boosts: the block formula for random rational b and generic (alpha, beta)
genb_ok = True
BRAND = [[[Fr((3 * i + 5 * j + 1) % 7 - 3, 1 + (i + 2 * j) % 4) for j in range(4)] for i in range(6)],
         [[Fr((2 * i * i + j + 2) % 5 - 2, 1 + (i + j) % 3) for j in range(4)] for i in range(6)],
         [[Fr((i + 3 * j * j) % 9 - 4, 2 + (2 * i + j) % 5) for j in range(4)] for i in range(6)]]
al_, be_ = Fr(3, 2), Fr(-5, 7)
Qab = [[al_ * a + be_ * b for a, b in zip(r5, r3)] for r5, r3 in zip(Q5, Q3)]
for bm in BRAND:
    X = zeros(10, 10)
    for i in range(6):
        for j in range(4):
            X[i][6 + j] = bm[i][j]
            X[6 + j][i] = bm[i][j]
    for (x, y), B in zip(POINTS, BASES):
        h = x + y
        m = dot(x, matvec(bm, y))
        for a in range(8):
            for b in range(8):
                u, v = B[a], B[b]
                ux, uy, vx, vy = u[:6], u[6:], v[:6], v[6:]
                pred = (-2 * m * al_ * dot(ux, vx) - 2 * m * be_ * dot(uy, vy)
                        + (al_ + be_) * (dot(ux, matvec(bm, vy)) + dot(vx, matvec(bm, uy))))
                genb_ok &= (lie_Q(X, Qab, h, u, v)[0] == pred)
say('  general boosts: L_xi(alpha g_S5 + beta g_S3) = [[-2m alpha P_x, (alpha+beta) P_x b P_y], [.., -2m beta P_y]] '
    'exactly for 3 random rational b at all points: %s' % genb_ok)
check('KS5e', oke_lor and oke_ckv and all(m_nonzero.values()) and indep_ok and oke_kill and genb_ok,
      'rho rotations in k, boosts in p; boosts conformal Killing (L g_N = -2m g_N), m not identically 0, '
      'L g_S5 and L g_S3 independent for every basis boost; general-boost block formula; k generators Killing')
say('  recorded [L]: the SO0(1,3) action on N is nontrivial (boost fields nonzero); Myers-Steenrod + no nontrivial map '
    'SO0(1,3) -> compact group: no Lorentz-invariant Riemannian metric on N (nor on any compact manifold with a '
    'nontrivial action, the flag manifolds included)')
say('  recorded [L]: no flag manifold SO(6,4)/P carries an SO(6,4)-invariant metric of any signature (the grading '
    'element acts on g/p with weights of one sign); N carries an invariant conformal class only')
REC['KS5'] = {'iso_dims': iso_dims, 'rho': rho_rec}

# ================================================================ KS6: towers
say('')
say('KS6: Kaluza-Klein towers on the natural invariant representative (unit radii)')
wv = sp.Symbol('w', positive=True)


def wave_coefficient(s, which):
    """Evaluate the wave operator of eta (+) s*g_int on cos(w x0)*Y exactly; return (w^2 solving box f = 0, l(l+n-1))."""
    if which == 'S3':
        a_, b_, c_ = sp.symbols('t phi psi')
        Xc = list(xs) + [a_, b_, c_]
        gi_ = sp.zeros(3, 3)
        gi_[0, 0] = sp.Rational(1, 4) / (1 - a_ ** 2)
        gi_[1, 1] = sp.Rational(1, 4)
        gi_[1, 2] = sp.Rational(1, 4) * a_
        gi_[2, 1] = sp.Rational(1, 4) * a_
        gi_[2, 2] = sp.Rational(1, 4)
        Yf, lval, pt = a_, 8, {a_: sp.Rational(1, 3)}
    else:
        a_, b_ = sp.symbols('u phi')
        Xc = list(xs) + [a_, b_]
        gi_ = sp.zeros(2, 2)
        gi_[0, 0] = 1 / (1 - a_ ** 2)
        gi_[1, 1] = 1 - a_ ** 2
        Yf, lval, pt = a_, 2, {a_: sp.Rational(1, 3)}
    n = len(Xc)
    Gm = sp.zeros(n, n)
    for i in range(4):
        Gm[i, i] = eta_l[i]
    k = n - 4
    for i in range(k):
        for j in range(k):
            Gm[4 + i, 4 + j] = s * gi_[i, j]
    Gi = sp.simplify(Gm.inv())
    detG = sp.simplify(Gm.det())
    sd = 1 if detG.subs(pt) > 0 else -1
    sq = sp.sqrt(sp.simplify(sd * detG))
    f = sp.cos(wv * xs[0]) * Yf
    box = 0
    for A in range(n):
        inner = 0
        for Bi in range(n):
            if Gi[A, Bi] != 0:
                inner += sq * Gi[A, Bi] * sp.diff(f, Xc[Bi])
        box += sp.diff(inner, Xc[A])
    ratio = sp.simplify(box / sq / f)
    c0 = sp.simplify(ratio + wv ** 2)
    if c0.free_symbols:
        raise ValueError('wave operator ratio not constant: %s' % c0)
    return to_fr(c0), lval


wave = {}
kappa = {}
for s in (-1, 1):
    for which in ('S3', 'S2'):
        w2, lval = wave_coefficient(s, which)
        wave[(s, which)] = (w2, lval)
        say('  wave operator of eta (+) %+d*round %s on cos(w x0)*Y (l(l+n-1) = %d): w^2 = %s' % (s, which, lval, w2))
    kappa[s] = wave[(s, 'S3')][0] / wave[(s, 'S3')][1]
op_ok = all(wave[(s, w_)][0] / wave[(s, w_)][1] == kappa[s] for s in (-1, 1) for w_ in ('S3', 'S2'))
say('  computed rule: a mode of a factor with metric sign s contributes kappa(s)*l(l+n-1) to m^2 R^2, kappa = %s; '
    'the same for S3 and S2: %s' % ({k: str(v) for k, v in kappa.items()}, op_ok))
gx0 = congr(BASES[0], QG)
SIGN_S5 = sgn(gx0[0][0]) if inertia([row[:5] for row in gx0[:5]]) == (5, 0, 0) else 0
SIGN_S3 = -1 if inertia([row[5:] for row in gx0[5:]]) == (0, 3, 0) else 0


def dimH5(a):
    return (a + 1) * (a + 2) ** 2 * (a + 3) // 12


def dimH3(b):
    return (b + 1) ** 2


def m2(a, b, s5, s3):
    return kappa[s5] * a * (a + 4) + kappa[s3] * b * (b + 2)


ks6 = {}
oka6 = op_ok and SIGN_S5 == 1 and SIGN_S3 == -1
for c in (1, -1):
    s5, s3 = c * SIGN_S5, c * SIGN_S3
    counts = []
    for Lc in (10, 20, 40, 60):
        lev = [(a, b) for a in range(Lc + 1) for b in range(Lc + 1) if (a + b) % 2 == 0 and m2(a, b, s5, s3) < 0]
        st = sum(dimH5(a) * dimH3(b) for (a, b) in lev)
        counts.append((Lc, len(lev), st))
    massless = [(a, b) for a in range(61) for b in range(61) if m2(a, b, s5, s3) == 0]
    if c == 1:
        ray = all(m2(a, 0, s5, s3) == -a * (a + 4) for a in range(0, 61, 2))
    else:
        ray = all(m2(0, b, s5, s3) == -b * (b + 2) for b in range(0, 61, 2))
    lowest = sorted([(m2(a, b, s5, s3), a, b) for a in range(7) for b in range(7) if (a + b) % 2 == 0])[:4]
    ks6[c] = {'counts': counts, 'massless': massless, 'ray': ray, 'lowest_ab_le_6': lowest}
    oka6 &= ray and massless == [(0, 0)]
    say('  c = %+d: along the even levels of the timelike sphere m^2 R^2 = %s -> -infinity: %s; tachyonic (levels, '
        'states) up to L: %s; massless levels: %s; lowest with a,b <= 6: %s'
        % (c, '-a(a+4) on (a,0)' if c == 1 else '-b(b+2) on (0,b)', ray,
           ['L=%d: %d, %d' % t for t in counts], massless, [(str(v), a, b) for (v, a, b) in lowest]))
pell = all((((a + 2) ** 2 - (b + 1) ** 2 == 3) == ((a, b) == (0, 0))) and
           ((a + 2) ** 2 - (b + 1) ** 2 == (a - b + 1) * (a + b + 3)) for a in range(201) for b in range(201))
check('KS6a', oka6 and pell, 'sign rule computed from the wave operator (kappa(s) = -s, S3 and S2); m^2 R^2 -> -inf '
      'along the timelike sphere for both c; only (0,0) massless (Pell factorisation, a,b <= 200)')
ctrl6 = (all(m2(a, b, HS, HS) >= 0 for a in range(61) for b in range(61)) and
         [(a, b) for a in range(61) for b in range(61) if m2(a, b, HS, HS) == 0] == [(0, 0)] and
         all(m2(a, b, HS, HS) == a * (a + 4) + b * (b + 2) for a in range(61) for b in range(61)))
check('KS6b', ctrl6, '[control] majorant (both factors with the spatial sign), computed rule: m^2 R^2 = a(a+4) + b(b+2) '
      '>= 0, massless only (0,0)')
xi = Fr(8 - 2, 4 * (8 - 1))
RgN = Fr(20) + Fr(-6)
yam_ok = xi * RgN == 3 and all(Fr(a * (a + 4) - b * (b + 2)) + xi * RgN == (a + 2) ** 2 - (b + 1) ** 2
                               for a in range(61) for b in range(61))
kern = [(a, b) for a in range(61) for b in range(61) if (a + 2) ** 2 - (b + 1) ** 2 == 0]
kern_ok = kern == [(a, a + 1) for a in range(60)] and all((a + b) % 2 == 1 for (a, b) in kern)
check('KS6c', yam_ok and kern_ok, '[recorded; not in the decision] Yamabe operator (xi = 3/14, R = 14): eigenvalue '
      '(a+2)^2 - (b+1)^2; kernel exactly b = a+1 (minimal-rep K-types), all with a+b odd (twisted on N)')
REC['KS6'] = {'kappa': {str(k): str(v) for k, v in kappa.items()},
              'wave': {'%+d %s' % k: [str(v[0]), v[1]] for k, v in wave.items()},
              'conventions': {str(c): ks6[c] for c in ks6}}

# ================================================================ KS7: the flip list
say('')
say('KS7: the flip list')


def blockdiag(A, B):
    n, m = len(A), len(B)
    M = zeros(n + m, n + m)
    for i in range(n):
        for j in range(n):
            M[i][j] = A[i][j]
    for i in range(m):
        for j in range(m):
            M[n + i][n + j] = B[i][j]
    return M


def mw(sig):
    return (sig[0] - sig[1]) % 8 == 0


gJ0 = congr(BASES[0], QJ)
sigs = {'Y14 c=+1': inertia(blockdiag(ETA, scale(GAM, 1)))[:2],
        'Y14 c=-1': inertia(blockdiag(ETA, scale(GAM, -1)))[:2],
        'XxN c=+1': inertia(blockdiag(ETA, scale(gx0, 1)))[:2],
        'XxN c=-1': inertia(blockdiag(ETA, scale(gx0, -1)))[:2],
        'XxN majorant': inertia(blockdiag(ETA, scale(gJ0, HS)))[:2]}
for k, v in sigs.items():
    say('  F1 %-13s signature %s (computed inertia), Majorana-Weyl %s' % (k, v, 'yes' if mw(v) else 'no'))
check('F1ctrl', sigs['Y14 c=+1'] == (7, 7), '[control] Y14 total signature (7,7) at c=+1 (MONO prop:total-sig)')
f1_ok = (sigs['Y14 c=-1'] == (5, 9) and sigs['XxN c=+1'] == (6, 6) and sigs['XxN c=-1'] == (4, 8)
         and sigs['XxN majorant'] == (1, 11) and mw(sigs['Y14 c=+1']) and not mw(sigs['Y14 c=-1'])
         and mw(sigs['XxN c=+1']) and not mw(sigs['XxN c=-1']) and not mw(sigs['XxN majorant']) and su4_at_plus)
check('F1', f1_ok, 'signatures (5,9), (6,6), (4,8), (1,11) as stated; ghost block so(6) at c=+1, so(4) at c=-1 (KS4)')

f2_ok = True
for lam in LAMS:
    iL = scan_L[str(lam)]
    if iL[2] != 0:
        cls = (iL[0] - 1, iL[1] - 1)
        iso_dim = iL[0] * (iL[0] - 1) // 2 + iL[1] * (iL[1] - 1) // 2
        f2_ok &= (iL[:2] == (6, 3) and lam == Fr(-1, 4))
        say('  F2 lambda = %-6s degenerate (kernel dim %d = eta); quotient inertia %s -> N\' class %s, isometry '
            'so(%d)+so(%d) (dim %d), not PS (the trace-free DeWitt metric)' % (lam, iL[2], iL[:2], cls, iL[0], iL[1],
                                                                              iso_dim))
        continue
    cls = (iL[0] - 1, iL[1] - 1)
    iso_dim = iL[0] * (iL[0] - 1) // 2 + iL[1] * (iL[1] - 1) // 2
    ps = (iL[0], iL[1]) == (6, 4)
    exp_cls = (5, 3) if lam < Fr(-1, 4) else (6, 2)
    f2_ok &= (cls == exp_cls)
    say('  F2 lambda = %-6s N class %s, isometry so(%d)+so(%d) (dim %d)%s; [derived] blocks of opposite sign'
        % (lam, cls, iL[0], iL[1], iso_dim, ' = PS' if ps else ', not PS'))
check('F2', f2_ok, 'N class (5,3) for every lambda < -1/4; (6,2), so(7)+so(3) above; (5,2), so(6)+so(3) at -1/4')

f3_ok = True
for lam in LAMS:
    iE = scan_E[str(lam)]
    exp = (9, 1, 0) if lam < Fr(-1, 4) else ((9, 0, 1) if lam == Fr(-1, 4) else (10, 0, 0))
    f3_ok &= (iE == exp)
say('  F3 Euclidean base: (9,1,0) for lambda < -1/4 -> N_E = S^8, Riemannian class (8,0), isometry so(9): not PS; '
    '(10,0,0) for lambda > -1/4 (the GHP-rotated trace sign): empty cone. (No time, so health is undefined.)')
check('F3', f3_ok, 'Euclidean inertia scan as stated')

PAIRS3 = [(a, b) for a in range(3) for b in range(a, 3)]


def E3(a, b):
    M = zeros(3, 3)
    if a == b:
        M[a][a] = Fr(1)
    else:
        M[a][b] = Fr(1)
        M[b][a] = Fr(1)
    return M


EB3 = [E3(a, b) for (a, b) in PAIRS3]
G3 = [[trace(matmul(A, B)) - trace(A) * trace(B) for B in EB3] for A in EB3]
i3 = inertia(G3)
say('  F4 ADM supermetric on Sym^2 R^3 (lambda_3 = -1): inertia %s -> N_3 = S^4, Riemannian class (4,0), isometry '
    'so(5): not PS; G_-1/2 on V+ %s, on V- %s: no null directions' % (i3, ine_p, ine_m))
check('F4', i3 == (5, 1, 0) and ine_p == (6, 0, 0) and ine_m == (0, 4, 0), 'canonical split as stated')

f5_point = True
for (x, y), B in zip(POINTS, BASES):
    h = x + y
    gT = congr(B, QJ)
    gTi = inv(gT)
    Px = [[Fr(int(i == j)) - x[i] * x[j] for j in range(6)] for i in range(6)]
    Py = [[Fr(int(i == j)) - y[i] * y[j] for j in range(4)] for i in range(4)]
    for X, (i0, j0) in zip(P_GENS, P_LAB):
        LT = [[lie_Q(X, QJ, h, B[a], B[b])[0] for b in range(8)] for a in range(8)]
        norm2 = trace(matmul(matmul(gTi, LT), matmul(gTi, LT)))
        bm = zeros(6, 4)
        bm[i0][j0] = Fr(1)
        PbP = matmul(matmul(Px, bm), Py)
        nrm = sum((v * v for row in PbP for v in row), Fr(0))
        m = x[i0] * y[j0]
        f5_point &= (norm2 == 8 * nrm + 32 * m * m)


def avg_exact(bm):
    """<8|P_x b P_y|_F^2 + 32 m^2> by moments: <xx^T> = I/6, <yy^T> = I/4, <P_x> = (5/6)I, <P_y> = (3/4)I."""
    b2 = sum((v * v for row in bm for v in row), Fr(0))
    t1 = Fr(5, 6) * Fr(3, 4) * b2
    t2 = sum((bm[i][j] * bm[k][l] * (Fr(1, 6) if i == k else 0) * (Fr(1, 4) if j == l else 0)
              for i in range(6) for j in range(4) for k in range(6) for l in range(4)), Fr(0))
    return 8 * t1 + 32 * t2, b2


f5_avg = True
for (i0, j0) in P_LAB:
    bm = zeros(6, 4)
    bm[i0][j0] = Fr(1)
    av, b2 = avg_exact(bm)
    f5_avg &= (av == Fr(19, 3) * b2)
bgen = BRAND[0]
avg_gen, b2gen = avg_exact(bgen)
f5_avg &= (avg_gen == Fr(19, 3) * b2gen)
bnp = np.array([[float(v) for v in row] for row in bgen])
mvals = np.einsum('ni,ij,nj->n', xg, bnp, yg)
Pxb = bnp[None, :, :] - xg[:, :, None] * (xg @ bnp)[:, None, :]
PxbPy = Pxb - (Pxb @ yg[:, :, None]) * yg[:, None, :]
ptv = 8 * np.sum(PxbPy ** 2, axis=(1, 2)) + 32 * mvals ** 2
mc_ratio = float(np.mean(ptv) / float(b2gen))
f5_mc = abs(mc_ratio / (19 / 3) - 1) < 2e-2
say('  F5(b) pointwise |L g_J|^2 = 8|P_x b P_y|^2 + 32 m^2 at all points and basis boosts: %s' % f5_point)
say('  F5(b) exact average = (19/3)|b|_F^2 for the 24 basis boosts and a random b: %s; MC ratio %.4f (19/3 = %.4f)'
    % (f5_avg, mc_ratio, 19 / 3))
say('  F5(b) recorded: rho-boost |b|_F^2 = %s' % ', '.join('%s: %s' % (k, v['b2']) for k, v in rho_rec.items()
                                                             if 'b2' in v))
check('F5', RES.get('KS5e', False) and f5_point and f5_avg and f5_mc,
      '(a) = KS5(e); (b) 19/3 exact by moments, pointwise identity exact, MC within 2e-2')
say('  F5(c) reading (declared, not computed), a dilemma: (1) compensated by the off-diagonal modes, an x-dependent '
    'majorant is a 12D diffeomorphism, unobservable; (2) pinned point by point, it is the Stueckelberg mode of the KK '
    'vectors along xi, gradient energy ~ Mbar^2 x (b): generically order-one aether couplings, excluded by |c1+c3| <~ '
    '1e-15 unless tuned (combination not computed); a pinning coupling acting on dg charges the graviton')

# F6: Pati-Salam-invariant fluxes
from itertools import combinations, permutations
from math import factorial

T_ISO = []
for (i, j) in combinations(range(5), 2):
    A = zeros(8, 8)
    A[j][i] = Fr(1)
    A[i][j] = Fr(-1)
    T_ISO.append(A)
for (i, j) in combinations(range(5, 8), 2):
    A = zeros(8, 8)
    A[j][i] = Fr(1)
    A[i][j] = Fr(-1)
    T_ISO.append(A)


def perm_sign(seq):
    s = 1
    seq = list(seq)
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                s = -s
    return s


def wedge_action(A, k):
    subs = list(combinations(range(8), k))
    idx = {S: n for n, S in enumerate(subs)}
    M = zeros(len(subs), len(subs))
    for col, S in enumerate(subs):
        for pos, i in enumerate(S):
            for j in range(8):
                a = A[j][i]
                if a == 0:
                    continue
                newS = list(S)
                newS[pos] = j
                if len(set(newS)) < k:
                    continue
                M[idx[tuple(sorted(newS))]][col] += perm_sign(newS) * a
    return M


inv_deg = {}
for k in range(9):
    ncol = len(list(combinations(range(8), k)))
    rows = []
    if k > 0:
        for A in T_ISO:
            rows.extend(wedge_action(A, k))
    inv_deg[k] = len(nullspace(rows, ncol)) if rows else ncol
say('  F6(a) dimensions of so(5)+so(3)-invariant k-forms on T, k = 0..8: %s' % inv_deg)
f6a = inv_deg == {0: 1, 1: 0, 2: 0, 3: 1, 4: 0, 5: 1, 6: 0, 7: 0, 8: 1}


def contractions(p, hdiag, q):
    det = Fr(1)
    for v in hdiag:
        det *= v
    ad = abs(det)
    F2 = Fr(0)
    FF = [Fr(0)] * p
    for perm in permutations(range(p)):
        w = Fr(1)
        for i in perm:
            w /= hdiag[i]
        F2 += q * q * ad * w
        w1 = Fr(1)
        for i in perm[1:]:
            w1 /= hdiag[i]
        FF[perm[0]] += q * q * ad * w1
    return F2, FF, det


f6b_contr = True
for p, base_d in ((5, [Fr(2), Fr(3, 2), Fr(5), Fr(1, 3), Fr(7)]), (3, [Fr(1, 2), Fr(4), Fr(9, 5)])):
    for sg_ in (1, -1):
        hd = [sg_ * v for v in base_d]
        q = Fr(3, 7)
        F2, FF, det = contractions(p, hd, q)
        sd = sgn(det)
        f6b_contr &= (F2 == factorial(p) * q * q * sd)
        f6b_contr &= all(FF[m] == factorial(p - 1) * q * q * sd * hd[m] for m in range(p))
D = 12
q5, q3 = Fr(3, 2), Fr(2, 5)
f6b_sol = True
sol_rec = []
for (al, be) in ((1, 1), (-1, 1), (1, -1), (-1, -1)):
    sg5, sg3 = al ** 5, be ** 3
    F2_5 = factorial(5) * q5 * q5 * sg5
    F2_3 = factorial(3) * q3 * q3 * sg3
    Lam = q5 * q5 * sg5 + q3 * q3 * sg3 / 2
    R5sq, R3sq = 8 / (q5 * q5), 4 / (q3 * q3)
    trace_term = (-(Fr(4) * F2_5) / (2 * factorial(5) * (D - 2)) - (Fr(2) * F2_3) / (2 * factorial(3) * (D - 2))
                  + 2 * Lam / (D - 2))
    eqX = trace_term == 0
    eq5 = Fr(4) / (al * R5sq) == Fr(1, 2 * factorial(4)) * factorial(4) * q5 * q5 * sg5 + trace_term
    eq3 = Fr(2) / (be * R3sq) == Fr(1, 2 * factorial(2)) * factorial(2) * q3 * q3 * sg3 + trace_term
    einstein_possible = (Fr(2 * be, al) > 0)
    f6b_sol &= eqX and eq5 and eq3 and (einstein_possible == (al * be > 0))
    sol_rec.append({'alpha': al, 'beta': be, 'Lambda': str(Lam), 'R5^2': str(R5sq), 'R3^2': str(R3sq),
                    'flatX': eqX, 'S5': eq5, 'S3': eq3, 'Einstein_internal_possible': einstein_possible})
    say('  F6(b) blocks (alpha, beta) = (%+d, %+d) [mostly plus; -1 = timelike]: option (i) Lambda = %s, R5^2 = %s, '
        'R3^2 = %s: flat X %s, S5 %s, S3 %s; Einstein internal metric (options ii, iii) possible: %s'
        % (al, be, Lam, R5sq, R3sq, eqX, eq5, eq3, einstein_possible))
say('  F6(b) contraction identities F^2 = p! q^2 sgn(det h), F_m..F_n.. = (p-1)! q^2 sgn(det h) h_mn (p = 3, 5; both '
    'signs): %s' % f6b_contr)
check('F6', f6a and f6b_contr and f6b_sol, '(a) invariant forms in degrees 0, 3, 5, 8 only; (b) option (i) solves the '
      'block equations with flat X for all four sign pairs; options (ii), (iii) impossible for opposite-sign blocks')
say('  F6(c) [derived, not machine-checked]: the admixed form omega_K has n-2 legs on K\'s own sphere (3 or 1, odd), so '
    'its norm flips with g(K,K): the ghost block stays a ghost; F8\'s omega_K carries sgn det g_int = -1: no '
    'PS-invariant flux cures the ghost block')
say('  F6(d): Bachas-Estes applies to these p-form backgrounds (P-S2), so KS6(a) is the spin-2 spectrum on-shell')
REC['KS7'] = {'signatures': {k: list(v) for k, v in sigs.items()}, 'G3_inertia': i3, 'F5_mc_ratio': mc_ratio,
              'F6_invariant_degrees': inv_deg, 'F6_solutions': sol_rec}

# ================================================================ decision
say('')
say('=' * 100)
controls = ['KS0', 'KS1a', 'KS2c', 'KS3ctrl', 'KS4ctrl', 'KS6b', 'F1ctrl']
s_items = ['KS1b', 'KS2a', 'KS2b', 'KS3', 'KS4', 'KS5a', 'KS5b', 'KS5e', 'KS6a', 'F1', 'F2', 'F3', 'F4', 'F5', 'F6']
inv_fail = [c for c in controls if not RES.get(c, False)]
exit_d = any(ks4[c]['ghost'] == [] and all(t[1] == 0 for t in ks6[c]['counts']) for c in (1, -1))
s_fail = [c for c in s_items if not RES.get(c, False)]
if inv_fail:
    verdict = 'INVALID'
elif exit_d:
    verdict = 'EXIT D'
elif not s_fail:
    verdict = 'EXIT S'
else:
    verdict = 'EXIT X'
TITLES = {'INVALID': 'INVALID: a control failed',
          'EXIT D': 'DERIVED: the natural structure gives healthy Pati-Salam gauge fields',
          'EXIT S': "SEPARATED. On N's natural conformal class the Pati-Salam Kaluza-Klein reduction is unhealthy: the "
                    "gauge fields of one sphere factor are ghosts (SU(4) at c = +1, SU(2)_L x SU(2)_R at c = -1), and "
                    "the spin-2 operator is ultrahyperbolic, with a tower unbounded below. Healthy Pati-Salam gauge "
                    "fields need a Riemannian Pati-Salam-invariant metric on N, which is neither in G's class nor "
                    "Lorentz-invariant (pure-metric and Pati-Salam-invariant-flux reductions; F6)",
          'EXIT X': 'FAILS AS STATED'}
say('controls failing: %s' % (inv_fail or 'none'))
say('EXIT S items failing: %s' % (s_fail or 'none'))
say('recorded-only items: KS6c %s' % ('PASS' if RES.get('KS6c') else 'FAIL'))
say('VERDICT: %s. %s' % (verdict, TITLES[verdict]))
REC['results'] = RES
REC['verdict'] = verdict
REC['runtime_s'] = round(time.time() - T_START, 1)
say('runtime %.1f s' % REC['runtime_s'])
with open(os.path.join(OUTDIR, 'ks_check_run%d.json' % RUN), 'w', encoding='utf-8', newline='\n') as fh:
    json.dump(fs(REC), fh, indent=1, default=str)
LOG.close()
