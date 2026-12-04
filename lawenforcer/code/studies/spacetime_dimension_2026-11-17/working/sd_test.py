"""TEST SD (17 Nov 2026). Protocol: ../PROTOCOL_SD.txt, frozen prefix sha256
e3cf2efc60ba6b12e5b495ee1fa1cc3b9efd4281956893b33e0194c827392f22 (written before this file existed).
Run: py -3.11 sd_test.py > sd_test_output.txt
"""
import hashlib, itertools, math, pathlib, random
from fractions import Fraction as Fr
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
FROZEN = "e3cf2efc60ba6b12e5b495ee1fa1cc3b9efd4281956893b33e0194c827392f22"
b = (HERE.parent / 'PROTOCOL_SD.txt').read_bytes()
marker = b'-' * 80 + b' frozen above this line'
print("protocol prefix matches the frozen hash:", hashlib.sha256(b[:b.index(marker)]).hexdigest() == FROZEN)
random.seed(20261121)
DMAX = 24
ok = {}

# ------------------------------------------------------------------------------------------------ Part A
print("\nPART A: inertia of G on Sym^2 R^(1,D-1), and the identity (D2)")
def mink(D):
    m = np.eye(D, dtype=np.int64); m[0, 0] = -1
    return m

def G2(h1, h2, m, lam2=-1):
    """2 G(h1,h2) with 2 lambda = lam2, integers"""
    a = m @ h1; c = m @ h2
    return 2 * int(np.trace(a @ c)) + lam2 * int(np.trace(a)) * int(np.trace(c))

d1 = True
for D in range(2, 10):
    m = mink(D)
    basis = []
    for i in range(D):
        for j in range(i, D):
            e = np.zeros((D, D), dtype=np.int64); e[i, j] = 1; e[j, i] = 1
            basis.append(e)
    gram = np.array([[G2(x, y, m) for y in basis] for x in basis], dtype=float) / 2
    ev = np.linalg.eigvalsh(gram)
    tol = 1e-9 * max(abs(ev))
    sig = (int((ev > tol).sum()), int((ev < -tol).sum()), int((abs(ev) <= tol).sum()))
    expect = (D * (D - 1) // 2, D, 0) if D >= 3 else (1, 1, 1)
    d1 &= sig == expect
    print(f"   D = {D}: (positive, negative, null) = {sig}   expected {expect}   {'ok' if sig == expect else 'MISMATCH'}")
ok['D1'] = d1

d2 = True; control_fails = 0; trials = 0
for D in range(3, 10):
    m = mink(D)
    for _ in range(5):
        k, xi, ze = (np.array([random.randint(-9, 9) for _ in range(D)], dtype=np.int64) for _ in range(3))
        a = np.outer(k, xi) + np.outer(xi, k); c = np.outer(k, ze) + np.outer(ze, k)
        rhs2 = 4 * int(k @ m @ k) * int(xi @ m @ ze)
        d2 &= G2(a, c, m, -1) == rhs2
        trials += 1
        control_fails += G2(a, c, m, 0) != rhs2
print(f"   (D2) at lambda = -1/2: holds in all {trials} trials: {d2};  control lambda = 0: fails in {control_fails} of {trials}")
ok['D2'] = d2 and control_fails > 0

# ------------------------------------------------------------------------------------------------ Part B
print(f"\nPART B: transfer reading, (T) of Test MM on (D(D-1)/2, D), 2 <= D <= {DMAX}")
def theorem(p, q):
    return p % 2 == 0 and q % 2 == 0 and (p + q) % 4 == 2 and p + q >= 10

def sig_of(D):
    return (D * (D - 1) // 2, D) if D >= 3 else (1, 1)

def signs(r, par=None):
    out = [w for w in itertools.product((1, -1), repeat=r)]
    if par is not None:
        out = [w for w in out if sum(1 for x in w if x < 0) % 2 == par]
    return out

def constituents(p, q):
    """weights doubled, block p coordinates then block q"""
    def prod(A, B):
        return [a + c for a in A for c in B]
    if p % 2 == 0 and q % 2 == 0:
        cs = [prod(signs(p // 2, 0), signs(q // 2, 0)), prod(signs(p // 2, 1), signs(q // 2, 1))]
    elif p % 2 == 1 and q % 2 == 1:
        cs = [prod(signs((p - 1) // 2), signs((q - 1) // 2))]
    elif p % 2 == 0:
        cs = [prod(signs(p // 2, 0), signs((q - 1) // 2)), prod(signs(p // 2, 1), signs((q - 1) // 2))]
    else:
        cs = [prod(signs((p - 1) // 2), signs(q // 2, 0)), prod(signs((p - 1) // 2), signs(q // 2, 1))]
    return [c for c in cs if c]

def canon(w, blk):
    out = []
    for typ, r, off in blk:
        part = list(w[off:off + r])
        a = sorted((abs(x) for x in part), reverse=True)
        if typ == 'D' and r >= 1 and sum(1 for x in part if x < 0) % 2 == 1:
            a[-1] = -a[-1]
        out += a
    return tuple(out)

def direct(p, q):
    """(X1)-(X3) of Test MM from the weights"""
    blk = []; off = 0
    for n in (p, q):
        blk.append(('D' if n % 2 == 0 else 'B', n // 2, off)); off += n // 2
    cs = constituents(p, q)
    doms = [canon(c[0], blk) for c in cs]
    for c, d in zip(cs, doms):
        assert all(canon(w, blk) == d for w in c[:: max(1, len(c) // 257)])
    duals = [canon(tuple(-x for x in c[0]), blk) for c in cs]
    chiral = not any(d in doms for d in duals)
    W = np.array([w for c in cs for w in c], dtype=np.int64)
    r = W.shape[1]
    lin = not W.sum(0).any()
    cub = all(not ((W[:, i, None] * W).T @ W).any() for i in range(r))
    idx = []
    for (typ, rk, o), n in zip(blk, (p, q)):
        if n == 3:
            idx.append(2 * int((W[:, o] ** 2).sum()))                       # doubled weights: /4
        if n == 4:
            idx.append(2 * int(((W[:, o] + W[:, o + 1]) ** 2).sum()) // 4)
            idx.append(2 * int(((W[:, o] - W[:, o + 1]) ** 2).sum()) // 4)
        if n == 5:
            idx.append(int((W[:, o] ** 2).sum()))
    idx = [v // 4 for v in idx]
    witten = all(v % 2 == 0 for v in idx)
    return chiral and lin and cub and witten, (chiral, lin and cub, witten), W

transfer = []; consistent = True; WEIGHTS = {}
for D in range(2, DMAX + 1):
    p, q = sig_of(D)
    t = theorem(p, q)
    extra = ''
    if D <= 8:
        dp, parts, W = direct(p, q)
        WEIGHTS[D] = W
        consistent &= dp == t
        extra = f"   direct (chiral, local, Witten) = {parts}  -> {dp}  {'agrees' if dp == t else 'DISAGREES'}"
    if t:
        transfer.append(D)
    print(f"   D = {D:2d}: ({p},{q}) rank {p + q:3d}  (T): {t!s:5s}{extra}")
print(f"   transfer passes: {transfer}")
ok['D3'] = transfer == [D for D in range(2, DMAX + 1) if D % 8 == 4]
ok['B-consistent'] = consistent

# ------------------------------------------------------------------------------------------------ Part C
print(f"\nPART C: native reading, 2 <= D <= {DMAX}")
def rpoint(r, lo=2, hi=19):
    pts = []
    while len(pts) < r:
        x = Fr(random.randint(lo, hi), random.randint(lo, hi))
        if x != 1:
            pts.append(x)
    return pts

def block_chars(n, xs):
    """characters of the spinor constituents of so(n) at torus point xs: list of (label, value)"""
    c = Fr(1); s = Fr(1)
    for x in xs:
        c *= x + 1 / x; s *= x - 1 / x
    if n % 2 == 1:
        return [('s', c)]
    return [('+', (c + s) / 2), ('-', (c - s) / 2)]

def cons_chars(p, q, xs):
    xp, xq = xs[:p // 2], xs[p // 2:]
    A, B = block_chars(p, xp), block_chars(q, xq)
    if p % 2 == 0 and q % 2 == 0:
        return [A[0][1] * B[0][1], A[1][1] * B[1][1]]
    return [a[1] * bb[1] for a in A for bb in B]

def duality(p, q):
    """for each constituent, the index of the constituent its dual is isomorphic to, or None"""
    r = p // 2 + q // 2
    pts = [rpoint(r) for _ in range(3)]
    vals = [cons_chars(p, q, x) for x in pts]
    dvals = [cons_chars(p, q, [1 / y for y in x]) for x in pts]
    n = len(vals[0]); out = []
    for i in range(n):
        match = [j for j in range(n) if all(dvals[t][i] == vals[t][j] for t in range(3))]
        out.append(match[0] if match else None)
    return out

def series_mul(a, bb, dmax):
    out = [Fr(0)] * (dmax + 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(bb[:dmax + 1 - i]):
                out[i + j] += x * y
    return out

def traces(p, q, dmax, h):
    """Tr_S (h)^d for d = 0..dmax, exact, from the character series"""
    r = p // 2 + q // 2
    C = [Fr(1)] + [Fr(0)] * dmax; S = [Fr(1)] + [Fr(0)] * dmax
    for hi in h[:r]:
        ch = [Fr(0)] * (dmax + 1); sh = [Fr(0)] * (dmax + 1)
        for j in range(dmax + 1):
            term = 2 * (hi / 2) ** j / math.factorial(j)
            (ch if j % 2 == 0 else sh)[j] = term
        C = series_mul(C, ch, dmax); S = series_mul(S, sh, dmax)
    if p % 2 == 0 and q % 2 == 0:
        ser = [(x + y) / 2 for x, y in zip(C, S)]
    else:
        ser = C
    return [ser[d] * math.factorial(d) for d in range(dmax + 1)]

def gammas(D):
    s1 = np.array([[0, 1], [1, 0]], dtype=complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex)
    k = D // 2; out = []
    for j in range(k):
        for s in (s1, s2):
            mats = [s3] * j + [s] + [np.eye(2, dtype=complex)] * (k - j - 1)
            g = mats[0]
            for x in mats[1:]:
                g = np.kron(g, x)
            out.append(g)
    return out

def c_symmetry(D):
    """symmetry of the Spin(D)-invariant bilinear form on one half-spin module: 'sym', 'antisym' or 'pairs' """
    g = gammas(D)
    C = np.eye(2 ** (D // 2), dtype=complex)
    for x in g[1::2]:
        C = C @ x
    for a in range(D - 1):                                   # adjacent rotations generate so(D)
        gen = g[a] @ g[a + 1]
        assert np.abs(gen.T @ C + C @ gen).max() < 1e-9
    chi = np.eye(2 ** (D // 2), dtype=complex)
    for x in g:
        chi = chi @ x
    chi = chi * (-1j) ** (D // 2)
    assert np.abs(chi @ chi - np.eye(len(chi))).max() < 1e-9
    P = (np.eye(len(chi)) + chi) / 2
    M = P.T @ C @ P
    if np.abs(M).max() < 1e-9:
        return 'pairs'
    if np.abs(M - M.T).max() < 1e-9:
        return 'sym'
    assert np.abs(M + M.T).max() < 1e-9
    return 'antisym'

CSYM = {}
for D in range(2, 17, 2):
    CSYM[D] = c_symmetry(D)
PATTERN = {0: 'sym', 2: 'pairs', 4: 'antisym', 6: 'pairs'}
print("   symmetry of C on one half-spin module, computed for even D <= 16:", CSYM)
ok['C-pattern'] = all(CSYM[D] == PATTERN[D % 8] for D in CSYM)
print("   agrees with the mod 8 pattern (sym, pairs, antisym, pairs):", ok['C-pattern'])

def half_type(n):
    return {0: 'real', 4: 'pseudoreal'}.get(n % 8, 'complex')

def native(p, q, D, verbose=False):
    """returns (strong, weak, reasons)"""
    reasons = []
    if D % 2:
        return False, False, ['odd D: no chirality']
    dual = duality(p, q)
    complex_ = all(x is None for x in dual)
    dmax = D // 2 + 1
    ds = list(range(dmax, -1, -2))
    pts = [rpoint(p // 2 + q // 2, 1, 9) for _ in range(3)]
    tr = [traces(p, q, dmax, h) for h in pts]
    bad = [d for d in ds if any(t[d] != 0 for t in tr)]
    y2 = not bad
    if bad:
        reasons.append(f"anomaly at degree {bad}")
    if not complex_:
        reasons.append("S not complex")
    # weak: is there a mass term?
    cs = PATTERN[D % 8]
    if complex_ or cs == 'pairs':
        mass = False
    elif p % 2 or q % 2:
        mass = None                                           # not needed: such cases fail elsewhere or are reported
    else:
        selfdual = all(dual[i] == i for i in range(len(dual)))
        if not selfdual:
            mass = True                                       # A + A*: forms of both symmetries exist
        else:
            tp, tq = half_type(p), half_type(q)
            typ = 'real' if tp == tq else 'pseudoreal'
            mass = (typ == 'pseudoreal') if cs == 'sym' else (typ == 'real')
            reasons.append(f"constituents {typ}, C {cs}")
    weak = (mass is False) and y2
    return complex_ and y2, weak, reasons

strong = []; weak = []; y2_cross = True
for D in range(2, DMAX + 1):
    p, q = sig_of(D)
    s, w, why = native(p, q, D)
    if D % 2 == 0 and D <= 8:                                 # cross-check of the trace series against the weights
        W = WEIGHTS[D]; dmax = D // 2 + 1
        h = [random.randint(1, 9) for _ in range(W.shape[1])]
        ser = traces(p, q, dmax, [Fr(x) for x in h])
        v = W @ np.array(h, dtype=np.int64)
        for d in range(dmax + 1):
            y2_cross &= Fr(int((v.astype(object) ** d).sum()), 2 ** d) == ser[d]
    if s: strong.append(D)
    if w: weak.append(D)
    print(f"   D = {D:2d}: ({p},{q})  strong: {s!s:5s} weak: {w!s:5s}  {'; '.join(why)}")
print(f"   native-strong passes: {strong}\n   native-weak passes:   {weak}")
print(f"   trace series agrees with the weights for even D <= 8: {y2_cross}")
ok['D4'] = strong == [D for D in range(2, DMAX + 1) if D % 8 == 4]
ok['D5'] = weak == [D for D in range(2, DMAX + 1) if D % 8 == 4 or D % 16 == 0]
ok['C-consistent'] = y2_cross
ok['D6'] = (min(transfer) == min(strong) == min(weak) == 4
            and [D for D in range(2, 200) if D * (D + 1) // 2 == 10] == [4])

# ------------------------------------------------------------------------------------------------ Part D
print("\nPART D (exploratory, not predicted): native-strong with spectators, and single p-forms")
rows = []
for D in range(2, DMAX + 1):
    for c in range(0, 13):
        if native(D * (D - 1) // 2 + c, D, D)[0]:
            rows.append((D, c))
print("   graviton + c scalars, (D, c) passing with 0 <= c <= 12:")
for D in sorted({r[0] for r in rows}):
    print(f"      D = {D:2d}: c = {[c for d, c in rows if d == D]}")
pf = []
for D in range(2, DMAX + 1):
    for pp in range(1, D // 2 + 1):
        P_, Q_ = math.comb(D - 1, pp), math.comb(D - 1, pp - 1)
        if P_ // 2 + Q_ // 2 > 40:                            # exact rational characters get too large: use the rule
            res = D % 4 == 0 and P_ % 2 == 0 and Q_ % 2 == 0 and (P_ + Q_) % 4 == 2
            how = 'rule'
        else:
            res = native(P_, Q_, D)[0]; how = 'computed'
        if res:
            pf.append((D, pp, (P_, Q_), how))
print(f"   single p-form passing: {pf if pf else 'none'}")

# ------------------------------------------------------------------------------------------------ verdict
print("\nCHECKS:", ok)
if not (ok['B-consistent'] and ok['C-consistent']):
    print("VERDICT: SD-INCONSISTENT")
elif all(ok.values()):
    print("VERDICT: SD-HOLDS")
else:
    print("VERDICT: SD-FAILS:", [k for k, v in ok.items() if not v])
