"""TEST MM (17 Nov 2026). Protocol: ../PROTOCOL_MM.txt, frozen prefix sha256
3dc20cb798a196cd119a1b0a6f2adf51c675905636d1369f327a6b253d5bd422 (written before this file existed).

Part A  exact, weights in rational arithmetic, all (p,q) with 1 <= p+q <= 18.
Part B  numerical, explicit gamma matrices, all (p,q) with 1 <= p+q <= 12; independent of the branching rules.
Part C  exact, chiral anomaly-free matter of G_PS = (SU(4) x SU(2) x SU(2))/<(-1,-1,-1)> up to total dimension 32.
Run: py -3.11 mm_test.py > mm_test_output.txt
"""
import hashlib, itertools, pathlib, sys
from collections import Counter
from fractions import Fraction as Fr
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
FROZEN = "3dc20cb798a196cd119a1b0a6f2adf51c675905636d1369f327a6b253d5bd422"
b = (HERE.parent / 'PROTOCOL_MM.txt').read_bytes()
marker = b'-' * 80 + b' frozen above this line'
prefix_ok = hashlib.sha256(b[:b.index(marker)]).hexdigest() == FROZEN
print(f"protocol prefix matches the frozen hash: {prefix_ok}")
NA, NB, DC = 18, 12, 32
H = Fr(1, 2)

# ---------------------------------------------------------------------------------------------------- Part A
def half(mm, par):
    return [w for w in itertools.product((H, -H), repeat=mm) if sum(1 for x in w if x < 0) % 2 == par]

def full(mm):
    return list(itertools.product((H, -H), repeat=mm))

def constituents(p, q):
    """irreducible constituents of S under so(p) + so(q), as lists of weights (block p coordinates, then block q)"""
    def prod(A, B):
        return [a + c for a in A for c in B]
    if p % 2 == 0 and q % 2 == 0:
        cs = [prod(half(p // 2, 0), half(q // 2, 0)), prod(half(p // 2, 1), half(q // 2, 1))]
    elif p % 2 == 1 and q % 2 == 1:
        cs = [prod(full((p - 1) // 2), full((q - 1) // 2))]
    elif p % 2 == 0:
        cs = [prod(half(p // 2, 0), full((q - 1) // 2)), prod(half(p // 2, 1), full((q - 1) // 2))]
    else:
        cs = [prod(full((p - 1) // 2), half(q // 2, 0)), prod(full((p - 1) // 2), half(q // 2, 1))]
    return [c for c in cs if c]

def blocks(p, q):
    """(type, rank, offset) of the two blocks"""
    out = []; off = 0
    for n in (p, q):
        r = n // 2
        out.append(('D' if n % 2 == 0 else 'B', r, off)); off += r
    return out

def canon(w, blk):
    """dominant representative of the Weyl orbit of w under the Weyl group of so(p) + so(q)"""
    out = []
    for typ, r, off in blk:
        part = list(w[off:off + r])
        a = sorted((abs(x) for x in part), reverse=True)
        if typ == 'D' and r >= 1 and sum(1 for x in part if x < 0) % 2 == 1:
            a[-1] = -a[-1]
        out += a
    return tuple(out)

def exact(p, q):
    blk = blocks(p, q)
    cs = constituents(p, q)
    doms = []
    for c in cs:
        orbit = {canon(w, blk) for w in c}
        assert len(orbit) == 1, "constituent is not a single Weyl orbit"
        doms.append(orbit.pop())
    duals = [canon(tuple(-x for x in c[0]), blk) for c in cs]
    chiral = not any(d in doms for d in duals)
    W = [w for c in cs for w in c]
    r = len(W[0])
    lin = all(sum(w[i] for w in W) == 0 for i in range(r))
    cub = all(sum(w[i] * w[j] * w[k] for w in W) == 0
              for i in range(r) for j in range(i, r) for k in range(j, r))
    idx = []
    for (typ, rk, off), n in zip(blk, (p, q)):
        if n == 3:
            idx.append(('so3', 2 * sum(w[off] ** 2 for w in W)))
        if n == 4:
            idx.append(('su2+', 2 * sum(((w[off] + w[off + 1]) / 2) ** 2 for w in W)))
            idx.append(('su2-', 2 * sum(((w[off] - w[off + 1]) / 2) ** 2 for w in W)))
        if n == 5:
            idx.append(('sp2', sum(w[off] ** 2 for w in W)))
    assert all(v.denominator == 1 for _, v in idx)
    witten = all(int(v) % 2 == 0 for _, v in idx)
    return dict(dim=len(W), chiral=chiral, local=lin and cub, witten=witten, idx=[(n, int(v)) for n, v in idx])

def theorem(p, q):
    return p % 2 == 0 and q % 2 == 0 and (p + q) % 4 == 2 and p + q >= 10

def realisable(p, q):
    out = []
    for a in range(0, q // 4 + 1):
        bb = q - 4 * a
        c = p - 6 * a - 3 * bb
        if c >= 0:
            out.append((a, bb, c))
    return out

print(f"\nPART A (exact), 1 <= N <= {NA}")
A = {}; t_ok = True
for n in range(1, NA + 1):
    row = []
    for q in range(0, n + 1):
        p = n - q
        A[(p, q)] = e = exact(p, q)
        e['pass'] = e['chiral'] and e['local'] and e['witten']
        if e['pass'] != theorem(p, q):
            t_ok = False
            print(f"   (T) FAILS at ({p},{q}): computed {e['pass']}, theorem {theorem(p, q)}")
        expect_dim = 2 ** (n // 2 - 1) if n % 2 == 0 else 2 ** ((n - 1) // 2)
        assert e['dim'] == expect_dim, (p, q, e['dim'])
        if e['pass']:
            row.append(f"({p},{q})")
    fails = Counter()
    for q in range(0, n + 1):
        e = A[(n - q, q)]
        if not e['pass']:
            fails['not chiral' if not e['chiral'] else 'local anomaly' if not e['local'] else 'Witten'] += 1
    print(f"   N = {n:2d}: pass: {', '.join(row) if row else 'none':60s} first failing condition of the rest: {dict(fails)}")
print(f"   (T) holds for every (p,q) with N <= {NA}: {t_ok}")
print("   passing AND realisable as (gravitons, Maxwell fields, scalars):")
for (p, q), e in A.items():
    if e['pass'] and realisable(p, q):
        print(f"      ({p},{q}): {realisable(p, q)}")
print("   detail for rank 6 and rank 10 (chiral, local, Witten, indices):")
for (p, q), e in A.items():
    if p + q in (6, 10):
        print(f"      ({p},{q}): {e['chiral']!s:5s} {e['local']!s:5s} {e['witten']!s:5s} {e['idx']}")

# ---------------------------------------------------------------------------------------------------- Part B
rng = np.random.default_rng(20261120)
PAULI = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]

def gammas_even(n):
    mm = n // 2; G = []
    for kk in range(mm):
        for a in (0, 1):
            mats = [PAULI[2]] * kk + [PAULI[a]] + [np.eye(2, dtype=complex)] * (mm - kk - 1)
            M = mats[0]
            for x in mats[1:]:
                M = np.kron(M, x)
            G.append(M)
    chi = np.eye(2 ** mm, dtype=complex)
    for g in G:
        chi = chi @ g
    if mm:
        chi = chi / np.sqrt((chi @ chi)[0, 0])
    return G, chi

def numeric(p, q):
    n = p + q
    if n % 2 == 0:
        G, chi = gammas_even(n)
        w, U = np.linalg.eigh((chi + chi.conj().T) / 2)
        assert np.allclose(chi, chi.conj().T)
        P = U[:, np.isclose(w, 1)]
    else:
        G, chi = gammas_even(n - 1)
        G = G + [chi]
        P = np.eye(chi.shape[0], dtype=complex)
    for i in range(p, n):
        G[i] = 1j * G[i]
    d = P.shape[1]
    gens = {}
    for (i, j) in itertools.combinations(range(n), 2):
        if (i < p) == (j < p):
            gens[(i, j)] = P.conj().T @ (0.5 * G[i] @ G[j]) @ P
    glist = list(gens.values())
    if not glist:
        return dict(dim=d, chiral=False, local=True, witten=True, idx=[])
    rand = lambda: sum(c * g for c, g in zip(rng.normal(size=len(glist)), glist))
    basis = np.zeros((d * d, d, d), complex)
    for a in range(d):
        for c in range(d):
            basis[a * d + c, a, c] = 1
    AtA = np.zeros((d * d, d * d), complex)
    for _ in range(3):
        X = rand()
        R = (np.einsum('ba,nbc->nac', X, basis) + np.einsum('nab,bc->nac', basis, X)).reshape(d * d, -1).T
        AtA += R.conj().T @ R
    ev = np.linalg.eigvalsh(AtA)
    chiral = int((ev < 1e-9 * max(1.0, ev.max())).sum()) == 0
    w1 = w3 = 0.0
    for _ in range(6):
        X = rand()
        w1 = max(w1, abs(np.trace(X))); w3 = max(w3, abs(np.trace(X @ X @ X)))
    idx = []
    for size, off in ((p, 0), (q, p)):
        if size == 3:
            J = gens[(off, off + 1)]; idx.append(('so3', int(round(np.trace(J @ J).real / -0.5))))
        if size == 4:
            for sgn, nm in ((1, 'su2+'), (-1, 'su2-')):
                J = gens[(off, off + 1)] + sgn * gens[(off + 2, off + 3)]
                idx.append((nm, int(round(np.trace(J @ J).real / -2.0))))
        if size == 5:
            J = gens[(off, off + 1)]; idx.append(('sp2', int(round(np.trace(J @ J).real / -1.0))))
    return dict(dim=d, chiral=chiral, local=w1 < 1e-8 and w3 < 1e-8, witten=all(v % 2 == 0 for _, v in idx), idx=idx)

print(f"\nPART B (numerical), 1 <= N <= {NB}; comparison with Part A")
agree = True; ncomp = 0
for n in range(1, NB + 1):
    for q in range(0, n + 1):
        p = n - q
        nb = numeric(p, q); ea = A[(p, q)]; ncomp += 1
        same = (nb['dim'] == ea['dim'] and nb['chiral'] == ea['chiral'] and nb['local'] == ea['local']
                and nb['witten'] == ea['witten'] and sorted(v for _, v in nb['idx']) == sorted(v for _, v in ea['idx']))
        if not same:
            agree = False
            print(f"   DISAGREE at ({p},{q}): A {ea}   B {nb}")
print(f"   signatures compared: {ncomp}; Parts A and B agree on dimension, (X1), (X2), (X3) and the indices: {agree}")

# ---------------------------------------------------------------------------------------------------- Part C
def su4_dim(a, b_, c):
    return (a + 1) * (b_ + 1) * (c + 1) * (a + b_ + 2) * (b_ + c + 2) * (a + b_ + c + 3) // 12

def su4_weights(a, b_, c):
    rows = [r for r in (a + b_ + c, b_ + c, c) if r > 0]
    tabs = []
    def fill(pos, tab):
        if pos == sum(rows):
            cnt = [0, 0, 0, 0]
            for row in tab:
                for v in row:
                    cnt[v - 1] += 1
            tabs.append(tuple(cnt)); return
        k = pos; r = 0
        while k >= rows[r]:
            k -= rows[r]; r += 1
        for v in range(1, 5):
            if k > 0 and tab[r][k - 1] > v:
                continue
            if r > 0 and tab[r - 1][k] >= v:
                continue
            tab[r][k] = v; fill(pos + 1, tab); tab[r][k] = 0
    fill(0, [[0] * r for r in rows])
    return tabs

def cubic(ws):
    """sum over weights of (Y.w)^3 for Y = diag(1,1,1,-3) and, as a second direction, diag(1,-1,0,0)+diag(0,0,2,-2)/1"""
    out = []
    for y in ([1, 1, 1, -3], [3, -1, -1, -1], [1, 1, -3, 1]):
        out.append(sum(sum(Fr(yi) * (wi - Fr(sum(w), 4)) for yi, wi in zip(y, w)) ** 3 for w in ws))
    return out

SU4 = {}
c4 = cubic(su4_weights(1, 0, 0))
for a, b_, c in itertools.product(range(6), repeat=3):
    d = su4_dim(a, b_, c)
    if d <= DC:
        ws = su4_weights(a, b_, c)
        assert len(ws) == d
        cs = cubic(ws)
        ratios = {x / y for x, y in zip(cs, c4)}
        assert len(ratios) == 1, "cubic anomaly is not direction independent"
        SU4[(a, b_, c)] = (d, ratios.pop(), (a + 2 * b_ + 3 * c) % 4)
NAMES = {(0,0,0): '1', (1,0,0): '4', (0,0,1): '4b', (0,1,0): '6', (2,0,0): '10', (0,0,2): '10b', (1,0,1): '15',
         (0,2,0): "20'", (1,1,0): '20', (0,1,1): '20b', (3,0,0): "20''", (0,0,3): "20''b"}
print(f"\nPART C (exact). SU(4) irreducibles of dimension <= {DC}: name, dim, anomaly (A(4) = 1), quadrality")
for k, v in sorted(SU4.items(), key=lambda kv: (kv[1][0], kv[0])):
    print(f"   {NAMES.get(k, str(k)):6s} {v[0]:3d} {str(v[1]):>4s} {v[2]}")

def conj(rep):
    (a, b_, c), jl, jr = rep
    return ((c, b_, a), jl, jr)

def reality(rep):
    """None complex, +1 real, -1 pseudoreal (self-conjugate SU(4) irreducibles are real)"""
    (a, b_, c), jl, jr = rep
    if a != c:
        return None
    return -1 if (jl + jr) % 2 == 1 else 1          # jl, jr are twice the spins

def irreps(dmax, global_form):
    out = []
    for k, (d, An, quad) in SU4.items():
        for jl in range(0, dmax):
            for jr in range(0, dmax):
                dim = d * (jl + 1) * (jr + 1)
                if dim > dmax:
                    break
                if global_form and (quad + jl + jr) % 2:
                    continue
                rep = (k, jl, jr)
                if reality(rep) == 1:
                    continue                        # a real irreducible always has a mass term
                out.append((rep, dim))
    return sorted(out, key=lambda x: (x[1], x[0]))

def anomaly_free(multi):
    if sum(SU4[r[0]][1] * (r[1] + 1) * (r[2] + 1) for r in multi) != 0:
        return False
    wl = sum(SU4[r[0]][0] * (r[2] + 1) for r in multi if r[1] % 4 == 1)
    wr = sum(SU4[r[0]][0] * (r[1] + 1) for r in multi if r[2] % 4 == 1)
    return wl % 2 == 0 and wr % 2 == 0

def search(dmax, global_form):
    irr = irreps(dmax, global_form); found = []
    def rec(start, cur, dim):
        if cur and anomaly_free(cur):
            found.append((dim, tuple(cur)))
        for i in range(start, len(irr)):
            rep, d = irr[i]
            if dim + d > dmax:
                break
            if conj(rep) != rep and conj(rep) in cur:
                continue                            # an irreducible with its conjugate: mass term
            if reality(rep) == -1 and rep in cur:
                continue                            # a pseudoreal irreducible twice: mass term
            rec(i, cur + [rep], dim + d)
    rec(0, [], 0)
    return sorted(found, key=lambda x: (x[0], x[1])), irr

def label(rep):
    k, jl, jr = rep
    return f"({NAMES.get(k, str(k))},{jl + 1},{jr + 1})"

def show(multi):
    cnt = Counter(multi)
    return ' + '.join((f"{n} " if n > 1 else '') + label(r) for r, n in sorted(cnt.items(), key=lambda x: label(x[0])))

res, irr = search(DC, True)
print(f"   G_PS: candidate irreducibles (allowed, not real): {len(irr)}; any pseudoreal among them: "
      f"{any(reality(r) == -1 for r, _ in irr)}")
print(f"   G_PS, total dimension <= {DC}: {len(res)} chiral anomaly-free multisets")
for dim, multi in res:
    print(f"      dim {dim:2d}: {show(multi)}")
SIXTEEN = {frozenset(Counter([((1,0,0),1,0), ((0,0,1),0,1)]).items()), frozenset(Counter([((0,0,1),1,0), ((1,0,0),0,1)]).items())}
below = [m for d, m in res if d <= 31]
c1 = len(below) == 2 and {frozenset(Counter(m).items()) for m in below} == SIXTEEN
print(f"   (C1) exactly the 16 and its conjugate for total dimension <= 31: {c1}")
res_sc, irr_sc = search(24, False)
print(f"   simply connected group, total dimension <= 24: {len(res_sc)} multisets; smallest dimension "
      f"{res_sc[0][0] if res_sc else None}: {', '.join(show(m) for d, m in res_sc if d == res_sc[0][0])}")

# ---------------------------------------------------------------------------------------------------- verdict
print("\nVERDICT")
if not prefix_ok:
    print("   protocol prefix does not match the frozen hash: nothing is concluded")
elif not agree:
    print("   MM-INCONSISTENT")
elif t_ok and c1:
    print("   MM-HOLDS")
else:
    print(f"   MM-FAILS: (T) {'holds' if t_ok else 'fails'}; (C1) {'holds' if c1 else 'fails'}")
