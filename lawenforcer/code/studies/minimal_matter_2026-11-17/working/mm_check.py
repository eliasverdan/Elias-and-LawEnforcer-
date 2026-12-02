"""Is the 16 the minimal chiral anomaly-free matter of the Pati-Salam group in its geometric global form? (17 Nov 2026)
Exploratory, not pre-registered.

Group: G_PS = (SU(4) x SU(2)_L x SU(2)_R) / <(-1,-1,-1)>, the image of Spin(6) x Spin(4) in Spin(6,4).
Matter: left-handed Weyl fermions in a multiset of irreducible representations (R4; jL, jR).
  allowed in G_PS      : (-1)^quadrality(R4) * (-1)^(2jL) * (-1)^(2jR) = +1
  anomaly-free         : sum of cubic SU(4) anomaly coefficients = 0; Witten: for each SU(2), the number of
                         multiplets with odd 2T(j) (j = 1/2 mod 2), weighted by the other dimensions, is even
  chiral               : no invariant mass term: no irrep together with its conjugate, and no real irrep
                         (a pseudoreal irrep allows a mass term only in even multiplicity)
Enumerates all multisets of total dimension <= DMAX and lists the chiral anomaly-free ones, for the global form
G_PS and, for comparison, for the simply connected group.
Run: py -3.11 mm_check.py > mm_check_output.txt
"""
import itertools
from fractions import Fraction as Fr
from collections import Counter

def su4_dim(a, b, c):
    return (a + 1) * (b + 1) * (c + 1) * (a + b + 2) * (b + c + 2) * (a + b + c + 3) // 12

def su4_anomaly(a, b, c):
    """cubic anomaly coefficient, normalised to A(4) = 1 (standard formula for SU(4) Dynkin labels)"""
    p, q, r = a + 1, b + 1, c + 1
    d = su4_dim(a, b, c)
    # A(R) = dim * (a - c) * (a + 2b + c + 4) * (2a + 2b ... ) ; use the general SU(N) cubic Casimir formula for N = 4
    # via weights: A(R) = sum over weights of the cubic invariant; computed by brute force below instead
    return None

def su4_weights(a, b, c):
    """weights of the SU(4) irrep (a,b,c) in the orthogonal basis (partition picture), by Freudenthal-free brute
    force: build the irrep as the top component of tensor products is overkill; use the Weyl character via
    semistandard Young tableaux of shape (a+b+c, b+c, c)."""
    shape = (a + b + c, b + c, c)
    rows = [r for r in shape if r > 0]
    tabs = []
    def fill(pos, tab):
        if pos == sum(rows):
            tabs.append([row[:] for row in tab]); return
        # locate cell
        k = pos; r = 0
        while k >= rows[r]:
            k -= rows[r]; r += 1
        for v in range(1, 5):
            if k > 0 and tab[r][k - 1] > v:
                continue
            if r > 0 and tab[r - 1][k] >= v:
                continue
            tab[r][k] = v
            fill(pos + 1, tab)
            tab[r][k] = 0
    fill(0, [[0] * r for r in rows])
    ws = []
    for t in tabs:
        cnt = [0, 0, 0, 0]
        for row in t:
            for v in row:
                cnt[v - 1] += 1
        ws.append(tuple(cnt))
    return ws

def su4_data(a, b, c):
    ws = su4_weights(a, b, c)
    n = a + 2 * b + 3 * c                     # number of boxes mod 4 = quadrality
    # traceless diagonal generator T = diag(1,1,1,-3)/..., cubic anomaly ~ sum_w (w.T)^3 with T = diag(1,-1,0,0):
    # use two independent Cartan directions and the symmetric invariant d: A = sum (h1(w))^3 for h1 = diag(1,1,-1,-1)?
    # d-symbol vanishes for some directions; use Y = diag(1,1,1,-3): sum_w (Y.w)^3, normalised by the value on the 4.
    def cub(w):
        tot = sum(w)
        y = [1, 1, 1, -3]
        return sum(yi * (wi - Fr(tot, 4)) * 4 for yi, wi in zip(y, w)) ** 3
    A = sum(cub(w) for w in ws)
    A4 = sum(cub(w) for w in su4_weights(1, 0, 0))
    return len(ws), Fr(A, A4), n % 4

SU4 = {}
for a, b, c in itertools.product(range(4), repeat=3):
    d = su4_dim(a, b, c)
    if d <= 20:
        dim, A, quad = su4_data(a, b, c)
        assert dim == d
        SU4[(a, b, c)] = (d, A, quad)
names = {(0,0,0): '1', (1,0,0): '4', (0,0,1): '4b', (0,1,0): '6', (2,0,0): '10', (0,0,2): '10b', (1,0,1): '15',
         (0,2,0): "20'", (1,1,0): '20', (0,1,1): '20b', (3,0,0): "20''", (0,0,3): "20''b"}
print("SU(4) irreps of dimension <= 20: name, dim, anomaly (A(4) = 1), quadrality")
for k, v in sorted(SU4.items(), key=lambda kv: kv[1][0]):
    print(f"   {names.get(k, str(k)):6s} {v[0]:3d} {str(v[1]):>4s} {v[2]}")

def conj(rep):
    (a, b, c), jl, jr = rep
    return ((c, b, a), jl, jr)

def is_real(rep):
    """self-conjugate with a symmetric invariant: SU(4) part real iff quadrality 0 or (quadrality 2 and self-conj: real),
    SU(2) spin j real iff integer; overall reality = product"""
    (a, b, c), jl, jr = rep
    if (a, b, c) != (c, b, a):
        return None                           # complex
    quad = SU4[(a, b, c)][2]
    sign = 1                                  # +1 real, -1 pseudoreal
    # self-conjugate SU(4) irreps are real (quadrality 0 or 2; e.g. 6, 15, 20' are real)
    for j in (jl, jr):
        if (2 * j) % 2 == 1:
            sign = -sign
    return sign

def irreps(dmax, global_form):
    out = []
    for k, (d, A, quad) in SU4.items():
        for jl2 in range(0, 5):
            for jr2 in range(0, 5):
                dim = d * (jl2 + 1) * (jr2 + 1)
                if dim > dmax:
                    continue
                if global_form and (quad + jl2 + jr2) % 2 != 0:      # (-1,-1,-1) must act trivially
                    continue
                out.append(((k, Fr(jl2, 2), Fr(jr2, 2)), dim))
    return out

def label(rep):
    k, jl, jr = rep
    return f"({names.get(k, str(k))},{int(2*jl+1)},{int(2*jr+1)})"

def ok(multi):
    cnt = Counter(multi)
    # chirality
    for rep, n in cnt.items():
        r = is_real(rep)
        if r is None:
            if conj(rep) in cnt:
                return False
        elif r == 1:
            return False
        elif n >= 2:
            return False
    # SU(4)^3
    if sum(SU4[rep[0]][1] * (2 * rep[1] + 1) * (2 * rep[2] + 1) for rep in multi) != 0:
        return False
    # Witten anomalies
    def odd(j):
        return int(2 * j) % 4 == 1
    wl = sum(SU4[rep[0]][0] * (2 * rep[2] + 1) for rep in multi if odd(rep[1]))
    wr = sum(SU4[rep[0]][0] * (2 * rep[1] + 1) for rep in multi if odd(rep[2]))
    return wl % 2 == 0 and wr % 2 == 0

def search(dmax, global_form):
    irr = irreps(dmax, global_form)
    found = []
    def rec(start, cur, dim):
        if cur and ok(cur):
            found.append((dim, tuple(cur)))
        for i in range(start, len(irr)):
            rep, d = irr[i]
            if dim + d <= dmax:
                rec(i, cur + [rep], dim + d)
    rec(0, [], 0)
    return sorted(found, key=lambda x: x[0])

for gf, title in [(True, "global form G_PS (the geometric one)"), (False, "simply connected SU(4) x SU(2) x SU(2)")]:
    res = search(24, gf)
    print(f"\nChiral anomaly-free multisets of total dimension <= 24, {title}: {len(res)} found")
    for dim, multi in res[:14]:
        print(f"   dim {dim:2d}: " + ' + '.join(label(r) for r in multi))
    if res:
        dmin = res[0][0]
        mins = [m for d, m in res if d == dmin]
        print(f"   minimal dimension {dmin}; {len(mins)} minimal solution(s)")
