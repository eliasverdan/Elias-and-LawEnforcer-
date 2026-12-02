# r3_enumerate.py - referee re-enumeration for N3. Own code: counting by dynamic programming over conjugate pairs
# (no explicit multiset generation for the counts); explicit lists only at total dimension <= 48.
# Conditions. Irreducible (R,m,n) of SU(4)xSU(2)xSU(2); allowed in G_PS: quadrality + (m-1) + (n-1) even.
# chiral: no self-conjugate irreducible, no irreducible together with its conjugate.
# SU(4)^3: sum k m n A(R) = 0. Witten L: sum k dimR n T(m) even; Witten R likewise.
# Scan 1 (c = -1): quadrality odd on every piece. Scan 2 (MM-type): all allowed.
# EXPECTED BEFORE RUNNING: scan 1: 2, 16, 90, 268, 1034, 4478, 11534, 36900 at 16,...,128 and nothing at other
# dimensions; scan 2 up to 64: 2@16, 16@32, 48@42, 90@48, 96@58, 6@60, 268@64 (authors' numbers; by hand I get
# 2, 16 at 16, 32). Orbits at 32 under conjugation and L<->R: 5 (4 without the doubled 16).
import sys
from collections import defaultdict
from ref_lib import su4_data, quad, dim_weyl, T_su2

DMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 128


def su4_irreps(maxdim):
    out = []
    L = 0
    while dim_weyl((L, 0, 0)) <= maxdim:
        L += 1
    for a in range(L + 1):
        for b in range(L + 1):
            for c in range(L + 1):
                if dim_weyl((a, b, c)) <= maxdim:
                    out.append((a, b, c))
    return out


def conj(ir):
    (a, b, c), m, n = ir
    return ((c, b, a), m, n)


def swapLR(ir):
    d, m, n = ir
    return (d, n, m)


def candidates(cminus):
    irs = []
    for dyn in su4_irreps(DMAX):
        dim = dim_weyl(dyn)
        q = quad(dyn)
        if cminus and q % 2 == 0:
            continue
        if dyn == dyn[::-1]:
            continue                      # self-conjugate: real, not chiral
        for m in range(1, DMAX // dim + 1):
            for n in range(1, DMAX // (dim * m) + 1):
                if (q + m - 1 + n - 1) % 2 == 0:
                    irs.append((dyn, m, n))
    return irs


def props(ir):
    dyn, m, n = ir
    dim, l, A = su4_data(dyn)
    return dim * m * n, A * m * n, (dim * n * T_su2(m)) % 2, (dim * m * T_su2(n)) % 2


def count(cminus):
    irs = candidates(cminus)
    pairs = []
    seen = set()
    for ir in irs:
        if ir in seen:
            continue
        seen.add(ir)
        seen.add(conj(ir))
        pairs.append(ir)
    state = defaultdict(int)
    state[(0, 0, 0, 0)] = 1
    for ir in pairs:
        d, A, wl, wr = props(ir)
        new = defaultdict(int)
        for (D, a, x, y), cnt in state.items():
            new[(D, a, x, y)] += cnt
            k = 1
            while D + k * d <= DMAX:
                for s in (1, -1):         # k copies of ir (s = 1) or of its conjugate (s = -1)
                    new[(D + k * d, a + s * k * A, (x + k * wl) % 2, (y + k * wr) % 2)] += cnt
                k += 1
        state = new
    res = defaultdict(int)
    resW = defaultdict(int)
    for (D, a, x, y), cnt in state.items():
        if D > 0 and a == 0:
            resW[D] += cnt
            if x == 0 and y == 0:
                res[D] += cnt
    return len(irs), res, resW


def explicit(cminus, dmax):
    irs = sorted(c for c in candidates(cminus) if props(c)[0] <= dmax)
    out = []

    def rec(i, D, a, x, y, cur):
        if D > 0 and a == 0 and x == 0 and y == 0:
            out.append((D, tuple(cur)))
        for j in range(i, len(irs)):
            ir = irs[j]
            d, A, wl, wr = props(ir)
            if D + d > dmax:
                continue
            if conj(ir) in cur:
                continue
            rec(j, D + d, a + A, (x + wl) % 2, (y + wr) % 2, cur + [ir])
    rec(0, 0, 0, 0, 0, [])
    return out


NAMES = {(1, 0, 0): '4', (0, 0, 1): '4b', (0, 1, 0): '6', (2, 0, 0): '10', (0, 0, 2): '10b', (1, 0, 1): '15',
         (1, 1, 0): '20', (0, 1, 1): '20b', (3, 0, 0): "20''", (0, 0, 3): "20''b", (0, 2, 0): "20'"}


def nm(ir):
    return f'({NAMES.get(ir[0], ir[0])},{ir[1]},{ir[2]})'


for cminus, label in ((True, 'SCAN 1: c = -1 on every piece'), (False, 'SCAN 2: all allowed (MM-type)')):
    nc, res, resW = count(cminus)
    print(label, f'- candidate irreducibles of dimension <= {DMAX}: {nc}')
    print('  total dim : sets (chiral, SU(4)^3 = 0, Witten L and R) [same without the Witten conditions]')
    for D in sorted(resW):
        print(f'   {D:4d} : {res[D]} [{resW[D]}]')
    if cminus:
        bad = [D for D in resW if D % 16]
        print('  totals not divisible by 16:', bad)
        print('  Witten conditions remove anything in scan 1:', any(res[D] != resW[D] for D in resW))

ex = explicit(True, 48)
by = defaultdict(list)
for D, s in ex:
    by[D].append(s)
print('EXPLICIT, c = -1, <= 48:', {D: len(v) for D, v in sorted(by.items())})
for D in (16, 32, 48):
    sets = [tuple(sorted(s)) for s in by[D]]
    S = set(sets)
    orbits = []
    seen = set()
    for s in sets:
        if s in seen:
            continue
        orb = set()
        for f in (lambda t: t, lambda t: tuple(sorted(map(conj, t))), lambda t: tuple(sorted(map(swapLR, t))),
                  lambda t: tuple(sorted(conj(swapLR(x)) for x in t))):
            orb.add(f(s))
        assert orb <= S
        seen |= orb
        orbits.append((s, len(orb)))
    print(f' dim {D}: {len(sets)} sets, {len(orbits)} orbits')
    if D <= 32:
        for s, k in orbits:
            print('    ', ' + '.join(nm(x) for x in s), f' x{k}')
# c = +1 content of scan-2 sets at 42 (explicit)
ex2 = explicit(False, 48)
by2 = defaultdict(list)
for D, s in ex2:
    by2[D].append(s)
print('EXPLICIT, all allowed, <= 48:', {D: len(v) for D, v in sorted(by2.items())})
for D in sorted(by2):
    npl = sum(1 for s in by2[D] if any(quad(x[0]) % 2 == 0 for x in s))
    print(f'   dim {D}: sets containing a c = +1 piece: {npl}')
