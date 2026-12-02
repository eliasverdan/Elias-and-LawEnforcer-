"""Referee check of Part C, Test MM. Independent code.
SU(4) weights from the bialternant (Weyl character) formula with sympy, not from tableaux.
Enumeration by multiplicity vectors, not by the author's recursion.
Run: py -3.11 ref_ps.py > ref_ps_output.txt
"""
import itertools, sys
from fractions import Fraction as Fr
from collections import Counter
import sympy as sp

x = sp.symbols('x1:5')

def schur(lam):
    lam = list(lam) + [0] * (4 - len(lam))
    num = sp.Matrix(4, 4, lambda i, j: x[i] ** (lam[j] + 3 - j)).det()
    den = sp.Matrix(4, 4, lambda i, j: x[i] ** (3 - j)).det()
    return sp.Poly(sp.cancel(num / den), *x)

def data(a, b, c):
    lam = (a + b + c, b + c, c)
    P = schur(lam)
    ws = []
    for mon, coef in P.terms():
        ws += [mon] * int(coef)
    dim = len(ws)
    n = sum(lam)
    def cub(y):
        return sum(sum(Fr(yi) * (Fr(wi) - Fr(n, 4)) for yi, wi in zip(y, w)) ** 3 for w in ws)
    def quad(y):
        return sum(sum(Fr(yi) * (Fr(wi) - Fr(n, 4)) for yi, wi in zip(y, w)) ** 2 for w in ws)
    return dim, cub, quad, n % 4

def wdim(a, b, c):
    return (a + 1) * (b + 1) * (c + 1) * (a + b + 2) * (b + c + 2) * (a + b + c + 3) // 12

DMAX = 32
# completeness: dimension is increasing in each Dynkin label, so labels <= 6 suffice if dim(7,0,0), dim(0,7,0) > 32
assert wdim(4, 0, 0) > DMAX and wdim(0, 3, 0) > DMAX and wdim(2, 1, 0) > DMAX and wdim(2, 0, 1) > DMAX and wdim(1, 1, 1) > DMAX
SU4 = {}
Y1 = (1, 1, 1, -3); Y2 = (1, -1, 0, 0); Y3 = (2, 1, 0, -3)
f = data(1, 0, 0)
for lab in itertools.product(range(7), repeat=3):
    if wdim(*lab) <= DMAX:
        dim, cub, quad, nal = data(*lab)
        assert dim == wdim(*lab)
        A1 = cub(Y1) / f[1](Y1); A3 = cub(Y3) / f[1](Y3)
        assert A1 == A3 and cub(Y2) == 0          # Y2 is in an su(2): cubic vanishes
        SU4[lab] = (dim, A1, nal, quad(Y1) / f[2](Y1))
print("SU(4) irreducibles of dimension <= 32: Dynkin label, dim, anomaly (4 -> 1), quadrality, index (4 -> 1)")
for lab, v in sorted(SU4.items(), key=lambda kv: (kv[1][0], kv[0])):
    print("  ", lab, v[0], v[1], v[2], v[3])

def su2_index(n):            # n = dimension; index in units of the doublet's
    return Fr(n * (n * n - 1), 6)

def irreps(dmax, quotient):
    out = []
    for lab, (d, A, nal, _) in SU4.items():
        for nl in range(1, dmax // d + 1):
            for nr in range(1, dmax // (d * nl) + 1):
                if quotient and (nal + (nl - 1) + (nr - 1)) % 2:
                    continue
                selfconj = lab == lab[::-1]
                # SU(4) self-conjugate irreducibles are real (N = 4 = 0 mod 4); SU(2) irreducible of dimension n is
                # real for n odd, pseudoreal for n even
                reality = 0 if not selfconj else (1 if (nl + nr) % 2 == 0 else -1)
                out.append(dict(lab=lab, nl=nl, nr=nr, dim=d * nl * nr, A=A * nl * nr, reality=reality,
                                wl=(d * nr * su2_index(nl)), wr=(d * nl * su2_index(nr))))
    return sorted(out, key=lambda r: (r['dim'], r['lab'], r['nl'], r['nr']))

def name(r):
    nm = {(0,0,0): '1', (1,0,0): '4', (0,0,1): '4b', (0,1,0): '6', (2,0,0): '10', (0,0,2): '10b', (1,0,1): '15',
          (0,2,0): "20'", (1,1,0): '20', (0,1,1): '20b', (3,0,0): "20''", (0,0,3): "20''b"}[r['lab']]
    return f"({nm},{r['nl']},{r['nr']})"

def search(dmax, quotient, weak_chirality=True):
    irr = [r for r in irreps(dmax, quotient) if r['reality'] != 1]
    key = lambda r: (r['lab'], r['nl'], r['nr'])
    pos = {key(r): i for i, r in enumerate(irr)}
    found = []
    mult = [0] * len(irr)
    def rec(i, dim, A, wl, wr):
        if i == len(irr):
            if dim > 0 and A == 0 and wl % 2 == 0 and wr % 2 == 0:
                found.append((dim, tuple(mult)))
            return
        r = irr[i]
        m = 0
        while dim + m * r['dim'] <= dmax:
            ok = True
            if m > 0:
                cj = (r['lab'][::-1], r['nl'], r['nr'])
                if cj != key(r) and cj in pos and pos[cj] < i and mult[pos[cj]] > 0:
                    ok = False
                if r['reality'] == -1 and (m > 1 or not weak_chirality):
                    ok = False
            if ok:
                mult[i] = m
                rec(i + 1, dim + m * r['dim'], A + m * r['A'], wl + m * r['wl'], wr + m * r['wr'])
            m += 1
        mult[i] = 0
    rec(0, 0, 0, 0, 0)
    out = []
    for dim, mv in found:
        out.append((dim, ' + '.join((f"{m} " if m > 1 else '') + name(irr[i]) for i, m in sorted(
            ((i, m) for i, m in enumerate(mv) if m), key=lambda t: name(irr[t[0]])))))
    return sorted(out), irr

res, irr = search(32, True)
print(f"\nG_PS = (SU(4)xSU(2)xSU(2))/Z2, candidates (allowed, not real): {len(irr)}; pseudoreal among them: "
      f"{sum(1 for r in irr if r['reality'] == -1)}")
print("candidates:", ', '.join(name(r) for r in irr))
print(f"G_PS, total dimension <= 32: {len(res)} multisets")
for d, s in res:
    print(f"   dim {d}: {s}")
print("below 32:", [(d, s) for d, s in res if d < 32])

# compare with the author's output
auth = []
import pathlib, re
for line in (pathlib.Path(__file__).resolve().parent.parent / 'mm_test_output.txt').read_text().splitlines():
    m = re.match(r"\s+dim\s+(\d+): (.*)$", line)
    if m:
        auth.append((int(m.group(1)), m.group(2).strip()))
print("identical to the author's list of 18:", sorted(auth) == sorted(res), len(auth))

res_sc, irr_sc = search(24, False)
print(f"\nsimply connected, total dimension <= 24: {len(res_sc)} multisets (pseudoreal allowed once); smallest: "
      f"{[s for d, s in res_sc if d == res_sc[0][0]]} (dim {res_sc[0][0]})")
res_sc2, _ = search(24, False, weak_chirality=False)
print(f"simply connected, <= 24, pseudoreal irreducibles not allowed at all (the Part A reading): {len(res_sc2)}; smallest dim "
      f"{res_sc2[0][0]}: {[s for d, s in res_sc2 if d == res_sc2[0][0]]}")
# how many of the dimension-32 G_PS sets contain a spin-3/2 multiplet, and the new SU(2) anomaly count (isospin 4r+3/2)
n32 = [s for d, s in res if d == 32]
print(f"\ndimension-32 sets: {len(n32)}; with a 4-dimensional SU(2) multiplet: {sum(1 for s in n32 if ',4' in s)}")
