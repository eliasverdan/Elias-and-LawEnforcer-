"""Twist counts of SU(4) irreps under the order-3 holonomy classes (vacuum-bit loop, iteration 2). Exact.

DN's interpolation identity R1, t(W_B) = (3/4) t(D), holds for some SU(4) content and fails for other content. For an
element g of order 3, the number of twisted components is t(g) = dim R - dim R^g, with dim R^g = (dim R + 2 Re chi(g))/3.
Characters are Schur polynomials from the Jacobi-Trudi formula in complete homogeneous symmetric polynomials, which
need no division and so work at repeated eigenvalues. Classes (DN §1.1): A = (1,1,1,1), B = W_B = (w,w,w,1),
C = (1,1,w,wbar), D = (w,w,wbar,wbar), w = exp(2 pi i/3).

The question for the sector route under strict K2. For bosons (twisting raises the one-loop energy) content helps W_B
against the A-D segment only if t(B) < (3/4) t(D). For fermions it helps only if t(B) > (3/4) t(D). Under strict K2
only odd-quadrality SU(4) content can be fermionic, since c = exp(3 pi i (B-L)) acts as (-1)^quadrality.
"""
import itertools
import sympy as sp

w = sp.exp(2 * sp.pi * sp.I / 3)
CLASSES = {"A": [1, 1, 1, 1], "B": [w, w, w, 1], "C": [1, 1, w, sp.conjugate(w)], "D": [w, w, sp.conjugate(w), sp.conjugate(w)]}
checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))


def h(k, x):
    if k < 0:
        return 0
    if k == 0:
        return 1
    return sum(sp.prod([x[i] for i in combo]) for combo in itertools.combinations_with_replacement(range(len(x)), k))


def schur(lam, x):
    n = len(lam)
    M = sp.Matrix(n, n, lambda i, j: h(lam[i] - i + j, x))
    return sp.nsimplify(sp.simplify(sp.expand(M.det())))


def dynkin_to_partition(a):
    a1, a2, a3 = a
    return [a1 + a2 + a3, a2 + a3, a3]


def info(a):
    lam = dynkin_to_partition(a)
    dim = int(schur(lam, [1, 1, 1, 1]))
    t = {}
    for name, g in CLASSES.items():
        chi = sp.expand(schur(lam, g))
        re = sp.simplify(sp.re(sp.expand_complex(chi)))
        inv = sp.simplify((dim + 2 * re) / 3)
        assert inv.is_Integer, (a, name, inv)
        t[name] = int(dim - inv)
    quad = (a[0] + 2 * a[1] + 3 * a[2]) % 4
    return dim, t, quad


reps = {"4": (1, 0, 0), "6": (0, 1, 0), "10": (2, 0, 0), "15": (1, 0, 1), "20'": (0, 2, 0), "20": (1, 1, 0),
        "20''": (3, 0, 0), "36": (2, 0, 1), "45": (2, 1, 0), "50": (0, 3, 0), "60": (1, 2, 0), "64": (1, 1, 1),
        "70": (3, 0, 1), "84": (2, 0, 2)}
print(" rep  dim  quad   t(A) t(B) t(C) t(D)   t(B)/t(D)   R1?   strict-K2 statistics   helps W_B?")
rows = {}
for name, a in reps.items():
    dim, t, quad = info(a)
    ratio = sp.Rational(t["B"], t["D"]) if t["D"] != 0 else None
    r1 = (t["B"] * 4 == 3 * t["D"])
    stat = "fermion" if quad % 2 == 1 else "boson"
    if r1:
        helps = "no (R1 holds)"
    elif stat == "boson":
        helps = "yes" if 4 * t["B"] < 3 * t["D"] else "no (hurts)"
    else:
        helps = "yes" if 4 * t["B"] > 3 * t["D"] else "no (hurts)"
    rows[name] = (dim, t, quad, r1, stat, helps)
    print(f" {name:>4} {dim:4d}   {quad}    {t['A']:4} {t['B']:4} {t['C']:4} {t['D']:4}   {str(ratio):>9}   "
          f"{'yes' if r1 else 'NO ':>3}   {stat:>8}               {helps}")

check("K1 controls: R1 holds for 4, 15 (DN §3.1) and fails for 6 (6:2), 10 (9:6) (DN)",
      rows["4"][3] and rows["15"][3] and rows["6"][1]["B"] == 6 and rows["6"][1]["D"] == 2
      and rows["10"][1]["B"] == 9 and rows["10"][1]["D"] == 6)
check("K2 the referee's counts: 20' has t(B) = 12, t(C) = 14, t(D) = 10",
      rows["20'"][1]["B"] == 12 and rows["20'"][1]["C"] == 14 and rows["20'"][1]["D"] == 10)
check("K3 every even-quadrality (bosonic) R1-violator listed hurts W_B (bosons can't open the window)",
      all(r[5].startswith("no") for r in rows.values() if r[4] == "boson" and not r[3]))
helpers = [n for n, r in rows.items() if r[5] == "yes"]
print("content that would help W_B against the A-D segment:", helpers)
check("K4 some odd-quadrality (fermionic) content violates R1 in the helpful direction (the 36 among them)",
      "36" in helpers and all(rows[n][4] == "fermion" for n in helpers))

print(f"\n{sum(checks)}/{len(checks)} checks passed")
