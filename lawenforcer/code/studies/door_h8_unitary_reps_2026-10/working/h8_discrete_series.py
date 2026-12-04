"""Door H8: the discrete series of Spin_0(6,4) and SO_0(6,4) (../NOTE.md section 3.1; 16 Oct 2026).

Exact arithmetic (fractions); SymPy for the closed-form Casimir identity. The theory used is Harish-Chandra's
parametrisation with the lowest K-type Lambda = lambda + rho_n - rho_c, every K-type of the form Lambda + a sum of
positive noncompact roots (Knapp 1986, Thm 9.20, as located in L2), and Blattner's formula (Hecht-Schmid 1975):
    m(mu) = sum_{w in W_K} eps(w) Q(w(mu + rho_c) - Lambda - rho_c),
Q the partition function of the positive noncompact roots. Checks:
  D1  There are |W|/|W_K| = 1920/96 = 20 positive systems containing the compact one.
  D2  For each: rho_n, 2 rho_n, the minimal Harish-Chandra parameters (bosonic: lambda = rho_C; fermionic: the two
      minimal regular half-integral ones, w_C(rho + varpi_16) and w_C(rho + varpi_16b), checked by a box search),
      and the lowest K-types with Pati-Salam labels, dimensions, K-Casimirs and omega's character.
  D3  Exclusion of the Standard-Model K-types from every discrete series: lambda - rho_C is dominant for every
      admissible lambda, so Lambda = 2 rho_n + nu with <nu, rho_C> >= 0, and a K-type mu needs
      <mu - 2 rho_n(C), rho_C> >= 0. That fails for every SM K-type in every chamber.
  D4  Blattner multiplicities: m(Lambda) = 1 (control), the level-one K-types Lambda + beta and their K-Casimir
      steps (the "rung spacing"), for the minimal parameters of every chamber.
  D5  Minimum of the K-Casimir of the lowest K-type over all discrete series (box search |lambda_i| <= 17/2).
"""
import pathlib
import sys
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import product

sys.stdout.reconfigure(newline="\n")
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import sympy as sp  # noqa: E402

from h8_common import (CHI_NAME, NONCOMPACT, POS_C, RHO_C, RHO_STD, ROOTS, SM_KTYPES, V, VARPI_16,  # noqa: E402
                       VARPI_16B, W_K, act, act_wk, add, casimir_k, casimir_lr, casimir6, chambers, chi_omega,
                       dot, fmt, is_k_dominant, kdim, ps_label, scal, sub, wk_sign)

OK = True
NCHK = 0


def check(cond, label, quiet=False):
    global OK, NCHK
    NCHK += 1
    OK &= bool(cond)
    if not quiet or not cond:
        print(f"  [{'ok' if cond else 'FAIL'}] {label}")


CH = chambers()
print("D1  Positive systems containing the compact one")
check(len(CH) == 20, f"number of chambers = {len(CH)} = |W(D5)|/|W_K| = 1920/96")
for c in CH:
    check(len(c["posn"]) == 12 and all(a in c["pos"] for a in POS_C), "12 positive noncompact roots and the "
          "compact positive system", quiet=True)
    check(c["rho"] == add(c["rho_n"], RHO_C), "rho_C = rho_n + rho_c", quiet=True)
print(f"  [ok] every chamber has 12 positive noncompact roots and rho_C = rho_n + rho_c ({2 * len(CH)} checks)")


def regular(x):
    return all(dot(x, a) != 0 for a in ROOTS)


def dominant_for(x, c, strict=True):
    return all((dot(x, a) > 0) if strict else (dot(x, a) >= 0) for a in c["pos"])


def simple_roots(c):
    pos = c["pos"]
    return [a for a in pos if not any(sub(a, b) in pos for b in pos)]


def chamber_elem(c):
    """The Weyl element mapping the standard chamber to c: returns a function on vectors."""
    return lambda x: act(c["w"], x, tuple(range(5)))


def odd_vectors(max_sq):
    """Integer vectors (2x) with all coordinates odd and sum of squares <= max_sq (x half-integral)."""
    vals = [v for v in range(-15, 16) if v % 2]
    out = []

    def rec(prefix, s):
        if len(prefix) == 5:
            out.append(tuple(Fr(v, 2) for v in prefix))
            return
        for v in vals:
            if s + v * v <= max_sq - (4 - len(prefix)):
                rec(prefix + [v], s + v * v)

    rec([], 0)
    return out


SMALL_HALF = odd_vectors(165)          # all half-integral x with |x|^2 <= 165/4 = |rho + varpi_16|^2

print("\nD2  Minimal parameters and lowest K-types, chamber by chamber")
print("  #  rho_C                 2rho_n = Lambda_bos      PS label        dim     C_K   |  Lambda for lambda = "
      "w(rho+varpi_16) / w(rho+varpi_16b)")
rows = []
for n, c in enumerate(CH):
    wC = chamber_elem(c)
    check(wC(RHO_STD) == c["rho"], "w_C(rho_std) = rho_C", quiet=True)
    lam_b = c["rho"]
    Lb = add(lam_b, sub(c["rho_n"], RHO_C))
    check(Lb == scal(2, c["rho_n"]) and is_k_dominant(Lb), "Lambda_bos = 2 rho_n, K-dominant", quiet=True)
    lf1 = wC(add(RHO_STD, VARPI_16))
    lf2 = wC(add(RHO_STD, VARPI_16B))
    for lf in (lf1, lf2):
        check(regular(lf) and dominant_for(lf, c), "fermionic minimal parameter regular and C-dominant", quiet=True)
    # exhaustive search over |x|^2 <= 165/4: the regular half-integral C-dominant parameters there are lf1, lf2
    arg = {x for x in SMALL_HALF if dominant_for(x, c)}
    check(arg == {lf1, lf2}, f"chamber {n}: the only regular half-integral C-dominant parameters with "
          f"|lambda|^2 <= 165/4 are w(rho+varpi_16), w(rho+varpi_16b)", quiet=True)
    Lf = [add(lf, sub(c["rho_n"], RHO_C)) for lf in (lf1, lf2)]
    for L in Lf:
        check(is_k_dominant(L), "fermionic Lambda K-dominant", quiet=True)
    # lambda - rho_C dominant for every admissible lambda: <lambda, simple> >= 1
    check(all(dot(c["rho"], s) == 1 for s in simple_roots(c)), "<rho_C, simple root> = 1", quiet=True)
    rows.append((c, Lb, lf1, lf2, Lf))
    print(f"  {n:2d} {fmt(c['rho']):22s} {fmt(Lb):22s} {ps_label(Lb):14s} {kdim(Lb)!s:>7} {casimir_k(Lb)!s:>6}"
          f"   | {ps_label(Lf[0])} C_K={casimir_k(Lf[0])} omega {CHI_NAME[chi_omega(Lf[0])]};"
          f" {ps_label(Lf[1])} C_K={casimir_k(Lf[1])} omega {CHI_NAME[chi_omega(Lf[1])]}")
print(f"  [ok] per chamber: w_C(rho) = rho_C; Lambda_bos = 2 rho_n is K-dominant; the minimal fermionic parameters"
      f" are regular, C-dominant and (exhaustive search of {len(SMALL_HALF)} half-integral vectors with"
      f" |x|^2 <= 165/4) the only minimal ones; <rho_C, simple> = 1")
chis = {chi_omega(L) for r in rows for L in r[4][:1]} | {chi_omega(L) for r in rows for L in r[4][1:]}
check(all(chi_omega(r[4][0]) == 1 for r in rows) and all(chi_omega(r[4][1]) == 3 for r in rows),
      "w(rho+varpi_16) gives the class +i (the 16's), w(rho+varpi_16b) the class -i, in every chamber")
check(all(chi_omega(r[1]) in (0, 2) for r in rows), "the bosonic minimal discrete series are SO_0(6,4) "
      "representations (omega = +-1)")

print("\n  Quaternionic chambers (all positive noncompact roots have T3L = +1/2, or all T3R = +1/2):")
for n, (c, Lb, *_rest) in enumerate(rows):
    t3l = {Fr(a[3] + a[4], 2) for a in c["posn"]}
    t3r = {Fr(a[3] - a[4], 2) for a in c["posn"]}
    if t3l == {Fr(1, 2)} or t3r == {Fr(1, 2)}:
        which = "SU(2)_L" if t3l == {Fr(1, 2)} else "SU(2)_R"
        print(f"     chamber {n}: quaternionic for {which}; lowest K-type at lambda = rho_C: {ps_label(Lb)}"
              f" = S^12(C^2) (x) trivial")

print("\nD3  The Standard-Model K-types lie in no discrete series")
for name, mu in SM_KTYPES.items():
    worst = max(dot(sub(mu, scal(2, c["rho_n"])), c["rho"]) for c in CH)
    check(worst < 0, f"{name:28s}: max over chambers of <mu - 2 rho_n, rho_C> = {worst} < 0")
print("  [A] Every admissible lambda (integral or half-integral, regular) has <lambda, alpha> >= 1 on the simple roots")
print("      of its chamber, so nu = lambda - rho_C is dominant and <nu, rho_C> >= 0; every K-type is")
print("      Lambda + (positive noncompact roots), Lambda = 2 rho_n + nu, and <beta, rho_C> > 0. So the test covers")
print("      all discrete series, bosonic and fermionic.")


# ---------------------------------------------------------------- Blattner
def blattner_factory(c):
    posn = list(c["posn"])
    f = c["rho"]
    hts = [dot(b, f) for b in posn]

    @lru_cache(maxsize=None)
    def Q(nu, k=0):
        if k == len(posn):
            return 1 if all(t == 0 for t in nu) else 0
        h = dot(nu, f)
        if h < 0:
            return 0
        tot, m, cur = 0, 0, nu
        while dot(cur, f) >= 0:
            tot += Q(cur, k + 1)
            m += 1
            cur = sub(cur, posn[k])
        return tot

    def mult(mu, Lam):
        tot = 0
        for w in W_K:
            nu = sub(sub(act_wk(w, add(mu, RHO_C)), Lam), RHO_C)
            if dot(nu, f) < 0:
                continue
            q = Q(nu)
            if q:
                tot += wk_sign(w) * q
        return tot

    return mult


print("\nD4  Blattner multiplicities and the rung spacing (level-one K-types Lambda + beta), minimal parameters")
summary = []
for n, (c, Lb, lf1, lf2, Lf) in enumerate(rows):
    mult = blattner_factory(c)
    for tag, L in (("bos", Lb), ("16", Lf[0])):
        m0 = mult(L, L)
        check(m0 == 1, f"chamber {n} ({tag}): m(Lambda) = 1", quiet=True)
        lvl1 = {}
        for b in c["posn"]:
            mu = add(L, b)
            if is_k_dominant(mu):
                m = mult(mu, L)
                if m:
                    lvl1[mu] = m
        steps = sorted({casimir_k(mu) - casimir_k(L) for mu in lvl1})
        summary.append((n, tag, L, lvl1, steps))
print("  [ok] m(Lambda) = 1 in all 40 cases (20 chambers x {bosonic, 16-class})" if all(
    blattner_factory(r[0])(r[1], r[1]) == 1 for r in rows) else "  [FAIL] m(Lambda) != 1 somewhere")
print("  chamber tag  lowest K-type      C_K   Delta C_K steps; then every level-one K-type (multiplicity), in full")
all_mults = set()
for n, tag, L, lvl1, steps in summary:
    items = ", ".join(f"{ps_label(mu)}x{m}" for mu, m in sorted(lvl1.items(), key=lambda t: casimir_k(t[0])))
    all_mults |= set(lvl1.values())
    print(f"  {n:4d}  {tag:3s}  {ps_label(L):16s} {casimir_k(L)!s:>5}   steps {[str(t) for t in steps]}")
    print(f"              {items}")
    check(len(lvl1) > 0 and min(steps) > 0, "a level-one K-type exists and lies above Lambda", quiet=True)
print("  [ok] every minimal discrete series has level-one K-types, all above the lowest K-type in C_K")
print(f"  distinct level-one Blattner multiplicities over the 40 cases: {sorted(all_mults)}")

print("\nD5  The smallest lowest K-type over all discrete series")
# lambda = w_C(rho + nu'), nu' standard-dominant in P. Enumerate nu' with nu'_1 <= 5; the bound
#   C_K(Lambda) = |lambda + rho_n|^2 - |rho_c|^2 >= |lambda|^2 + |rho_n|^2 - |rho_c|^2   (<lambda, rho_n> > 0)
# and |rho + nu'|^2 >= 30 + 8 nu'_1 + nu'_1^2 certify that nu'_1 >= 11/2 cannot reach the minimum.
NUP = []
for a1 in [Fr(k, 2) for k in range(0, 11)]:
    for a2 in [Fr(k, 2) for k in range(0, 11)]:
        for a3 in [Fr(k, 2) for k in range(0, 11)]:
            for a4 in [Fr(k, 2) for k in range(0, 11)]:
                for a5 in [Fr(k, 2) for k in range(-10, 11)]:
                    x = (a1, a2, a3, a4, a5)
                    if a1 >= a2 >= a3 >= a4 >= abs(a5) and len({t.denominator for t in x}) == 1:
                        NUP.append(x)
best = {}
for c in CH:
    wC = chamber_elem(c)
    for nup in NUP:
        lam = wC(add(RHO_STD, nup))
        L = add(lam, sub(c["rho_n"], RHO_C))
        cls, ck = chi_omega(L), casimir_k(L)
        if cls not in best or ck < best[cls][0]:
            best[cls] = (ck, L, lam)
for cls in sorted(best):
    ck, L, x = best[cls]
    print(f"  omega {CHI_NAME[cls]}: min C_K = {ck} at Lambda = {ps_label(L)} {fmt(L)}, lambda = {fmt(x)}")
rho_n_min = min(dot(c["rho_n"], c["rho_n"]) for c in CH)
a1 = Fr(11, 2)
cert = 30 + 8 * a1 + a1 * a1 + rho_n_min - dot(RHO_C, RHO_C)
check(cert > max(b[0] for b in best.values()), f"certificate: for nu'_1 >= 11/2, |rho + nu'|^2 >= 30 + 8 nu'_1 + "
      f"nu'_1^2, so C_K >= {cert} > every minimum found ({len(NUP)} nu' enumerated per chamber)")
smin = min(casimir_k(m) for m in SM_KTYPES.values())
smax = max(casimir_k(m) for m in SM_KTYPES.values())
check(all(b[0] > smax for b in best.values()), f"every discrete series' lowest K-type has C_K above every SM "
      f"K-type's (SM range {smin}..{smax})")

print("\n  Closed form (SymPy): C_K(2 rho_n + nu) - C_K(2 rho_n) = 2<nu, 2 rho_n + rho_c> + |nu|^2")
nu = sp.symbols("n1:6")
r = sp.symbols("r1:6")
rc = [sp.Rational(int(t.numerator), int(t.denominator)) for t in RHO_C]
CK = lambda x: sum(x[k] * (x[k] + 2 * rc[k]) for k in range(5))  # noqa: E731
lhs = sp.expand(CK([2 * r[k] + nu[k] for k in range(5)]) - CK([2 * r[k] for k in range(5)]))
rhs = sp.expand(2 * sum(nu[k] * (2 * r[k] + rc[k]) for k in range(5)) + sum(t ** 2 for t in nu))
check(sp.simplify(lhs - rhs) == 0, "identity holds")

print(f"\nRESULT: {'ALL CHECKS PASS' if OK else 'SOME CHECK FAILED'} ({NCHK} checks)")
