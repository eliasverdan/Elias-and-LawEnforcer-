"""Check H8T, steps 1-2 (13 Nov 2026): the index vectors of the good-range A_q(lambda) of Spin_0(6,4) that have the
infinitesimal character of the finite 16 (or of the 16bar).

Read-only import of ../../door_h8_unitary_reps_2026-10/working/h8_common.py (run with python -B so that no bytecode
is written into the source folder). Exact arithmetic (fractions / integers) throughout.

  A1  The 20 chambers C (positive systems containing Delta_c^+), the spin module's S+ - S-, and the 20 signed
      K-types of I(16) and of I(16bar) (as h8_dirac.py S2).
  A2  The 256 theta-stable parabolics q (root patterns of Delta_c^+-dominant H, as h8_candidates.py C5 and
      h8_aq_modules.py Q1), |W(l,t)^1| for each: by Weyl-group orders and by direct count of the chambers
      containing Delta(u). Distribution; which q reach 12.
  A3  For every proper q and every x in the W(D5)-orbit of rho + varpi_16 (1920 elements; likewise 16bar):
      lambda = x - rho_C must be a character of l (orthogonal to Delta(l), in P) in the good range
      (<lambda + rho_C, alpha> > 0 on Delta(u)). Exhaustive; no assumption on the form of lambda.
  A4  Index vector of each such tower. Rule derived in REPORT_H8T.txt section 2 from the generalised Blattner
      formula and Weyl's denominator formula for l:
          I(A_q(lambda)) = (-1)^{dim(u cap p)} sum_{C' contains Delta(u)} sgn_F(C') E_{gamma_F(C')},
      where gamma_F(C') = w_{C'}(rho + varpi_F) - rho_c and sgn_F(C') is the sign of that K-type in I(F), F = 16 or
      16bar. HERE THE RULE IS NOT ASSUMED: every coefficient is computed from the generalised Blattner formula,
          [E_gamma : X (x) (S+ - S-)] = sum_{w in W_K} eps(w) sum_sigma (S+ - S-)(sigma)
                                           p_{u cap p}( w^{-1}(gamma + rho_c) - sigma - mu_0 - rho_c ),
      on all 20 K-types gamma_F(C), and compared with the rule.
  A5  Duplicates (Prlic Prop 2.2 via L2 3d: A_q(lambda) = A_q'(lambda') iff lambda = lambda' and u cap p = u' cap p),
      the maps conj (x3 -> -x3), parity (x5 -> -x5) and their composition on the towers, and the output file
      h8t_towers.json for the minimisation script.
"""
import json
import math
import pathlib
import sys
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations, product

sys.dont_write_bytecode = True
sys.stdout.reconfigure(newline="\n")
HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE.parent.parent / "door_h8_unitary_reps_2026-10" / "working"
sys.path.insert(0, str(SRC))

from h8_common import (CHI_NAME, RHO_C, RHO_STD, ROOTS, V, VARPI_16, VARPI_16B, W_D5, W_K, act, act_wk, add,  # noqa: E402
                       casimir_k, chambers, chi_omega, dot, fmt, is_compact, is_k_dominant, is_weight, kdim, ps_label,
                       scal, sub, tensor_racah_speiser, wk_sign)

OK = True
NCHK = 0


def check(cond, label, quiet=False):
    global OK, NCHK
    NCHK += 1
    OK &= bool(cond)
    if not quiet or not cond:
        print(f"  [{'ok' if cond else 'FAIL'}] {label}", flush=True)


ALL5 = tuple(range(5))
ZERO = V(0, 0, 0, 0, 0)

# ------------------------------------------------------------------------------------------------ A1
print("A1  Chambers, S+ - S-, and the Dirac indices of the finite 16 and 16bar")
CH = chambers()
check(len(CH) == 20 and all(len(c["posn"]) == 12 for c in CH), "20 positive systems contain Delta_c^+, each with 12 "
      "positive noncompact roots")
C0 = CH[0]
posn0 = list(C0["posn"])
Splus, Sminus = {}, {}
for r in range(13):
    for A in combinations(range(12), r):
        w = C0["rho_n"]
        for k in A:
            w = sub(w, posn0[k])
        tgt = Splus if r % 2 == 0 else Sminus
        tgt[w] = tgt.get(w, 0) + 1
SmS = {w: Splus.get(w, 0) - Sminus.get(w, 0) for w in set(Splus) | set(Sminus)}
SmS = {w: m for w, m in SmS.items() if m}
print(f"     S+ - S- has {len(SmS)} weights with non-zero net multiplicity (of {len(set(Splus) | set(Sminus))})")


def parity(c):
    return len(set(c["posn"]) - set(posn0)) % 2


def w16_weights(bar):
    out = {}
    for signs in range(32):
        s = tuple(Fr(1, 2) if not (signs >> k) & 1 else Fr(-1, 2) for k in range(5))
        if sum(1 for t in s if t < 0) % 2 == (1 if bar else 0):
            out[s] = 1
    return out


FAM = {"16": [V(Fr(1, 2), Fr(1, 2), Fr(1, 2), Fr(1, 2), Fr(1, 2)), V(Fr(1, 2), Fr(1, 2), Fr(-1, 2), Fr(1, 2), Fr(-1, 2))],
       "16bar": [V(Fr(1, 2), Fr(1, 2), Fr(-1, 2), Fr(1, 2), Fr(1, 2)), V(Fr(1, 2), Fr(1, 2), Fr(1, 2), Fr(1, 2), Fr(-1, 2))]}
VARPI = {"16": VARPI_16, "16bar": VARPI_16B}
GAMMA, SGN, XDOM = {}, {}, {}
for F in ("16", "16bar"):
    DI = {}
    for mu in FAM[F]:
        for g, m in tensor_racah_speiser(mu, SmS).items():
            DI[g] = DI.get(g, 0) + m
    DI = {k: v for k, v in DI.items() if v}
    # x_C = the C-dominant element of the orbit W(rho + varpi_F); gamma_C = x_C - rho_c
    orbit = {act(w, add(RHO_STD, VARPI[F]), ALL5) for w in W_D5}
    check(len(orbit) == 1920, f"{F}: the W(D5)-orbit of rho + varpi has 1920 elements (regular)", quiet=True)
    xs = []
    for c in CH:
        cand = [x for x in orbit if all(dot(x, a) > 0 for a in c["pos"])]
        assert len(cand) == 1
        xs.append(cand[0])
    XDOM[F] = xs
    GAMMA[F] = [sub(x, RHO_C) for x in xs]
    expected = {GAMMA[F][i]: (1 if parity(c) == 0 else -1) for i, c in enumerate(CH)}
    check(DI == expected and len(DI) == 20, f"I({F}) = {F}|_K (x) (S+ - S-) = sum_C (-1)^par(C) E_(x_C - rho_c): 20 "
          f"K-types, each +-1, x_C the C-dominant conjugate of rho + varpi_{F} (reproduces h8_dirac.py S2)")
    SGN[F] = [(1 if parity(c) == 0 else -1) for c in CH]
    check({dot(x, x) for x in xs} == {Fr(165, 4)}, f"   all at |gamma + rho_c|^2 = 165/4", quiet=True)
    print(f"     the 20 signed K-types of I({F}) (chamber index, sign, K-type, highest weight, class, dim):")
    for i, c in enumerate(CH):
        g = GAMMA[F][i]
        print(f"       C{i:02d} {'+' if SGN[F][i] > 0 else '-'} {ps_label(g):16s} {fmt(g):28s} omega "
              f"{CHI_NAME[chi_omega(g)]}  dim {kdim(g)}")
    check(sum(SGN[F][i] * kdim(GAMMA[F][i]) for i in range(20)) == 0, f"   the signed dimensions of I({F}) add up to 0 "
          f"(dim S+ = dim S-)", quiet=True)
check(set(XDOM["16"]).isdisjoint(set(XDOM["16bar"])), "the two orbits are disjoint (rho + varpi_16 and rho + varpi_16bar "
      "are not W(D5)-conjugate)")
print(f"     signs by chamber: 16: {''.join('+' if s > 0 else '-' for s in SGN['16'])}   "
      f"({SGN['16'].count(1)} plus, {SGN['16'].count(-1)} minus)")

# ------------------------------------------------------------------------------------------------ A2
print("\nA2  The theta-stable parabolics and |W(l,t)^1|")
pats = {}
for h in product(range(-5, 6), repeat=5):
    if not (h[0] >= h[1] >= abs(h[2]) and h[3] >= abs(h[4])):
        continue
    Hh = V(*h)
    u = frozenset(a for a in ROOTS if dot(Hh, a) > 0)
    if u not in pats:
        pats[u] = Hh
check(len(pats) == 256, f"{len(pats)} root patterns (theta-stable q up to K-conjugacy), {len(pats) - 1} proper")


def comps(roots):
    roots = list(roots)
    out, seen = [], set()
    for r in roots:
        if r in seen:
            continue
        stack, cur = [r], []
        seen.add(r)
        while stack:
            x = stack.pop()
            cur.append(x)
            for y in roots:
                if y not in seen and dot(x, y) != 0:
                    seen.add(y)
                    stack.append(y)
        out.append(cur)
    return out


def comp_type(c):
    n = len(c)
    r = next(rr for rr in range(1, 6) if rr * (rr + 1) == n or (rr >= 3 and 2 * rr * (rr - 1) == n))
    if r * (r + 1) == n and not (r == 3 and any(add(a, b) == ZERO or False for a in c for b in c if False)):
        # A_3 = D_3 has 12 roots either way; name it by its real form below
        return "A", r
    return "D", r


def wg_order(roots):
    order = 1
    for c in comps(roots):
        t, r = comp_type(c)
        order *= math.factorial(r + 1) if t == "A" else 2 ** (r - 1) * math.factorial(r)
    return order


def real_form(c):
    n = len(c)
    nc = sum(1 for a in c if not is_compact(a))
    t, r = comp_type(c)
    # does the component contain a pair e_i - e_j, e_i + e_j (a D_2 inside it)? then it is of "so" shape
    so_shape = any(sub(a, b) != ZERO and [abs(t) for t in a] == [abs(t) for t in b] and a != scal(-1, b)
                   for a in c for b in c)
    if t == "D" or (r == 3 and so_shape):
        rk = r
        ab = [(a, rk - a) for a in range(rk, -1, -1) if 4 * a * (rk - a) == nc and a >= rk - a]
        a, b = ab[0]
        return f"so({2 * a},{2 * b})" if b else f"so({2 * a})"
    m = r + 1
    p, q = [(p, m - p) for p in range(m, -1, -1) if 2 * p * (m - p) == nc and p >= m - p][0]
    return f"su({p},{q})" if q else f"su({p})"


def l_type(l):
    cs = comps(l)
    ssr = sum(comp_type(c)[1] for c in cs)
    parts = sorted(real_form(c) for c in cs)
    if 5 - ssr:
        parts.append(f"u(1)^{5 - ssr}")
    return " + ".join(parts) if parts else "0", 5 - ssr


QS = []
for u, Hh in pats.items():
    l = [a for a in ROOTS if dot(Hh, a) == 0]
    lc = [a for a in l if is_compact(a)]
    up = [a for a in u if not is_compact(a)]
    chs = [i for i, c in enumerate(CH) if u <= c["pos"]]
    w1 = wg_order(l) // wg_order(lc)
    lt, zdim = l_type(l)
    QS.append({"H": Hh, "u": u, "l": l, "up": up, "chs": chs, "w1": w1, "ltype": lt, "zdim": zdim,
               "rho_u": scal(Fr(1, 2), tuple(sum(c) for c in zip(*u))) if u else ZERO,
               "2rup": tuple(sum(c) for c in zip(*up)) if up else ZERO,
               # l "of so shape": Delta(l) contains e_i - e_j and e_i + e_j for some pair i, j
               "has_pm": any(add(a, b) != ZERO and [abs(t) for t in a] == [abs(t) for t in b] and a != b
                             and sub(a, b) != ZERO and scal(-1, a) != b for a in l for b in l)})
QS.sort(key=lambda q: (-q["w1"], len(q["up"]), q["ltype"], tuple(-t for t in q["H"])))
for k, q in enumerate(QS):
    q["id"] = k
check(all(len(q["chs"]) == q["w1"] for q in QS), "|W(l,t)^1| = |W_l|/|W_(l cap k)| equals the number of chambers "
      "(positive systems containing Delta_c^+) that contain Delta(u), for every q")
sizes = {}
for q in QS:
    if q["u"]:
        sizes[q["w1"]] = sizes.get(q["w1"], 0) + 1
check(sizes == {1: 118, 2: 54, 3: 34, 4: 21, 6: 18, 8: 3, 10: 4, 12: 3}, f"distribution of |W(l,t)^1| over the 255 "
      f"proper q: {dict(sorted(sizes.items()))} (the record's C5 / R6 line; 3 of 255 reach 12)")
print("     the proper q with |W(l,t)^1| >= 8 (id, |W^1|, H, l_0, dim(u cap p), dim u, l contains a pair e_i -+ e_j):")
for q in QS:
    if q["u"] and q["w1"] >= 8:
        print(f"       q{q['id']:03d} |W^1| = {q['w1']:2d}  H = {fmt(q['H']):22s} l0 = {q['ltype']:34s} "
              f"dim(u cap p) = {len(q['up']):2d}  dim u = {len(q['u']):2d}  pair: {q['has_pm']}")

# ------------------------------------------------------------------------------------------------ A3
print("\nA3  Good-range characters lambda with lambda + rho in the orbit of rho + varpi_F (exhaustive over the orbit)")
TOWERS = []
ORB = {F: sorted({act(w, add(RHO_STD, VARPI[F]), ALL5) for w in W_D5}) for F in ("16", "16bar")}
WTS = {F: set(w16_weights(F == "16bar")) for F in ("16", "16bar")}
n_pairs_tested = 0
for q in QS:
    if not q["u"]:
        continue
    rhoC = CH[q["chs"][0]]["rho"]
    for F in ("16", "16bar"):
        lams = set()
        for x in ORB[F]:
            # lambda + rho_C' = x for some chamber C' containing Delta(u); W_l fixes lambda and permutes these C', so
            # it is enough to use one C (the good-range test does not depend on the choice: referee.txt l.372-373).
            lam = sub(x, rhoC)
            n_pairs_tested += 1
            if any(dot(lam, a) != 0 for a in q["l"]) or not is_weight(lam):
                continue
            if min(dot(x, a) for a in q["u"]) <= 0:
                continue
            lams.add(lam)
        for lam in sorted(lams):
            # controls: same answer from every chamber containing Delta(u); lambda is a weight of F
            for ci in q["chs"]:
                xx = add(lam, CH[ci]["rho"])
                assert xx == XDOM[F][ci], "lambda + rho_C' must be the C'-dominant orbit element"
                assert min(dot(xx, a) for a in q["u"]) > 0
            assert lam in WTS[F]
            TOWERS.append({"q": q, "F": F, "lam": lam})
check(True, f"{n_pairs_tested} (q, x) pairs tested; {len(TOWERS)} good-range (q, lambda) found: "
      f"{sum(1 for t in TOWERS if t['F'] == '16')} with the 16's infinitesimal character, "
      f"{sum(1 for t in TOWERS if t['F'] == '16bar')} with the 16bar's")
check(all(not t["q"]["has_pm"] for t in TOWERS), "no q whose l contains a pair e_i - e_j, e_i + e_j carries such a "
      "lambda (lambda has all coordinates +-1/2, so it cannot be orthogonal to both): l is a product of su(p,q)'s")
bysize = {}
for t in TOWERS:
    if t["F"] == "16":
        bysize[t["q"]["w1"]] = bysize.get(t["q"]["w1"], 0) + 1
print(f"     (q, lambda) pairs with the 16's infinitesimal character, by |W(l,t)^1|: {dict(sorted(bysize.items()))}")
qs_with = {}
for t in TOWERS:
    if t["F"] == "16":
        qs_with.setdefault(t["q"]["w1"], set()).add(t["q"]["id"])
print("     number of q that admit at least one such lambda, by |W(l,t)^1|: "
      f"{ {k: len(v) for k, v in sorted(qs_with.items())} }  (of {dict(sorted(sizes.items()))})")
check(12 not in bysize and 8 not in bysize, "NONE of the 3 q with |W(l,t)^1| = 12 (and none of the 3 with 8) admits a "
      "good-range lambda with the 16's infinitesimal character: the largest index-carrying towers have "
      f"{max(bysize)} index K-types")

# ------------------------------------------------------------------------------------------------ A4
print("\nA4  Index vectors: computed from the generalised Blattner formula on all 20 K-types, against the rule")


def to2(x):
    return tuple(int(2 * t) for t in x)


SMS2 = [(to2(s), m) for s, m in SmS.items()]
WK2 = []
for w in W_K:
    # matrix action on doubled integer vectors, by images of the basis
    img = [act_wk(w, tuple(Fr(1) if k == i else Fr(0) for k in range(5))) for i in range(5)]
    M = tuple(tuple(int(img[i][j]) for i in range(5)) for j in range(5))      # (w x)_j = sum_i M[j][i] x_i
    WK2.append((M, wk_sign(w)))
WK2INV = []
for M, s in WK2:
    Mt = tuple(tuple(M[i][j] for i in range(5)) for j in range(5))            # orthogonal: inverse = transpose
    WK2INV.append((Mt, s))
RHOC2 = to2(RHO_C)


import numpy as np  # noqa: E402

S_ARR = np.array([s for s, _ in SMS2], dtype=np.int64)                 # (1295, 5), doubled weights of S+ - S-
S_MUL = [m for _, m in SMS2]
WINV_ARR = np.array([Mt for Mt, _ in WK2INV], dtype=np.int64)          # (96, 5, 5)
WINV_SGN = [s for _, s in WK2INV]
G_ALL = np.array(list(product((-1, 0, 1), repeat=5)), dtype=np.int64)  # trial functionals for the cone prefilter
N_P_CALLS = 0


def index_coeffs(q, lam, F):
    """[E_gamma : A_q(lambda) (x) (S+ - S-)] for the 20 gamma = x_C - rho_c, from the generalised Blattner formula.
    numpy is used ONLY to discard arguments nu that lie outside the cone of Delta(u cap p) (necessary conditions
    <g, nu> >= 0 for functionals g that are >= 0 on Delta(u cap p)); the partition function p and the sums are
    exact integers."""
    global N_P_CALLS
    roots = [to2(a) for a in q["up"]]
    f = to2(scal(2, q["rho_u"]))                 # integer vector, strictly positive on Delta(u)
    hts = [sum(a * b for a, b in zip(r, f)) for r in roots]
    assert all(h > 0 for h in hts)
    n = len(roots)
    R_ARR = np.array(roots, dtype=np.int64)
    G = G_ALL[(G_ALL @ R_ARR.T >= 0).all(axis=1)]
    G = np.vstack([G, np.array([f], dtype=np.int64)])

    @lru_cache(maxsize=None)
    def p(nu, k=0):
        h = sum(a * b for a, b in zip(nu, f))
        if h < 0:
            return 0
        if k == n:
            return 1 if not any(nu) else 0
        tot, cur = 0, nu
        r = roots[k]
        while h >= 0:
            tot += p(cur, k + 1)
            cur = tuple(a - b for a, b in zip(cur, r))
            h -= hts[k]
        return tot

    mu0 = to2(add(lam, q["2rup"]))
    base = np.array([a + b for a, b in zip(mu0, RHOC2)], dtype=np.int64)
    out = []
    for i in range(20):
        y = np.array(to2(XDOM[F][i]), dtype=np.int64)      # gamma + rho_c, doubled
        D = WINV_ARR @ y - base                            # (96, 5): w^{-1}(gamma + rho_c) - mu_0 - rho_c
        NU = D[:, None, :] - S_ARR[None, :, :]             # (96, 1295, 5)
        mask = (NU % 2 == 0).all(axis=2) & ((NU @ G.T) >= 0).all(axis=2)
        tot = 0
        for wi, si in zip(*np.nonzero(mask)):
            nu = tuple(int(x) for x in NU[wi, si])
            N_P_CALLS += 1
            pv = p(nu)
            if pv:
                tot += WINV_SGN[wi] * S_MUL[si] * pv
        out.append(tot)
    return out


n_rule_ok = 0
for k, t in enumerate(TOWERS):
    q, lam, F = t["q"], t["lam"], t["F"]
    R = len(q["up"])
    rule = [((-1) ** R) * SGN[F][i] if i in q["chs"] else 0 for i in range(20)]
    t["rule"] = rule
    comp = index_coeffs(q, lam, F)
    t["computed"] = comp
    if comp == rule:
        n_rule_ok += 1
    else:
        print(f"     MISMATCH q{q['id']:03d} {F} lambda {fmt(lam)}: computed {comp}, rule {rule}")
    if (k + 1) % 100 == 0:
        print(f"     ... {k + 1} towers done", flush=True)
print(f"     ({N_P_CALLS} partition-function evaluations after the cone prefilter)")
check(n_rule_ok == len(TOWERS), f"for all {len(TOWERS)} (q, lambda): the 20 coefficients [E_gamma_F(C) : A_q(lambda) (x) "
      f"(S+ - S-)] computed from the generalised Blattner formula equal (-1)^dim(u cap p) sgn_F(C) on the chambers "
      f"containing Delta(u) and 0 on the others ({n_rule_ok} agree)")
check(all(sum(1 for v in t["computed"] if v) == t["q"]["w1"] and set(t["computed"]) <= {-1, 0, 1} for t in TOWERS),
      "each tower carries exactly |W(l,t)^1| index K-types, each with coefficient +-1 (Huang-Kang-Pandzic's count)")

# bottom layers
for t in TOWERS:
    q = t["q"]
    t["mu0"] = add(t["lam"], q["2rup"])
check(all(is_k_dominant(t["mu0"]) for t in TOWERS), "every bottom layer lambda + 2 rho(u cap p) is K-dominant")
check(all(chi_omega(t["mu0"]) == (1 if t["F"] == "16" else 3) for t in TOWERS), "every 16-type tower has omega = +i and "
      "every 16bar-type tower has omega = -i")
ckmin = min(casimir_k(t["mu0"]) for t in TOWERS)
print(f"     smallest C_K of a bottom layer among these towers: {ckmin} "
      f"({sorted({ps_label(t['mu0']) for t in TOWERS if casimir_k(t['mu0']) == ckmin})}); record G1: 261/4")

# ------------------------------------------------------------------------------------------------ A5
print("\nA5  Distinct modules, conjugation and parity")


def key(t):
    return (t["F"], t["lam"], frozenset(t["q"]["up"]))


MODS = {}
for t in TOWERS:
    MODS.setdefault(key(t), []).append(t)
check(all(len({tuple(t["computed"]) for t in v}) == 1 for v in MODS.values()), "pairs (q, lambda) with the same lambda "
      "and the same u cap p (the same module, Prlic Prop 2.2) have the same index vector")
n16 = sum(1 for k in MODS if k[0] == "16")
n16b = sum(1 for k in MODS if k[0] == "16bar")
print(f"     distinct modules (distinct (lambda, u cap p)): {n16} with the 16's infinitesimal character, {n16b} with the "
      f"16bar's; from {sum(1 for t in TOWERS if t['F'] == '16')} and {sum(1 for t in TOWERS if t['F'] == '16bar')} pairs")


def flip(x, idx):
    return tuple(-t if k in idx else t for k, t in enumerate(x))


def image_key(k, idx, swapF):
    F, lam, up = k
    F2 = {"16": "16bar", "16bar": "16"}[F] if swapF else F
    return (F2, flip(lam, idx), frozenset(flip(a, idx) for a in up))


# conj: the contragredient of A_q(lambda) is A_qbar(-lambda); conjugating back by -w_0^K ... acts as x3 -> -x3 on
# K-dominant data (the dual K-type of highest weight mu has highest weight (x1, x2, -x3; x4, x5): NOTE.md l.172-173).
# parity: x5 -> -x5.  Both exchange the classes; the composition (x3, x5) -> (-x3, -x5) preserves them.
check(all(image_key(k, (2,), True) in MODS for k in MODS), "conj (x3 -> -x3) maps the list of modules to itself, "
      "exchanging the 16 and 16bar lists")
check(all(image_key(k, (4,), True) in MODS for k in MODS), "parity (x5 -> -x5) maps the list to itself, exchanging the "
      "two lists")
check(all(image_key(k, (2, 4), False) in MODS for k in MODS), "parity o conj ((x3, x5) -> (-x3, -x5)) maps each list to "
      "itself")


def chamber_perm(idx):
    out = []
    for c in CH:
        img = frozenset(flip(a, idx) for a in c["pos"])
        out.append(next(j for j, d in enumerate(CH) if d["pos"] == img))
    return out


PERM_C = chamber_perm((2,))
PERM_P = chamber_perm((4,))
PERM_PC = chamber_perm((2, 4))
check(all(flip(GAMMA["16bar"][i], (2,)) == GAMMA["16"][PERM_C[i]] and SGN["16bar"][i] == SGN["16"][PERM_C[i]]
          for i in range(20)), "conj I(16bar) = I(16), K-type by K-type with signs (so I(conj X) = conj I(X): the dual "
      "of S+ - S- is S+ - S-)")
ok_conj = True
for k, v in MODS.items():
    if k[0] != "16bar":
        continue
    img = MODS[image_key(k, (2,), True)][0]
    vec = v[0]["computed"]
    ok_conj &= all(vec[i] == img["computed"][PERM_C[i]] for i in range(20))
check(ok_conj, "for every 16bar-type module pi', the index of conj(pi') is the index of the 16-type module conj maps "
      "it to: the towers entering Corollary 3 as -conj(pi') are exactly minus the 16-type list")
check(all(SGN["16"][PERM_PC[i]] == SGN["16"][i] for i in range(20)), "I(16) is invariant under parity o conj (signs "
      "included)")

MLIST = []
for k, v in sorted(MODS.items(), key=lambda kv: (kv[0][0], -kv[1][0]["q"]["w1"], kv[1][0]["q"]["id"],
                                                 tuple(-x for x in kv[0][1]))):
    if k[0] != "16":
        continue
    t = max(v, key=lambda t: len(t["q"]["l"]))          # the largest q giving this module
    R = len(t["q"]["up"])
    MLIST.append({"key": k, "t": t, "all_q": sorted(x["q"]["id"] for x in v), "R": R})
for i, m in enumerate(MLIST):
    m["mid"] = i
KEY2MID = {m["key"]: m["mid"] for m in MLIST}
for m in MLIST:
    m["pc"] = KEY2MID[image_key(m["key"], (2, 4), False)]
print(f"\n     The {len(MLIST)} distinct index-carrying towers with the 16's infinitesimal character (class +i).")
print("     s = (-1)^dim(u cap p) is the sign of the tower's index relative to I(16) on its support;")
print("     'PC' = the tower parity o conj maps it to; q = the largest parabolic giving the module.")
print("     id   q    |W^1| dim(u^p) dim u  s  l_0                          H                 lambda"
      "                        bottom layer          C_K     PC   support (chambers)")
for m in MLIST:
    t = m["t"]
    q = t["q"]
    sup = [i for i in range(20) if t["computed"][i]]
    print(f"     T{m['mid']:03d} q{q['id']:03d} {q['w1']:3d}   {m['R']:3d}     {len(q['u']):3d}   {'+' if m['R'] % 2 == 0 else '-'}  "
          f"{q['ltype']:28s} {fmt(q['H']):17s} {fmt(t['lam']):29s} {ps_label(t['mu0']):21s} "
          f"{str(casimir_k(t['mu0'])):>6s}  T{m['pc']:03d}  {','.join(str(i) for i in sup)}")

out = {"chambers": [{"i": i, "sgn16": SGN["16"][i], "gamma16": [str(x) for x in GAMMA["16"][i]],
                     "label16": ps_label(GAMMA["16"][i]), "pc": PERM_PC[i]} for i in range(20)],
       "towers": [{"mid": m["mid"], "q": m["t"]["q"]["id"], "all_q": m["all_q"], "H": [str(x) for x in m["t"]["q"]["H"]],
                   "ltype": m["t"]["q"]["ltype"], "w1": m["t"]["q"]["w1"], "R": m["R"], "dim_u": len(m["t"]["q"]["u"]),
                   "lam": [str(x) for x in m["t"]["lam"]], "mu0": [str(x) for x in m["t"]["mu0"]],
                   "mu0_label": ps_label(m["t"]["mu0"]), "ck": str(casimir_k(m["t"]["mu0"])),
                   "index": m["t"]["computed"], "pc": m["pc"],
                   "up": [[str(x) for x in a] for a in sorted(m["t"]["q"]["up"])],
                   "rho_u": [str(x) for x in m["t"]["q"]["rho_u"]]} for m in MLIST]}
(HERE / "h8t_towers.json").write_text(json.dumps(out, indent=1), encoding="utf-8", newline="\n")
print(f"\n     wrote h8t_towers.json ({len(MLIST)} towers)")
print(f"\nRESULT: {'ALL CHECKS PASS' if OK else 'SOME CHECK FAILED'} ({NCHK} checks)")
