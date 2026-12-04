"""Check H8T, steps 3-5 (13 Nov 2026): the minimum number of index-carrying towers.

Input: h8t_towers.json (written by h8t_index_vectors.py): the distinct good-range A_q(lambda) with the finite 16's
infinitesimal character (class +i), each with its index vector on the 20 K-types of I(16), computed there from
the generalised Blattner formula.

The condition (NOTE.md Proposition 4, from Corollary 3):
    sum_i I(pi_i) - sum_j I(conj pi'_j) = N_f I(16),      pi_i of class +i, pi'_j of class -i.
conj pi'_j is again a unitary module of class +i with the 16's infinitesimal character, so it is in the same list
(h8t_index_vectors.py A5). In the basis sgn_16(C) E_gamma(C), I(16) = (1,...,1) and a tower t has the vector
s_t 1_{S_t}, s_t = (-1)^dim(u cap p), S_t = the chambers containing Delta(u). So the condition reads
    sum_t c_t s_t 1_{S_t} = N_f (1,...,1),   c_t in Z,
c_t > 0: |c_t| copies of t as class +i towers; c_t < 0: |c_t| copies of conj(t) as class -i towers.
The number of towers is sum |c_t|. This is a NECESSARY condition only (the index, not chi_net).

  B1  Load, and the counting bound with the true maximal support.
  B2  Exact minimisation by depth-first branch and bound (integers only), all minimal solutions, N_f = 1..6.
  B3  Independent brute force without pruning: every signed multiset of at most 2, 4, 6 towers for N_f = 1, 2, 3
      (meet in the middle on pair and triple sums); also "no solution with at most 5 towers at N_f = 3".
  B4  The minimal solution: closure under parity o conj; the full K-character on a window (generalised Blattner
      formula), against chi_net = N_f 16|_K.
  B5  The efficiency table.
"""
import json
import pathlib
import sys
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations_with_replacement

sys.dont_write_bytecode = True
sys.stdout.reconfigure(newline="\n")
HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE.parent.parent / "door_h8_unitary_reps_2026-10" / "working"
sys.path.insert(0, str(SRC))

from h8_common import (RHO_C, SM_KTYPES, W_K, act_wk, add, casimir_k, chi_omega, dot, fmt, is_k_dominant,  # noqa: E402
                       kdim, ps_label, sub, wk_sign)

OK = True
NCHK = 0


def check(cond, label, quiet=False):
    global OK, NCHK
    NCHK += 1
    OK &= bool(cond)
    if not quiet or not cond:
        print(f"  [{'ok' if cond else 'FAIL'}] {label}", flush=True)


def ceil_div(a, b):
    return -(-a // b)


# ------------------------------------------------------------------------------------------------ B1
print("B1  The towers and the counting bound")
data = json.loads((HERE / "h8t_towers.json").read_text(encoding="utf-8"))
CHB = data["chambers"]
SG = [c["sgn16"] for c in CHB]
TW = data["towers"]
for t in TW:
    t["vec"] = tuple(t["index"][i] * SG[i] for i in range(20))          # in the basis where I(16) = (1,...,1)
    t["S"] = frozenset(i for i in range(20) if t["vec"][i])
    t["s"] = (-1) ** t["R"]
check(all(set(t["vec"]) <= {0, t["s"]} and len(t["S"]) == t["w1"] for t in TW), f"{len(TW)} towers; each has the vector "
      f"s 1_S with s = (-1)^dim(u cap p) and |S| = |W(l,t)^1|")
sizes = {}
for t in TW:
    sizes[len(t["S"])] = sizes.get(len(t["S"]), 0) + 1
MAXS = max(sizes)
print(f"     support sizes |S| of the distinct towers: {dict(sorted(sizes.items()))}; signs s: "
      f"{sum(1 for t in TW if t['s'] > 0)} plus, {sum(1 for t in TW if t['s'] < 0)} minus")
check(MAXS == 10, f"the largest support is {MAXS} (not 12): sum_t |c_t| |S_t| >= 20 N_f gives sum |c_t| >= "
      f"ceil(20 N_f / {MAXS}) = 2 N_f towers, which is stronger than ceil(5 N_f / 3) for every N_f >= 1")
distinct_S = {}
for t in TW:
    distinct_S.setdefault((t["S"], t["s"]), []).append(t["mid"])
print(f"     distinct (support, sign) pairs: {len(distinct_S)}; towers sharing a support and sign with another: "
      f"{sum(len(v) for v in distinct_S.values() if len(v) > 1)}")
big = [t for t in TW if len(t["S"]) == MAXS]
for t in big:
    print(f"     T{t['mid']:03d}: l0 = {t['ltype']}, H = ({','.join(t['H'])}), lambda = ({','.join(t['lam'])}), s = "
          f"{'+' if t['s'] > 0 else '-'}, bottom layer {t['mu0_label']} (C_K = {t['ck']}), support {sorted(t['S'])}")
if len(big) == 2:
    check(big[0]["S"].isdisjoint(big[1]["S"]) and len(big[0]["S"] | big[1]["S"]) == 20 and big[0]["s"] == big[1]["s"] == 1,
          "the two towers with 10 index K-types have disjoint supports that together cover the 20 chambers, both with "
          "s = +1: I(T_a) + I(T_b) = I(16)")

# ------------------------------------------------------------------------------------------------ B2
print("\nB2  Exact minimisation (depth-first branch and bound; integers only)")
ORDER = sorted(TW, key=lambda t: (-len(t["S"]), t["mid"]))
SUFMAX = [0] * (len(ORDER) + 1)                  # largest support among towers k.. (admissible bound)
for k in range(len(ORDER) - 1, -1, -1):
    SUFMAX[k] = max(SUFMAX[k + 1], len(ORDER[k]["S"]))
NODES = 0


def solve(N, T, limit=100000):
    """All coefficient vectors c with sum |c_t| = T exactly and sum c_t vec_t = N (1,...,1)."""
    global NODES
    sols = []
    r0 = [N] * 20

    def rec(k, r, budget, chosen):
        global NODES
        NODES += 1
        l1 = sum(abs(x) for x in r)
        linf = max(abs(x) for x in r)
        if l1 == 0:
            if budget == 0:
                sols.append(dict(chosen))
            # budget > 0 with zero residual: more towers summing to zero are not minimal and not of size T... they
            # do exist (t - t), so continue the search only through the general branch below
            if budget == 0:
                return
        if budget == 0:
            return
        if k == len(ORDER):
            return
        # admissible prunes: each remaining tower changes each coordinate by at most 1 and the L1 norm by at most
        # SUFMAX[k]
        if l1 > SUFMAX[k] * budget or linf > budget:
            return
        if len(sols) >= limit:
            return
        t = ORDER[k]
        v = t["vec"]
        for c in range(-budget, budget + 1):
            r2 = [r[i] - c * v[i] for i in range(20)] if c else r
            if c:
                chosen[t["mid"]] = c
            rec(k + 1, r2, budget - abs(c), chosen)
            if c:
                del chosen[t["mid"]]

    rec(0, r0, T, {})
    return sols


TMIN, SOLS = {}, {}
for N in range(1, 7):
    lb = ceil_div(20 * N, MAXS)
    found = None
    T = max(1, ceil_div(5 * N, 3))               # start from the record's bound, to show it fails
    tried = []
    while found is None:
        NODES = 0
        s = solve(N, T)
        tried.append((T, len(s), NODES))
        if s:
            found = s
        else:
            T += 1
    TMIN[N], SOLS[N] = T, found
    print(f"     N_f = {N}: record bound ceil(5 N_f/3) = {ceil_div(5 * N, 3)}; (T, solutions, nodes) tried: {tried}")
    for sol in found[:5]:
        print("        " + ", ".join(f"{c:+d} x T{mid:03d}" for mid, c in sorted(sol.items())))
check(all(TMIN[N] == 2 * N for N in TMIN), f"T_min(N_f) = 2 N_f for N_f = 1..6: {TMIN}")
check(all(len(SOLS[N]) == 1 for N in SOLS), "the minimal solution is unique for each N_f = 1..6: "
      "N_f copies of each of the two 10-K-type towers, all with c > 0 (class +i)")
ATT = [N for N in TMIN if TMIN[N] == ceil_div(5 * N, 3)]
check(ATT == [1, 2], f"the record's bound ceil(5 N_f/3) equals T_min only at N_f = {ATT}, where ceil(5 N_f/3) = 2 N_f by "
      f"rounding (record bound: { {N: ceil_div(5 * N, 3) for N in TMIN} }); it is NOT attained at N_f = 3, 4, 5, 6. "
      "(run 0 of this script asserted 'attained for no N_f' and that check failed: the assertion was wrong, not the "
      "numbers)")
check(TMIN[3] == 6 and ceil_div(5 * 3, 3) == 5, "N_f = 3: the 'no slack' case 12 | 20 N_f of the record needs 5 towers "
      "with 12 index K-types each; no tower has 12, and T_min(3) = 6")

# ------------------------------------------------------------------------------------------------ B3
print("\nB3  Brute force without pruning (meet in the middle), N_f = 1, 2, 3")
B = 64
OFF = [B ** i for i in range(20)]


def enc(v):
    return sum(v[i] * OFF[i] for i in range(20))           # linear; unique while |v_i| < 32


SIGNED = []                                                # (label, encoded vector)
for t in TW:
    e = enc(t["vec"])
    SIGNED.append(((t["mid"], +1), e))
    SIGNED.append(((t["mid"], -1), -e))
ZERO_LABEL = None
n = len(SIGNED)
print(f"     {n} signed towers", flush=True)
# multisets of size <= 1, 2, 3 (size < k by padding with 'nothing')
ITEMS = [(None, 0)] + SIGNED                               # index 0 = the empty slot


def multisets(k):
    for combo in combinations_with_replacement(range(len(ITEMS)), k):
        yield combo, sum(ITEMS[i][1] for i in combo)


def canon(combo_a, combo_b):
    lab = sorted([ITEMS[i][0] for i in combo_a + combo_b if ITEMS[i][0] is not None])
    return tuple(lab)


def brute(N, half):
    """All multisets of at most 2*half signed towers summing to N (1,...,1); returned as canonical label tuples."""
    target = enc([N] * 20)
    table = {}
    for combo, e in multisets(half):
        table.setdefault(e, []).append(combo)
    out = set()
    for e, combos in table.items():
        other = table.get(target - e)
        if other:
            for a in combos:
                for b in other:
                    out.add(canon(a, b))
    return out, len(table)


for N, half in ((1, 1), (2, 2), (3, 3)):
    sols, nkeys = brute(N, half)
    by_size = {}
    for s in sols:
        by_size.setdefault(len(s), []).append(s)
    # a multiset containing both (t,+1) and (t,-1) is not reduced; drop those (they are a smaller solution plus t - t)
    reduced = {k: [s for s in v if not any((m, -sg) in s for m, sg in s)] for k, v in by_size.items()}
    msg = {k: len(v) for k, v in sorted(reduced.items())}
    print(f"     N_f = {N}: signed multisets of at most {2 * half} towers ({nkeys} distinct partial sums): reduced "
          f"solutions by number of towers: {msg}", flush=True)
    check(min(reduced) == 2 * N and len(reduced[2 * N]) == 1 and
          sorted(reduced[2 * N][0]) == sorted([(big[0]["mid"], 1)] * N + [(big[1]["mid"], 1)] * N),
          f"N_f = {N}: no solution with fewer than {2 * N} towers; exactly one with {2 * N}: {N} x T{big[0]['mid']:03d} + "
          f"{N} x T{big[1]['mid']:03d} (agrees with B2)")
    if N == 1:
        three = by_size.get(3, [])
        print(f"        (N_f = 1 is not reached by this table beyond 2 towers; 3-tower solutions are counted below)")
# N_f = 1 with exactly 3 or 4 towers, N_f = 3 with at most 5: pairs + triples
tab1, tab2, tab3 = {}, {}, {}
for combo, e in multisets(1):
    tab1.setdefault(e, []).append(combo)
for combo, e in multisets(2):
    tab2.setdefault(e, []).append(combo)
for combo, e in multisets(3):
    tab3.setdefault(e, []).append(combo)


def cross(ta, tb, N):
    target = enc([N] * 20)
    out = set()
    for e, combos in ta.items():
        other = tb.get(target - e)
        if other:
            for a in combos:
                for b in other:
                    s = canon(a, b)
                    if not any((m, -sg) in s for m, sg in s):
                        out.add(s)
    return out


s13 = cross(tab1, tab2, 1)
s14 = cross(tab2, tab2, 1)
c13 = {}
for s in s13 | s14:
    c13[len(s)] = c13.get(len(s), 0) + 1
print(f"     N_f = 1, reduced solutions with at most 4 towers, by number of towers: {dict(sorted(c13.items()))}")
s35 = cross(tab2, tab3, 3)
check(len(s35) == 0, "N_f = 3: no signed multiset of at most 5 towers has index 3 I(16) (the record's bound "
      "ceil(5 N_f/3) = 5 is not attained)")
s23 = cross(tab1, tab2, 2)
check(len(s23) == 0, "N_f = 2: no signed multiset of at most 3 towers has index 2 I(16)")
del tab3

# ------------------------------------------------------------------------------------------------ B4
print("\nB4  The minimal solution: parity o conj, and the full K-character on a window")
Ta, Tb = big
check(Ta["pc"] == Tb["mid"] and Tb["pc"] == Ta["mid"], f"parity o conj exchanges T{Ta['mid']:03d} and T{Tb['mid']:03d}: "
      f"the minimal solution N_f (T_a + T_b) is closed under it")
PCC = [c["pc"] for c in CHB]
check(frozenset(PCC[i] for i in Ta["S"]) == Tb["S"], "   and it exchanges their supports", quiet=True)


def fv(xs):
    return tuple(Fr(x) for x in xs)


def blattner(t):
    up = [fv(a) for a in t["up"]]
    f = fv(t["rho_u"])
    mu0 = fv(t["mu0"])
    assert all(dot(a, f) > 0 for a in up)

    @lru_cache(maxsize=None)
    def P(nu, k=0):
        if k == len(up):
            return 1 if all(x == 0 for x in nu) else 0
        if dot(nu, f) < 0:
            return 0
        tot, cur = 0, nu
        while dot(cur, f) >= 0:
            tot += P(cur, k + 1)
            cur = sub(cur, up[k])
        return tot

    def mult(mu):
        tot = 0
        for w in W_K:
            nu = sub(sub(act_wk(w, add(mu, RHO_C)), RHO_C), mu0)
            if dot(nu, f) < 0:
                continue
            p = P(nu)
            if p:
                tot += wk_sign(w) * p
        return tot

    return mult, mu0


def window(cls_, cmax):
    out = []
    for t1 in range(0, 21):
        for t2 in range(0, t1 + 1):
            for t3 in range(-t2, t2 + 1):
                for t4 in range(0, 23):
                    for t5 in range(-t4, t4 + 1):
                        x = (Fr(t1, 2), Fr(t2, 2), Fr(t3, 2), Fr(t4, 2), Fr(t5, 2))
                        if len({x_.denominator for x_ in x}) != 1:
                            continue
                        if casimir_k(x) > cmax or chi_omega(x) != cls_:
                            continue
                        out.append(x)
    return out


CMAX = Fr(120)
WIN = window(1, CMAX)
# the loops cover x1 <= 10 and x4 <= 11; C_K >= x1 (x1 + 4) and C_K >= x4 (x4 + 2), so C_K <= 120 forces x1 <= 9.2, x4 <= 10
assert all(x[0] < 10 and x[3] < 11 for x in WIN)
ma, mu0a = blattner(Ta)
mb, mu0b = blattner(Tb)
va = {mu: ma(mu) for mu in WIN}
vb = {mu: mb(mu) for mu in WIN}
check(va[mu0a] == 1 and vb[mu0b] == 1 and min(va.values()) >= 0 and min(vb.values()) >= 0,
      f"window: the {len(WIN)} K-types of class +i with C_K <= {CMAX}; m(mu_0) = 1 for both towers and no negative "
      f"multiplicity (generalised Blattner formula)")
fam = [SM_KTYPES["(4,2,1) family, left"], SM_KTYPES["(4b,1,2) family, right"]]
check(all(va[x] == 0 and vb[x] == 0 for x in fam), "neither tower contains a family K-type (4,2,1) or (4b,1,2) "
      "(NOTE.md Proposition 4 item 4)")
tot = {mu: va[mu] + vb[mu] for mu in WIN if va[mu] + vb[mu]}
print(f"     K-types of T_a + T_b in the window ({len(tot)}; coefficient = multiplicity in T_a, in T_b):")
for mu in sorted(tot, key=lambda m: (casimir_k(m), ps_label(m))):
    print(f"       C_K = {str(casimir_k(mu)):>6s}  {ps_label(mu):18s} {fmt(mu):28s} dim {str(kdim(mu)):>6s}   "
          f"{va[mu]}, {vb[mu]}")
chi_net_ok = all((tot.get(mu, 0) == (1 if mu in fam else 0)) for mu in WIN)
check(not chi_net_ok, "the index-carrying towers ALONE do not satisfy chi_net = N_f 16|_K on the window: the family "
      "K-types have coefficient 0 instead of N_f, and the K-types listed above have positive coefficients")
resid_low = min(casimir_k(mu) for mu in tot)
print(f"     so chi_net = N_f 16|_K needs further towers of Dirac index zero whose net K-character is")
print(f"       N_f [ (4,2,1) + (4b,1,2) - T_a|_K - T_b|_K ],")
print(f"     i.e. +N_f on the two family K-types and minus the list above (from C_K = {resid_low} upwards, without end).")
print("     Whether index-zero towers with that net K-character exist is NOT decided here (NOTE.md Remark 5 argues")
print("     existence through Zuckerman's identity; it was not computed there either).")
# parity o conj on the window: K-type (x1,x2,x3;x4,x5) of T_a <-> (x1,x2,-x3;x4,-x5) of T_b
check(all(va[mu] == vb.get((mu[0], mu[1], -mu[2], mu[3], -mu[4]), None) for mu in WIN),
      "on the window, T_b|_K is the image of T_a|_K under (x3, x5) -> (-x3, -x5) (parity o conj), K-type by K-type")

# ------------------------------------------------------------------------------------------------ B5
print("\nB5  Efficiency")
print("     N_f   ceil(5 N_f/3)   2 N_f = ceil(20 N_f/10)   T_min   minimal solutions   T_min/N_f   record bound met")
for N in range(1, 7):
    print(f"     {N:3d}   {ceil_div(5 * N, 3):8d}        {2 * N:8d}              {TMIN[N]:4d}    {len(SOLS[N]):8d}            "
          f"{Fr(TMIN[N], N)!s:>4s}        {'yes' if TMIN[N] == ceil_div(5 * N, 3) else 'no'}")
check(len({Fr(TMIN[N], N) for N in TMIN}) == 1, "T_min(N_f)/N_f = 2 for every N_f = 1..6: no N_f is singled out")

print(f"\nRESULT: {'ALL CHECKS PASS' if OK else 'SOME CHECK FAILED'} ({NCHK} checks)")
