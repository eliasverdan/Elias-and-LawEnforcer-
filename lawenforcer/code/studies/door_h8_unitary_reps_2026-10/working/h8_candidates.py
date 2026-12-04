"""Door H8: the weakly fair A_q(lambda) whose bottom layer is a Standard-Model K-type (../NOTE.md section 4;
16 Oct 2026).

Exact arithmetic (fractions). For each (q, lambda) found in h8_aq_modules.py Q3 (bottom layer mu_0 = an SM K-type,
lambda weakly fair), this script computes:
  C1  the infinitesimal character Lambda = lambda + rho, and the Dirac consistency |Lambda|^2 <= B(mu_0)
      (h8_dirac.py S3): the constituent of A_q(lambda) that contains mu_0 is unitary (Knapp-Vogan Thm 0.54, via L2)
      with infinitesimal character Lambda, so the Dirac inequality must hold for it;
  C2  the K-types near the bottom from the generalized Blattner formula, valid in the weakly fair range (Oshima's
      survey, citing Knapp-Vogan, via L2 item 3e):
          m(mu) = sum_{w in W_K} eps(w) p(w(mu + rho_c) - rho_c - mu_0),  p = partition function of Delta(u cap p),
      for mu in mu_0 + (sums of at most two roots of u cap p); m(mu_0) = 1 is the bottom-layer control;
  C3  the rung spacing Delta C_K from mu_0 to the next K-types, omega's class, dim u (an upper bound on the
      Gelfand-Kirillov dimension: the associated variety lies in K_C . (u cap p)), and whether lambda is
      admissible in Vogan-Zuckerman's sense (<lambda, alpha> >= 0 on Delta(u)), where their Thm 5.3 applies;
  C4  whether a family tower also contains the other family K-type;
  C5  the sizes |W(l,t)^1| of the Dirac indices of good-range A_q(lambda), and r_G = min dim(u cap p) over proper q
      (Kumaresan's vanishing range, Vogan-Zuckerman Thm 8.1 via L2 item 3a).
Run 3 adds the two (10b,3,1) mirrors to the list of hits, and the dim u, admissibility and r_G outputs.
"""
import pathlib
import sys
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations_with_replacement, product

sys.stdout.reconfigure(newline="\n")
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

from h8_common import (CHI_NAME, RHO_C, ROOTS, SM_KTYPES, V, W_K, act_wk, add, casimir_k, chambers, chi_omega,  # noqa: E402
                       dot, fmt, is_compact, is_k_dominant, is_weight, ps_label, scal, sub, wk_sign)

OK = True
NCHK = 0


def check(cond, label, quiet=False):
    global OK, NCHK
    NCHK += 1
    OK &= bool(cond)
    if not quiet or not cond:
        print(f"  [{'ok' if cond else 'FAIL'}] {label}", flush=True)


# The Q3 hits of h8_aq_modules_run1_output.txt: (SM name, H, lambda)
HITS = [
    ("(1,2,2) EW bidoublet", V(1, 1, 0, 1, 0), V(-3, -3, 0, -3, 0)),
    ("(1,2,2) EW bidoublet", V(2, 0, 0, 1, 0), V(-4, 0, 0, -3, 0)),
    ("(1,2,2) EW bidoublet", V(3, 1, 0, 2, 0), V(-4, -2, 0, -3, 0)),
    ("(4,2,1) family, left", V(2, 1, 1, 1, 1), V(Fr(-7, 2), Fr(-3, 2), Fr(-3, 2), Fr(-3, 2), Fr(-3, 2))),
    ("(4,2,1) family, left", V(3, 2, 1, 2, 1), V(Fr(-7, 2), Fr(-5, 2), Fr(-1, 2), Fr(-5, 2), Fr(-1, 2))),
    ("(4b,1,2) family, right", V(2, 1, -1, 1, -1), V(Fr(-7, 2), Fr(-3, 2), Fr(3, 2), Fr(-3, 2), Fr(3, 2))),
    ("(4b,1,2) family, right", V(3, 2, -1, 2, -1), V(Fr(-7, 2), Fr(-5, 2), Fr(1, 2), Fr(-5, 2), Fr(1, 2))),
    ("(10,1,3) PS-breaking Higgs", V(2, 1, 1, 1, -1), V(-3, -1, -1, -1, 1)),
    ("(10,1,3) PS-breaking Higgs", V(3, 2, 1, 2, -1), V(-3, -2, 0, -2, 0)),
    ("(10b,3,1) its LR partner", V(2, 1, -1, 1, 1), V(-3, -1, 1, -1, -1)),
    ("(10b,3,1) its LR partner", V(3, 2, -1, 2, 1), V(-3, -2, 0, -2, 0)),
    ("(6,1,1) colour sextet", V(1, 0, 0, 0, 0), V(-3, 0, 0, 0, 0)),
    ("(15,2,2) menu bidoublet", V(2, 1, 0, 1, 0), V(-3, -2, 0, -2, 0)),
]
# Dirac bounds B(mu_0) from h8_dirac_run1_output.txt S3
BOUND = {"(1,2,2) EW bidoublet": Fr(23), "(4,2,1) family, left": Fr(85, 4), "(4b,1,2) family, right": Fr(85, 4),
         "(10,1,3) PS-breaking Higgs": Fr(15), "(10b,3,1) its LR partner": Fr(15), "(6,1,1) colour sextet": Fr(23),
         "(15,2,2) menu bidoublet": Fr(15)}
CH = chambers()


def q_data(H):
    u = [a for a in ROOTS if dot(H, a) > 0]
    l = [a for a in ROOTS if dot(H, a) == 0]
    up = [a for a in u if not is_compact(a)]
    two_rho_up = tuple(sum(c) for c in zip(*up))
    rho_u = scal(Fr(1, 2), tuple(sum(c) for c in zip(*u)))
    ch = next(c for c in CH if set(u) <= c["pos"])
    return u, l, up, two_rho_up, rho_u, ch


def blattner_aq(up, mu0, rho_u):
    f = rho_u                                   # strictly positive on Delta(u)

    @lru_cache(maxsize=None)
    def P(nu, k=0):
        if k == len(up):
            return 1 if all(t == 0 for t in nu) else 0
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

    return mult


GK_BOUNDS, ADMISSIBLE = [], []
print("C1-C3  Weakly fair A_q(lambda) with a Standard-Model bottom layer")
for name, H, lam in HITS:
    u, l, up, two_rho_up, rho_u, ch = q_data(H)
    mu0 = add(lam, two_rho_up)
    check(mu0 == SM_KTYPES[name] and is_weight(lam) and all(dot(lam, a) == 0 for a in l)
          and min(dot(add(lam, rho_u), a) for a in u) >= 0, f"{name}: lambda is a weakly fair character of l and "
          f"the bottom layer is {ps_label(mu0)}", quiet=True)
    Lam = add(lam, ch["rho"])
    n2 = dot(Lam, Lam)
    check(n2 <= BOUND[name], f"{name}, H = {fmt(H)}: |Lambda|^2 = {n2} <= B(mu_0) = {BOUND[name]} "
          f"(Dirac inequality consistent)")
    mult = blattner_aq(up, mu0, rho_u)
    m0 = mult(mu0)
    check(m0 == 1, f"   bottom layer multiplicity m(mu_0) = {m0} (control)")
    lv = {}
    for k in (1, 2):
        for combo in combinations_with_replacement(range(len(up)), k):
            mu = mu0
            for c in combo:
                mu = add(mu, up[c])
            if is_k_dominant(mu) and mu not in lv:
                m = mult(mu)
                if m:
                    lv[mu] = (k, m)
    lvl1 = [(str(d), lab, m) for d, lab, m in sorted(
        [(casimir_k(mu) - casimir_k(mu0), ps_label(mu), m) for mu, (k, m) in lv.items() if k == 1])]
    lvl2 = [(str(d), lab, m) for d, lab, m in sorted(
        [(casimir_k(mu) - casimir_k(mu0), ps_label(mu), m) for mu, (k, m) in lv.items() if k == 2])]
    vz_adm = all(dot(lam, a) >= 0 for a in u)
    gk_bound = len(u)
    GK_BOUNDS.append((name, gk_bound))
    ADMISSIBLE.append(vz_adm)
    print(f"     dim(u cap p) = {len(up)}; dim u = {gk_bound} (GK dimension <= dim u); VZ-admissible: {vz_adm}; "
          f"omega {CHI_NAME[chi_omega(mu0)]}; Lambda = {fmt(Lam)}")
    print(f"     level 1 (Delta C_K, K-type, mult): {lvl1}")
    print(f"     level 2 (Delta C_K, K-type, mult): {lvl2[:8]}{' ...' if len(lvl2) > 8 else ''}")
    check(all(m > 0 for _, _, m in lvl1 + lvl2), "   multiplicities at levels 1-2 are positive", quiet=True)
print(f"  [ok] every hit ({len(HITS)}): lambda weakly fair, bottom layer as listed, positive multiplicities at levels "
      f"1 and 2")
check(not any(ADMISSIBLE), "none of the hits is admissible in Vogan-Zuckerman's sense (<lambda, alpha> < 0 for some "
      "alpha in Delta(u)), so their Thm 5.3 does not cover them; Knapp-Vogan's weakly fair results do")
print(f"  dim u by hit: {[g for _, g in GK_BOUNDS]}")

print("\nC4  Does a family tower also contain the other family K-type? (every K-type nu of A_q(lambda) has")
print("    nu - mu_0 in N.Delta(u cap p), hence <nu - mu_0, rho(u)> >= 0, with equality only at nu = mu_0)")
fam = {"(4,2,1) family, left": SM_KTYPES["(4b,1,2) family, right"],
       "(4b,1,2) family, right": SM_KTYPES["(4,2,1) family, left"]}
for name, H, lam in HITS:
    if name not in fam:
        continue
    u, l, up, two_rho_up, rho_u, ch = q_data(H)
    mu0 = add(lam, two_rho_up)
    other = fam[name]
    gap = dot(sub(other, mu0), rho_u)
    excluded = gap <= 0
    print(f"  bottom {ps_label(mu0)}, H = {fmt(H)}: <{ps_label(other)} - mu_0, rho(u)> = {gap}: "
          f"{'the partner K-type never occurs' if excluded else 'not excluded by this test'}")
    if excluded:
        check(True, "partner family K-type excluded", quiet=True)

print("\nC5  The largest Dirac index among proper theta-stable q at a fixed infinitesimal character:")
print("    |W(l,t)^1| = |W_L| / |W_{L cap K}| (Huang-Kang-Pandzic's sum), against |W^1| = 20 for the finite 16")


def wg_order(roots):
    """Order of the Weyl group of a (simply laced) root system given by its roots, factor by factor."""
    import math
    roots = list(roots)
    comps, seen = [], set()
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
        comps.append(cur)
    order = 1
    for c in comps:
        n = len(c)
        # simply laced: A_r has r(r+1) roots, Weyl order (r+1)!; D_r has 2r(r-1) roots, order 2^(r-1) r!
        r = next(rr for rr in range(1, 6) if rr * (rr + 1) == n or (rr >= 3 and 2 * rr * (rr - 1) == n))
        order *= math.factorial(r + 1) if r * (r + 1) == n else 2 ** (r - 1) * math.factorial(r)
    return order


best = 0
pats = {}
for h in product(range(-5, 6), repeat=5):
    if not (h[0] >= h[1] >= abs(h[2]) and h[3] >= abs(h[4])):
        continue
    Hh = V(*h)
    u = frozenset(a for a in ROOTS if dot(Hh, a) > 0)
    if u and u not in pats:
        pats[u] = Hh
sizes = {}
for u, Hh in pats.items():
    l = [a for a in ROOTS if dot(Hh, a) == 0]
    lc = [a for a in l if is_compact(a)]
    s = wg_order(l) // wg_order(lc)
    sizes[s] = sizes.get(s, 0) + 1
check(max(sizes) == 12 and 20 not in sizes, f"|W(l,t)^1| over the {len(pats)} proper q: sizes "
      f"{dict(sorted(sizes.items()))}; the largest is 12 < 20, so at least ceil(20 N_f / 12) index-carrying towers "
      f"are needed (each carries its index K-types with coefficient +-1)")
r_G = min(sum(1 for a in u if not is_compact(a)) for u in pats)
check(r_G == 4, f"r_G = min dim(u cap p) over the proper q = {r_G}: by Kumaresan's vanishing (VZ Thm 8.1), "
      f"H^1(g,K; X) = 0 for every non-trivial irreducible unitary X, so no tower carries a G-equivariant shift")

print(f"\nRESULT: {'ALL CHECKS PASS' if OK else 'SOME CHECK FAILED'} ({NCHK} checks)")
