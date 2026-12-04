"""Door H8: the cohomologically induced modules A_q(lambda) of Spin_0(6,4) (../NOTE.md section 3.2; 16 Oct 2026).

Exact arithmetic (fractions); SymPy for ranks and nullspaces. Conventions of Vogan-Zuckerman / Knapp-Vogan (as
located in L2): q = l + u is the theta-stable parabolic of a Delta_c^+-dominant H in the compact Cartan;
lambda is a character of l (lambda orthogonal to Delta(l), lambda in the weight lattice P); A_q(lambda) has
infinitesimal character lambda + rho; the bottom-layer K-type is mu = lambda + 2 rho(u cap p), and every K-type is
mu + (a sum of weights of u cap p). Ranges, for all alpha in Delta(u):
  good  <lambda + rho, alpha> > 0;   weakly good  >= 0;   fair  <lambda + rho(u), alpha> > 0;   weakly fair  >= 0.
Checks:
  Q1  The theta-stable parabolics up to K-conjugacy (distinct root patterns of dominant H); the real form of l.
  Q2  For every q (except the Borel ones, which are the discrete series of h8_discrete_series.py), every lambda in a
      box within the weakly fair range: the bottom layer mu when it is K-dominant, its Pati-Salam label, K-Casimir,
      omega's class and the range. The smallest bottom layers per class.
  Q3  Which Standard-Model K-types occur as bottom layers, for which q, lambda and range.
  Q4  The maximal parabolics: the ladders of bottom layers along lambda, and the rung directions Delta(u cap p).
"""
import pathlib
import sys
from fractions import Fraction as Fr
from itertools import product

sys.stdout.reconfigure(newline="\n")
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import sympy as sp  # noqa: E402

from h8_common import (CHI_NAME, POS_C, RHO_C, ROOTS, SM_KTYPES, V, add, casimir_k, chambers, chi_omega,  # noqa: E402
                       dot, fmt, is_compact, is_k_dominant, is_weight, kdim, ps_label, scal, sub)

OK = True
NCHK = 0


def check(cond, label, quiet=False):
    global OK, NCHK
    NCHK += 1
    OK &= bool(cond)
    if not quiet or not cond:
        print(f"  [{'ok' if cond else 'FAIL'}] {label}")


CH = chambers()
SM_SET = {v: k for k, v in SM_KTYPES.items()}

# ---------------------------------------------------------------- Q1: theta-stable parabolics
pats = {}
rng = range(-5, 6)
for h in product(rng, repeat=5):
    if not (h[0] >= h[1] >= abs(h[2]) and h[3] >= abs(h[4])):
        continue
    H = V(*h)
    u = frozenset(a for a in ROOTS if dot(H, a) > 0)
    if u not in pats:
        pats[u] = H


def components(roots):
    roots = list(roots)
    comp, seen = [], set()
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
        comp.append(cur)
    return comp


def real_form(comp):
    n = len(comp)
    nc = sum(1 for a in comp if not is_compact(a))
    rk = sp.Matrix([[int(t) for t in a] for a in comp]).rank()
    if n == rk * (rk + 1):                     # type A_rk: su(p,q) with p + q = rk + 1, noncompact roots 2pq
        m = rk + 1
        pq = [(p, m - p) for p in range(m, -1, -1) if 2 * p * (m - p) == nc and p >= m - p]
        p, q = pq[0]
        return f"su({p},{q})" if q else f"su({p})"
    if n == 2 * rk * (rk - 1) and rk >= 3:     # type D_rk: so(2a, 2b), noncompact roots 4ab... (a + b = rk)
        ab = [(a, rk - a) for a in range(rk, -1, -1) if 4 * a * (rk - a) == nc and a >= rk - a]
        a, b = ab[0]
        return f"so({2 * a},{2 * b})" if b else f"so({2 * a})"
    return f"[{n} roots, rank {rk}]"


def l_type(lroots):
    comps = components(lroots)
    ss_rank = sp.Matrix([[int(t) for t in a] for a in lroots]).rank() if lroots else 0
    parts = sorted(real_form(c) for c in comps)
    return " + ".join(parts + [f"u(1)^{5 - ss_rank}"] if 5 - ss_rank else parts), 5 - ss_rank


QS = []
for u, H in pats.items():
    l = [a for a in ROOTS if dot(H, a) == 0]
    up = [a for a in u if not is_compact(a)]
    two_rho_up = tuple(sum(c) for c in zip(*up)) if up else V(0, 0, 0, 0, 0)
    rho_u = scal(Fr(1, 2), tuple(sum(c) for c in zip(*u))) if u else V(0, 0, 0, 0, 0)
    comp_c = [c for c in CH if u <= c["pos"]]
    lt, zdim = l_type(l)
    QS.append({"H": H, "u": u, "l": l, "up": up, "2rup": two_rho_up, "rho_u": rho_u, "ch": comp_c[0] if comp_c else
               None, "ltype": lt, "zdim": zdim})
QS.sort(key=lambda q: (q["zdim"], len(q["up"]), q["ltype"]))
print("Q1  Theta-stable parabolics q = l + u up to K-conjugacy (one per root pattern of a Delta_c^+-dominant H)")
check(all(q["ch"] is not None for q in QS), f"{len(QS)} patterns; each lies in a positive system containing the "
      f"compact one (so rho = rho(l) + rho(u) is defined)")
check(sum(1 for q in QS if q["zdim"] == 5) == 20, "the 20 Borel patterns are the 20 discrete-series chambers")
check(sum(1 for q in QS if q["zdim"] == 0) == 1, "one pattern with u = 0 (q = g)")
for q in QS:
    if q["zdim"] in (1, 2):
        print(f"     H = {fmt(q['H']):26s} l0 = {q['ltype']:34s} dim(u cap p) = {len(q['up']):2d}  2rho(u cap p) = "
              f"{fmt(q['2rup'])} = {ps_label(q['2rup'])}")
print(f"  (patterns by dim of the centre of l: " + ", ".join(
    f"{z}: {sum(1 for q in QS if q['zdim'] == z)}" for z in range(6)) + ")")


# ---------------------------------------------------------------- Q2: characters lambda and bottom layers
def char_basis(lroots):
    if not lroots:
        return [list(map(Fr, row)) for row in sp.eye(5).tolist()]
    M = sp.Matrix([[int(t) for t in a] for a in lroots])
    ns = M.nullspace()
    out = []
    for v in ns:
        v = v / max(abs(t) for t in v)
        out.append([Fr(int(sp.fraction(t)[0]), int(sp.fraction(t)[1])) for t in v])
    return out


RANGE_R = {1: 12, 2: 8, 3: 5, 4: 3}
records = []
for q in QS:
    if q["zdim"] in (0, 5):
        continue
    B = char_basis(q["l"])
    check(len(B) == q["zdim"] and all(dot(tuple(b), a) == 0 for b in B for a in q["l"]),
          "character basis orthogonal to Delta(l)", quiet=True)
    R = RANGE_R[q["zdim"]]
    vals = [Fr(k, 2) for k in range(-2 * R, 2 * R + 1)]
    rho = q["ch"]["rho"]
    for t in product(vals, repeat=len(B)):
        lam = tuple(sum((t[j] * B[j][k] for j in range(len(B))), Fr(0)) for k in range(5))
        if not is_weight(lam):
            continue
        wf = [dot(add(lam, q["rho_u"]), a) for a in q["u"]]
        if min(wf) < 0:
            continue
        mu = add(lam, q["2rup"])
        if not is_k_dominant(mu):
            continue
        gd = [dot(add(lam, rho), a) for a in q["u"]]
        rngname = ("good" if min(gd) > 0 else "weakly good" if min(gd) == 0 else
                   "fair" if min(wf) > 0 else "weakly fair")
        records.append((q, lam, mu, rngname))
print(f"\nQ2  Bottom layers in the weakly fair range ({len(records)} (q, lambda) pairs with a K-dominant bottom layer;")
print("    lambda boxes: |t| <= 12, 8, 5, 3 for centres of dimension 1, 2, 3, 4)")
for cls in range(4):
    for rn in ("good", "any weakly fair"):
        sel = [r for r in records if chi_omega(r[2]) == cls and (rn != "good" or r[3] == "good")]
        if not sel:
            print(f"  omega {CHI_NAME[cls]}, {rn}: none in the box")
            continue
        ck = min(casimir_k(r[2]) for r in sel)
        best = sorted({(ps_label(r[2]), r[0]["ltype"], fmt(r[1]), r[3]) for r in sel if casimir_k(r[2]) == ck})
        print(f"  omega {CHI_NAME[cls]}, {rn:15s}: min C_K = {ck}: " + "; ".join(
            f"{b[0]} from l0 = {b[1]}, lambda = {b[2]} ({b[3]})" for b in best[:4]))

print("\nQ3  Standard-Model K-types as bottom layers (exact, every lambda): lambda = mu - 2 rho(u cap p) must be")
print("    a character of l (orthogonal to Delta(l), in P) in the weakly fair range")
q3hits = []
for name, smu in SM_KTYPES.items():
    found = False
    for q in QS:
        if q["zdim"] == 0:
            continue
        lam = sub(smu, q["2rup"])
        if not is_weight(lam) or any(dot(lam, a) != 0 for a in q["l"]):
            continue
        wf = [dot(add(lam, q["rho_u"]), a) for a in q["u"]]
        if min(wf) < 0:
            continue
        gd = [dot(add(lam, q["ch"]["rho"]), a) for a in q["u"]]
        rn = ("good" if min(gd) > 0 else "weakly good" if min(gd) == 0 else
              "fair" if min(wf) > 0 else "weakly fair")
        found = True
        q3hits.append((name, q, lam, rn))
        print(f"  {name:28s}: l0 = {q['ltype']:30s} H = {fmt(q['H'])}, lambda = {fmt(lam)}, {rn};"
              f" infinitesimal character {fmt(add(lam, q['ch']['rho']))}")
    if not found:
        print(f"  {name:28s}: never a bottom layer of a weakly fair A_q(lambda)")
box_hits = {(r[2], id(r[0])) for r in records if r[2] in SM_SET}
exact_hits = {(SM_KTYPES[h[0]], id(h[1])) for h in q3hits}
check(box_hits <= exact_hits, "the box search of Q2 finds no SM bottom layer that the exact solve misses")

print("\nQ3b Necessary condition for an SM K-type to occur at all in a weakly fair A_q(lambda), every lambda:")
print("    every K-type nu satisfies <nu, rho(u)> >= b_q := <2 rho(u cap p) - rho(u), rho(u)>, since")
print("    <lambda + rho(u), alpha> >= 0 on Delta(u) gives <lambda + rho(u), rho(u)> >= 0, and <beta, rho(u)> > 0")
print("    for beta in Delta(u)")
check(all(dot(q["rho_u"], a) > 0 for q in QS for a in q["u"]), "<rho(u), alpha> > 0 for every alpha in Delta(u), "
      "every q")
allowed = {}
for name, smu in SM_KTYPES.items():
    ok_q = [q for q in QS if q["zdim"] and dot(smu, q["rho_u"]) >= dot(sub(q["2rup"], q["rho_u"]), q["rho_u"])]
    allowed[name] = ok_q
    print(f"  {name:28s}: not excluded for {len(ok_q):3d} of {len(QS) - 1} q: " + "; ".join(
        sorted({q["ltype"] for q in ok_q}))[:160])

print("\nQ4  Maximal parabolics (centre of l one-dimensional): bottom layers along lambda = t z")
for q in QS:
    if q["zdim"] != 1:
        continue
    sel = sorted([r for r in records if r[0] is q], key=lambda r: casimir_k(r[2]))
    print(f"  l0 = {q['ltype']}, H = {fmt(q['H'])}, dim(u cap p) = {len(q['up'])}, "
          f"2 rho(u cap p) = {ps_label(q['2rup'])}")
    for qq, lam, mu, rn in sel[:6]:
        steps = sorted({casimir_k(add(mu, b)) - casimir_k(mu) for b in qq["up"] if is_k_dominant(add(mu, b))})
        print(f"     lambda = {fmt(lam):26s} {rn:12s} mu = {ps_label(mu):14s} C_K = {casimir_k(mu)!s:>5}  "
              f"steps to mu + beta (beta in u cap p; support only) = {[str(s) for s in steps]}")

print(f"\nRESULT: {'ALL CHECKS PASS' if OK else 'SOME CHECK FAILED'} ({NCHK} checks)")
