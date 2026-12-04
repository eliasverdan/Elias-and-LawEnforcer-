"""Door H8: exact minima of the good-range bottom layers, by class (../NOTE.md section 3.2; 16 Oct 2026).

Exact arithmetic (fractions). h8_aq_modules.py Q2 found the smallest good-range bottom layers inside a lambda-box. Here the
search runs the other way and needs no box: for every K-dominant weight mu of P with C_K(mu) below a ceiling, and every
proper theta-stable q (excluding the Borel ones, which are the discrete series), lambda = mu - 2 rho(u cap p) is solved
exactly and tested (a character of l in P, good range). Checks:
  G1  For each omega-class the smallest C_K of a good-range bottom layer, with the (q, lambda) attaining it; the
      ceiling is above it, so the minimum is certified. Discrete series (Borel q) are covered by h8_discrete_series D5.
  G2  No Standard-Model K-type is a good-range bottom layer (control on h8_dirac S3's general statement).
"""
import pathlib
import sys
from fractions import Fraction as Fr
from itertools import product

sys.stdout.reconfigure(newline="\n")
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

from h8_common import (CHI_NAME, ROOTS, SM_KTYPES, V, add, casimir_k, chambers, chi_omega, dot, fmt,  # noqa: E402
                       is_compact, is_k_dominant, is_weight, ps_label, scal, sub)

OK = True
NCHK = 0


def check(cond, label):
    global OK, NCHK
    NCHK += 1
    OK &= bool(cond)
    print(f"  [{'ok' if cond else 'FAIL'}] {label}", flush=True)


CH = chambers()
pats = {}
for h in product(range(-5, 6), repeat=5):
    if not (h[0] >= h[1] >= abs(h[2]) and h[3] >= abs(h[4])):
        continue
    H = V(*h)
    u = frozenset(a for a in ROOTS if dot(H, a) > 0)
    if u not in pats:
        pats[u] = H
QS = []
for u, H in pats.items():
    l = [a for a in ROOTS if dot(H, a) == 0]
    if not u or len(l) == 0:                   # skip q = g and the Borel q (discrete series)
        continue
    up = [a for a in u if not is_compact(a)]
    two_rho_up = tuple(sum(c) for c in zip(*up)) if up else V(0, 0, 0, 0, 0)
    ch = next(c for c in CH if u <= c["pos"])
    QS.append((H, u, l, two_rho_up, ch["rho"]))
print(f"{len(QS)} proper non-Borel theta-stable q", flush=True)

CEIL = Fr(70)
cands = []
halves = [Fr(k, 2) for k in range(-20, 21)]
for x1 in halves:
    if x1 < 0:
        continue
    for x2 in halves:
        if not (0 <= x2 <= x1):
            continue
        for x3 in halves:
            if abs(x3) > x2:
                continue
            for x4 in halves:
                if x4 < 0:
                    continue
                for x5 in halves:
                    if abs(x5) > x4:
                        continue
                    mu = (x1, x2, x3, x4, x5)
                    if is_weight(mu) and casimir_k(mu) < CEIL:
                        cands.append(mu)
print(f"{len(cands)} K-dominant weights of P with C_K < {CEIL}", flush=True)

best = {}
hits_sm = []
for mu in cands:
    for H, u, l, two_rho_up, rho in QS:
        lam = sub(mu, two_rho_up)
        if any(dot(lam, a) != 0 for a in l) or not is_weight(lam):
            continue
        if min(dot(add(lam, rho), a) for a in u) <= 0:
            continue
        cls, ck = chi_omega(mu), casimir_k(mu)
        if cls not in best or ck < best[cls][0]:
            best[cls] = (ck, mu, H, lam)
        if mu in SM_KTYPES.values():
            hits_sm.append((mu, H, lam))

print("\nG1  Smallest good-range bottom layer by class (exact; Borel q excluded)")
for cls in range(4):
    if cls not in best:
        print(f"  omega {CHI_NAME[cls]}: none below C_K = {CEIL}")
        continue
    ck, mu, H, lam = best[cls]
    print(f"  omega {CHI_NAME[cls]}: C_K = {ck}: {ps_label(mu)} hw {fmt(mu)}, from H = {fmt(H)}, lambda = {fmt(lam)}")
check(all(c in best and best[c][0] < CEIL for c in range(4)), f"every class attains its minimum below the ceiling "
      f"{CEIL}, so each minimum is certified")
check(best[0][0] == 32 and best[2][0] == 45 and best[1][0] == Fr(261, 4) and best[3][0] == Fr(261, 4),
      "the minima agree with h8_aq_modules Q2's box search: 32, 45, 261/4, 261/4")

print("\nG2  Standard-Model K-types as good-range bottom layers")
check(not hits_sm, "none (consistent with the Dirac bounds of h8_dirac S3)")

print(f"\nRESULT: {'ALL CHECKS PASS' if OK else 'SOME CHECK FAILED'} ({NCHK} checks)")
