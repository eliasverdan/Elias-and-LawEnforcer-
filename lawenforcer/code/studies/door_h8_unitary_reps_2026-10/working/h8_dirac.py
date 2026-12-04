"""Door H8: the spin module of p, the Dirac index of the finite 16, and Dirac-inequality bounds (../NOTE.md
sections 2 and 5; 16 Oct 2026).

Exact arithmetic (fractions). Tensor products by the Brauer-Klimyk (Racah-Speiser) formula for K = Spin(6) x Spin(4)
(h8_common.tensor_racah_speiser), cross-checked against Freudenthal weight multiplicities on small cases. The
theory used (located in L2, item 6): Parthasarathy's D^2 = -(Omega_g + |rho|^2) + (Omega_{k_Delta} + |rho_c|^2), so
on the K-type gamma of X (x) S, for X with infinitesimal character Lambda, D^2 = |gamma + rho_c|^2 - |Lambda|^2;
for unitary X, D^2 >= 0 (the Dirac inequality); Huang-Pandzic: a K-type gamma of the Dirac cohomology forces
Lambda to be W-conjugate to gamma + rho_c; the Dirac index I(X) = X (x) S+ - X (x) S- depends only on X|_K.
Checks:
  S0  Control of the Racah-Speiser routine against Freudenthal weight multisets.
  S1  The spin module S of p (dim 2^12 = 4096) restricted to K is the sum over the 20 chambers C of the K-types
      rho_n(C) = rho_C - rho_c, each once; S+ / S- by the parity of the number of positive noncompact roots
      changed relative to a base chamber.
  S2  The Dirac index of the finite-dimensional 16 (the family's Cl(6,4) half-spin module): 16|_K (x) (S+ - S-) is
      the signed sum of the 20 K-types w_C(rho + varpi_16) - rho_c, all with |gamma + rho_c|^2 = 165/4; the same
      for the trivial representation (S+ - S-) at |rho|^2 = 30.
  S3  Dirac-inequality bounds B(mu) = min over K-types gamma of mu (x) S of |gamma + rho_c|^2: a unitary
      representation with real infinitesimal character Lambda containing mu has |Lambda|^2 <= B(mu). Control: the
      minimal representation (infinitesimal character (3,2,1,1,0) up to order, |Lambda|^2 = 15; KO-I Thm 3.6.1 via
      L1) contains (1,2,2) and its rungs, so their bounds must be >= 15.
"""
import pathlib
import sys
from fractions import Fraction as Fr
from itertools import combinations

sys.stdout.reconfigure(newline="\n")
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

from h8_common import (RHO_C, RHO_STD, SM_KTYPES, V, VARPI_16, act, add, chambers, decompose_k, dot,  # noqa: E402
                       fmt, k_weights, kdim, ps_label, sub, tensor_racah_speiser)

OK = True
NCHK = 0


def check(cond, label, quiet=False):
    global OK, NCHK
    NCHK += 1
    OK &= bool(cond)
    if not quiet or not cond:
        print(f"  [{'ok' if cond else 'FAIL'}] {label}", flush=True)


def n2(g):
    y = add(g, RHO_C)
    return dot(y, y)


CH = chambers()
C0 = CH[0]
posn0 = list(C0["posn"])
ZERO = V(0, 0, 0, 0, 0)

# ---------------------------------------------------------------- S0
print("S0  Racah-Speiser control against Freudenthal", flush=True)
for a, b in ((V(Fr(1, 2), Fr(1, 2), Fr(1, 2), Fr(1, 2), Fr(1, 2)), V(1, 0, 0, 1, 0)),
             (V(0, 0, 0, 1, 0), V(1, 0, 0, 1, 0)), (V(1, 1, 1, 1, -1), V(0, 0, 0, 1, 0))):
    wa, wb = k_weights(a), k_weights(b)
    prod = {}
    for x, mx in wa.items():
        for y, my in wb.items():
            prod[add(x, y)] = prod.get(add(x, y), 0) + mx * my
    check(decompose_k(prod) == tensor_racah_speiser(a, wb), f"{ps_label(a)} (x) {ps_label(b)}: Racah-Speiser = "
          f"weight-multiset decomposition: {', '.join(f'{ps_label(k)}x{v}' for k, v in tensor_racah_speiser(a, wb).items())}")

# ---------------------------------------------------------------- S1
print("\nS1  The spin module of p restricted to K", flush=True)
Splus, Sminus = {}, {}
for r in range(13):
    for A in combinations(range(12), r):
        w = C0["rho_n"]
        for k in A:
            w = sub(w, posn0[k])
        tgt = Splus if r % 2 == 0 else Sminus
        tgt[w] = tgt.get(w, 0) + 1
check(sum(Splus.values()) + sum(Sminus.values()) == 4096, "4096 weights rho_n(C0) - (sums of subsets of the 12 "
      "positive noncompact roots)")
Sall = {w: Splus.get(w, 0) + Sminus.get(w, 0) for w in set(Splus) | set(Sminus)}
SmS = {w: Splus.get(w, 0) - Sminus.get(w, 0) for w in set(Splus) | set(Sminus)}
decS = tensor_racah_speiser(ZERO, Sall)
decSp = tensor_racah_speiser(ZERO, Splus)
decSm = tensor_racah_speiser(ZERO, Sminus)
check(decS == {c["rho_n"]: 1 for c in CH}, "S|_K = sum over the 20 chambers of the K-type rho_n(C) = rho_C - rho_c, "
      "each once (Parthasarathy / Kostant; Huang 2015 Lemma 2.1 via L2)")
check(sum(kdim(x) for x in decS) == 4096, "the 20 dimensions add up to 4096")


def parity(c):
    return len(set(c["posn"]) - set(posn0)) % 2


check(all((decSp.get(c["rho_n"], 0), decSm.get(c["rho_n"], 0)) == ((1, 0) if parity(c) == 0 else (0, 1))
          for c in CH), "rho_n(C) lies in S+ iff an even number of positive noncompact roots differ from C0's")
for c in CH:
    print(f"     {ps_label(c['rho_n']):14s} hw {fmt(c['rho_n']):22s} dim {kdim(c['rho_n'])!s:>4}  in S"
          f"{'+' if parity(c) == 0 else '-'}")

# ---------------------------------------------------------------- S2
print("\nS2  Dirac index of the finite 16 and of the trivial representation", flush=True)
fam = [SM_KTYPES["(4,2,1) family, left"], SM_KTYPES["(4b,1,2) family, right"]]
w16 = {}
for signs in range(32):
    s = tuple(Fr(1, 2) if not (signs >> k) & 1 else Fr(-1, 2) for k in range(5))
    if sum(1 for t in s if t < 0) % 2 == 0:
        w16[s] = 1
check(decompose_k(w16) == {fam[0]: 1, fam[1]: 1}, "16|_K = (4,2,1) + (4b,1,2): the family")
DI16 = {}
for mu in fam:
    for g, m in tensor_racah_speiser(mu, SmS).items():
        DI16[g] = DI16.get(g, 0) + m
DI16 = {k: v for k, v in DI16.items() if v}
expected = {}
for c in CH:
    g = sub(act(c["w"], add(RHO_STD, VARPI_16), tuple(range(5))), RHO_C)
    expected[g] = expected.get(g, 0) + (1 if parity(c) == 0 else -1)
check(DI16 == expected, "16|_K (x) (S+ - S-) = sum over C of (+-) E_{w_C(rho + varpi_16) - rho_c}: 20 K-types "
      "(Huang-Kang-Pandzic's formula for a finite-dimensional module)")
check({n2(g) for g in DI16} == {Fr(165, 4)}, "every K-type of DI(16) has |gamma + rho_c|^2 = 165/4 = "
      "|rho + varpi_16|^2")
print("     the 20 signed K-types of DI(16):")
for g, m in sorted(DI16.items(), key=lambda t: (-t[1], ps_label(t[0]))):
    print(f"       {'+' if m > 0 else '-'} {ps_label(g):14s} hw {fmt(g)}")
DI1 = tensor_racah_speiser(ZERO, SmS)
check(DI1 == {c["rho_n"]: (1 if parity(c) == 0 else -1) for c in CH} and {n2(g) for g in DI1} == {Fr(30)},
      "trivial representation: S+ - S- is the signed sum of the 20 rho_n(C), all at |gamma + rho_c|^2 = 30")

# ---------------------------------------------------------------- S3
print("\nS3  Dirac-inequality bounds B(mu) = min |gamma + rho_c|^2 over gamma in mu (x) S", flush=True)
targets = dict(SM_KTYPES)
targets.update({"minimal rep rung 1 (6,3,3)": V(1, 0, 0, 2, 0), "minimal rep rung 2 (20',4,4)": V(2, 0, 0, 3, 0),
                "trivial K-type (1,1,1)": ZERO})
bounds = {}
for name, mu in targets.items():
    dec = tensor_racah_speiser(mu, Sall)
    check(all(m > 0 for m in dec.values()) and sum(m * kdim(g) for g, m in dec.items()) == kdim(mu) * 4096,
          f"{name}: mu (x) S has positive multiplicities and dimension {kdim(mu)} x 4096", quiet=True)
    b = min(n2(g) for g in dec)
    arg = sorted(ps_label(g) for g in dec if n2(g) == b)
    bounds[name] = b
    print(f"  {name:30s} {ps_label(mu):12s} B = {b!s:>6} = {float(b):7.3f}   attained at {', '.join(arg)}")
print(f"  [ok] every mu (x) S has positive multiplicities and the right dimension ({len(targets)} cases)")
for name in ("(1,2,2) EW bidoublet", "minimal rep rung 1 (6,3,3)", "minimal rep rung 2 (20',4,4)"):
    check(bounds[name] >= 15, f"control: the minimal representation (|Lambda|^2 = 15) contains {name.split()[0]}"
          f"{' ' + name.split()[-1] if 'rung' in name else ''}: B = {bounds[name]} >= 15")
check(bounds["trivial K-type (1,1,1)"] == 30, "control: the trivial representation (|Lambda|^2 = |rho|^2 = 30) "
      "saturates its bound, B(1,1,1) = 30")
print("  Consequences for unitary representations with real infinitesimal character Lambda:")
for name in SM_KTYPES:
    b = bounds[name]
    print(f"     {name:28s}: |Lambda|^2 <= {b!s:>6};  inf. char. rho (|.|^2 = 30): "
          f"{'allowed' if b >= 30 else 'excluded'};  the finite 16's (165/4): "
          f"{'allowed' if b >= Fr(165, 4) else 'excluded'}")

print(f"\nRESULT: {'ALL CHECKS PASS' if OK else 'SOME CHECK FAILED'} ({NCHK} checks)")
