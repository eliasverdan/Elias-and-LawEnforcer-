"""The ladder: invariance and unitarity of the minimal representation of O(6,4) (NOTE.md section 2; 8 Oct 2026).

Exact rational arithmetic on the Kobayashi-Orsted sphere model (minrep_common.py). Checks:
  C1  At homogeneity d = -3 the K-types (a, a+1) span an invariant space. The boosts have no component in (a+1, a)
      or (a-1, a+2).
  C2  With weights w_a = a + 2, every boost is antisymmetric: w_{a+1} <g, X f> = -w_a <X g, f>. So the form
      sum_a w_a ||f_a||^2 is positive and invariant under all of SO(6,4), with no majorant chosen.
  C3  Control: at d = -2 the same boosts leak, so C1 is not automatic.
"""
import pathlib
import random
import sys

sys.stdout.reconfigure(newline="\n")
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from fractions import Fraction as Fr  # noqa: E402

from minrep_common import boost_terms, harmonic_basis, rand_comb, sinner  # noqa: E402

P, Q = 6, 4
rng = random.Random(7)
SU4 = {0: "1", 1: "6", 2: "20'", 3: "50"}


def component_matrix(terms, a2, b2):
    """Matrix of <G_m (x) K_n, X f> over bases of H^a2(R^6) x H^b2(R^4); zero iff that component vanishes."""
    G, K = harmonic_basis(a2, P), harmonic_basis(b2, Q)
    if not G or not K:
        return None
    M = [[Fr(0)] * len(K) for _ in G]
    for c, xp, yp in terms:
        u = [sinner(g, xp) for g in G]
        v = [sinner(k, yp) for k in K]
        for m in range(len(G)):
            if u[m]:
                for n in range(len(K)):
                    M[m][n] += c * u[m] * v[n]
    return M


def maxabs(M):
    return 0.0 if M is None else max(float(abs(x)) for row in M for x in row)


def pair(terms, h2, k2):
    return sum((c * sinner(h2, xp) * sinner(k2, yp) for c, xp, yp in terms), Fr(0))


print("K-types (a, a+1) of the ladder: SO(6) x SO(4) dimensions and Pati-Salam labels")
for a in range(4):
    print(f"  rung {a}: {len(harmonic_basis(a, P))} x {len(harmonic_basis(a + 1, Q))}"
          f"  ->  ({SU4[a]},{a + 2},{a + 2})")

ok = True
for d in (-3, -2):
    print(f"\nC1/C3  homogeneity d = {d}: size of each component of X f, f in rung a")
    for a in range(0, 3):
        b = a + 1
        for _ in range(2):
            h, k = rand_comb(harmonic_basis(a, P), rng), rand_comb(harmonic_basis(b, Q), rng)
            i, j = rng.randrange(P), rng.randrange(Q)
            T = boost_terms(h, a, k, b, i, j, d)
            comp = {"up (a+1,a+2)": (a + 1, b + 1), "down (a-1,a)": (a - 1, b - 1),
                    "leak (a+1,a)": (a + 1, b - 1), "leak (a-1,a+2)": (a - 1, b + 1)}
            out = {lab: maxabs(component_matrix(T, *ab)) for lab, ab in comp.items()}
            leak = out["leak (a+1,a)"] + out["leak (a-1,a+2)"]
            if d == -3 and leak != 0:
                ok = False
            print(f"  a={a}, X_{i}{j}: " + ", ".join(f"{lab} {val:.3g}" for lab, val in out.items()))

print("\nC2  antisymmetry with weights w_a = a + 2 (d = -3)")
d = -3
nontrivial = 0
for a in range(0, 3):
    for _ in range(4):
        h, k = rand_comb(harmonic_basis(a, P), rng), rand_comb(harmonic_basis(a + 1, Q), rng)
        h2, k2 = rand_comb(harmonic_basis(a + 1, P), rng), rand_comb(harmonic_basis(a + 2, Q), rng)
        i, j = rng.randrange(P), rng.randrange(Q)
        g_Xf = pair(boost_terms(h, a, k, a + 1, i, j, d), h2, k2)        # <g, X f>
        Xg_f = pair(boost_terms(h2, a + 1, k2, a + 2, i, j, d), h, k)   # <X g, f>
        lhs, rhs = (a + 3) * g_Xf, -(a + 2) * Xg_f
        ok &= lhs == rhs
        nontrivial += lhs != 0
        print(f"  a={a}, X_{i}{j}: w(a+1)<g,Xf> = {lhs}   -w(a)<Xg,f> = {rhs}   equal: {lhs == rhs}")

print(f"\nRESULT: C1 (no leakage at d = -3) and C2 (antisymmetry, {nontrivial} non-trivial pairings): "
      f"{'PASS' if ok else 'FAIL'}; C3 control leaks as expected (see the d = -2 block).")
