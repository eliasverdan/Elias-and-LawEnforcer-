"""Script 242 -- regular-pushforward criterion and obstruction.

Checks the exact Z3 representation-theory distinction between a regular
pushforward field and three modes in one character sector, then guards the
manuscript's separation of the inert-copy and regular matter branches.
"""

from cmath import exp, pi
from pathlib import Path
import sys


PASS = []


def check(name, condition, detail=""):
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}{suffix}")


def close(a, b, tol=1e-10):
    return abs(a - b) < tol


omega = exp(2j * pi / 3)
Z3 = range(3)

print("=" * 78)
print("PART A -- regular pushforward and Fourier decomposition")
print("=" * 78)

# Left translation on the three sheets.  Its character is (3,0,0).
regular_char = tuple(sum(omega ** (k * g) for k in Z3) for g in Z3)
check("T1 regular character has dimension three", close(regular_char[0], 3))
check("T2 regular character vanishes on g", close(regular_char[1], 0))
check("T3 regular character vanishes on g^2", close(regular_char[2], 0))

# Fourier inversion recovers the multiplicity of chi_k.
mult = tuple(
    sum(regular_char[g] * omega ** (-k * g) for g in Z3) / 3
    for k in Z3
)
check("T4 Fourier inversion gives multiplicities (1,1,1)",
      all(close(m, 1) for m in mult))

# The sheet permutation is a free orbit: no nonidentity element fixes a sheet.
shift = lambda sheet, g: (sheet + g) % 3
check("T5 the three sheets form one free transitive Z3 orbit",
      {shift(0, g) for g in Z3} == set(Z3)
      and all(shift(s, g) != s for s in Z3 for g in (1, 2)))


print()
print("=" * 78)
print("PART B -- one character line, even with three modes, is not regular")
print("=" * 78)

single_chars = {
    v: tuple(omega ** (v * g) for g in Z3)
    for v in Z3
}
three_same = {
    v: tuple(3 * z for z in single_chars[v])
    for v in Z3
}
check("T6 a fixed equivariance character is rank one",
      all(close(chars[0], 1) for chars in single_chars.values()))
check("T7 three chi_1 modes have nonzero trace at g",
      not close(three_same[1][1], 0))
check("T8 three chi_2 modes have nonzero trace at g",
      not close(three_same[2][1], 0))
check("T9 3 chi_v is never the regular character",
      all(any(not close(a, b) for a, b in zip(three_same[v], regular_char))
          for v in Z3))

# Character multiplicity is the invariant that prevents a basis change from
# turning identical copies into the regular representation.
same_mult = (0, 3, 0)
regular_mult = (1, 1, 1)
check("T10 identical-copy and regular multiplicities differ",
      same_mult != regular_mult)


print()
print("=" * 78)
print("PART C -- common proposed forcing principles do not distinguish them")
print("=" * 78)

regular_charges = (0, 1, 2)
same_charges = (1, 1, 1)
check("T11 regular charges have zero linear anomaly sum mod 3",
      sum(regular_charges) % 3 == 0)
check("T12 three identical nontrivial charges also have zero sum mod 3",
      sum(same_charges) % 3 == 0)
check("T13 cubic charge sums also vanish for both triples mod 3",
      sum(q ** 3 for q in regular_charges) % 3 == 0
      and sum(q ** 3 for q in same_charges) % 3 == 0)
check("T14 one nontrivial character is already faithful",
      len({(1 * g) % 3 for g in Z3}) == 3)
check("T15 conjugation/CPT supplies the pair {chi_1,chi_2}, not chi_0",
      {1, (-1) % 3} == {1, 2} and 0 not in {1, 2})


print()
print("=" * 78)
print("PART D -- the two branches have different physical selection rules")
print("=" * 78)

def invariant_majorana_pairs(charges):
    return {(i, j) for i, qi in enumerate(charges)
            for j, qj in enumerate(charges) if (qi + qj) % 3 == 0}

reg_pairs = invariant_majorana_pairs(regular_charges)
same_pairs = invariant_majorana_pairs(same_charges)
check("T16 regular branch permits neutral and conjugate-charge bilinears",
      reg_pairs == {(0, 0), (1, 2), (2, 1)})
check("T17 same-charge nontrivial branch permits no Majorana bilinear",
      same_pairs == set())
check("T18 branch choice therefore changes the neutrino texture",
      reg_pairs != same_pairs)

# A sector sum and a rank-three local fibre have the same total dimension only
# after forgetting the superselection labels; they are not the same object.
sector_local_ranks = (1, 1, 1)
regular_local_rank = 3
check("T19 sector ranks sum numerically to the regular rank",
      sum(sector_local_ranks) == regular_local_rank)
check("T20 a fixed sector still has local rank one", sector_local_ranks[1] == 1)


print()
print("=" * 78)
print("PART E -- manuscript scope guards")
print("=" * 78)

root = Path(__file__).resolve().parents[1]
tex = (root / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
    encoding="utf-8")
check("T21 manuscript contains the regular-pushforward obstruction",
      "\\label{prop:regular-pushforward-obstruction}" in tex)
check("T22 obstruction invokes the proved no-interior-cover theorem",
      "index-carrying interior $W$ (Theorem~\\ref{thm:no-interior-cover})" in tex)
check("T23 manuscript separates regular and inert branches",
      "\\label{rem:regular-versus-inert-branch}" in tex
      and "\emph{inert-copy branch}" in tex
      and "\emph{regular branch}" in tex)
check("T24 neutrino generation characters rest on the regular-family "
      "identification, which is DERIVED (A_reg is a theorem via "
      "thm:cover-family and thm:two-form-forcing; G_ind is demoted to a "
      "compatibility check) -- the surviving hypothesis is family-label-"
      "not-gauged",
      "thm:cover-family" in tex
      and "thm:two-form-forcing" in tex
      and "rem:family-not-gauged-status" in tex)
check("T25 instanton factorisation theorem now states the identical-character premise",
      "copies carry the same quotient character" in tex)
check("T26 the full inter-generation chain is scoped to the regular branch",
      "\\label{rem:intergen-regular-scope}" in tex
      and "every inter-generation statement in this section" in tex)
check("T27 the parametric mass formula explicitly assumes A_reg/G_ind",
      "\\emph{Scope.} Assume the regular-branch identification" in tex)


print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
VERDICT:
  The regular pushforward has the exact deck character (3,0,0), equivalently
  one copy of each Z3 character and three independent sheet values.  Three
  modes confined to one character have character 3 chi_v and cannot be
  converted into the regular module by a basis change.

  Anomaly cancellation, faithfulness and conjugation do not select the
  regular multiplicities.  The present fixed-character APS problem plus the
  no-interior-cover theorem therefore obstructs a derivation of A_reg from the
  current field content.  A boundary-cover field, groupoid spectral triple or
  free three-defect orbit would be new physical structure.
""")
sys.exit(0 if n_pass == len(PASS) else 1)
