"""
Script 203 -- Global negative-index audit for the compactified conformal field.

The DeWitt metric has one negative direction in each pointwise 10-dimensional
fibre.  On the field Hilbert space this produces one negative copy of L^2(M),
not one negative vector.  Compactification makes its Fourier spectrum discrete
but countably infinite.

Consequently the GHP rotation of the whole conformal field cannot be represented
by a rank-one projection P_- on the global Hilbert space.  It is an infinite-mode
contour rotation.  This script compares the two operations explicitly.
"""

import numpy as np


PASS = []


def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}"
          + (f"  --  {detail}" if detail else ""))


print("=" * 78)
print("PART 1 -- FIBREWISE RANK ONE BECOMES GLOBAL INFINITE INDEX")
print("=" * 78)

# A pointwise DeWitt model with 13 positive directions and one conformal
# direction.  Its negative index is indeed one.
j_fibre = np.diag([1.0] * 13 + [-1.0])
check("pointwise DeWitt fundamental symmetry has negative index one",
      int(np.sum(np.linalg.eigvalsh(j_fibre) < 0)) == 1)

# On N independent base/KK modes the global symmetry is I_N tensor J_fibre.
indices = []
for n_modes in (3, 7, 15, 31):
    j_global = np.kron(np.eye(n_modes), j_fibre)
    indices.append(int(np.sum(np.linalg.eigvalsh(j_global) < 0)))
check("global negative index equals the number of field modes",
      indices == [3, 7, 15, 31], f"indices = {indices}")
check("negative index is unbounded as the spectral cutoff is removed",
      all(indices[i+1] > indices[i] for i in range(len(indices)-1)),
      "compact/discrete does not mean finite-index")

print()
print("=" * 78)
print("PART 2 -- THE ACTUAL CONFORMAL CIRCLE USED BY SCRIPT 88")
print("=" * 78)

length = 1.37
t = 1e-3

def momentum(m):
    return 2 * np.pi * m / length

cutoffs = np.array([10, 20, 30, 40])
negative_counts = 2 * cutoffs + 1
check("circle conformal tower has 2M+1 negative modes below cutoff M",
      np.array_equal(negative_counts, np.array([21, 41, 61, 81])),
      f"counts = {negative_counts.tolist()}")

def naive_wrong_sign(mmax):
    modes = np.arange(-mmax, mmax + 1)
    return float(np.sum(np.exp(t * momentum(modes) ** 2)))

naive = np.array([naive_wrong_sign(int(value)) for value in cutoffs])
check("unrotated conformal heat partial sums diverge with the mode cutoff",
      np.all(np.diff(naive) > 0) and naive[-1] > 1e10 * naive[0],
      f"first={naive[0]:.3e}, last={naive[-1]:.3e}")

print()
print("=" * 78)
print("PART 3 -- A RANK-ONE J CORRECTION CANNOT IMPLEMENT GHP")
print("=" * 78)

# Tr_J f = Tr f - 2 Tr(P_- f) with rank(P_-)=1 changes at most one modal
# contribution.  Give it the most favourable choice: subtract twice the largest
# wrong-sign mode at each cutoff.  The remaining sum still diverges.
rank_one_corrected = []
for mmax in cutoffs:
    modes = np.arange(-mmax, mmax + 1)
    terms = np.exp(t * momentum(modes) ** 2)
    rank_one_corrected.append(float(np.sum(terms) - 2 * np.max(terms)))
rank_one_corrected = np.abs(np.array(rank_one_corrected))
check("even the optimal rank-one subtraction leaves a divergent tower",
      rank_one_corrected[-1] > 1e10 * rank_one_corrected[0],
      f"first={rank_one_corrected[0]:.3e}, last={rank_one_corrected[-1]:.3e}")

# The genuine GHP operation flips every conformal quadratic mode and gives the
# ordinary positive theta sum, which converges rapidly.
def ghp_rotated(mmax):
    modes = np.arange(-mmax, mmax + 1)
    return float(np.sum(np.exp(-t * momentum(modes) ** 2)))

rotated = np.array([ghp_rotated(int(value)) for value in (20, 40, 80, 160)])
check("full infinite-mode GHP rotation gives a convergent theta trace",
      abs(rotated[-1] - rotated[-2]) / rotated[-1] < 1e-12,
      f"limit ~ {rotated[-1]:.8f}")
check("rank-one J subtraction and full GHP rotation are inequivalent",
      rank_one_corrected[-1] > 1e10 * rotated[-1])

print()
print("=" * 78)
print("PART 4 -- WHAT H1/H2 DO AND DO NOT SHOW")
print("=" * 78)

# Orthogonality of the pointwise trace and traceless DeWitt sectors is exact,
# but tensoring that one negative line with N scalar modes still gives index N.
trace_vector = np.ones(4)
traceless_vector = np.array([1.0, -1.0, 0.0, 0.0])
check("pointwise trace/traceless orthogonality is exact",
      abs(np.dot(trace_vector, traceless_vector)) < 1e-14)
check("pointwise decoupling does not bound the global negative index",
      negative_counts[-1] > 1,
      "H2 can decouple sectors without turning L^2(M) into one dimension")

print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 203):
  * The conformal sector is rank one only pointwise.  Globally it is a negative
    copy of L^2 and has countably infinite index after compactification.
  * The Pi_1/Langer argument in thm:krein-jtrace is therefore not established by
    scripts 88/103.  Finite-index definitizability is not automatic here.
  * The convergent object demonstrated by script 88 is the full GHP contour
    rotation of every conformal Fourier mode.  It is not equal to a rank-one
    J-trace correction Tr f - 2 Tr(P_- f).
  * WP-7.7B must be formulated using an infinite-mode sectorial contour/Feynman
    continuation (or a genuinely defined infinite-index Krein calculus), not a
    global Pontryagin Pi_1 space.
""")

raise SystemExit(0 if n_pass == len(PASS) else 1)
