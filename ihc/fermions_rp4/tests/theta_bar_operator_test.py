"""theta-bar from CP-invariant couplings of twisted scalars to G Gtilde.

Gauged CP (Principle O) forbids a constant theta other than 0 or pi (theta_cp_test). It does NOT
forbid c (X/sqrt F) G Gtilde for a twisted scalar X: X is odd and G Gtilde is odd under the
reflection, so the product is even. It is the same kind of term as paper 3's f(Phi/sqrt F) R Rtilde,
which Principle S allows (weight zero, dimensionless c). In the Einstein gauge sqrt F = M.
Once X takes a vacuum value it shifts theta-bar by c <X>/M (in the normalisation where the term
is theta-bar G Gtilde /(32 pi^2)). The neutron EDM needs |theta-bar| <~ 1e-10.

X = sigma (separate CP-breaking scalar, window 5e14 - 2e16 GeV, cp_walls_test)
X = Phi   (the inflaton, twisted, vacuum Phi_v = M/sqrt(eta), paper 3)
"""
import numpy as np

M_GeV = 2.435e18
bound = 1e-10
print("Required |c| <~ 1e-10 M / <X>:\n")
print("sigma, CP-breaking window:")
for v in [5e14, 1e15, 1e16, 2e16]:
    print("  v_CP = %.0e GeV (%.1e M):  |c| <~ %.1e" % (v, v / M_GeV, bound * M_GeV / v))
print("\nPhi, the inflaton vacuum Phi_v = M/sqrt(eta):")
for eta in [1e-5, 1e-4, 1e-3, 2e-3]:
    Phiv = 1 / np.sqrt(eta)
    print("  eta = %.0e: Phi_v = %.0f M:  |c_Phi| <~ %.1e" % (eta, Phiv, bound / Phiv))
print("""
Reading:
- The inflaton's vacuum already breaks the gauged reflection: Phi is twisted, so the reflection
  acts as Phi -> -Phi (paper 3, Prop. 2(iv): the only orientation-reversing symmetry is
  P o (Phi -> -Phi)), and Phi_v != 0. CP is therefore spontaneously broken in every vacuum of paper 3.
  Whether the visible sector feels it depends on couplings of Phi to SM fields, which equal energy omits.
- The same freedom that allows Phi R Rtilde (whose size paper 3 says is irrelevant) allows Phi G Gtilde,
  whose size is NOT irrelevant: it must be below ~1e-11 to 1e-12. Nothing in Principles N, O, S
  sets it to zero. For a separate sigma in the window the bound is milder, |c| <~ 1e-8 to 5e-7.
- So gauged CP removes explicit CP-violating couplings, but not the dimension-5, CP-invariant
  operators that feed a CP-breaking vev into theta-bar. This is the Nelson-Barr quality problem
  in its usual form; the framework does not solve it. (Corrects the cp_walls note of 6 October.)
""")
