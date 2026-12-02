"""Weyl-vector dark matter and the reflection-even kinetic mixing (Phi/sqrt F) W_{mu nu} B^{mu nu}.

Correction to conformal_higgs_N1_test.py part B (9 Oct), which said this coupling is excluded by Principle S. It is not:
Phi/sqrt(F) has Weyl weight zero, and papers 3 and 4 already allow couplings of this form (f(Phi/sqrt F) R R~, paper 3
Prop. 2; c (X/sqrt F) G G~, paper 4). W = d omega has weight zero, B is C-odd, so W.B is odd under the gauged reflection
(CP) and Phi is odd: the product is even. The constant-coefficient W.B is forbidden; c (Phi/sqrt F) W.B is allowed.

In the vacuum Phi_v = M / sqrt(eta). With the canonical omega_c = omega / q ((1/4q^2) W^2 -> (1/4) W_c^2), the term
c (Phi/sqrt F) W.B becomes c q (Phi_v / M) W_c.B, a kinetic mixing -(eps/2) W_c.B with eps = 2 c q / sqrt(eta).
The massive vector then decays to Standard Model pairs through hypercharge:
  Gamma = eps^2 g'^2 m / (24 pi) * sum_Weyl Y^2  (+ the Higgs doublet, 2 x Y^2 / 48 pi per complex scalar),
with sum over the 45 Weyl fermions of Y^2 = 10 (three generations, colour included).
Bounds on the lifetime of decaying superheavy dark matter (gamma rays, neutrinos, cosmic rays) are tau >~ 1e27-1e29 s;
the age of the universe is 4.4e17 s.
"""
import numpy as np

hbar = 6.582e-25            # GeV s
gp = 0.47                   # hypercharge coupling near 1e13 GeV (SM running, GUT-normalised g1 = sqrt(5/3) g' ~ 0.6)
sumY2 = 10.0 + 2 * 0.25 * 0.5   # fermions + Higgs (scalar width is half the Weyl-fermion width per unit Y^2)
for lab, m, qe in [('conformal benchmark', 7.0e13, 5.8e-5), ('alternative / paper 3 v1', 9.3e13, 7.6e-5)]:
    G_per_eps2 = gp ** 2 * m / (24 * np.pi) * sumY2
    print(f"{lab}: m_omega = {m:.1e} GeV, q/sqrt(eta) = {qe:.1e}; Gamma = {G_per_eps2:.1e} eps^2 GeV, eps = {2 * qe:.1e} c")
    for tau, tl in [(4.4e17, 'age of the universe'), (1e27, 'tau > 1e27 s'), (1e29, 'tau > 1e29 s')]:
        eps_max = np.sqrt(hbar / tau / G_per_eps2)
        print(f"   {tl:<20} eps < {eps_max:.1e}   ->   |c| < {eps_max / (2 * qe):.1e}")
print("""
Reading.
 * The gauged reflection forbids a constant kinetic mixing, but not c (Phi/sqrt F) W.B, which the same rule as the
   R R~ and G G~ couplings allows. Stability over the age of the universe needs |c| <~ 1e-23; the indirect-detection
   bounds on decaying superheavy dark matter need |c| <~ 1e-28 to 1e-29.
 * Nothing in Principles N, O or S sets c to zero. It is a quality condition of the same kind as the bound on the
   inflaton's gluon coupling (paper 4: |c_Phi| <~ 3e-13 to 5e-12), and far stronger.
 * Radiative generation is not the issue: below the Planck scale Phi couples to the Standard Model only through
   gravity and N1, and the omega vertices are gradient currents, so loops do not produce the transverse mixing at any
   order considered. The question is why the tree-level coefficient vanishes.
 * Consequence for the papers: the Weyl vector is stable if this coupling is absent; 'gravitational only' holds under
   that condition. The claim that Principle S excludes it (9 Oct) is withdrawn.
""")
