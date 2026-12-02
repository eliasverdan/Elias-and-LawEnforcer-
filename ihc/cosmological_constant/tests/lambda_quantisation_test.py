"""
Can the framework fix the value of Lambda by quantising the integration constant?

Q1  Is quantisation forced?   The Henneaux-Teitelboim pair (lambda, tau^mu) is a 4-form field strength
    F4 = lambda * vol and its 3-form potential (tau^mu = dual of A3). On RP^4 a 4-form must be twisted, and
    H^4(RP^4; twisted Z) = Z (flux_ladder_test F1). But flux is quantised only if A3 is a gauge field with a
    compact gauge group, i.e. if charged membranes exist (Brown-Teitelboim). Without them any real lambda solves
    the equations.
Q2  If quantised, the ladder is rho_n = rho_b + (1/2) g^2 n^2 M^4 with dimensionless charge g (Principle S).
    Compare the g needed with every coupling the framework has.
Q3  Does a ladder fix the value, or relabel it?
Units M = 1 (reduced Planck mass).
"""
import numpy as np
rho_obs = 7.0e-121
M_GeV = 2.435e18
print("=" * 78); print(" Q1  IS QUANTISATION FORCED?"); print("=" * 78)
print("""  The framework's fields are the metric, the Weyl vector, the Planck field F and the twisted scalar Phi.
  None is charged under A3; there are no membranes. With no charged objects, the 4-form is a free field and
  lambda is any real constant (the Henneaux-Teitelboim integration constant). The twisted cohomology
  H^4(RP^4; Z~) = Z says WHICH fluxes would be allowed if A3 had a compact gauge group; it does not supply one.
  Quantisation requires adding membranes: a new ingredient. (Weyl-invariant membranes are possible: tension
  T = tau F^(3/2), tau dimensionless.)                                       -> NOT FORCED""")

print("\n" + "=" * 78); print(" Q2  THE CHARGE NEEDED, AGAINST THE FRAMEWORK'S COUPLINGS"); print("=" * 78)
beta = 4.8e8; m_omega = 9e13
q = m_omega/(np.sqrt(1.5)*M_GeV); eta = (q/7.6e-5)**2
U0 = 1/(16*beta); H_inf = np.sqrt(U0/3)
couplings = {"Weyl coupling q": q, "1/sqrt(beta)": 1/np.sqrt(beta), "sqrt(eta)": np.sqrt(eta),
             "H_inf / M": H_inf, "A_s^(1/2)": np.sqrt(2.1e-9)}
for k, v in couplings.items(): print(f"    {k:>16} = {v:.1e}")
print("  Charge needed:")
cases = [("bare vacuum energy exactly zero, one quantum (n = 1)", 0.0),
         ("Standard-Model loops, |rho_b| ~ 1e-64", 1e-64),
         ("Weyl-vector loops, |rho_b| ~ 1e-19", 1e-19)]
for lab, rb in cases:
    g = np.sqrt(2*rho_obs) if rb == 0 else rho_obs/np.sqrt(2*rb)
    best = min(couplings.items(), key=lambda kv: abs(np.log10(kv[1]/g)))
    print(f"    {lab:>52}: g <~ {g:.0e}  (closest coupling: {best[0]}, off by 10^{np.log10(best[1]/g):.0f})")
print("""  Bare zero is not available anyway: the tree-level vacuum energy of the twisted sector vanishes, but loops
  regenerate it (paper 2, closing paragraph of Section 6).
  => No coupling in the framework comes within 50 orders of magnitude of the charge required.
                                                                             -> NO MATCH""")

print("\n" + "=" * 78); print(" Q3  WOULD A LADDER FIX THE VALUE?"); print("=" * 78)
print("""  With a charge small enough to reach rho_obs, many rungs fall inside the range observers allow, and the
  no-boundary weight over them is flat (flux_ladder_test F3). The value is then a draw from the rungs, as in
  route 7: quantisation changes a continuous flat prior into a discrete flat one, and the prediction is the
  same. Only one rung could give an exact value: zero bare energy plus one quantum, rho_Lambda = g^2/2. Then the
  value IS the charge, g ~ 1e-60, and 'why is Lambda small' becomes 'why is g ~ 1e-60': a relabelling.
                                                                             -> RELABELS, DOES NOT FIX""")

print("\n" + "=" * 78); print(" VERDICT"); print("=" * 78)
print("""  - Quantisation is not forced: it needs charged membranes, which the framework does not contain.
  - If added, the charge must be <~ 1e-60 to 1e-111; the framework's couplings are 1e-6 to 0.4.
  - Even then a ladder reproduces route 7's distribution; an exact value would only move the problem into g.
  - Route 7's distribution is the framework's answer for the value: log10 rho_Lambda/M_P^4 = -121.2 (+1.1, -1.4).""")
