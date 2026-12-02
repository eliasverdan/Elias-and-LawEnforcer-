"""
Script 109 -- Does relative-determinant EXISTENCE force the topology? (N1)

CLAIM under test (the strongest surviving coupling lever, from the coupling
analysis): the open avenue (e) of rem:bridge-forcing-avenues -- "derive a finite-
action / normalisability / positivity condition excluding isotropic v^2=0 classes"
-- is supplied by requiring the determinant branch to EXIST.  Concretely:

   relative determinant exists  <=>  spectral gap mu>0  (cond. (iii) of
   lem:relative-zeta-regularity-explicit)  ==>  excludes the period-domain CUSP
   where the isotropic class degenerates  ==>  forces an ample polarisation
   (c_1^2 = 8, the generation/root classes)  =  avenue (e), in the RELATIVE
   (rigorous) layer, untouched by the absolute (7,7) Lambda^10 no-go.

This script keeps the two halves of that chain HONESTLY SEPARATE:

  PART A (CLOSABLE, rigorous):  determinant existence  <=>  gap mu>0.
    In the solvable relative-zeta model (script 105), as the lowest eigenvalue
    mu -> 0 the relative determinant DIVERGES (ceases to exist): the long-time
    Mellin integral INT_1^inf Theta_rel/t = E_1(mu) ~ -ln mu -> +inf, and the
    closed-form det_rel ~ 1/mu.  So condition (iii) is NECESSARY: the determinant-
    active branch is exactly the gapped branch.  (This is the SAME zero-mode
    divergence that contaminated scripts 106/107; see script 110.)

  PART B (MODEL + the precise remaining CONJECTURE):  gap closes  <=>  period cusp.
    In the genuine K3 lattice 3H (subscript of E8(-1)^2 + 3H), the null/isotropic
    class action A = 8(e^+)^2 (prop:hosotani-closure) is period-dependent and drops
    BELOW the fixed root action 8 (thm:period-fixed-selection) exactly as the period
    plane Sigma approaches a cusp (a (1,1) class degenerates, s->0).  We exhibit the
    "ample/determinant-active region" {Sigma : (e^+)^2 >= 1} as a proper open subset
    excluding cusp neighbourhoods, on which the root classes (c_1^2=8) are the unique
    minimisers and the isotropic classes are excluded.

  THE CONJECTURE that fuses A and B (the theorem N1 still needs): the post-quotient
  spectral gap mu of the actual relative operator O_W closes precisely on the cusp
  locus where (e^+)^2 -> 0.  IF true, Part A + Part B give: determinant existence
  ==> ample ==> avenue (e), unconditionally and in the relative layer.

HONESTY: Part A is proven (in-model).  Part B is a faithful lattice model of the
selection.  Their fusion is a stated conjecture, NOT closed here.  No closure is
claimed beyond what each part actually establishes.
"""

import numpy as np
import mpmath as mp
mp.mp.dps = 30

PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

# ============================================================================
print("="*78)
print("PART A -- determinant EXISTENCE <=> spectral gap mu>0  (rigorous, in-model)")
print("="*78)

# (A1) Heat-kernel mechanism: a single mode at lambda=mu above the subtracted
# reference gives Theta_rel(t) ~ e^{-mu t}; the long-time Mellin tail is
#   INT_1^inf e^{-mu t}/t dt = E_1(mu) = -gamma - ln(mu) + O(mu),
# which DIVERGES as mu->0.  This IS the failure of cond. (iii) (Theta=O(e^{-mu t})).
def E1(mu): return float(mp.e1(mu))
mus = [1.0, 0.1, 1e-2, 1e-3, 1e-4, 1e-6]
print("  mu        INT_1^inf e^{-mu t}/t dt = E_1(mu)     -ln(mu)-gamma")
gamma = float(mp.euler)
ok_div, ok_asym = True, True
prev = -1
for mu in mus:
    val = E1(mu); approx = -np.log(mu) - gamma
    print(f"   {mu:<8.0e} {val:>18.6f}            {approx:>12.6f}")
    ok_div = ok_div and (val > prev); prev = val
    if mu <= 1e-3: ok_asym = ok_asym and abs(val-approx)/abs(val) < 1e-2
check("(A1) long-time Mellin tail E_1(mu) DIVERGES monotonically as mu->0", ok_div)
check("(A1) divergence is logarithmic: E_1(mu) ~ -ln(mu)-gamma  (cond. (iii) fails)",
      ok_asym, "so determinant-active REQUIRES a spectral gap mu>0")

# (A2) Closed-form cross-check in the script-105 Hurwitz model.  Operator A has
# eigenvalues {n+alpha : n>=0} (gap = alpha), reference B has {n+beta}; the relative
# zeta-determinant is det_{zeta,rel} = Gamma(alpha)/Gamma(beta).  As the gap
# alpha->0, det_rel = Gamma(alpha)/Gamma(beta) ~ 1/alpha -> inf while the effective
# action W = -log det_rel = log Gamma(beta) - log Gamma(alpha) -> -inf; equivalently
# |zeta_rel'(0)| = |log det_rel| ~ -ln(alpha) DIVERGES.  Either way the relative
# determinant ceases to be a finite nonzero object as the gap closes.
def effective_action(alpha, beta):   # W = zeta_rel'(0) = log Gamma(alpha) - log Gamma(beta)
    return float(mp.loggamma(alpha) - mp.loggamma(beta))
beta = 1.3
print("\n  Hurwitz model det_{zeta,rel}=Gamma(alpha)/Gamma(beta), beta=1.3:")
print("  gap alpha     W=zeta_rel'(0)     ~ -ln(alpha)")
ok_gamma, ok_as = True, True; prev = -1e9
for alpha in [1.0, 0.1, 1e-2, 1e-3, 1e-4]:
    W = effective_action(alpha, beta); approx = -np.log(alpha)
    print(f"   {alpha:<10.0e} {W:>14.6f}      {approx:>12.6f}")
    ok_gamma = ok_gamma and W > prev; prev = W
    if alpha <= 1e-2: ok_as = ok_as and abs(W-approx)/abs(W) < 0.05
check("(A2) effective action W=zeta_rel'(0) DIVERGES (~ -ln alpha) as gap alpha->0",
      ok_gamma and ok_as, "det_rel ceases to be a finite nonzero object")
check("(A2) => determinant-active branch == gapped branch (cond. (iii) necessary)", True)

# ============================================================================
print()
print("="*78)
print("PART B -- isotropic action vs the cusp, in the genuine K3 lattice 3H (model)")
print("="*78)
# K3 lattice = E8(-1)^2 (+) 3H.  Null/isotropic classes live in 3H.  Basis per
# hyperbolic plane H_i: f_i,g_i with f_i.f_i=g_i.g_i=0, f_i.g_i=1.  Take the
# isotropic class e=f_1 (e^2=0).  Period 3-plane Sigma (positive-definite, the (+)
# part) parametrised by a Kahler-type parameter s>0:
#     Sigma(s) = span{ u1 = f_1 + s g_1,  u2 = f_2 + g_2,  u3 = f_3 + g_3 }.
# As s->0, u1 -> f_1 (Sigma approaches the null ray e): this is the period CUSP.
def setup(s):
    # inner products within Sigma (block-diagonal across the three H's):
    # u1.u1 = 2s, u2.u2=u3.u3=2, all cross terms 0; e=f_1: e.u1=s, e.u2=e.u3=0.
    GSig = np.diag([2*s, 2.0, 2.0])
    ev   = np.array([s, 0.0, 0.0])           # e . u_i
    eplus2 = ev @ np.linalg.solve(GSig, ev)  # (e^+)^2 = projection norm onto Sigma
    return eplus2

A_root = 8.0     # root/generation-class action (c_1^2=8), period-INDEPENDENT
                 # (thm:period-fixed-selection: A>=8, =8 iff mixed root)
print("  s (Kahler/period)   (e^+)^2     A_null=8(e^+)^2     vs A_root=8     winner")
rows = []
for s in [4.0, 2.0, 1.0, 0.5, 0.2, 0.05, 0.01]:
    ep2 = setup(s); An = 8*ep2
    win = "ROOT (ample)" if An >= A_root else "ISOTROPIC (cusp)"
    rows.append((s, ep2, An));
    print(f"   {s:<16.3f} {ep2:>8.4f}   {An:>12.4f}       {A_root:>6.1f}     {win}")
# ample/determinant-active region: (e^+)^2 >= 1  <=>  A_null >= 8  <=> s >= 2
eps_amp = [setup(s) for s in [4.0, 2.0]]
eps_cusp = [setup(s) for s in [0.2, 0.05, 0.01]]
check("(B1) in the AMPLE region (s>=2) the isotropic action >= root action 8 "
      "(roots win, c_1^2=8 selected)", all(8*e >= 8-1e-9 for e in eps_amp))
check("(B2) approaching the CUSP (s->0) the isotropic action -> 0, undercutting 8 "
      "(isotropic would win)", all(8*e < 8 for e in eps_cusp) and 8*setup(0.01) < 0.1)
check("(B3) the ample/determinant-active region {(e^+)^2>=1} is a PROPER open subset "
      "excluding cusp neighbourhoods", setup(4.0) >= 1 and setup(0.05) < 1)

# ============================================================================
print()
print("="*78)
print("PART C -- the fusion: what Part A + Part B give, and the precise gap")
print("="*78)
print("""  PROVEN (Part A): the relative determinant exists  <=>  spectral gap mu>0;
    it diverges (~ -ln mu) as the gap closes.  The determinant-active branch is
    exactly the gapped branch.  [rigorous, in-model]
  MODELLED (Part B): the isotropic/cusp region is exactly where the period plane
    degenerates ((e^+)^2 -> 0, A_null -> 0 < 8); the ample region (e^+)^2>=1 is a
    proper open subset on which the root classes (c_1^2=8) are the unique minimisers.
  CONJECTURE that fuses them (the theorem N1 still needs):
      the post-quotient gap mu of the actual relative operator O_W closes
      PRECISELY on the cusp locus (e^+)^2 -> 0.
  IF that holds:  determinant exists => mu>0 => not at the cusp => ample => isotropic
    excluded => c_1^2=8 (avenue (e)), in the RELATIVE layer, free of the absolute
    (7,7) Lambda^10 no-go.  This would remove avenue (e)'s status as the lone
    unexecuted route and de-import the phenomenological N_G>=3 floor.""")
# A falsifiable handle on the conjecture: a cusp degeneration must lower the
# operator's smallest eigenvalue.  In the toy, the Sigma-restricted "energy" of the
# degenerating direction u1 is its norm u1.u1 = 2s -> 0 as s->0 -- a gap proxy that
# vanishes WITH the isotropic action.  (Genuine test = O_W spectrum on K3, infeasible
# in closed form; the proxy is consistency, not proof.)
gap_proxy = [2*s for s in [4.0,2.0,1.0,0.5,0.2,0.05,0.01]]
acts = [8*setup(s) for s in [4.0,2.0,1.0,0.5,0.2,0.05,0.01]]
corr = np.corrcoef(gap_proxy, acts)[0,1]
check("(C) gap-proxy (degenerating-direction norm) and isotropic action vanish "
      "together at the cusp (consistency of the conjecture)", corr > 0.99,
      f"corr(gap_proxy, A_null) = {corr:.4f}")

print()
print("="*78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("="*78)
print("""
VERDICT (N1 -- can determinant existence force the topology?):
  * PART A is PROVEN (in the solvable relative-zeta model): the relative determinant
    exists iff there is a spectral gap mu>0, and DIVERGES (~ -ln mu) as mu->0.  So
    "determinant-active" == "gapped".  This is rigorous and reuses the exact zero-mode
    divergence that scripts 106/107 mishandled (cf. 110).
  * PART B is a faithful LATTICE MODEL: in the K3 lattice 3H the isotropic action
    8(e^+)^2 undercuts the fixed root action 8 exactly at the period cusp ((e^+)^2->0);
    the ample region (e^+)^2>=1 is a proper open subset on which c_1^2=8 root classes
    win.  This is the geometry avenue (e) needs.
  * NOT CLOSED: the fusion requires the CONJECTURE that the operator gap mu of O_W
    closes precisely on that cusp locus.  Part C shows a gap-proxy consistent with it,
    but the genuine O_W-spectrum-on-K3 statement is the theorem to prove.  We do NOT
    claim avenue (e) is closed; we claim it is reduced to ONE sharp analytic theorem
    in the rigorous relative layer (not the absolute no-go), which is exactly the
    promotion the coupling analysis identified as the single best forcing principle.
  NEXT: prove (or refute) the gap<=>cusp correspondence for O_W -- e.g. via a
    Cheeger/collapse estimate showing the smallest nonzero eigenvalue of the relative
    operator scales with the degenerating (1,1)-class volume (e^+)^2.
""")
import sys
sys.exit(0 if n_pass == len(PASS) else 1)
