"""
PINNING STr M^2: tree-level ledger, continuum vs confined decomposition.

The non-compact fibre GL(4,R)/O(3,1) = [SL(4,R)/SO(3,1), 9-dim, |lam|^9 CONTINUUM]  x  [R^+ trace, CONFINED].
The Lambda^10 divergence (and the avenue-#1 trace-class question) lives on the |lam|^9 CONTINUUM.
The R^+ trace direction is Morse-confined (discrete, mass M_X) -> contributes to the CC, NOT to the
continuum trace-class question.

Tree-level facts (from the monolith):
  * V_tree = 0 for ALL scalars (prop:flat-potential, prop:nu-mass): coset(24)+matter(48) scalars are
    TREE-MASSLESS. Their GUT/soft masses are RADIATIVE (one-loop), so they do NOT enter the LEADING
    one-loop relative determinant's Lambda^8 coefficient.
  * Wilson-induced masses are at M_3 = 1/R_3 (prop:nu-splitting: twisted nu ~ 1/R_3), NOT M_X.
    A flat gauge holonomy acts identically on B and F in the same rep -> the Wilson phase shift is
    common to partners and CANCELS in STr M^2; the residual B-F splitting is the curvature
    (Lichnerowicz R/4 ~ M_3^2) on S^3/T*  ->  SOFT.
  * The only Lambda-scale TREE mass is the trace/conformal mode, M_X = sqrt(189) Lambda
    (prop:morse-trace-mass) -- the CONFINED R^+ direction, NOT the |lam|^9 continuum.
"""
import math
Lam = 7.46e14
M_X = math.sqrt(189)*Lam
M_3 = math.sqrt(135)*math.exp(-57/4)*Lam
print(f"Lambda={Lam:.3e}  M_X=sqrt(189)Lambda={M_X:.3e}  M_3={M_3:.3e}")
print(f"(M_X/Lambda)^2={(M_X/Lam)**2:.1f}   (M_3/Lambda)^2={(M_3/Lam)**2:.2e}\n")

print("="*94)
print("LEDGER: which modes contribute to STr M^2 on the |lam|^9 CONTINUUM (the avenue-#1 obstruction)")
print("="*94)
print(f"{'mode':34s}{'sector':12s}{'tree mass':14s}{'on continuum?':16s}{'B-F status'}")
rows=[
 ("coset scalars (24)",          "continuum","0 (V=0)",    "yes","tree-massless"),
 ("matter nu scalars (48)",      "continuum","0 (V=0)",    "yes","tree-massless"),
 ("broken gauge bosons (Wilson)","continuum","~M_3",       "yes","B-F DEGENERATE (gauge holonomy)->cancel"),
 ("curvature (Lichnerowicz R/4)","continuum","~M_3",       "yes","SPLITS B-F  (the soft residual)"),
 ("nu_R Majorana",               "continuum","~M_3",       "yes","fermion only -> -M_3^2 (soft)"),
 ("trace/conformal mode (Morse)","CONFINED", "M_X=sqrt189","NO  (R^+ discrete)","-> CC, not continuum"),
 ("leptoquark exchange scale",   "CONFINED", "M_X",        "NO  (trace half-mode)","-> proton decay, not continuum"),
]
for m,sec,mass,cont,bf in rows:
    print(f"{m:34s}{sec:12s}{mass:14s}{cont:16s}{bf}")

print("""
=> On the |lam|^9 CONTINUUM the only surviving tree splitting is the M_3-scale curvature/Wilson
   residual: the leading O(Lambda^2) Wilson masses CANCEL between B-F partners (common gauge
   holonomy), and scalars are tree-massless. So the avenue-#1 obstruction is SOFT, ~M_3^2 scale.
""")

# ---- SOFT FLOOR (firm): continuum curvature/radiative splitting, matter sector lower bound ----
soft_floor = 5.05e18   # GeV^2 (matter-soft sector, computed in strM2_quantitative.py)
print(f"SOFT FLOOR (firm)  : STr M^2|_continuum  >~  +{soft_floor:.2e} GeV^2  = +{soft_floor/Lam**2:.1e} Lambda^2  (>0)")

# ---- HARD CEILING: IF the retracted SUSY fails so that even M_X-confined / KK B-F masses don't pair ----
hard_ceiling = 189*Lam**2   # one trace-mode-scale imbalance
print(f"HARD CEILING (cond): if B-F degeneracy fails at M_X, STr M^2 ~ O(189) Lambda^2 = {hard_ceiling:.2e} GeV^2")

print(f"""
THE CONTROLLING DATUM (what 'pinning' actually reduces to):

   Sign & coefficient of STr M^2  ==  whether the Bose-Fermi degeneracy (186=186) cancels masses
   or is 'representational only'.  This is PRECISELY the programme's RETRACTED-SUSY question
   (rem:exact-susy / rem:susy-retraction) and the SAME datum as the CC residual fork (~84 vs ~105 orders).

   * If the multiplet structure holds at every scale (Wilson + KK + trace B-F degenerate):
        STr M^2|_continuum = SOFT, +O(M_3^2) ~ +{soft_floor/Lam**2:.0e} Lambda^2, sign POSITIVE
        (curvature/radiative bosonic soft masses; chiral fermions protected).  G5 = small residual.
   * If 'mass distributions generically unequal' extends to the heavy/confined sector:
        the CC (full vacuum energy) is HARD, O(Lambda^2) ~ ~105-order baseline; but this lives in the
        CONFINED trace/KK sector, only PARTLY overlapping the |lam|^9-continuum obstruction.

   => The exact sign/coefficient is NOT independently pinnable: it IS the retracted-SUSY number.
      What is pinned: (a) STr M^2 != 0 (avenue #1 fails, robust); (b) the |lam|^9-CONTINUUM piece is
      SOFT and POSITIVE, +O(1e-11) Lambda^2 (scalars tree-massless + Wilson B-F cancellation); (c) the
      HARD O(Lambda^2) piece lives in the CONFINED trace/KK sector = the CC, controlled by the same
      open SUSY datum.
""")
print("="*94)
print("""
PINNED VERDICT:
  STr M^2 (continuum, avenue-#1)  =  +O(1e-11) Lambda^2   [SOFT, POSITIVE, firm floor +5e18 GeV^2]
  STr M^2 (full vacuum / CC)      =  the retracted-SUSY number, soft<->hard fork = ~84-vs-105-order CC
  Sign: POSITIVE on the continuum (bosonic soft masses dominate; fermions chirally light).
  Coefficient: pinned to the matter-soft value as a floor; the full value IS the open SUSY/CC datum.
  Avenue #1 fails (STr M^2 != 0) -- but on the continuum it fails SOFTLY (+1e-11 Lambda^2), NOT by O(Lambda^2);
  the hard O(Lambda^2) obstruction is the CONFINED trace/CC sector, already handled by compactification.
""")
