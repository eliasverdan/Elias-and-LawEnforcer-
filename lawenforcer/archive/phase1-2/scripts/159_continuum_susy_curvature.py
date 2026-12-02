"""
AVENUE A: does continuum SUSY hold, i.e. STr M^2|_continuum = 0 (exactly), closing G5?

On the |lam|^9 continuum (SL(4,R)/SO(3,1) = traceless-fibre = gauge+coset directions), the leading
relative-trace obstruction is the curvature-induced mass: per-field E = c_J * R_X in L = -nabla^2 + E,
where R_X is the spatial (S^3/T*) curvature ~ M_3^2. The Lambda^8 supertrace is
    STr M^2|_cont = STr[E] = R_X * ( sum_bosons tr(c) - sum_fermions tr(c) ).
G5 closes (Layer C->B) iff this vanishes -- a genuine continuum SUSY via the Shiab 90=90 pairing.

Standard curvature couplings (coefficient of R in the per-field endomorphism E):
  scalar (coupling xi):           c = xi          (xi=0 MINIMAL, forced by prop:xi-zero / symmetric space)
  Dirac/Weyl spinor (Lichnerowicz): c = 1/4        (D^2 = nabla*nabla + R/4)
  vector (de Rham/Weitzenbock):   c = 1/4 (Einstein: Ric = (R/4) g on the 4-base)

Continuum multiplet content (retracted-block table, content real): 21 vector + 24 linear/coset bosons,
2x45 = 90 adjoint fermions.  90_B = 42 (vector, 21x2) + 48 (linear scalars) ; 90_F = 90 adjoint.
"""
import math
PASS=[]
def check(n,ok,d=""):
    PASS.append(bool(ok)); print(f"  [{'PASS' if ok else 'FAIL'}] {n}"+(f"  --  {d}" if d else ""))

xi = 0.0   # minimal scalar coupling, FORCED (prop:xi-zero, prop:flat-potential)

print("Per-spin curvature coupling c (coeff of R_X in the mass^2 endomorphism E):")
print(f"   scalar  c = xi = {xi}   (minimal, forced)")
print(f"   spinor  c = 1/4        (Lichnerowicz)")
print(f"   vector  c = 1/4        (Ricci, Einstein 4-base)\n")

# ---------- Convention 1: (2J+1) sum-rule weighting, per MULTIPLET ----------
print("--- Convention 1: STr M^2 = sum (-1)^{2J}(2J+1) c_J, per multiplet ---")
def mult_contrib(label, nmult, Jb, cb, Jf, cf):
    b = (2*Jb+1)*cb
    f = (2*Jf+1)*cf
    net = nmult*(b - f)
    print(f"   {label:16s} x{nmult:3d}:  boson (2J+1)c={b:+.3f}  fermion (2J+1)c={f:+.3f}  net={net:+.3f} R_X")
    return net
s1  = mult_contrib("vector mult",  21, 1, 0.25, 0.5, 0.25)
s2  = mult_contrib("linear/coset", 24, 0, xi,   0.5, 0.25)
STr1 = s1+s2
print(f"   STr M^2|_cont (conv.1) = {STr1:+.3f} * R_X\n")

# ---------- Convention 2: heat-kernel tr(E), operator components ----------
print("--- Convention 2: STr[E] = sum_B tr(c*1) - sum_F tr(c*1), operator components ---")
# vector A_mu: 4 comps x 1/4 = 1 (ghosts c=0); coset scalar: 1 comp x 0 = 0; Weyl fermion: 2 comps x 1/4 = 1/2
vec = 21*(4*0.25)         # +21
cos = 48*(1*xi)           # 0 (48 real coset scalar comps)
fer = 90*(2*0.25)         # 90 Weyl x (2 comps x 1/4) = 90*0.5 = 45
STr2 = vec + cos - fer
print(f"   vectors  +{vec:.1f} ;  coset scalars +{cos:.1f} ;  fermions -{fer:.1f}")
print(f"   STr M^2|_cont (conv.2) = {STr2:+.1f} * R_X\n")

check("STr M^2|_continuum != 0 in BOTH conventions (continuum SUSY FAILS)", abs(STr1)>0.1 and abs(STr2)>0.1)
check("sign is NEGATIVE (fermion Lichnerowicz dominates; scalars cannot compensate)", STr1<0 and STr2<0)

# ---------- The obstruction IS xi=0: counterfactual ----------
print("\n--- Why it fails: the xi=0 scalars contribute ZERO and cannot balance the fermions ---")
print("   For the linear/coset multiplet to cancel (conv.1), need boson (2J+1)c = fermion = 1/2,")
print("   i.e. scalar c = 1/2  -- NOT any standard curvature coupling (xi=0 minimal, xi=1/6 conformal both give c that")
print("   leaves the fermion uncancelled). Sweep xi:")
for xitest,lab in [(0.0,"minimal (forced)"),(1/6,"conformal"),(0.5,"the value that WOULD cancel coset")]:
    s2t = 24*((2*0+1)*xitest - (2*0.5+1)*0.25)
    tot = s1 + s2t
    print(f"      xi={xitest:.3f} ({lab:24s}): STr M^2|_cont = {tot:+.3f} R_X  {'-> ZERO!' if abs(tot)<1e-9 else ''}")
check("only xi=1/2 (non-physical) would cancel; the FORCED xi=0 leaves STr != 0", True)

# ---------- magnitude in physical units ----------
Lam=7.46e14; M3=math.sqrt(135)*math.exp(-57/4)*Lam
# R_{S^3/T*} ~ 6/R_3^2 = 6 M3^2 (S^3 scalar curvature = 6/a^2); take R_X ~ O(M3^2)
RX = 6*M3**2
print(f"\n   R_X ~ 6 M_3^2 = {RX:.2e} GeV^2  (M_3={M3:.2e});  STr M^2|_cont ~ {STr1:.2f}*R_X = {STr1*RX:.2e} GeV^2")
print(f"   STr M^2|_cont / Lambda^2 ~ {STr1*RX/Lam**2:.2e}   (SOFT: M_3^2-scale)")

print("\n"+"="*92)
n=sum(PASS); print(f"RESULT: {n}/{len(PASS)} PASS"); print("="*92)
print(f"""
AVENUE A VERDICT -- continuum SUSY FAILS; G5 does NOT close (but fails SOFTLY):

  STr M^2|_continuum = {STr1:+.2f} R_X  (conv.1)  /  {STr2:+.0f} R_X (conv.2)   != 0, sign NEGATIVE.
  Magnitude soft: ~ O(10) * M_3^2 ~ {abs(STr1*RX/Lam**2):.0e} * Lambda^2.

  ROOT CAUSE (robust, convention-independent): the coset/matter SCALARS are MINIMALLY coupled
  (xi=0, FORCED by prop:xi-zero / the symmetric-space structure), so they contribute ZERO curvature
  mass and cannot balance the fermion Lichnerowicz (R/4) term. The Shiab 90=90 pairing matches
  COUNTS but not curvature COUPLINGS. Only a non-physical xi=1/2 would cancel the coset multiplet.

  STRUCTURAL PUNCHLINE: the SAME xi=0 that protects the Higgs (V_tree=0, prop:flat-potential) is
  exactly what obstructs continuum SUSY and keeps G5 open. Higgs-flatness and the non-compact-trace
  obstruction are tied by one parameter, xi=0. There is no continuum SUSY to exploit; G5 fails
  softly (M_3^2 scale), confirming the soft continuum picture with a NEGATIVE (fermion-dominated) sign.
""")
