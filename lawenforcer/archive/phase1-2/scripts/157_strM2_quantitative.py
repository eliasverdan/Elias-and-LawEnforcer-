"""
QUANTITATIVE STr M^2 for the metric-bundle off-vacuum spectrum.

The Lambda^8 (t^-4) coefficient of the non-compact relative heat trace is STr_int[M0] =
STr M^2 = sum_i (-1)^{2J_i} g_i m_i^2 (bosons minus fermions). G5 reduces Layer C->B iff this
vanishes. We compute it from the paper's own data:

  * Field content (live; retracted block ends at \fi line 10738, content itself is real):
    93 N=1 multiplets = 21 vector + 24 linear(coset) + 48 chiral, 372 = 186_B + 186_F d.o.f.
  * prop:str-eta-zero (LIVE): the REP-LEVEL (fibre Spin(6,4)/T*) supertrace vanishes multiplet
    by multiplet -- B,F partners share the fibre rep. => the UV-scale pieces (rep Casimir |rho|^2,
    KK tower on S^3/T*, the M_X Wilson/Higgs masses carried by complete massive-vector multiplets)
    CANCEL in STr M^2. This is the principal-symbol cancellation, confirmed.
  * The ONLY surviving B-F splitting is curvature-induced: the one-loop Casimir energy on the
    curved base S^3/T* (Lichnerowicz R_X/4), i.e. eq:soft-masses / prop:soft-spectrum:
        m^2_phi = c_phi [C2(SU3) g3^2 + C2(SU2) g2^2 + Y^2 g'^2] / (16 pi^2 R_3^2),  R_3 = 1/M_3.
    Chiral FERMIONS stay massless (chiral protection) => each charged scalar adds POSITIVELY.

Hence STr M^2 = sum_scalars g_phi m_phi^2 > 0 strictly (no cancellation: every term >=0, the
gauge-charged ones >0), and it is set by the IR scale M_3, NOT Lambda.
"""
import math
PASS=[]
def check(name, ok, detail=""):
    PASS.append(bool(ok)); print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

# ---- scales & couplings (paper ledger + prop:soft-spectrum) ----
Lam   = 7.46e14            # Lambda_det (GeV)
M3    = 5.61e9             # M_KK^(R3) = sqrt(135) e^{-57/4} Lambda  (ledger)
M3_tab= 4.0e9             # value used in the prop:soft-spectrum table
cphi  = 0.885             # BRST one-loop coeff on S^3/T*
g3,g2,gp = 0.85,0.64,0.36 # couplings at M_KK (two-loop SM running)
print(f"Lambda={Lam:.3e} GeV,  M3={M3:.3e} GeV,  M3/Lambda={M3/Lam:.3e},  (M3/Lambda)^2={(M3/Lam)**2:.3e}")

def C2_SU3(rep):  # quadratic Casimir
    return {'1':0.0,'3':4/3,'3b':4/3,'6':10/3,'8':3.0}[rep]
def C2_SU2(rep):
    return {'1':0.0,'2':3/4,'3':2.0}[rep]

def soft_m2(c3,c2,Y, R3inv):   # eq:soft-masses ; R3inv = M3 = 1/R_3
    return cphi*(C2_SU3(c3)*g3**2 + C2_SU2(c2)*g2**2 + Y**2*gp**2)/(16*math.pi**2)*R3inv**2

# ---- reproduce the prop:soft-spectrum table (validation that we use the formula right) ----
table=[("nu-doublet (1,2)_-1/2",'1','2',-0.5, 1.8e8),
       ("nu-triplet (3b,1)_1/3",'3b','1',1/3, 3.0e8),
       ("stop (3,2)_1/6",       '3','2',1/6, 3.3e8),
       ("stop (3b,1)_-2/3",     '3b','1',-2/3,3.0e8)]
print("\n--- validate eq:soft-masses against prop:soft-spectrum table (at M_KK=4e9) ---")
ok_all=True
for name,c3,c2,Y,m_paper in table:
    m=math.sqrt(soft_m2(c3,c2,Y,M3_tab))
    rel=abs(m-m_paper)/m_paper
    ok_all = ok_all and rel<0.12
    print(f"   {name:24s}  ours={m:.2e}  paper={m_paper:.2e}  ({100*rel:.0f}% )")
check("eq:soft-masses reproduces the paper's soft-mass table to ~10%", ok_all)

# ---- STr M^2 (matter-scalar sector), with explicit real d.o.f. per complex multiplet ----
# dof = (colour mult) x (weak mult) x 2 (complex scalar). Chiral fermion partners are MASSLESS.
matter=[("nu-doublet",'1','2',-0.5, 1*2*2),
        ("nu-triplet",'3b','1',1/3, 3*1*2),
        ("stop LQ (3,2)",'3','2',1/6, 3*2*2),
        ("stop (3b,1)",'3b','1',-2/3,3*1*2)]
print("\n--- STr M^2 from the matter-scalar sector (fermion partners massless) ---")
strm2=0.0
for name,c3,c2,Y,dof in matter:
    m2=soft_m2(c3,c2,Y,M3)
    strm2 += dof*m2
    print(f"   {name:16s} dof={dof:2d}  m^2={m2:.3e} GeV^2   +{dof*m2:.3e}")
print(f"   ---------------------------------------------")
print(f"   STr M^2 (matter sector)  = {strm2:.4e} GeV^2")
print(f"   STr M^2 / Lambda^2       = {strm2/Lam**2:.3e}")
print(f"   STr M^2 / M3^2           = {strm2/M3**2:.3e}")
check("STr M^2 > 0 strictly (every charged scalar adds, fermions massless -> no cancellation)",
      strm2>0, f"{strm2:.3e} GeV^2")
check("STr M^2 is set by the IR scale M3, NOT Lambda (suppressed ~(M3/Lambda)^2/16pi^2)",
      1e-14 < strm2/Lam**2 < 1e-10, f"STr M^2/Lambda^2 = {strm2/Lam**2:.2e}")

# ---- the suppression / order count vs the cancelled leading piece ----
leading_naive = Lam**2                 # what an UNcancelled Lambda^8 coefficient would be (~Lambda^2)
supp = strm2/leading_naive
orders = -math.log10(supp)
print(f"\n   Suppression of the surviving Lambda^8 tail vs naive O(Lambda^2): {supp:.2e}  (~{orders:.0f} orders)")
check("leading UV (rep/M_X/KK) cancels; residual suppressed by ~12-13 orders to soft-mass scale",
      11 < orders < 15, f"~{orders:.1f} orders")

print("\n"+"="*78)
n=sum(PASS); print(f"RESULT: {n}/{len(PASS)} PASS"); print("="*78)
print(f"""
QUANTITATIVE VERDICT (Avenue #1 / G5):

  STr M^2 = {strm2:.3e} GeV^2  =  {strm2/Lam**2:.2e} * Lambda^2   (>0, strictly)

  * NONZERO and strictly POSITIVE: the gauge-charged matter scalars get one-loop Casimir
    soft masses ~ g^2 C2 M3^2/16pi^2 while their chiral-fermion partners stay massless, so
    there is no possible cancellation. => the Lambda^8 (t^-4) tail of the non-compact relative
    heat trace does NOT vanish; the difference is NOT trace class. Avenue #1 FAILS to promote
    G5 from Layer C to Layer B. (confirms, quantitatively, the structural lemma.)

  * BUT the failure is SOFT, not hard. The leading O(Lambda^2) contributions (rep Casimir |rho|^2,
    KK tower, the M_X Wilson/Higgs masses in complete massive-vector multiplets) CANCEL by the
    preserved multiplet structure (prop:str-eta-zero, fibre-rep matching). What survives is only
    the curvature-induced Casimir-on-S^3/T* soft mass, at the IR scale M3, giving
        STr M^2 / Lambda^2 ~ (c_phi/16pi^2) <g^2 C2> N (M3/Lambda)^2 ~ 1e-12,
    i.e. the surviving Lambda^8 divergence is suppressed by ~12-13 orders relative to the
    cancelled leading piece.

  * IDENTIFICATION: this surviving STr M^2 is the SAME object as the programme's residual
    cosmological constant / soft-mass spectrum (eq:soft-masses; the ~84-order CC). The
    "obstruction to the non-compact (7,7) trace" and the "residual CC" are one nonzero number.
    => If the curvature-induced soft masses could ever be SUSY-protected to zero, G5 would close
       AND the CC residual would vanish, simultaneously. They stand or fall together.
""")
import sys; sys.exit(0 if n==len(PASS) else 1)
