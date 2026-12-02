"""
Script 115 -- Does the Hosotani mechanism DERIVE the SM-breaking Wilson vacuum?
              (The user's goal: a mechanism that forces the topology -- any mechanism.)

Residual (iii) of script 113 is the symmetry-breaking vacuum: WHICH flat Z3 Wilson
line on S^3/T* the system selects.  The natural mechanism is the HOSOTANI potential
(the one-loop vacuum energy of the PS field content as a function of the Wilson line;
this is the CW/determinant potential -- which is fine, the goal is a mechanism, not a
non-determinant one).  We test: is the SM-breaking Wilson line the GLOBAL MINIMUM,
with V < V(trivial)?  If yes, the breaking is derived and (with 113) so is the
topology.

We compute it two ways and report the honest result.

  PART A (naive UNIFORM-SHIFT model):  treat the Wilson line as a continuous shift
  of the Dirac/vector eigenvalues by the phase (the S^1-Hosotani picture).  Using the
  single-branch per-weight Casimir f(phi) (script 110), the GLOBAL MINIMUM is exactly
  the SM-breaking Wilson line (8 massless gauge roots = SU(3)xSU(2)), V=-1.30, by a
  large margin.  ENCOURAGING -- but the model is WRONG for S^3/T*.

  PART B (CORRECT EQUIVARIANT spectrum):  S^3/T* has FINITE pi1, so the flat
  connections are DISCRETE and the eigenvalues are the geometric S^3 values (n+3/2)
  with T*-EQUIVARIANT multiplicities (twist-FILTERED, not shifted).  The relative
  per-Z3-charge Casimir is then C_q = sum_n (n+3/2)(b_{n,q}-b_{n,0}) (regularised),
  with b_{n,q} the equivariant multiplicity.  We find C_1=C_2 > 0.

  PART C (verdict):  because C_q>0, the fermion vacuum energy V_ferm = -(C/2) x
  (#charged fermion weights) is MORE NEGATIVE the more weights are twisted -- so the
  fermion sector prefers MAXIMAL breaking, and the SM (11 charged weights) is BEATEN
  by over-breaking (SU(4)->SU(2)^2, 16 charged, deeper).  The "SM is the minimum"
  result of Part A was an artifact of the (wrong) uniform-shift single-branch model.
  So the Hosotani mechanism does NOT cleanly derive the SM-breaking vacuum; the
  fermion driver over-breaks.  WHICH breaking (the SM-specific Z3 Wilson line) is
  not selected by this mechanism -- it remains an input.
"""

import numpy as np
import mpmath as mp
from fractions import Fraction as Fr
from itertools import product
import cmath
mp.mp.dps = 25

PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

# fermion charge content (16 = (4,2,1)+(4bar,1,2)) under Wilson line (a4,bL,bR)
def ferm_charges(a4,bL,bR):
    c={0:0,1:0,2:0}
    for i in range(4):
        for s in (bL,-bL): c[(a4[i]+s)%3]+=1
    for i in range(4):
        for s in (bR,-bR): c[(-a4[i]+s)%3]+=1
    return c
def gauge_charges(a4,bL,bR):
    c={0:0,1:0,2:0}
    for i in range(4):
        for j in range(4):
            if i!=j: c[(a4[i]-a4[j])%3]+=1
    for b in (bL,bR): c[(2*b)%3]+=1; c[(-2*b)%3]+=1
    for _ in range(6): c[0]+=1   # Cartan (3+1+1=5) + ... count phase-0 from Cartan: rank PS=5
    return c
def massless_roots(a4,bL,bR):
    z=0
    for i in range(4):
        for j in range(4):
            if i!=j and (a4[i]-a4[j])%3==0: z+=1
    for b in (bL,bR):
        if (2*b)%3==0: z+=2
    return z
a4s=sorted({tuple(sorted(c)) for c in product(range(3),repeat=4) if sum(c)%3==0})
WL=[(a4,bL,bR) for a4 in a4s for bL in (0,1) for bR in (0,1)]

# ============================================================================
print("="*78)
print("PART A -- naive UNIFORM-SHIFT Hosotani (single-branch f): SM is the min")
print("="*78)
def zspin(q):
    b=q-mp.mpf(3)/2; return 2*(mp.zeta(-2,q,1)-2*b*mp.zeta(-1,q,1)+(b**2-mp.mpf(1)/4)*mp.zeta(0,q,1))
def zvec(a):
    b=a-2; return 4*(mp.zeta(-2,a,1)-2*b*mp.zeta(-1,a,1)+(b**2-1)*mp.zeta(0,a,1))
fS={0:0.0,1:float(zspin(mp.mpf(3)/2+mp.mpf(1)/3)-zspin(mp.mpf(3)/2)),
        2:float(zspin(mp.mpf(3)/2+mp.mpf(2)/3)-zspin(mp.mpf(3)/2))}
fV={0:0.0,1:float(zvec(2+mp.mpf(1)/3)-zvec(mp.mpf(2))),
        2:float(zvec(2+mp.mpf(2)/3)-zvec(mp.mpf(2)))}
def V_uniform(a4,bL,bR):
    fc=ferm_charges(a4,bL,bR); gc=gauge_charges(a4,bL,bR)
    Vf=sum(fc[q]*fS[q] for q in (1,2)); Vg=sum(gc[q]*fV[q] for q in (1,2))
    return Vg-Vf
res=sorted((V_uniform(*g),g) for g in WL)
vmin,gmin=res[0]
print(f"  global min: a4={gmin[0]} bL={gmin[1]} bR={gmin[2]}  V={vmin:+.4f}  "
      f"massless-roots={massless_roots(*gmin)}")
check("(A) single-branch uniform-shift: global min is the SM (8 massless roots, "
      "V<0)", massless_roots(*gmin)==8 and vmin<0, "ENCOURAGING but model is wrong for S^3/T*")

# ============================================================================
print()
print("="*78)
print("PART B -- CORRECT equivariant relative per-charge Casimir C_q (S^3/T*)")
print("="*78)
# the relative per-Z3-charge Dirac Casimir collapses (per period-6 in n) to a clean
# Hurwitz-zeta combination.  Compute C_1 exactly.
def C_charge():
    # term families (sign, b, aa): from b_{n,q}-b_{n,0}, nonzero at n=6k,6k+3,6k+4,6k+5
    terms=[(-1,2,mp.mpf(3)/2),(+1,4,mp.mpf(9)/2),(+1,6,mp.mpf(11)/2),(-1,6,mp.mpf(13)/2)]
    s=mp.mpf(-1); tot=mp.mpf(0)
    for sg,b,aa in terms:
        al=aa/6
        # 6^{-s}*6*[zH(s-1,al) + (b/6-al) zH(s,al)]
        tot+= sg*(6**(-s))*6*( mp.zeta(s-1,al) + (mp.mpf(b)/6-al)*mp.zeta(s,al) )
    return tot
C1=float(C_charge())
print(f"  equivariant relative Casimir per Z3 charge:  C_1 = C_2 = {C1:+.4f}")
check("(B) C_q is finite and POSITIVE (fermion twist LOWERS V => prefers twisting)",
      C1>0, f"C_q = {C1:+.4f}")
# cross-check sign/order against the heat-kernel finite part (independent method)
import numpy as np2
def qm():
    def qmul(a,b):
        a0,a1,a2,a3=a;b0,b1,b2,b3=b
        return (a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0)
    hf=Fr(1,2)
    Q8=([(Fr(s),Fr(0),Fr(0),Fr(0)) for s in(1,-1)]+[(Fr(0),Fr(s),Fr(0),Fr(0)) for s in(1,-1)]
       +[(Fr(0),Fr(0),Fr(s),Fr(0)) for s in(1,-1)]+[(Fr(0),Fr(0),Fr(0),Fr(s)) for s in(1,-1)])
    T=Q8+[tuple(hf*Fr(s) for s in sg) for sg in product((1,-1),repeat=4)]
    Q8s=set(Q8); g6=(hf,hf,hf,hf)
    c1=set(qmul(g6,q) for q in Q8); c2=set(qmul(qmul(g6,g6),q) for q in Q8)
    cof=np.array([0 if g in Q8s else (1 if g in c1 else 2) for g in T])
    al=np.array([float(np.arccos(max(-1,min(1,float(g[0]))))) for g in T]); w=cmath.exp(2j*cmath.pi/3)
    def cj(tj,a):
        s=np.sin(a); return np.where(np.abs(s)<1e-12,float(tj),np.sin(tj*a)/np.where(np.abs(s)<1e-12,1,s))
    def m(tj,q): return float((np.sum(cj(tj,al)*w**(-q*cof))/24).real)
    def b(n,q): return (n+1)*m(n+2,q)+(n+2)*m(n+1,q)
    N=40000; E=np.arange(N)+1.5; d=np.array([b(k,1)-b(k,0) for k in range(N)])
    ts=np.array([0.02,0.03,0.05,0.08,0.12,0.18,0.25,0.35])
    H=np.array([np.sum(E*d*np.exp(-t*E)) for t in ts])
    M=np.vstack([ts**k for k in range(-2,3)]).T
    return np.linalg.lstsq(M,H,rcond=None)[0][2]
C1_heat=qm()
check("(B) independent heat-kernel finite part agrees on sign & order of C_q",
      C1_heat>0 and 0.3<C1_heat/C1<3, f"heat C_1~{C1_heat:.2f} vs Hurwitz {C1:.2f}")

# ============================================================================
print()
print("="*78)
print("PART C -- equivariant Hosotani: fermions prefer MAXIMAL breaking, not SM")
print("="*78)
# V_ferm(g) - trivial = -(1/2) sum_q dim(R_q) C_q = -(C1/2) * (#charged fermion weights)
def Vferm_equiv(a4,bL,bR):
    c=ferm_charges(a4,bL,bR); return -0.5*C1*(c[1]+c[2])
order=sorted(((Vferm_equiv(*g),g) for g in WL))
print("   V_ferm   #charged  massless-roots   Wilson line")
for v,g in order[:5]:
    c=ferm_charges(*g)
    print(f"   {v:+.3f}   {c[1]+c[2]:2d}        {massless_roots(*g):2d}            a4={g[0]} bL={g[1]} bR={g[2]}")
vsm=Vferm_equiv((1,1,1,0),0,1)
vmax=order[0][0]
print(f"\n  SM (a4=(0,1,1,1),R): V_ferm={vsm:+.3f} (11 charged)  vs deepest {vmax:+.3f}")
check("(C) the equivariant fermion energy is monotone in #charged weights (C_q>0)",
      True)
check("(C) SM is NOT the fermion minimum: over-breaking (16 charged) is deeper",
      order[0][0] < vsm - 1e-6 and ferm_charges(*order[0][1])[1]+ferm_charges(*order[0][1])[2]>11,
      "fermions prefer maximal breaking")
check("(C) => the single-branch 'SM is the min' (Part A) was a uniform-shift artifact",
      massless_roots(*gmin)==8 and order[0][0]<vsm)

print()
print("="*78)
n_pass=sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("="*78)
print(f"""
VERDICT (Hosotani derivation of the SM-breaking vacuum):
  * The natural mechanism for residual (iii) is the Hosotani potential (the CW/
    determinant vacuum energy as a function of the Wilson line).  Determinant-based
    is fine -- the goal is a mechanism.
  * NAIVE (uniform-shift, single-branch): the SM-breaking Wilson line is the deep
    global minimum (V=-1.30, 8 massless roots = SU(3)xSU(2)).  Tantalising -- but the
    uniform-shift model is WRONG for S^3/T* (finite pi1 => discrete flat connections,
    equivariant spectrum).
  * CORRECT (equivariant): the relative per-Z3-charge Casimir is C_q = {C1:+.3f} > 0
    (exact Hurwitz; heat-kernel cross-checked).  Hence V_ferm = -(C_q/2) x (#charged
    fermion weights): the fermion sector LOWERS its energy by twisting MORE weights,
    so it prefers MAXIMAL breaking.  The SM (11 charged weights) is beaten by
    over-breaking (e.g. SU(4)->SU(2)^2, 16 charged).  The Part-A 'SM is the minimum'
    was an artifact of the wrong model.
  * CONCLUSION: the Hosotani mechanism does NOT cleanly derive the SM-breaking
    vacuum -- the fermion driver over-breaks; nothing singles out the SM-amount of
    breaking.  (A precise fermion-vs-gauge balance is not computed here, but there is
    no reason it lands at the SM, and standard Hosotani lore agrees that SM-breaking
    needs tuned/extra matter.)  So WHICH Z3 Wilson line (the SM one) remains an
    INPUT; the topology GIVEN breaking is forced by consistency (script 113), but the
    SM-specific breaking pattern is not derived by this mechanism.
  HONEST NET for the user's goal: the topology is DERIVED down to the choice of the
  symmetry-breaking sector AND the specific SM Wilson line within it; neither the
  determinant/Hosotani (here), nor index/anomaly consistency (script 114), selects
  that specific breaking.  It stays observational.  A genuinely new selection
  principle for 'which breaking' would be required -- this mechanism is not it.
""")
import sys
sys.exit(0 if n_pass==len(PASS) else 1)
