"""Exact general charge-preserving family seed and its high-scale obstruction."""
from correlated_model import *
from core_model_II import Span

checks={}; record={}
def check(name,ok):
 checks[name]=bool(ok); print(name,'PASS' if ok else 'FAIL',flush=True)
 if not ok: raise AssertionError(name)
def show(name,value):
 record[name]=value; print(name,'=',value,flush=True)
def tilde(F): return -QB[2]*F.conjugate()*QB[2]
def flatreal(A): return s.Matrix([v for z in A for v in (s.re(z),s.im(z))])
Pu=E(2,0,0); Pd=E(2,1,1)
WP=[(q,p) for q in QB for p in QB]
WM=s.Matrix.hstack(*[flatreal(q*Pu*p) for q,p in WP])
pivots=WM.rref()[1]; WR=WM[:,list(pivots)]
show('weak_map_rank',WM.rank());check('A1_complex_weak_surjection',WM.rank()==8)
check('A1_quaternion_reality_of_second_slot',all(zero(q*Pd*p-tilde(q*Pu*p)) for q,p in WP))

def hermitian_decomposition(S):
 """Signed real-weight rank-one decomposition; keeps the tensor over R."""
 n=S.rows; out=[]; e=s.eye(n)
 for i in range(n): out.append((s.re(S[i,i]),e[:,i]))
 for i in range(n):
  for j in range(i+1,n):
   for coefficient,v in [(s.re(S[i,j]),e[:,i]+e[:,j]),(s.im(S[i,j]),e[:,i]-s.I*e[:,j])]:
    out.extend([(coefficient,v),(-coefficient,e[:,i]),(-coefficient,e[:,j])])
 return [(c,v) for c,v in out if c!=0]

def section(F,S,X):
 terms=[(EL,EL),(ER,ER)]
 # The opposite action conjugates the colour matrices on the particle block.
 for slot,M in [(3,S.conjugate()),(0,s.eye(4)-S.conjugate())]:
  for c,v in hermitian_decomposition(M):
   K=v*s.eye(4)[slot,:]; terms.append((alg(m=c*K),alg(m=dagger(K))))
 coeffs=WR.inv()*flatreal(F)
 for j,c in zip(pivots,coeffs):
  if c==0: continue
  q,p=WP[j]; a,b=alg(l=c*q),alg(r=p)
  terms.extend([(a,b),(dagger(b),dagger(a))])
 terms.extend(perturbation(s.zeros(2),X)[5:])
 return terms

def Bof(F,S,Y):
 Yu,Yd,Yn,Ye=Y
 return clean(kron(s.eye(4),kron(F,Yu)+kron(tilde(F),Yd))+
              kron(S,kron(F,Yn-Yu)+kron(tilde(F),Ye-Yd)))
def general_D(B,H,n):
 L=s.SparseMatrix(16*n,8*n,{((4*i+a)*n+f,(2*i+a)*n+f):1 for i in range(4) for a in range(2) for f in range(n)})
 Rr=kron(T,s.eye(n)); A=clean(L*B*Rr.T+Rr*dagger(B)*L.T); M=Rr*H*Rr.T
 return s.SparseMatrix(s.BlockMatrix([[A,M],[dagger(M),A.conjugate()]]).as_explicit())
def lift_apply(terms,D,n):
 Cn=kron(C0,s.eye(n)); ts=[(kron(a,s.eye(n)),kron(b,s.eye(n))) for a,b in terms]
 first=clean(sum((a*D*b for a,b in ts),s.zeros(32*n)))
 return clean(sum((Cn*a.conjugate()*Cn*first*Cn*b.conjugate()*Cn for a,b in ts),s.zeros(32*n)))

F=s.Matrix([[1,s.I],[2,1-s.I]])
S=s.Matrix([[1,1+s.I,0,0],[1-s.I,2,0,0],[0,0,-1,0],[0,0,0,3]])
X=s.Matrix([[1,s.I],[0,1],[1,0],[2,1-s.I]])
Yu=s.diag(1,2,4);Yd=s.Matrix([[2,1,0],[0,3,1],[1,0,5]])
Yn=s.Matrix([[1,s.I,1],[2,5,0],[0,1,3]]);Ye=s.Matrix([[7,0,s.I],[1,2,0],[0,0,1]])
Y=[Yu,Yd,Yn,Ye]; R=s.Matrix([[1,s.I,0],[s.I,2,1],[0,1,3]])
terms=section(F,S,X)
check('A1_tensor_normalization',tensor_checks(terms)[0])
check('A1_real_tensor_selfadjointness',tensor_checks(terms)[1])
check('A1_hermitian_decomposition',zero(sum((c*v*dagger(v) for c,v in hermitian_decomposition(S)),s.zeros(4))-S))
family_rank=s.Matrix.hstack(*[s.Matrix(list(M)) for M in [Yu,Yd,Yn-Yu,Ye-Yd]]).rank()
show('family_coefficient_complex_rank',family_rank);check('A1_generic_family_independence',family_rank==4)
B=Bof(F,S,Y); H=kron(composite(X),R)
seed=general_D(Bof(Pu,E(4,3,3),Y),kron(composite(X0),R),3)
target=general_D(B,H,3)
print('Computing full 96-by-96 direct fluctuation',flush=True)
actual=lift_apply(terms,seed,3)
check('A1_full_three_family_map',zero(actual-target))
Cn=kron(C0,s.eye(3))
check('A1_Jreal_and_selfadjoint',zero(target-dagger(target)) and zero(target-Cn*target.conjugate()*Cn))
K=clean(dagger(B)*B); HH=clean(H*dagger(H)); d2=clean(target*target)
# Expand numerical complex entries before a second product. Forming the entire
# unexpanded fourth power caused expression swell in run 1 (interrupted).
tr2=s.expand(s.trace(d2));tr4=s.expand(sum(v*s.conjugate(v) for v in d2.todok().values()))
check('A3_general_trace2',s.expand(tr2-4*s.trace(K)-2*norm2(H))==0)
check('A3_general_trace4',s.expand(tr4-4*s.trace(K*K)-8*s.trace(K*HH)-2*s.trace(HH*HH))==0)
show('sample_TrD2',tr2);show('sample_TrD4',tr4)

FB=[phase*E(2,i,j) for i in range(2) for j in range(2) for phase in (1,s.I)]
SB=[E(4,i,i) for i in range(4)]
SB += [phase*E(4,i,j)+s.conjugate(phase)*E(4,j,i) for i in range(4) for j in range(i+1,4) for phase in (1,s.I)]
span=Span(real=True)
for k,f in enumerate(FB):span.add(s.SparseMatrix(Bof(f,S,Y)),('F',k))
for k,h in enumerate(SB):span.add(s.SparseMatrix(kron(h,kron(F,Yn-Yu)+kron(tilde(F),Ye-Yd))),('S',k))
check('A1_Dirac_differential_rank24',span.rank()==24);show('generic_Dirac_rank',span.rank())
xspan=Span(real=True)
for k,y in enumerate(XB):xspan.add(kron(dcomposite(X,y),R),k)
check('A1_Majorana_differential_rank16',xspan.rank()==16)
show('generic_total_real_coordinate_rank',span.rank()+xspan.rank())
dF=FB[2]+FB[5];dS=SB[1]+SB[6];dX=XB[4]+2*XB[13]
dB=Bof(dF,S,Y)+kron(dS,kron(F,Yn-Yu)+kron(tilde(F),Ye-Yd))
dH=kron(dcomposite(X,dX),R);dD=general_D(dB,dH,3)
a=norm2(R);b=s.expand(s.trace((dagger(R)*R)**2));z=norm2(X);ip=s.trace(dagger(X)*dX)
pred=2*norm2(dB)+2*a*(z*norm2(dX)+s.expand(ip*s.conjugate(ip)))
check('A3_pulled_back_kinetic',s.expand(s.trace(dD*dD)/2-pred)==0)
show('sample_family_a',a);show('sample_family_b',b)

# Setting the LR cross tensor to zero kills every charge-preserving Dirac seed,
# while leaving all 16 precursor coordinates available.
pure_terms=section(s.zeros(2),S,X)
pure=lift_apply(pure_terms,seed,3)
check('A2_accessible_pure_Majorana_slice',zero(pure-general_D(s.zeros(24),H,3)))
Yeq=[s.ones(1)]*4;ph=F+tilde(F)
check('A3_previous_quaternionic_limit',zero(Bof(F,S,Yeq)-kron(s.eye(4),ph)))
check('A3_quaternionic_reality',zero(ph-tilde(ph)))

aa,bb,c2,c4,r,e=s.symbols('a b c2 c4 r e',positive=True)
V=2*c4*bb*(r**4+e**4)**2-2*c2*aa*(r**2+e**2)**2
second=s.diff(V,e,2).subs(e,0)
Gshape=4*aa*r**2
check('A2_universal_shape_mass',s.simplify(second/Gshape+2*c2)==0)
radial=s.diff(V,r).subs(e,0)
check('A2_radial_stationarity',s.simplify(radial-8*aa*r**3*(2*c4*bb*r**4/aa-c2))==0)
show('pure_Majorana_shape_mass_squared',s.simplify(second/Gshape))
show('radial_stationarity_r4','c2*a/(2*c4*b)')
show('number_of_independent_negative_shape_directions',6)

# Six exact physical non-gauge precursor directions, with arbitrary-family weights.
c2sample=2*b/a; masslist=[];normlist=[]
for i in range(3):
 for phase in (1,s.I):
  y=phase*EX(i,1); xx=X0+e*y; hh=kron(composite(xx),R)
  potential=2*s.trace((dagger(hh)*hh)**2)-2*c2sample*norm2(hh)
  hes=s.diff(potential,e,2).subs(e,0)
  tangent=kron(dcomposite(X0,y),R);metric=2*norm2(tangent)
  masslist.append(s.simplify(hes/metric));normlist.append(metric)
check('A2_six_family_weighted_tachyons',all(m==-2*c2sample for m in masslist))
check('A2_six_positive_kinetic_norms',all(g>0 for g in normlist))
show('sample_c2',c2sample);show('sample_six_shape_masses',masslist);show('sample_shape_metric',normlist)
show('A2_physical_verdict','FAIL for an exactly SM-preserving nonzero high-scale vacuum in this seed/action class, for arbitrary Dirac Yukawas and nonzero symmetric R')
record['checks']=checks;save('vacuum_general_seed.json',record)
print('ALL',len(checks),'EXACT CHECKS PASS; PHYSICAL A2 FAIL',flush=True)
