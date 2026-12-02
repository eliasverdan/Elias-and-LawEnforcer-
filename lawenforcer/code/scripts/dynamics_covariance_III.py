"""D1,D2,D5: field decomposition, covariance, trace identity and flavour map."""
from dynamics_model_III import *
Dp=[h-HS(h) for h in HB];Sp=[HS(h) for h in HB]
DM=s.Matrix.hstack(*[vec(h) for h in Dp]);SM=s.Matrix.hstack(*[vec(h) for h in Sp])
assert DM.rank()==60 and SM.rank()==12 and all(inner(d,h)==0 for d in Dp for h in Sp)
assert all(HS(HS(h))==HS(h) for h in HB)
print('D1 scalar content phi8 + Delta60 + S12 =80 real; exact orthogonal projection ranks60/12',flush=True)
# A dense exact point and all basis directions for the linear intertwiner.
phi=s.Matrix([[1+s.I,2-s.I],[-1+2*s.I,3]])
H=s.SparseMatrix(8,8,lambda i,j:s.Integer(((min(i,j)+1)*(max(i,j)+2))%7-3)+s.I*s.Integer((min(i,j)+2*max(i,j))%5-2))
D=DE(phi,H);DL=CMIN*D
assert zero(D-dagger(D)) and zero(C0*D.conjugate()*C0-D) and zero(CH*D+D*CH)
assert zero(CMIN*dagger(DL)*CMIN-DL) and zero(C0*DL.conjugate()*C0-DL)
for k,g in enumerate(GG):
 c,l,r=g;A=kron(c,s.eye(2))+kron(s.eye(4),r);F=finitegen(g);dp,dh=variation(phi,H,g)
 assert zero(DE(dp,dh)-(F*D-D*F))
 assert zero(HS(dh)-(A*HS(H)+HS(H)*A.T))
 assert zero(F.T*(C0*CMIN)+(C0*CMIN)*F)
 assert zero(C0*F.conjugate()*C0-F) and zero(F*CH-CH*F) and zero(F*CMIN-CMIN*F)
 # Check the scalar H projector intertwines on every independent real basis vector.
 for h in HB:assert zero(HS(A*h+h*A.T)-(A*HS(h)+HS(h)*A.T))
 G=H*dagger(H);dg=dh*dagger(H)+H*dagger(dh);R=partial_c(G);X=partial_w(G)-s.trace(G)*s.eye(4)/4
 assert zero(partial_c(dg)-(r*R-R*r)) and zero(partial_w(dg)-(c*partial_w(G)-partial_w(G)*c))
 assert s.expand(s.trace(dg))==0 and s.expand(s.trace(dg*G+G*dg))==0
 eps=s.Matrix([[0,1],[-1,0]]);tilde=lambda p:eps*p.conjugate()*eps.inv()
 assert zero(tilde(dp)-(l*tilde(phi)-tilde(phi)*r))
print('D1 all21 gauge generators: finite embedding, J/chi/beta invariance, Delta/S intertwiners, partial traces, tilde-phi covariance PASS',flush=True)
P,G,t,q,R=invariants(phi,H)
tr2=s.expand(s.trace(D*D));tr4=s.expand(s.trace((D*D)*(D*D)))
a2=s.expand(16*s.trace(P)+2*t);a4=s.expand(16*s.trace(P*P)+8*s.trace(P*R)+2*q)
assert tr2==a2 and tr4==a4
print('D2 dense exact trace identity: Tr D²=',tr2,'Tr D⁴=',tr4,'both residuals0',flush=True)
# General tensor proof in the note; exact scalar derivative test at the same point.
z=s.symbols('z',real=True)
for k,g in enumerate(GG):
 dp,dh=variation(phi,H,g)
 G=H*dagger(H);dG=dh*dagger(H)+H*dagger(dh);P=dagger(phi)*phi;dP=dagger(dp)*phi+dagger(phi)*dp;R=partial_c(G);dR=partial_c(dG)
 F=P-s.eye(2)-s.Rational(1,3)*R;dF=dP-s.Rational(1,3)*dR
 # Derivative of each invariant; determinant derivative by adjugate, valid also if singular.
 vals=[s.trace(dG),s.trace(dG*G+G*dG),2*inner(HS(H),HS(dh)),2*inner(F,dF),s.trace(phi.adjugate()*dp)]
 assert all(s.simplify(x)==0 for x in vals)
print('D1 new potential: all invariant derivatives zero for all21 generators, independently of the vacuum',flush=True)
# Gauge boson mass Gram and unbroken generator kernel.
w=3;phi0=s.diag(2,1);H0=w*E(8,6,6)
orb=s.Matrix.hstack(*[coord(*variation(phi0,H0,g)) for g in GG]);K=s.diag(*[inner(p,p)+inner(h,h) for p,h in B]);MG=2*orb.T*K*orb
assert MG.rank()==12;save_matrix('dynamics_III_gauge_mass_gram.json',MG);dump('dynamics_III_unbroken_gauge_kernel.json',[list(v) for v in MG.nullspace()])
print('D1 gauge mass Gram rank12, nullity9; positive semidefinite by construction',flush=True)
# Flavour map with fully independent family entries; no fitted data.
u,v,w,L=s.symbols('u v w Lambda',positive=True);q=s.Rational(-1,4)*w*w/(L*L);l=s.Rational(3,4)*w*w/(L*L)
fl=s.Matrix([[u,v,q*u,q*v],[v,u,q*v,q*u],[u,v,l*u,l*v],[v,u,l*v,l*u]])
det=s.factor(fl.det());assert s.simplify(det-w**4*(u*u-v*v)**2/L**4)==0
print('D5 renormalisable sector: Mu=Mnu and Md=Me as matrices at matching; no realistic flavour claim',flush=True)
print('D5 dimension-six flavour map determinant =',det,'; full rank iff w!=0 and u²!=v²',flush=True)
fl0=fl.subs({u:2,v:1,w:3,L:10});assert fl0.det()==s.Rational(729,10000)
# One illustrative arbitrary exact four-matrix target, solved entry by entry.
targets=[s.Matrix(3,3,lambda i,j:(k+1)*(i+1)+(j+1)*s.I+(1 if i==j else 0)) for k in range(4)]
coef=[s.zeros(3) for _ in range(4)]
for i in range(3):
 for j in range(3):
  sol=fl0.inv()*s.Matrix([m[i,j] for m in targets])
  for k in range(4):coef[k][i,j]=sol[k]
reconstructed=[sum((fl0[k,j]*coef[j] for j in range(4)),s.zeros(3)) for k in range(4)]
assert reconstructed==targets
print('D5 arbitrary3x3 matrix reconstruction exact residual0; this is linear algebra, not a phenomenological fit or EFT-control test',flush=True)
# Anomaly counts for left Weyl (4,2,1)+(bar4,1,2) per family.
Nf=3;su4cubic=2*Nf-2*Nf;wittenL=4*Nf;wittenR=4*Nf
assert su4cubic==0 and wittenL%2==wittenR%2==0
print('D5 three-family gauge-anomaly counts: SU4 cubic',su4cubic,'SU2L/R Weyl doublets',wittenL,wittenR,'both even; simple-factor mixed traces zero',flush=True)
# Symmetric H means both Delta and S require symmetric family coefficients.
f=s.Matrix([[1,2+s.I,3],[2+s.I,4,5-s.I],[3,5-s.I,6]])
assert all(zero(kron(h,f)-kron(h,f).T) for h in [H-HS(H),HS(H)])
print('D5 Delta and S Majorana spinor tensors symmetric; symmetric family coefficients PASS',flush=True)
dump('dynamics_III_covariance.json',dict(scalar_real_dimensions=[8,60,12],generators=21,trace2=tr2,trace4=tr4,trace_residuals=[0,0],gauge_mass_rank=12,gauge_mass_nullity=9,flavour_determinant=str(det),example_determinant=str(fl0.det()),flavour_targets=[sparse_record(m) for m in targets],flavour_coefficients=[sparse_record(m) for m in coef],SU4_cubic=su4cubic,SU2_doublets=[wittenL,wittenR]))
dump('dynamics_III_model_matrices.json',dict(H=sparse_record(H),phi=sparse_record(phi),DE=sparse_record(D),DL=sparse_record(DL),C0=sparse_record(C0),chi=sparse_record(CH),beta=sparse_record(CMIN),scalar_basis=[dict(phi=sparse_record(p),H=sparse_record(h)) for p,h in B],gauge_generators=[dict(colour=sparse_record(c),left=sparse_record(l),right=sparse_record(r)) for c,l,r in GG]))
print('D1 PASS, D2 trace identity PASS, D5 minimal-flavour limitation and optional dimension-six repair recorded.',flush=True)
