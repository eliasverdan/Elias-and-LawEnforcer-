"""A5/F1--F3: exact product signs and explicit commuting/Grassmann action expansion."""
from core_model_II import *
# Base gammas reuse the legacy hermitian_gammas function definition.
node=next(n for n in ast.parse(pathlib.Path('fst_check.py').read_text(encoding='utf-8-sig')).body if isinstance(n,ast.FunctionDef) and n.name=='hermitian_gammas')
exec(compile(ast.Module(body=[node],type_ignores=[]),'legacy_hermitian_gammas','exec'),ctx)
hg=list(map(exact,ctx['hermitian_gammas'](4)));g=[hg[0]]+[s.I*q for q in hg[1:]]
chM=-s.I*prod(g,4);bM=-g[0];CM=s.I*g[2]
assert CM*CM.conjugate()==s.eye(4)
assert all(CM*q.conjugate()*CM.inv()==-q for q in g)
assert zero(CM*chM.conjugate()+chM*CM)
ct=kron(chM,chi);P=s.SparseMatrix((s.eye(128)+ct)/2);phys=[i for i in range(128) if P[i,i]==1]
part=[i for i in phys if kron(s.eye(4),Cp)[i,i]==1];Bp=s.SparseMatrix(s.eye(128)[:,part]);PP=s.SparseMatrix(s.eye(128)[:,phys])
ci=[i for i in range(8) if cp[i,i]==1];ri=[i for i in range(4) if cm[i,i]==-1]
ell=kron(unit(8,ci[3]),unit(4,ri[0]));jel=C*ell.conjugate();DE=jel*ell.conjugate().T+ell*jel.conjugate().T
HE=s.I*kron(s.eye(8),g4[0]);HA=s.I*Gam[6]
def sigmat(Cr,beta,ch):
 eps=sign(Cr*Cr.conjugate(),s.eye(Cr.rows));ep=sign(Cr*ch.conjugate(),ch*Cr)
 kap=eps*sign(Cr*beta.conjugate(),beta*Cr);kp=ep*sign(beta*ch,ch*beta)
 return eps,ep,kap,kp
def frob2(m):return s.simplify(s.trace(m.conjugate().T*m))
def scalar_multiple(A,B):
 for (i,j),val in B.todok().items():
  if val!=0:
   q=s.simplify(A[i,j]/val);assert zero(A-q*B);return q
 raise ValueError('zero comparator')
records={}
for label,CF,bF in [('26',C,Cp),('66',C,Cm),('62',chi*C,Cp),('22',chi*C,Cm)]:
 sf=sigmat(CF,bF,chi);kf=sf[2]
 DD=s.SparseMatrix(bF*(HE if kf==1 else HA));DM=s.SparseMatrix(bF*DE if kf==1 else s.zeros(32));DF=DD+DM
 assert zero(bF*DF.conjugate().T*bF-DF) and zero(CF*DF.conjugate()*CF.inv()-DF) and zero(chi*DF+DF*chi)
 CJ=kron(CM,CF*chi.conjugate());beta=kron(bM,bF*chi);sg=sigmat(CJ,beta,ct);eps,ep,kap,kp=sg;sprod=eps*kap
 assert sg==(-sf[0],1,-kf,-1)
 Q=CJ*Bp.conjugate()
 ADir=beta*kron(chM,DD);AMaj=beta*kron(chM,DM);AK=[beta*kron(s.I*q,s.eye(32)) for q in g]
 # Matrix conditions valid for arbitrary menu D by the written sign proof.
 Mass=kron(chM,DF);Ci=CJ.inv()
 assert zero(beta*Mass.conjugate().T*beta-Mass) and zero(CJ*Mass.conjugate()*Ci-Mass)
 for gm in g:
  K=kron(s.I*gm,s.eye(32));assert zero(beta*K.conjugate().T*beta+K) and zero(CJ*K.conjugate()*Ci-K)
 N= Bp.conjugate().T*beta*kron(g[0],s.eye(32))*Bp
 inertia=[list(N.diagonal()).count(1),list(N.diagonal()).count(-1)]
 assert inertia==([0,32] if label in ('66','22') else [16,16])
 GT=[kron(q,s.eye(32)) for q in g]+[kron(chM,q) for q in Gam]
 kreins=[sign(beta*q.conjugate().T*beta,q) for q in GT];jsigns=[sign(CJ*q.conjugate()*Ci,q) for q in GT]
 # Exact infinitesimal Lorentz invariance; the kinetic gamma commutator is the vector representation.
 for a,b in itertools.combinations(range(4),2):
  sm=(g[a]*g[b]-g[b]*g[a])/4;S=kron(sm,s.eye(32))
  assert zero(S.conjugate().T*beta+beta*S) and zero(S*Mass-Mass*S) and zero(CJ*S.conjugate()-S*CJ)
  for c in range(4):
   eta=[1,-1,-1,-1];rhs=(eta[b]*g[a] if b==c else s.zeros(4))-(eta[a]*g[b] if a==c else s.zeros(4))
   assert zero(sm*g[c]-g[c]*sm-rhs)
 Mb=CJ.conjugate().T*beta
 M0=PP.T*Mb*Mass*PP;M1=[PP.T*Mb*kron(q,s.eye(32))*PP for q in g]
 assert zero(M0.T-kap*M0) and all(zero(q.T+kap*q) for q in M1)
 # Reconstructed sesquilinear action: canonical bar(psi) ... psi ordering.
 H=Bp.conjugate().T*ADir*Bp;Ha=Q.conjugate().T*ADir*Q
 comm_mass=H+Ha.T;grass_mass=H-Ha.T
 mass_factors=[scalar_multiple(comm_mass,H),scalar_multiple(grass_mass,H)]
 kin_factors=[]
 for A in AK:
  h=Bp.conjugate().T*A*Bp;ha=Q.conjugate().T*A*Q
  # Integration by parts supplies minus, and Grassmann interchange another minus.
  ck=h-ha.T;gk=h+ha.T
  kin_factors.append([scalar_multiple(ck,h),scalar_multiple(gk,h)])
 assert mass_factors==[1+sprod,1-sprod] and all(q==mass_factors for q in kin_factors)
 Bcross=Q.conjugate().T*AMaj*Bp;Bbar=Bp.conjugate().T*AMaj*Q
 comm_major=Bcross+Bcross.T;grass_major=Bcross-Bcross.T
 assert zero(comm_major)
 # 1 tensor X vs chi_M tensor X: coefficient spaces differ by i; equality only after chirality reparametrization on Weyl states.
 X=s.I*DF;btotal=bF*chi;ctfinite=CF*chi.conjugate()
 assert zero(btotal*X.conjugate().T*btotal-X) and zero(ctfinite*X.conjugate()*ctfinite.inv()-X)
 assert zero((kron(s.eye(4),X)-kron(chM,X*chi))*P)
 # Majorana support, exact 2-spinor block and Grassmann survival on the unrestricted Weyl space.
 Rmaj=PP.T*Mb*kron(chM,DM)*PP
 kinrank=M1[0].rank();majorank=Rmaj.rank()
 assert kinrank==64
 if kf==1:assert majorank==4 and not zero(grass_major)
 else:assert majorank==0 and zero(grass_major)
 # Every nonzero particle Majorana entry is on the two-spinor nu_R block.
 nuindices=[j for j,i in enumerate(part) if (i%32)==next(k for k,v in enumerate(ell) if v!=0)]
 support=set(nuindices)
 assert all(i in support and j in support for (i,j),q in Bcross.todok().items() if q!=0)
 majorblock=Bcross.extract(nuindices,nuindices)
 rec=dict(finite_signs=sf,total_signs=sg,particle_inertia=inertia,krein_gamma_signs=kreins,J_gamma_signs=jsigns,mass_transpose=kap,kinetic_transpose=-kap,normal_mass_factors_commuting_Grassmann=mass_factors,normal_kinetic_factors=kin_factors,majorana_cross_block=sparse_record(majorblock),majorana_cross_norm_squared=str(frob2(Bcross)),unrestricted_kinetic_rank=kinrank,unrestricted_Majorana_rank=majorank,Grassmann_J_bilinear_survives=(kap==-1))
 records[label]=rec
 print('F1 reading',label,'total signs',sg,'particle inertia',inertia,'transpose mass/kinetic',kap,-kap,'Lorentz generator residuals 0',flush=True)
 print('F2 reading',label,'normal Dirac and kinetic factors [commuting, Grassmann]',mass_factors,'Majorana commutative symmetric part 0; Grassmann cross norm^2',frob2(grass_major),flush=True)
 print('F3 reading',label,'unrestricted Weyl J-bilinear kinetic rank',kinrank,'Majorana rank',majorank,'cross block',majorblock,flush=True)
 dump('core_II_action_matrices_'+label+'.json',dict(CJ=sparse_record(CJ),beta=sparse_record(beta),Ddir=sparse_record(DD),Dmaj=sparse_record(DM),M0=sparse_record(M0),M1=[sparse_record(q) for q in M1],normal_mass_commuting=sparse_record(comm_mass),normal_mass_Grassmann=sparse_record(grass_mass),Majorana_cross=sparse_record(Bcross)))
# Fibre-vector checks and exact menu/branching dimensions.
assert all(zero(C*q.conjugate()*C.inv()-q) and zero(Cm*q.conjugate().T*Cm-q) for q in Gam)
CJm=chi*C
assert all(sign(CJm*q.conjugate()*CJm.inv(),q)==-1 and sign(Cm*(s.I*q).conjugate().T*Cm,s.I*q)==-1 for q in Gam)
assert all(zero(CJm*(Cp*q).conjugate()*CJm.inv()-Cp*q) and zero(Cm*(Cp*q).conjugate().T*Cm-Cp*q) for q in Gam[6:])
syms=[4,60,6,6,30,30];alts=[4,60,18,18,10,10]
assert sum(syms)==136 and sum(alts)==120
print('A5 exact menu dimensions',2*sum(syms),2*sum(alts),'symmetric/exterior complex branching sums',sum(syms),sum(alts),'fibre vector tests PASS',flush=True)
dump('core_actions_II.json',records)
print('F1 F3 and A5 PASS. F2: reconstructed sesquilinear completeness is not valid with one consistent coefficient statistics; see exact factors.',flush=True)
