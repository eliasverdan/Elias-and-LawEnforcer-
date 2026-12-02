"""A1--A4: exact block models and constructive fluctuation spans."""
from core_model_II import *
I2=s.eye(2);I4=s.eye(4);I16=s.eye(16)
# Canonical particle and J-particle bases, related exactly to the legacy gammas.
ci=[i for i in range(8) if cp[i,i]==1];wi=[i for i in range(4) if cm[i,i]==1]+[i for i in range(4) if cm[i,i]==-1]
U=s.Matrix.hstack(*[kron(unit(8,i),unit(4,j)) for i in ci for j in wi]);T=s.Matrix.hstack(U,C*U.conjugate());T=s.SparseMatrix(T)
C0=s.SparseMatrix(s.BlockMatrix([[s.zeros(16),I16],[I16,s.zeros(16)]]).as_explicit())
assert T.conjugate().T*T==s.eye(32) and T.conjugate().T*C*T.conjugate()==C0
# chi_m is diag(1,1,-1,-1) on both particle and antiparticle sectors.
weakchi=s.diag(1,1,-1,-1);assert T.conjugate().T*Cm*T==s.diag(kron(I4,weakchi),kron(I4,weakchi))
def E(n,i,j):return s.SparseMatrix(n,n,{(i,j):1})
def alg(m,q):return s.SparseMatrix(s.diag(kron(I4,q),kron(m,I4)))
def Jc(a):return C0*a.conjugate()*C0
def opp(a):return C0*a.T*C0
def comm(a,b):return a*b-b*a
# Real quaternion basis, with i sigma_a, embeds independently on L/R.
quat=[s.eye(2),s.diag(s.I,-s.I),s.Matrix([[0,1],[-1,0]]),s.Matrix([[0,s.I],[s.I,0]])]
Ar=[]
for i,j in itertools.product(range(4),repeat=2):
 for phase in (1,s.I):Ar.append(alg(phase*E(4,i,j),s.zeros(4)))
for side in (0,1):
 for q in quat:Ar.append(alg(s.zeros(4),s.diag(q,s.zeros(2)) if side==0 else s.diag(s.zeros(2),q)))
Ac=[alg(E(4,i,j),s.zeros(4)) for i,j in itertools.product(range(4),repeat=2)]
for side in (0,1):
 for i,j in itertools.product(range(2),repeat=2):Ac.append(alg(s.zeros(4),E(4,2*side+i,2*side+j)))
assert len(Ar)==40 and len(Ac)==24
# Order zero is structural for both assignments; check all basis pairs exactly.
assert all(zero(comm(a,opp(b))) for a in Ac for b in Ac)
Acc=[Jc(a) for a in Ac];assert all(zero(comm(a,opp(b))) for a in Acc for b in Acc)
# Left/right support gives noncommuting full colour matrices in the same block.
PL=kron(I4,s.diag(1,1,0,0));PR=I16-PL
m1=E(4,0,1);m2=E(4,0,0)
def lr(m,q):return s.SparseMatrix(s.diag(kron(m.conjugate(),I4)*PL+kron(I4,q)*PR,kron(m,I4)*PL+kron(I4,q.conjugate())*PR))
fail=comm(lr(m1,s.zeros(4)),opp(lr(m2,s.zeros(4))))
assert not zero(fail)
print('A1 CC and conjugate order-zero residual 0 for all 576 complex basis pairs each; LR counterexample max entry',max(abs(v) for v in fail),flush=True)
h=s.Matrix([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]])
Dd=s.SparseMatrix(s.diag(kron(I4,h),kron(I4,h.conjugate())))
ell=unit(16,14);ell2=unit(16,10)+2*unit(16,15)
def maj(v):
 M=v*v.T
 return s.SparseMatrix(s.BlockMatrix([[s.zeros(16),M.conjugate().T],[M,s.zeros(16)]]).as_explicit())
Dm=maj(ell);Dm2=maj(ell2);bc=alg(I4,s.zeros(4));opc=opp(bc)
assert all(zero(comm(comm(Dd,a),opp(b))) for a in Ac for b in Ac)
# Central opposite idempotent proves necessity; commutation proves sufficiency.
ranks={};kernels={}
for name,D in [('segre',Dm),('rank2',Dm2)]:
 cols=[]
 for a in Ar:
  W=comm(D,a);V=comm(W,opc)
  assert zero(V[:16,:16]) and zero(V[16:,16:])
  assert V[:16,16:]==-W[:16,16:] and V[16:,:16]==W[16:,:16]
  flat=list(W);cols.append(s.Matrix([s.re(v) for v in flat]+[s.im(v) for v in flat]))
 M=s.Matrix.hstack(*cols);rank=M.rank();ranks[name]=rank;kernels[name]=M.nullspace()
 print('A2',name,'commutant rank',rank,'equalizer dimension',40-rank,flush=True)
 dump('core_II_equalizer_'+name+'.json',dict(rank=rank,kernel=[list(v) for v in kernels[name]]))
assert ranks==dict(segre=16,rank2=27)
print('A2 exact dimensions Dirac/Segre/rank2/full = 40/24/13/24; full reduction follows disjoint block supports.',flush=True)
# Actual first-order generators, not just target dimension counting.
def omega1(D):
 sp=Span()
 for ib,b in enumerate(Ac):
  X=comm(D,b)
  for ia,a in enumerate(Ac):sp.add(a*X,[ia,ib])
 return sp
Od=omega1(Dd);Om=omega1(Dm);Ot=omega1(Dd+Dm)
assert (Od.rank(),Om.rank(),Ot.rank())==(8,16,24)
print('A3 actual complex first-order dimensions',Od.rank(),Om.rank(),Ot.rank(),flush=True)
Ah=[Jc(a) for a in Ac];O2=Span()
for ix,X in enumerate(Ot.basis):
 for ib,b in enumerate(Ah):
  W=comm(X,b)
  if zero(W):continue
  for ia,a in enumerate(Ah):O2.add(a*W,[ia,ix,ib])
assert O2.rank()==128
print('A3 actual complex second-order dimension',O2.rank(),flush=True)
def phys(sp):
 out=Span(real=True)
 for ix,X in enumerate(sp.basis):
  for phase in (1,s.I):
   Y=phase*X;Y=(Y+Y.conjugate().T)/2;Y=(Y+Jc(Y))/2;out.add(s.SparseMatrix(Y),[ix,str(phase)])
 return out
Pd,Pm,Pt,P2=map(phys,[Od,Om,Ot,O2]);cl=Span(real=True)
for x in Pt.basis+P2.basis:cl.add(x)
assert (Pd.rank(),Pm.rank(),Pt.rank(),P2.rank(),cl.rank())==(8,16,24,72,80)
print('A3 physical Dirac/Majorana/first/second/closure',Pd.rank(),Pm.rank(),Pt.rank(),P2.rank(),cl.rank(),flush=True)
# Every projected Majorana block is symmetric; spans have the predicted support.
for X in P2.basis:assert X[16:,:16]==X[16:,:16].T
M=E(16,2,15)+E(16,15,2);X=s.SparseMatrix(s.BlockMatrix([[s.zeros(16),M],[M,s.zeros(16)]]).as_explicit());rank=M.rank()
before=Pm.rank();assert not Pm.add(X,'rank2 check') and Pm.rank()==before
assert rank==2
print('A4 first-order physical Majorana space contains exact rank',rank,'block; NOT a rank-one slice.',flush=True)
for name,sp in [('Omega1dir',Od),('Omega1maj',Om),('Omega1',Ot),('Omega2',O2),('physical1',Pt),('physical2',P2)]:dump('core_II_'+name+'.json',dict(rank=sp.rank(),basis=[sparse_record(x) for x in sp.basis],provenance=sp.provenance))
dump('core_blocks_II.json',dict(orderzero=True,LR_nonzero=sparse_record(fail),equalizer=[40,24,13,24],omega_complex=[8,16,24,128],physical_real=[8,16,24,72,80],Sigma_counterexample_rank=rank,canonical_transform=sparse_record(T)))
print('A1 A2 A3 PASS; A4 rank-one claim false for the linear space.',flush=True)
