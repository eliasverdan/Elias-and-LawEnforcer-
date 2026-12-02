"""Independent exterior-monomial expansion of the reconstructed field."""
from core_model_II import *
# Only the common spacetime definitions; no action loop or result writing is run.
source=pathlib.Path('core_actions_II.py').read_text(encoding='utf-8-sig')
exec(source.split('records={}')[0])
def readmat(r):
 return s.SparseMatrix(r['shape'][0],r['shape'][1],{(int(i),int(j)):s.sympify(v) for i,j,v in r['entries']})
def wedge_add(out,a,b,c):
 if a==b:return
 if a>b:a,b,c=b,a,-c
 out[a,b]=s.expand(out.get((a,b),0)+c)
 if out[a,b]==0:del out[a,b]
def expand(A,left,right):
 out={}
 for (i,j),v in A.todok().items():
  for a,x in left[i]:
   for b,y in right[j]:wedge_add(out,a,b,v*x*y)
 return out
records={}
for label in ('26','66','62','22'):
 raw=json.loads(pathlib.Path('../results/core_II_action_matrices_'+label+'.json').read_text())
 CJ=readmat(raw['CJ']);beta=readmat(raw['beta']);DD=readmat(raw['Ddir']);DM=readmat(raw['Dmaj'])
 Q=CJ*Bp.conjugate();n=Bp.cols
 right=[[] for _ in range(128)];left=[[] for _ in range(128)]
 for (i,j),v in Bp.todok().items():right[i].append((n+j,v));left[i].append((j,s.conjugate(v)))
 for (i,j),v in Q.todok().items():right[i].append((j,v));left[i].append((n+j,s.conjugate(v)))
 jet=[[(a+2*n,v) for a,v in row] for row in right]
 mass=expand(beta*kron(chM,DD),left,right)
 major=expand(beta*kron(chM,DM),left,right)
 kin0=expand(beta*kron(s.I*g[0],s.eye(32)),left,jet);kin={}
 for (a,b),v in kin0.items():
  # psi_j d(barpsi_i) = barpsi_i d(psi_j), modulo a total derivative.
  if n<=a<2*n and 2*n<=b<3*n:wedge_add(kin,b-2*n,a+2*n,v)
  else:wedge_add(kin,a,b,v)
 H=Bp.conjugate().T*beta*kron(chM,DD)*Bp;K=Bp.conjugate().T*beta*kron(s.I*g[0],s.eye(32))*Bp
 factor=0 if label in ('66','22') else 2
 expectmass={(i,n+j):factor*v for (i,j),v in H.todok().items() if factor*v!=0}
 expectkin={(i,3*n+j):factor*v for (i,j),v in K.todok().items() if factor*v!=0}
 assert mass==expectmass and kin==expectkin
 assert bool(major)==(label in ('66','62'))
 def record(d):return [[a,b,str(v)] for (a,b),v in sorted(d.items())]
 records[label]=dict(mass=record(mass),kinetic_before_IBP=record(kin0),kinetic_after_IBP=record(kin),Majorana=record(major))
 print(label,'independent exterior expansion: normal factor',factor,'Majorana monomials',len(major),'PASS',flush=True)
dump('core_II_exterior_coefficients.json',records)
print('F4 all readings PASS; coefficient ordering barpsi, psi, dbarpsi, dpsi.',flush=True)
