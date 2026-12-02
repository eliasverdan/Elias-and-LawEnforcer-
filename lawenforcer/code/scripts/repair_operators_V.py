"""Exact character certificate and explicit mixed-portal basis."""
from repair_model_V import *
from collections import Counter
from math import comb
from dynamics_model_III import B,GG,variation,coord,HS,partial_c,dagger
zero=(0,0,0,0,0)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(k,a):return tuple(k*x for x in a)
e=[(1,0,0,0,0),(0,1,0,0,0),(0,0,1,0,0),(-1,-1,-1,0,0)]
phi=Counter({(0,0,0,l,r):2 for l in [-1,1] for r in [-1,1]})
heavy=Counter()
for i in range(4):
 for j in range(i,4):
  color=add(e[i],e[j])
  for r in [-2,0,2]:
   heavy[add(color,(0,0,0,0,r))]+=1
   heavy[add(scale(-1,color),(0,0,0,0,r))]+=1
for i in range(4):
 for j in range(i+1,4):heavy[add(e[i],e[j])]+=2
roots=[add(e[i],scale(-1,e[j])) for i in range(4) for j in range(i+1,4)]+[(0,0,0,2,0),(0,0,0,0,2)]
den=Counter({zero:1})
for root in roots:
 nxt=Counter(den)
 for weight,m in den.items():nxt[add(weight,scale(-1,root))]-=m
 den=Counter({k:v for k,v in nxt.items() if v})
def chars(weights,N=4):
 dp=[{zero:1}]+[{} for _ in range(N)]
 for weight,m in sorted(weights.items()):
  new=[Counter() for _ in range(N+1)]
  for n in range(N+1):
   for k in range(N-n+1):
    factor=comb(m+k-1,k);shift=scale(k,weight)
    for a,c in dp[n].items():new[n+k][add(a,shift)]+=c*factor
  dp=new
 dim=sum(weights.values())
 for n in range(N+1):assert sum(dp[n].values())==comb(dim+n-1,n)
 return dp

def count(ch):return sum(c*ch.get(scale(-1,w),0) for w,c in den.items())
def charsave(name,cc):dump(name,[{'degree':n,'weights':[[list(w),int(m)] for w,m in sorted(ch.items())]} for n,ch in enumerate(cc)])
# Analytic test cases for the same constant-term routine.
for ws,expect in [(Counter({(0,0,0,1,0):1,(0,0,0,-1,0):1}),[1,0,0,0,0]),
                  (Counter({(0,0,0,1,0):2,(0,0,0,-1,0):2}),[1,0,1,0,1]),
                  (Counter({(0,0,0,2,0):2,zero:2,(0,0,0,-2,0):2}),[1,0,3,0,6])]:
 got=[count(c) for c in chars(ws)];assert got==expect,(got,expect)
cf=chars(phi);ch=chars(heavy);ct=chars(phi+heavy)
nf=[count(c) for c in cf];nh=[count(c) for c in ch];nt=[count(c) for c in ct]
assert nf==[1,0,3,0,6] and nh[2]==4 and nt[2]==7 and nt[1]==nt[3]==0
mixed=nt[4]-nf[4]-nh[4];assert mixed==13
print('EXACT_INVARIANT_COUNTS phi H total',nf,nh,nt,'mixed_quartics',mixed,flush=True)
charsave('repair_V_characters_phi.json',cf);charsave('repair_V_characters_H.json',ch);charsave('repair_V_characters_full.json',ct)
dump('repair_V_weights_denominator.json',{'representation_weights':[[list(w),m] for w,m in sorted((phi+heavy).items())],'positive_roots':[list(r) for r in roots],'Weyl_denominator':[[list(w),m] for w,m in sorted(den.items())]})
# Explicit 12 scalar-product portals plus one triplet portal.
def HSnp(H):
 S=np.zeros_like(H)
 for i in range(8):
  for j in range(8):S[i,j]=(H[i,j]-H[2*(i//2)+j%2,2*(j//2)+i%2])/2
 return S

def pc(G):return sum(G[2*i:2*i+2,2*i:2*i+2] for i in range(4))
def mixed_basis(phi,H):
 P=phi.conj().T@phi;p=np.trace(P).real;d=phi[0,0]*phi[1,1]-phi[0,1]*phi[1,0]
 S=HSnp(H);D=H-S;A=np.array([[S[2*i,2*j+1] for j in range(4)] for i in range(4)])
 pf=A[0,1]*A[2,3]-A[0,2]*A[1,3]+A[0,3]*A[1,2]
 qphi=np.array([p,d.real,d.imag]);qH=np.array([np.vdot(D,D).real,np.vdot(S,S).real,pf.real,pf.imag])
 trip=np.trace((P-p*np.eye(2)/2)@pc(D@D.conj().T)).real
 return np.r_[np.outer(qphi,qH).ravel(),trip]
rng=np.random.default_rng(20260918);samples=[];points=[]
for k in range(40):
 phiN=rng.integers(-2,3,(2,2))+1j*rng.integers(-2,3,(2,2))
 a=rng.integers(-2,3,(8,8))+1j*rng.integers(-2,3,(8,8));HN=np.triu(a)+np.triu(a,1).T
 samples.append(mixed_basis(phiN,HN));points.append((phiN,HN))
mat=np.array(samples);exact=s.Matrix([[s.Rational(str(z)) for z in row] for row in mat[:13]])
rank=exact.rank();assert rank==13;det=exact.det();assert det!=0
p0,H0=points[0];derivatives=[]
for g in GG:
 c,l,r=[np.array(a,complex) for a in g];A=np.kron(c,np.eye(2))+np.kron(np.eye(4),r)
 dp=l@p0-p0@r;dh=A@H0+H0@A.T
 vals={z:mixed_basis(p0+z*dp,H0+z*dh) for z in [-2,-1,1,2]}
 derivative_numerator=8*(vals[1]-vals[-1])-(vals[2]-vals[-2])
 assert np.array_equal(derivative_numerator,np.zeros(13));derivatives.append(derivative_numerator)
print('MIXED_BASIS_EXACT_RANK',rank,'INVARIANT_DERIVATIVES',len(derivatives)*13,'RESIDUAL',0,flush=True)
np.savez(O/'repair_V_mixed_basis_samples.npz',evaluation_matrix=mat,phi=np.array([a for a,b in points]),H=np.array([b for a,b in points]),derivative_numerators=np.array(derivatives))
# These integer generator matrices define the complete tensor-constraint spaces.
metric=readmat('dynamics_III_kinetic_gram.json');genrecords=[]
for index,g in enumerate(GG):
 T=s.Matrix.hstack(*[coord(*variation(p,h,g)) for p,h in B])
 assert T.T*metric+metric*T==s.zeros(80)
 genrecords.append({'index':index,'matrix':sparse(T)})
dump('repair_V_real_scalar_generators.json',genrecords)
out={'real_field_dimension':sum((phi+heavy).values()),'phi_singlets_degrees0to4':nf,'H_singlets_degrees0to4':nh,'full_singlets_degrees0to4':nt,'mixed_quartic_dimension':mixed,'mixed_basis_exact_rank':rank,'mixed_basis_13by13_determinant':str(det),'all_infinitesimal_mixed_tests':len(derivatives)*13,'generator_count':len(genrecords),'kinetic_metric_compatibility_residual':0,'implicit_scalar_potential_basis_complete':True,'explicit_pure_H_quartic_contraction_basis_constructed':False,'full_dimension_six_EFT_basis_constructed':False}
dump('repair_V_operators.json',out);print(json.dumps(out,default=encode,indent=2));print('OPERATOR_AUDIT_V_COMPLETED')
