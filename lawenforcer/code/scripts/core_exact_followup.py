"""Frozen K1--K4. Exact algebra; no execution or alteration of legacy modules."""
import sympy as s
import numpy as np
import json, itertools, pathlib, ast
O=pathlib.Path('../results'); z=s.zeros(4); eta=s.diag(1,-1,-1,-1); eye=s.eye(4)
pairs=list(itertools.combinations_with_replacement(range(4),2))
B=[]
for i,j in pairs:
 m=s.zeros(4);m[i,j]=m[j,i]=1;B.append(m)
def vec(m):return s.Matrix([m[i,j] for i,j in pairs])
def gram(g):
 gi=g.inv();return s.Matrix(10,10,lambda a,b:s.trace(gi*B[a]*gi*B[b])-s.trace(gi*B[a])*s.trace(gi*B[b])/2)
G=gram(eye); H=gram(eta); v=vec(eye); w=G*v; d=(v.T*w)[0]
Q=G-2*w*w.T/d; R=H.inv()*Q
cols=[]
for col in range(20):
 h=B[col] if col<10 else z
 dv= s.zeros(10,1) if col<10 else s.eye(10)[:,col-10]
 dg=s.Matrix(10,10,lambda a,b:-s.trace(h*B[a]*B[b]+B[a]*h*B[b])+(s.trace(h*B[a])*s.trace(B[b])+s.trace(B[a])*s.trace(h*B[b]))/2)
 dw=dg*v+G*dv;dd=(2*dv.T*w+v.T*dg*v)[0]
 dq=dg-2*(dw*w.T+w*dw.T)/d+2*w*w.T*dd/d**2
 dr=H.inv()*dq;df=dr*R+R*dr;df-=s.trace(df)*s.eye(10)/10
 cols.append(df.reshape(100,1))
J=s.Matrix.hstack(*cols);rank=J.rank()
ker=[s.Matrix.vstack(v,s.zeros(10,1)),s.Matrix.vstack(s.zeros(10,1),v)]
for i in (1,2,3):
 h=s.zeros(4);h[0,i]=h[i,0]=-2;ker.append(s.Matrix.vstack(vec(h),vec(h)))
K=s.Matrix.hstack(*ker)
_,cs=J.rref(); _,rs=J[:,list(cs)].T.rref();minor=J.extract(list(rs),list(cs)).det()
assert rank==15 and K.rank()==5 and J*K==s.zeros(100,5) and minor!=0
print('K1 rank',rank,'nullity',20-rank,'kernel residual 0; minor',minor,flush=True)
O.joinpath('core_exact_jacobian.txt').write_text(str(J));O.joinpath('core_exact_kernel.txt').write_text(str(K))
# Exact connection check: variable lambda in the metric compatibility identity.
lam=s.symbols('lambda',real=True)
def met(a,b):return s.trace(eta*a*eta*b)+lam*s.trace(eta*a)*s.trace(eta*b)
def conn(a,b):return -(a*eta*b+b*eta*a)/2
def dmet(h,a,b):
 return -s.trace(eta*h*eta*a*eta*b+eta*a*eta*h*eta*b)-lam*(s.trace(eta*h*eta*a)*s.trace(eta*b)+s.trace(eta*a)*s.trace(eta*h*eta*b))
def dc(h,a,b):return (a*eta*h*eta*b+b*eta*h*eta*a)/2
C=[];curv=[];checks=0
for h,k,l in itertools.product(B,repeat=3):
 assert s.expand(dmet(h,k,l)-met(conn(h,k),l)-met(k,conn(h,l)))==0
 rr=dc(h,k,l)-dc(k,h,l)+conn(h,conn(k,l))-conn(k,conn(h,l))
 a=eta*h;b=eta*k;c=eta*l; comm=a*b-b*a
 target=-eta*(comm*c-c*comm)/4
 assert rr==target
 curv.append(list(vec(rr)));checks+=1
ws=s.Matrix.hstack(*[(eta*h*eta*k-eta*k*eta*h).reshape(16,1) for h,k in itertools.combinations(B,2)])
assert ws.rank()==6
O.joinpath('core_exact_curvature.json').write_text(json.dumps(curv,default=str))
print('K2 metric compatibility and curvature residual 0 across',checks,'basis triples; Lorentz span rank',ws.rank(),flush=True)
# Reuse gamma declarations from the existing module without importing its side effects.
source=pathlib.Path('fst_check2.py').read_text(encoding='utf-8-sig'); tree=ast.parse(source)
sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]]);sz=np.diag([1,-1])
def kr(*xs):
 a=np.array([[1]],complex)
 for x in xs:a=np.kron(a,x)
 return a
ctx=dict(np=np,kr=kr,s1=sx,s2=sy,s3=sz,I2=np.eye(2))
for node in tree.body:
 if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id in ('g6','g4') for t in node.targets):exec(compile(ast.Module(body=[node],type_ignores=[]),'legacy_gamma_declarations','exec'),ctx)
def exact(m):return s.Matrix(m).applyfunc(lambda a:s.simplify(s.nsimplify(a)))
g6=list(map(exact,ctx['g6']));g4=list(map(exact,ctx['g4']))
def prod(xs,n):
 a=s.eye(n)
 for x in xs:a=a*x
 return a
cp=s.I*prod(g6,8);cm=prod(g4,4)
Gam=[s.kronecker_product(g,s.eye(4)) for g in g6]+[s.kronecker_product(cp,g) for g in g4]
Cp=s.kronecker_product(cp,s.eye(4));Cm=s.kronecker_product(s.eye(8),cm)
# Exact framed basis from framed_observer.py, including its orientation.
def off(i,j):
 m=s.zeros(4);m[i,j]=m[j,i]=1/s.sqrt(2);return m
lap=s.diag(1,s.Rational(1,3),s.Rational(1,3),s.Rational(1,3))
fr=[off(1,2),off(1,3),off(2,3),s.diag(0,1,-1,0)/s.sqrt(2),s.diag(0,1,1,-2)/s.sqrt(6),lap/s.sqrt(s.Rational(4,3)),off(0,1),off(0,2),off(0,3),eta/2]
T=s.Matrix.hstack(*map(vec,fr));wi=s.zeros(4);wi[1,2]=-1;wi[2,1]=1
L=T.inv()*s.Matrix.hstack(*[vec(-(wi.T*h+h*wi)) for h in fr]);L=s.simplify(L)
Lp=L[:6,:6];Lm=L[6:,6:];pp2=(Lp**2*(Lp**2+s.eye(6)))/12;pp1=-(Lp**2*(Lp**2+4*s.eye(6)))/3
Jbase=Lp*(pp2/2+pp1)
def plane(n,i,j):
 q=s.zeros(n);q[i,j]=1;q[j,i]=-1;return q
metric=s.diag(*([1]*6+[-1]*4))
def rho(x):
 a=x*metric;out=s.zeros(32)
 for i in range(10):
  for j in range(10):
   if a[i,j]!=0:out+=a[i,j]*Gam[i]*Gam[j]/4
 return s.simplify(out)
records=[];selected=None
for sp,sm in itertools.product((1,-1),repeat=2):
 jp=Jbase+sp*plane(6,4,5);jm=Lm+sm*plane(4,2,3);jj=s.diag(jp,jm)
 eig=(jj-s.I*s.eye(10)).nullspace()
 annih=s.Matrix.vstack(*[sum((x[a]*Gam[a] for a in range(10)),s.zeros(32)) for x in eig]);ns=annih.nullspace();ell=ns[0]
 secp=next(q for q in (1,-1) if Cp*ell==q*ell);secm=next(q for q in (1,-1) if Cm*ell==q*ell)
 records.append([sp,sm,len(ns),secp,secm])
 if (secp,secm)==(1,-1):selected=(jp,jm,ell)
jp,jm,ell=selected
JP=s.diag(jp,s.zeros(4));JM=s.diag(s.zeros(6),jm)
def weight(op,e):
 out=op*e
 for i,x in enumerate(e):
  if x!=0:return s.simplify(out[i]/(s.I*x))
pweight=weight(rho(JP),ell);rweight=weight(rho(JM)/2,ell)
BL=-JP/pweight;TR=JM/(4*rweight);TL=s.diag(s.zeros(6),Lm)-TR
CC=s.diag(Lp-jp,s.zeros(4));Qem=TL+TR+BL/2
coeff=s.simplify(-pweight-s.Rational(1,2))
assert s.simplify(L-Qem-coeff*BL-CC)==s.zeros(10)
assert rho(CC)*ell==s.zeros(32,1) and rho(Qem)*ell==s.zeros(32,1)
assert TL*TR==TR*TL and rho(TL)*(s.eye(32)-Cm)==s.zeros(32)
spin={name:rho(x) for name,x in [('BL',BL),('TR',TR),('TL',TL),('Q',Qem),('C',CC)]}
# all physical 4 x (2L+2R) spinor weights, identified by simultaneous restriction
P=(s.eye(32)+Cp)/2
weights=[]
for sector in (1,-1):
 inds=[i for i in range(32) if Cp[i,i]==1 and Cm[i,i]==sector]
 # charges commute but need not be diagonal in original gamma basis
 A=spin['BL'].extract(inds,inds)/s.I;Tweak=(spin['TL'] if sector==1 else spin['TR']).extract(inds,inds)/s.I
 for b,evecs_mult,evs in A.eigenvects():
  V=s.Matrix.hstack(*evs);Tc=(V.conjugate().T*V).inv()*V.conjugate().T*Tweak*V
  for tw,mult in Tc.eigenvals().items():weights.append(dict(sector='L' if sector==1 else 'R',BL=str(b),T3=str(tw),Q=str(s.simplify(tw+b/2)),multiplicity=mult))
O.joinpath('core_exact_charges.txt').write_text('\n'.join(f'{k}={v}' for k,v in {'L':L,'Jplus':JP,'Jminus':JM,'BL':BL,'TR':TR,'TL':TL,'Q':Qem,'C':CC,**spin}.items()))
print('K3 helicity choices [sign+,sign-,line dimension,chi+,chi-]',records,flush=True)
print('K3 nu_R rho(Jplus)/i',pweight,'rho(Jminus/2)/i',rweight,'; L = Q +',coeff,'(B-L) + C; exact residual 0',flush=True)
print('K3 spinor charges',json.dumps(weights),flush=True)
# K4: enumerate spacetime Clifford grades (4D Euclidean generators).
def cmul(a,b):
 sign=(-1)**sum((b & ((1<<i)-1)).bit_count() for i in range(4) if (a>>i)&1)
 return a^b,sign
counts={k:0 for k in range(5)};pseudos={k:0 for k in range(5)};grades={k:set() for k in range(5)}
for word in itertools.product(range(5),repeat=4):
 mask=0;sign=1;k=word.count(4)
 for q in word:mask,sg=cmul(mask,15 if q==4 else 1<<q);sign*=sg
 counts[k]+=1;grades[k].add(mask.bit_count());pseudos[k]+=int(mask==15)
assert all(pseudos[k]==0 for k in range(1,5))
print('K4 spacetime grades by number of matter factors',{k:sorted(v) for k,v in grades.items()},'pseudoscalar words',pseudos,flush=True)
result=dict(K1=dict(rank=rank,nullity=20-rank,minor=str(minor),minor_rows=list(rs),minor_cols=list(cs)),K2=dict(triples=checks,span=ws.rank()),K3=dict(helicity=records,Jp_weight=str(pweight),TR_weight=str(rweight),BL_coefficient=str(coeff),weights=weights),K4=dict(wordcounts=counts,pseudos=pseudos,grades={k:sorted(v) for k,v in grades.items()}))
O.joinpath('core_exact_followup.json').write_text(json.dumps(result,indent=2,default=str))
print('K1 K2 K4 PASS; K3 exact convention dictionary saved',flush=True)

