"""V5 exact rational counterexample, reconstructed from the saved rational-point model."""
import numpy as np,sympy as s,pathlib,json,ast
O=pathlib.Path('../results');raw=np.load(O/'core_matter_generic_one_family_quark_lepton_split.npz')
def exact(a):
 def q(z):return s.Rational(float(np.real(z))).limit_denominator(100000)+s.I*s.Rational(float(np.imag(z))).limit_denominator(100000)
 out=s.SparseMatrix(np.asarray(a).shape[0],np.asarray(a).shape[1],lambda i,j:q(a[i,j]))
 assert np.max(np.abs(np.array(out,dtype=complex)-a))<1e-13
 return out
D=exact(raw['D']);C=exact(raw['C']);Zsaved=exact(raw['Z']);Zmsaved=list(map(exact,raw['Zmu']));gam=list(map(exact,raw['gam']))
sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]]);sz=np.diag([1,-1])
def kr(*ms):
 q=np.array([[1]],complex)
 for m in ms:q=np.kron(q,m)
 return q
ctx=dict(np=np,kr=kr,s1=sx,s2=sy,s3=sz,I2=np.eye(2))
for node in ast.parse(pathlib.Path('fst_check2.py').read_text(encoding='utf-8-sig')).body:
 if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id in ('g6','g4') for t in node.targets):exec(compile(ast.Module(body=[node],type_ignores=[]),'legacy_gamma_declarations','exec'),ctx)
g6=list(map(exact,ctx['g6']));g4=list(map(exact,ctx['g4']))
def prod(xs,n):
 q=s.eye(n)
 for m in xs:q=q*m
 return q
cp=s.I*prod(g6,8);cm=prod(g4,4);Cp=s.kronecker_product(cp,s.eye(4));Cm=s.kronecker_product(s.eye(8),cm);chi=Cp*Cm
Gp=[s.I*q for q in g4]+[prod(g4,4)];Gm=[g6[0]*g6[a] for a in range(1,6)]
y=s.Matrix([1,2,1,1,3])/4;yp=s.Matrix([1,2,0,2,0])/3
Pp=(s.eye(32)+Cp)/2;Pm=(s.eye(32)-Cp)/2
def slash(gs,ys):return sum((g*q for g,q in zip(gs,ys)),s.zeros(gs[0].rows))
def jc(m):return C*m.conjugate()*C.inv()
E=Pp*s.kronecker_product(s.eye(8),(s.eye(4)+slash(Gp,y))/2)+Pm*s.kronecker_product((s.eye(8)-s.I*slash(Gm,yp))/2,s.eye(4))
Z=s.SparseMatrix(2*E*jc(E)-s.eye(32)).applyfunc(s.expand);assert (Z-Zsaved).applyfunc(s.simplify)==s.zeros(32);print('V5 Z reconstruction residual 0',flush=True);assert (Z*Z-s.eye(32)).applyfunc(s.simplify)==s.zeros(32);print('V5 involution residual 0',flush=True)
Pyp=s.eye(5)-yp*yp.T;dyps=[Pyp[:,i] for i in (0,2,3,4)];Zmu=[]
for dy in dyps:
 dE=Pm*s.kronecker_product(-s.I*slash(Gm,dy)/2,s.eye(4));Zmu.append(s.SparseMatrix(2*(dE*jc(E)+E*jc(dE))).applyfunc(s.expand))
assert all((a-b).applyfunc(s.simplify)==s.zeros(32) for a,b in zip(Zmu,Zmsaved))
assert jc(D)==D and chi*D+D*chi==s.zeros(32) and Cm*D.conjugate().T*Cm==D
K=s.SparseMatrix(D*Z-Z*D).applyfunc(s.expand)
def cmul(a,b):return a^b,(-1)**sum((b&((1<<i)-1)).bit_count() for i in range(4) if (a>>i)&1)
inputs=[(1<<mu,0,Zmu[mu]) for mu in range(4)]+[(15,1,K)]
co={(0,0):s.SparseMatrix(s.eye(32))}
for stage in range(4):
 nxt={}
 for (mask,k),mat in co.items():
  for m,j,A in inputs:
   if k+j>1:continue
   dest,sign=cmul(mask,m);key=(dest,k+j)
   val=(sign*mat*A).applyfunc(s.expand)
   nxt[key]=nxt.get(key,s.SparseMatrix(32,32,{}))+val
 co={key:value.applyfunc(s.expand) for key,value in nxt.items()}
 print('V5 exact product stage',stage+1,'Clifford/order blocks',len(co),flush=True)
coeff={mask:s.simplify(s.trace(Z*mat)/(24*32)) for (mask,k),mat in co.items() if k==1}
coeff={mask:q for mask,q in coeff.items() if q!=0}
T=s.zeros(4)
for mask,q in coeff.items():T+=q*prod([gam[i] for i in range(4) if (mask>>i)&1],4)
assert max(abs(q) for q in T)==s.Rational(1,18)
print('V5 exact nonzero first-order Clifford coefficients (bitmask)',coeff,flush=True)
print('V5 first-order spacetime matrix',T,'; max absolute entry 1/18; PASS',flush=True)
print('V5 exact constraints J-real, odd, Krein-selfadjoint, Z^2=1, dZ reconstructed: all residuals 0.',flush=True)
O.joinpath('core_matter_exact_counterexample.json').write_text(json.dumps(dict(coefficients={str(k):str(v) for k,v in coeff.items()},matrix=str(T),max_entry='1/18',properties='exact residuals 0'),indent=2))
O.joinpath('core_matter_exact_counterexample_matrices.txt').write_text('\n'.join(f'{name}={value}' for name,value in dict(D=D,C=C,Z=Z,Zmu=Zmu,K=K,y=y,yp=yp,dyps=dyps).items()))



