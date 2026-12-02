"""Frozen D1--D4. Exact jet construction, principal symbol, zero-shear limit."""
import sympy as s
import json,pathlib
O=pathlib.Path('../results');r=s.symbols('r',positive=True);t,x,y,z=s.symbols('t x y z');xx=[t,x,y,z]
def off(i,j):
 a=s.zeros(3);a[i,j]=a[j,i]=1/s.sqrt(2);return a
B=[off(0,1),off(0,2),off(1,2),s.diag(1,-1,0)/s.sqrt(2),s.diag(1,1,-2)/s.sqrt(6)]
S0=r*B[4]; dS=[r*B[0],r*B[3],r*B[1],r*B[2]]
# v^j_(,i) = -S_ij and v^j_(,ki) = -(S_ij,k + S_kj,i - S_ki,j).
a=s.zeros(3,4)
for j in range(3):
 for i in range(3):a[j,i+1]=-S0[i,j]
b=[s.zeros(4) for j in range(3)]
for j in range(3):
 for i in range(3):
  b[j][0,i+1]=b[j][i+1,0]=-dS[0][i,j]
  for k in range(3):b[j][k+1,i+1]=-dS[k+1][i,j]-dS[i+1][k,j]+dS[j+1][k,i]
vp=s.Matrix([sum(a[j,mu]*xx[mu] for mu in range(4))+sum(b[j][mu,nu]*xx[mu]*xx[nu]/2 for mu in range(4) for nu in range(4)) for j in range(3)])
# Independent tensor evaluation of sigma_ab and its derivatives at the origin.
# n=(sqrt(1+v.v),v), e_a=(v_a,delta_i a+v_i v_a/(n0+1)).
eta=s.diag(1,-1,-1,-1);n=s.Matrix([1,0,0,0]);e=s.Matrix.vstack(s.zeros(1,3),s.eye(3))
dn=s.Matrix.vstack(s.zeros(1,4),a)
ddn=[s.zeros(4) for alpha in range(4)]
ddn[0]=a.T*a
for j in range(3):ddn[j+1]=b[j]
de=[s.Matrix.vstack(a[:,mu].T,s.zeros(3)) for mu in range(4)]
def sym(m):return (m+m.T)/2
# nabla_mu n_nu = (eta dn)_{nu,mu}; sym gives a lower-index tensor.
N=sym(eta*dn);theta=s.trace(dn)
Sig=e.T*N*e+theta*s.eye(3)/3
Sig=s.simplify(Sig)
der=[]
for mu in range(4):
 dN=sym(eta*s.Matrix(4,4,lambda alpha,nu:ddn[alpha][mu,nu]))
 dtheta=sum(ddn[alpha][mu,alpha] for alpha in range(4))
 der.append(s.simplify(de[mu].T*N*e+e.T*dN*e+e.T*N*de[mu]+dtheta*s.eye(3)/3))
assert Sig==S0 and all(der[mu]==dS[mu] for mu in range(4))
sv=s.Matrix([s.trace(q*Sig) for q in B]);dsv=s.Matrix(5,4,lambda A,mu:s.trace(B[A]*der[mu]))
y0=sv/r;dy=(s.eye(5)-y0*y0.T)*dsv/r
jac=s.simplify(s.Matrix.hstack(y0,dy).det());assert jac==1
# independently perturb v1,11 and recompute the corresponding shear derivative.
p=s.symbols('p'); pert=-s.diag(1,0,0)+s.eye(3)/3
dd=s.Matrix([s.trace(q*pert) for q in B]);dyp=dy.copy();dyp[:,1]+=p*(s.eye(5)-y0*y0.T)*dd/r
jp=s.simplify(s.Matrix.hstack(y0,dyp).det());coeff=s.diff(jp,p)
assert s.simplify(coeff+1/(s.sqrt(2)*r))==0
print('D1 shear residual 0; all four shear-derivative residuals 0; Jacobian',jac,flush=True)
print('D1 derivative dJ/d(v1,11) =',coeff,'; nonzero for r > 0',flush=True)
print('D1 velocity two-jet',list(map(str,vp)),flush=True)
print('D1 CK data: fix v2,v3 to the printed polynomials; v1 and d_x v1 on x=0 from its polynomial. Solve J=1 for d_x^2 v1.',flush=True)
# Scalar constraint principal symbol at the constructed point.
# dy columns are e1,e4,e2,e3; their inverse gives the sphere cofactor C_A^mu.
C=dy.T # at this orientation the four tangent columns are orthonormal, J=1
w=s.symbols('w');k1,k2,k3=s.symbols('k1 k2 k3');xi=s.Matrix([w,k1,k2,k3]);ks=s.Matrix([k1,k2,k3])
M=s.Matrix(5,3,lambda A,j:-sum(B[A][i,j]*ks[i] for i in range(3))/r)
L=s.simplify((C.T*xi).T*M)
block=s.zeros(4)
for j in range(3):block[j,3]=block[3,j]=L[j]
rank=block.subs({w:1,k1:1,k2:2,k3:3,r:1}).rank()
assert rank==2 and L.subs({k1:0,k2:0,k3:0})==s.zeros(1,3)
assert s.simplify(L[0].subs({w:0,k1:1,k2:0,k3:0})-coeff)==0
print('D2 observer symbol L(xi) =',L,flush=True)
print('D2 n/lambda principal block sample rank',rank,'nullity',4-rank,'; pure time symbol 0',flush=True)
# Exact normalization derivative and path dependence.
ss=s.symbols('s1:6',real=True);u=s.Matrix(ss);rr=s.sqrt((u.T*u)[0]);norm=u/rr
Nder=norm.jacobian(ss).subs(dict(zip(ss,[0,0,0,0,r])))
assert Nder==s.diag(1/r,1/r,1/r,1/r,0)
paths=[s.Matrix([r,0,0,0,0])/r,s.Matrix([0,0,0,0,r])/r]
assert paths[0]!=paths[1]
print('D3 regular zero-shear extension FAIL: derivative eigenvalues 1/r (four), 0 (one); two normalized limits differ by sqrt(2)',flush=True)
print('D4 lambda=tau=0 makes every source/observer term zero; g=eta gives Einstein tensor 0; CK supplies J=1 locally, n.n=1 identically.',flush=True)
print('D1 PASS (analytic local existence, not a global solution); D2 INFORMATIVE degeneracy; D3 FAIL as predicted; D4 INFORMATIVE',flush=True)
O.joinpath('shear_dynamics_followup.json').write_text(json.dumps(dict(shear=str(Sig),dShear=list(map(str,der)),velocity_jet=list(map(str,vp)),Jacobian=str(jac),noncharacteristic=str(coeff),principal_symbol=str(L),symbol_sample_rank=rank,normalization_derivative=str(Nder),regularity='FAIL',CK_surface='x1=0 (timelike, not physical Cauchy data)'),indent=2))
O.joinpath('shear_dynamics_jet.txt').write_text('\n'.join(map(str,[a,b,sv,dsv,dy,C,L,block])))
