"""V4: exact first prolongation of the analytic congruence constraint."""
import sympy as s,json,pathlib
O=pathlib.Path('../results');r=s.symbols('r',positive=True);t,x,y,z=s.symbols('t x y z');xx=[t,x,y,z];cs=s.symbols('c0:4')
data=json.loads(O.joinpath('shear_dynamics_followup.json').read_text());loc=dict(r=r,t=t,x=x,y=y,z=z)
v=s.Matrix([s.sympify(q,locals=loc) for q in data['velocity_jet']])
v[0]+=cs[0]*t*x*x/2+cs[1]*x**3/6+cs[2]*x*x*y/2+cs[3]*x*x*z/2
at0={q:0 for q in xx}
def trunc(q,degree):
 pp=s.Poly(s.expand(q),*xx)
 return s.Add(*(co*s.prod(xx[i]**powers[i] for i in range(4)) for powers,co in pp.terms() if sum(powers)<=degree))
n=s.Matrix([1+trunc((v.T*v)[0],3)/2,*list(v)])
e=s.Matrix.vstack(v.T,s.eye(3)+(v*v.T).applyfunc(lambda q:trunc(q,2)/2))
eta=s.diag(1,-1,-1,-1);dn=n.jacobian(xx);N=(eta*dn+(eta*dn).T)/2
sig=(e.T*N*e).applyfunc(lambda q:trunc(q,2))+s.trace(dn)*s.eye(3)/3
sig=sig.applyfunc(lambda q:trunc(q,2))
def off(i,j):
 q=s.zeros(3);q[i,j]=q[j,i]=1/s.sqrt(2);return q
B=[off(0,1),off(0,2),off(1,2),s.diag(1,-1,0)/s.sqrt(2),s.diag(1,1,-2)/s.sqrt(6)]
u=s.Matrix([s.trace(b*sig) for b in B]);u0=u.subs(at0);du=u.jacobian(xx).subs(at0)
A=s.Matrix.hstack(u0,du);assert s.simplify(A.det()/r**5)==1
jgrad=[]
for mu in range(4):
 Adot=s.Matrix.hstack(du[:,mu],u.jacobian(xx).diff(xx[mu]).subs(at0))
 deriv=0
 for col in range(5):
  Ap=A.copy();Ap[:,col]=Adot[:,col];deriv+=Ap.det()
 deriv=deriv/r**5-5*(u0.T*du[:,mu])[0]*A.det()/r**7
 jgrad.append(s.simplify(deriv))
sol=s.solve(jgrad,cs,dict=True)[0]
res=[s.simplify(q.subs(sol)) for q in jgrad];assert res==[0]*4
for mu in range(4):assert s.simplify(s.diff(jgrad[mu],cs[mu])+1/(s.sqrt(2)*r))==0
print('V4 gradient J before continuation',jgrad,flush=True)
print('V4 solved v1,11mu third derivatives',sol,flush=True)
print('V4 continued Jacobian gradient residuals',res,'; all four normal coefficients -1/(sqrt(2) r); PASS',flush=True)
O.joinpath('shear_prolongation_followup.json').write_text(json.dumps(dict(J_gradient=list(map(str,jgrad)),third_derivatives={str(k):str(v) for k,v in sol.items()},residuals=list(map(str,res))),indent=2))
O.joinpath('shear_prolongation_polynomial.txt').write_text(str(v.subs(sol)))
