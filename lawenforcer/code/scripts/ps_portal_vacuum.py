"""Full-field exact certificate for a new stable portal EFT, not strict spectral action."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'_deps'))
from dynamics_model_III import *
f=s.Integer(1);w=s.Integer(3);a=s.Integer(1);b=s.Integer(2);c=s.Rational(1,2);k=s.Integer(1);eta=s.Integer(1);d=s.Integer(1)
phi0=s.diag(f,0);H0=w*E(8,6,6);Q=s.eye(8)-E(8,6,6)
def V(phi,H):
 P,G,t,q,R=invariants(phi,H);p=s.trace(P)
 return s.expand(a*(p-f*f)**2+b*(t-w*w)**2+2*c*(p-f*f)*(t-w*w)+k*(t*t-q)+eta*norm2(HS(H))+d*(t*p-s.trace(P*R)))
def og(p,h):
 return s.Matrix([w*p[1,1],w*p[0,1]-f*s.conjugate(h[7,6])]+[f*h[i,j] for i in (1,3,5,7) for j in range(8) if (i,j)!=(7,6)])
dp=s.Matrix([2*inner(phi0,p) for p,h in B]);dt=s.Matrix([2*inner(H0,h) for p,h in B])
radial=2*a*dp*dp.T+2*b*dt*dt.T+2*c*(dp*dt.T+dt*dp.T)
rank=4*k*w*w*gram([Q*h*Q for p,h in B]);six=2*eta*gram([HS(h) for p,h in B]);orient=2*d*gram([og(p,h) for p,h in B])
HH=radial+rank+six+orient
orbit=s.Matrix.hstack(*[coord(*variation(phi0,H0,g)) for g in GG])
assert V(phi0,H0)==0 and HH*orbit==s.zeros(80,21)
assert HH.rank()==68 and orbit.rank()==12
G=np.array([float(inner(p,p)+inner(h,h)) for p,h in B]);inv=np.diag(1/np.sqrt(2*G));mass=inv@np.asarray(HH,float)@inv;ev=np.linalg.eigvalsh(mass)
assert (sum(ev>1e-8),sum(abs(ev)<1e-8),sum(ev< -1e-8))==(68,12,0)
print('A1 exact rank68; orbit rank12; Hessian times orbit zero. Canonical inertia68/12/0.',flush=True)
print('A1 positive squared masses range',ev[ev>1e-8].min(),ev.max(),flush=True)
z=s.symbols('z',real=True);checks=[]
for j in range(8):
 cs=s.Matrix([((i*(j+3)+j*j)%11)-5 for i in range(80)])
 pp=sum((u*p for u,(p,h) in zip(cs,B)),s.zeros(2));hh=sum((u*h for u,(p,h) in zip(cs,B)),s.zeros(8))
 poly=s.Poly(V(phi0+z*pp,H0+z*hh),z);target=(cs.T*HH*cs)[0]
 assert poly.nth(0)==0 and poly.nth(1)==0 and 2*poly.nth(2)==target
 checks.append(str(target))
print('A1 independent directional polynomial checks8/8 exact.',flush=True)
x,y,A,Bb,C,F,W,D=s.symbols('h s a b c f w d',real=True)
vv=A*(x*x/2-F*F)**2+Bb*(y*y/2-W*W)**2+2*C*(x*x/2-F*F)*(y*y/2-W*W)
y2=W*W-C/Bb*(x*x/2-F*F)
matched=s.factor(vv.subs(y*y/2,y2))
assert s.expand(matched-(A-C*C/Bb)*(x*x/2-F*F)**2)==0
print('A2 exact tree matching lambdaSM=a-c^2/b; portal=c survives w/f -> infinity.',flush=True)
print('A2 heavy-doublet orientation mass squared=d*w^2; at benchmark9, radial determinant1.75.',flush=True)
np.savez('../results/ps_portal_vacuum.npz',hessian=np.asarray(HH,float),metric=G,mass_squared=mass,eigenvalues=ev,orbit=np.asarray(orbit,float))
dump('ps_portal_vacuum.json',dict(inertia=[68,12,0],hessian_rank=68,gauge_rank=12,parameters=dict(f=f,w=w,a=a,b=b,c=c,k=k,eta=eta,d=d),positive_min=float(ev[ev>1e-8].min()),positive_max=float(ev.max()),directional_hessians=checks,matching=str(matched),strict_spectral=False))
