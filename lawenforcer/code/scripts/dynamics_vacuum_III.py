"""D2--D4: exact full-field Hessians, gauge orbits and constructive vacuum."""
from dynamics_model_III import *
w=s.Integer(3);u=s.Integer(2);v=s.Integer(1);idx=6
H0=w*E(8,idx,idx);phi0=s.diag(u,v);Q=s.eye(8)-E(8,idx,idx)
metric=s.diag(*[inner(p,p)+inner(h,h) for p,h in B]);save_matrix('dynamics_III_kinetic_gram.json',metric)
# At a common zero, a squared-norm term has Hessian 2 times its Jacobian Gram.
def hessian(phi0,H0,with_phi=True):
 w=H0[idx,idx];b=(u*u-v*v)/(w*w);g0=H0*dagger(H0)
 scal=[];perp=[];six=[];align=[];det=[]
 for p,h in B:
  dG=h*dagger(H0)+H0*dagger(h)
  scal.append(s.trace(dG));perp.append(Q*h*Q);six.append(HS(h))
  align.append(dagger(p)*phi0+dagger(phi0)*p-b*partial_c(dG))
  det.append(v*p[0,0]+u*p[1,1])
 normal=2*s.Matrix(scal)*s.Matrix(scal).T
 rank=4*w*w*gram(perp);sextet=2*gram(six)
 alignment=2*gram(align) if with_phi else s.zeros(80)
 determinant=2*s.Matrix([[s.re(a*s.conjugate(b)) for b in det] for a in det]) if with_phi else s.zeros(80)
 return s.simplify(normal+rank+sextet+alignment+determinant),[normal,rank,sextet,alignment,determinant]
HH,terms=hessian(phi0,H0)
for name,m in zip(['radial','rank_penalty','sextet','alignment','determinant'],terms):save_matrix('dynamics_III_hessian_'+name+'.json',m)
assert Vnew(phi0,H0)==0
orbit=s.Matrix.hstack(*[coord(*variation(phi0,H0,g)) for g in GG]);rank=orbit.rank();hrank=HH.rank()
assert rank==12 and hrank==68 and HH*orbit==s.zeros(80,21)
null=HH.nullspace();save_matrix('dynamics_III_joint_hessian.json',HH);save_matrix('dynamics_III_joint_orbit.json',orbit)
dump('dynamics_III_joint_nullspace.json',[list(x) for x in null])
# Positivity follows from all five exact Gram terms, their common kernel and ranks.
K=np.diag([float(x) for x in metric.diagonal()]);hn=np.asarray(HH,float)
inv=np.diag(1/np.sqrt(2*np.diag(K)));mass=inv@hn@inv;ev=np.linalg.eigvalsh(mass)
assert np.sum(ev>1e-8)==68 and np.sum(np.abs(ev)<1e-8)==12 and ev.min()>-1e-10
print('D3 exact joint V=0. D4 joint scalar Hessian positive/zero/negative = 68/12/0; gauge-orbit rank',rank,'Hessian rank',hrank,flush=True)
print('D4 illustrative canonically normalised squared masses: min positive',ev[ev>1e-8].min(),'max',ev.max(),'zero residual',max(abs(ev[:12])),flush=True)
# H-only potential, independent of the electroweak stage.
HHonly=sum(terms[:3],s.zeros(80))[8:,8:];orbitH=s.Matrix.hstack(*[coord(s.zeros(2),variation(s.zeros(2),H0,g)[1])[8:,0] for g in GG])
assert HHonly.rank()==63 and orbitH.rank()==9 and HHonly*orbitH==s.zeros(72,21)
save_matrix('dynamics_III_H_hessian.json',HHonly);save_matrix('dynamics_III_H_orbit.json',orbitH)
print('D4 H-only positive/zero/negative = 63/9/0; gauge orbit9; stabiliser Lie dimension12',flush=True)
# Strict spectral H potential V=2c4 Tr G²-2c2 Tr G, w=3,c4=1,c2=18.
c2=2*w*w;c4=s.Integer(1);G0=H0*dagger(H0)
dGs=[h*dagger(H0)+H0*dagger(h) for h in HB]
strict=s.Matrix(72,72,lambda i,j:s.expand(4*c4*s.trace(dGs[i]*dGs[j])+4*c4*s.trace(G0*(HB[i]*dagger(HB[j])+HB[j]*dagger(HB[i])))-4*c2*inner(HB[i],HB[j])))
sev=strict.eigenvals();inertia=[sum(mult for z,mult in sev.items() if z>0),sum(mult for z,mult in sev.items() if z==0),sum(mult for z,mult in sev.items() if z<0)]
assert inertia==[1,15,56];save_matrix('dynamics_III_strict_H_hessian.json',strict)
print('D2 strict spectral candidate physical success FAIL: H Hessian positive/zero/negative',inertia,'exact coordinate eigenvalues',sev,flush=True)
# All 21 generators, including the expected stabiliser, in exact coordinates.
bl=s.I*s.diag(s.Rational(1,6),s.Rational(1,6),s.Rational(1,6),-s.Rational(1,2));t3=s.I*s.diag(s.Rational(1,2),-s.Rational(1,2))
assert all(zero(x) for x in variation(s.zeros(2),H0,(bl,s.zeros(2),t3)))
assert all(zero(x) for x in variation(phi0,H0,(bl,t3,t3)))
for a in sun(3):
 c=s.diag(a,0);assert all(zero(x) for x in variation(phi0,H0,(c,s.zeros(2),s.zeros(2))))
print('D3 exact stabilisers: H alone SU3 x SU2L x U1Y; joint SU3 x U1Q, Y=T3R+(B-L)/2, Q=T3L+Y',flush=True)
# Independent directional polynomial checks of the assembled Hessian and stationarity.
z=s.symbols('z',real=True);checks=[]
for k in range(12):
 cs=[s.Integer(((7*i+3*k)%7)-3) for i in range(80)] if k==0 else [s.Integer(((i*(k+2)+k)%9)-4) for i in range(80)]
 dp=sum((a*p for a,(p,h) in zip(cs,B)),s.zeros(2));dh=sum((a*h for a,(p,h) in zip(cs,B)),s.zeros(8))
 poly=s.Poly(Vnew(phi0+z*dp,H0+z*dh),z);hv=(s.Matrix(cs).T*HH*s.Matrix(cs))[0]
 assert poly.nth(0)==0 and poly.nth(1)==0 and 2*poly.nth(2)==hv
 checks.append(dict(coefficients=list(poly.all_coeffs()),hessian=hv))
print('D4 independent directional polynomial checks 12/12 exact; all gradients zero',flush=True)
np.savez('../results/dynamics_III_mass_spectrum.npz',kinetic_gram=K,hessian=hn,canonical_mass_squared=mass,eigenvalues=ev)
dump('dynamics_III_vacuum.json',dict(parameters=dict(w=w,u=u,v=v,lambda_H=1,kappa=1,eta=1,rho=1,lambda_d=1),joint_inertia=[68,12,0],H_inertia=[63,9,0],strict_H_inertia=inertia,strict_eigenvalues={str(k):v for k,v in sev.items()},joint_orbit_rank=rank,high_orbit_rank=9,kinetic_convention='Lkin = dx^T G dx; canonical squared masses from (2G)^(-1/2) Hess (2G)^(-1/2)',directional_checks=checks))
print('D2 strict potential fails; D3/D4 constructive effective potential PASS. New coefficients and scales are assumptions.',flush=True)
