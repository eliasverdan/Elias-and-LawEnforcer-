#!/usr/bin/env python3
"""Full hybrid two-point algebra and common-projection diagnostics.

Finite numerical values are not a certified continuum matched residue.
"""
from __future__ import annotations
import hashlib,importlib.util,json,math,sys,time
from fractions import Fraction
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
PFX='FULL_HYBRID_RESIDUE_2026-09-07'

def load(name,filename):
 s=importlib.util.spec_from_file_location(name,HERE/filename)
 m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m

prior=load('full_hybrid_prior','INTERACTING_DOMAIN_RESIDUE_2026-09-07.py')

def e1(x):
 """Real E1, power series for x<=1 and Lentz continued fraction otherwise."""
 x=np.asarray(x,float);out=np.empty_like(x);small=x<=1
 z=x[small];term=-z.copy();s=term.copy()
 for k in range(2,80):
  term*=(-z)/k;add=term/k;s+=add
  if not len(add) or np.max(abs(add))<1e-17:break
 out[small]=-0.57721566490153286061-np.log(z)-s
 z=x[~small];b=z+1.;c=np.full_like(z,1e300);d=1/b;h=d.copy()
 for k in range(1,300):
  a=-float(k*k);b+=2.;d=1/(a*d+b);c=b+a/c;delta=c*d;h*=delta
  if not len(delta) or np.max(abs(delta-1))<2e-15:break
 out[~small]=h*np.exp(-z)
 return out

def invsqrt(m):
 l,u=np.linalg.eigh(m);return (u/np.sqrt(l))@u.T

def reference_projection(ns,nl,theta_ref=math.pi/2):
 """Conforming A0 FEM; paired first-order projection in one fixed Hilbert space.

 Two-point Gaussian element integration is exact for the linear basis and
 constant connection. No theta-dependent FE frame is differentiated.
 """
 ad=prior.old.mesh(3).adM
 dims=[7,11];counts=[ns,nl];lengths=[.25,1.]
 densities=[np.diag(prior.arr['density_s']),np.eye(11)]
 offsets=[0,7*(ns+1)];size=offsets[1]+11*(nl+1)
 M=np.zeros((size,size));K=np.zeros_like(M);W=np.zeros_like(M)
 for edge in range(2):
  n=counts[edge];d=dims[edge];h=lengths[edge]/n;rho=densities[edge]
  T=np.zeros((d,d)) if edge==0 else ad
  for el in range(n):
   ix=list(range(offsets[edge]+el*d,offsets[edge]+(el+2)*d))
   mm=h/6*np.block([[2*rho,rho],[rho,2*rho]])
   kk=np.zeros((2*d,2*d));ww=kk.copy()
   for t in [.5-.5/math.sqrt(3),.5+.5/math.sqrt(3)]:
    shape=np.column_stack([(1-t)*np.eye(d),t*np.eye(d)])
    deriv=np.column_stack([-np.eye(d)/h,np.eye(d)/h])+theta_ref*T@shape
    kk+=h/2*deriv.T@rho@deriv
    ww+=h/2*deriv.T@rho@T@shape
   M[np.ix_(ix,ix)]+=mm;K[np.ix_(ix,ix)]+=kk;W[np.ix_(ix,ix)]+=ww
 boundary=np.zeros((14,size));boundary[:7,:7]=np.eye(7)
 long_allowed=list(range(6))+[10]
 boundary[7:,np.array(long_allowed)+offsets[1]]=np.eye(7)
 K+=boundary.T@prior.B@boundary
 forbidden=[offsets[1]+el*11+a for el in [0,nl] for a in range(6,10)]
 selected=np.array([a for a in range(size) if a not in forbidden])
 M=M[np.ix_(selected,selected)];K=K[np.ix_(selected,selected)];W=W[np.ix_(selected,selected)]
 root=invsqrt(M);values,vec=np.linalg.eigh(root@K@root)
 positive=values>1e-8;u=root@vec[:,positive];m=np.sqrt(values[positive])
 V=(u.T@W@u)/m[:,None]
 return dict(d=np.diag(m),V=V,ns=ns,nl=nl,theta_ref=theta_ref,
  reference_eigenvalues=values,reference_zero_modes=int((~positive).sum()),
  V_norm=float(np.linalg.norm(V,2)),Kcross_symmetry=float(np.linalg.norm(W-W.T)))

def heat_residue(d,V,tau,order=48):
 """Exact finite-mode proper-time formula, evaluated by finite x quadrature."""
 left,m,right=np.linalg.svd(d,full_matrices=False);right=right.T
 v=left.T@V@right;lam=m*m
 p0=m[:,None]*v+v.T*m[None,:]
 p1=v*m[None,:]+m[:,None]*v.T
 nodes,weights=np.polynomial.legendre.leggauss(order)
 scalar0=scalar1=spin=correction=0.
 for x,w in zip((nodes+1)/2,weights/2):
  denom=x*lam[:,None]+(1-x)*lam[None,:]
  f=x*(1-x)*np.exp(-tau*denom)/denom
  ee=e1(tau*denom)
  scalar0+=w*np.sum(p0*p0*f)/(32*math.pi**2)
  scalar1+=w*np.sum(p1*p1*f)/(32*math.pi**2)
  spin+=-4*w*np.sum(v*v*ee)/(16*math.pi**2)
  correction+=-w*np.sum(v*v*(5-2*x)*ee)/(16*math.pi**2)
 direct=2*scalar0+scalar1+spin;reduced=3*scalar0+correction
 return dict(full=float(direct),reduced=float(reduced),three_scalar=float(3*scalar0),
  scalar0=float(scalar0),scalar1=float(scalar1),spin=float(spin),
  reduction_defect=float(abs(direct-reduced)),minimum_mass_squared=float(lam.min()))

def finite_checks():
 rng=np.random.default_rng(709071);d=np.diag([.7,1.2,2.1,3.]);V=.2*rng.normal(size=(4,4))
 a0=d.T@d;a1=d@d.T;q=.8;r0=np.linalg.inv(a0+q*q*np.eye(4));r1=np.linalg.inv(a1+q*q*np.eye(4))
 resolvent=float(np.linalg.norm(r1-(np.eye(4)-d@r0@d.T)/(q*q)))
 result=heat_residue(d,V,.2,96)
 # Momentum mixing produces a second-order log coefficient -4 Tr(R1 V R0 Vt).
 h0=np.block([[a0+q*q*np.eye(4),np.zeros((4,4))],[np.zeros((4,4)),a1+q*q*np.eye(4)]])
 vertex=np.block([[np.zeros((4,4)),2*V.T],[2*V,np.zeros((4,4))]])
 g=np.linalg.inv(h0)
 coefficient=-.25*np.trace(g@vertex@g@vertex)
 expected=-2*np.trace(r1@V@r0@V.T)
 return dict(resolvent_identity_defect=resolvent,paired_reduction_defect=result['reduction_defect'],
  spin_mixing_coefficient_defect=float(abs(coefficient-expected)),
  omitted_spin_vertex_change=float(abs(result['spin'])),
  replacing_full_by_three_scalars_change=float(abs(result['full']-result['three_scalar'])),
  E1_at_one=float(e1(np.array([1.]))[0]))

def jm(a,b):return [sum(a[i]@b[n-i] for i in range(n+1)) for n in range(3)]
def ji(a):
 g=np.linalg.inv(a[0]);h=g@a[1]
 return [g,-h@g,h@h@g-g@a[2]@g]
def js(a,b):return [sum(a[i]*b[n-i] for i in range(n+1)) for n in range(3)]
def ej(p,length):
 length=np.asarray(length);f=np.exp(-p*length)
 return [f,-length*f/(2*p),(length/(8*p**3)+length**2/(8*p*p))*f]

def continuum_data(p,theta,partner=False):
 """Exact long-edge Green data, including the short cap and boundary metric."""
 eye14=np.eye(14);eye7=np.eye(7);eye11=np.eye(11)
 rho=np.concatenate([prior.arr['density_s'],prior.arr['density_l']])[prior.slots]
 S=prior.B/np.sqrt(rho[:,None]*rho[None,:])
 qj=[p,1/(2*p),-1/(8*p**3)]
 inv=ji([p*eye14+S,qj[1]*eye14,qj[2]*eye14])
 raw=[2*sum(qj[i]*inv[n-i] for i in range(n+1)) for n in range(3)]
 rj=[prior.R@a@prior.R.T for a in raw];rj[0]-=np.eye(18)
 rss=[a[:7,:7] for a in rj];rsl=[a[:7,7:] for a in rj]
 rls=[a[7:,:7] for a in rj];rll=[a[7:,7:] for a in rj]
 cap=ej(p,.5);a=[sum(rss[i]*cap[n-i] for i in range(n+1)) for n in range(3)]
 den=[-z for z in a];den[0]+=eye7
 loop=jm(jm(rls,[x*eye7 for x in cap]),ji(den))
 correction=jm(loop,rsl);left=[rll[n]+correction[n] for n in range(3)]
 T=prior.old.mesh(3).adM;U=prior.old.gp.matrix_exp(theta*T)
 far0=np.diag([1.]*6+[-1.]*4+[1.]);far=U@far0@U.T
 if partner:left=[-x for x in left];far=-far
 travel=ej(p,1.);size=22
 H=[np.zeros((size,size)) for _ in range(3)];H[0]=np.eye(size)
 for n in range(3):
  H[n][:11,11:]=-sum(travel[i]*left[n-i] for i in range(n+1))
  H[n][11:,:11]=-travel[n]*far
 return dict(p=p,left=left,far=far,inverse=ji(H),T=T)

def continuum_kernel(data,y,z,derivative=False):
 """Bulk resolvent jets in r=p² at paired positions y,z on the long edge."""
 p=data['p'];y=np.asarray(y);z=np.asarray(z);num=len(y);ident=np.eye(11)
 pref=[1/(2*p),-1/(4*p**3),3/(16*p**5)]
 ez=ej(p,z);ezr=ej(p,1-z)
 rhs=[]
 for n in range(3):
  l=sum(ez[i][:,None,None]*data['left'][n-i][None,:,:] for i in range(n+1))
  r=ezr[n][:,None,None]*data['far'][None,:,:]
  rhs.append(np.concatenate([l,r],axis=1))
 rhs=[sum(pref[i]*rhs[n-i] for i in range(n+1)) for n in range(3)]
 coeff=[sum(np.einsum('ab,nbc->nac',data['inverse'][i],rhs[n-i]) for i in range(n+1)) for n in range(3)]
 ey=ej(p,y);eyr=ej(p,1-y);free=ej(p,abs(y-z))
 if derivative:
  qj=[p,1/(2*p),-1/(8*p**3)]
  ey=[-a for a in js(qj,ey)];eyr=js(qj,eyr)
  free=[.5*np.sign(z-y)*x for x in free]
 else:free=js(pref,free)
 return [free[n][:,None,None]*ident+sum(ey[i][:,None,None]*coeff[n-i][:,:11,:]+eyr[i][:,None,None]*coeff[n-i][:,11:,:] for i in range(n+1)) for n in range(3)]

def continuum_integrand(p,theta,order=12):
 """Exact operator formula with finite spatial quadrature, not a FEM spectrum."""
 x,w=np.polynomial.legendre.leggauss(order);x=(x+1)/2;w=w/2
 u,v=np.meshgrid(x,x,indexing='ij');wu,wv=np.meshgrid(w,w,indexing='ij')
 y=np.concatenate([u.ravel(),(u*v).ravel()]);z=np.concatenate([(u*v).ravel(),u.ravel()])
 weight=np.tile((wu*wv*u).ravel(),2)
 zero=continuum_data(p,theta);one=continuum_data(p,theta,True);T=zero['T']
 G0=continuum_kernel(zero,y,z);G1=continuum_kernel(one,y,z)
 G0swap=continuum_kernel(zero,z,y)
 D0=continuum_kernel(zero,y,z,True);Dswap=continuum_kernel(zero,z,y,True)
 A=[-2*np.einsum('ab,nbc->nac',T,a) for a in D0]
 Aswap=[-2*np.einsum('ab,nbc->nac',T,a) for a in Dswap]
 tr=lambda a,b:float(np.sum(weight*np.einsum('nab,nba->n',a,b)))
 scalar=-.5*tr(A[0],Aswap[1])-.5*p*p*tr(A[0],Aswap[2])
 def pair(a,b):return tr(np.einsum('nab,bc->nac',a,T),-np.einsum('nab,bc->nac',b,T))
 t11=pair(G1[0],G0swap[0]);t12=-pair(G1[0],G0swap[1]);t21=-pair(G1[1],G0swap[0])
 diag0=continuum_kernel(zero,x,x);diag1=continuum_kernel(one,x,x)
 W=-T@T
 U0=[float(np.sum(w*np.einsum('ab,nba->n',W,g))) for g in diag0]
 U1=[float(np.sum(w*np.einsum('ab,nba->n',W,g))) for g in diag1]
 corr=.5*(-U1[1]+U0[1]-p*p*(U1[2]-U0[2]+t12-t21))-4*t11
 return dict(full=3*scalar+corr,scalar=scalar,correction=corr)

def phi(m,a):
 if abs(a)<1:
  term=1.;out=term/(m+1)
  for k in range(1,80):
   term*=a/k;add=term/(m+k+1);out+=add
   if abs(add)<1e-17*max(1,abs(out)):break
  return out
 v=math.expm1(a)/a;ea=math.exp(a)
 for k in range(1,m+1):v=ea/a-k*v/a
 return v

def triangle_moment(m,n,a,b):
 if abs(b)<1e-12:return phi(m+n+1,a)/(n+1)
 if n==0:return (phi(m,a+b)-phi(m,a))/b
 if n==1:return (b*phi(m+1,a+b)-phi(m,a+b)+phi(m,a))/(b*b)
 if n==2:return (b*b*phi(m+2,a+b)-2*b*phi(m+1,a+b)+2*phi(m,a+b)-2*phi(m,a))/(b**3)
 raise ValueError('Only degree two is needed')

def poly_h(a,sy,sz,c):
 out={}
 for (m,n),v in a.items():
  for dm,dn,fac in [(1,0,sy),(0,1,sz),(0,0,-c)]:
   key=(m+dm,n+dn);out[key]=out.get(key,0)+fac*v
 return out

def poly_add(*args):
 out={}
 for a in args:
  for k,v in a.items():out[k]=out.get(k,0)+v
 return out

def kernel_terms(data,swap=False,derivative=False,left_operator=None):
 p=data['p'];ident=np.eye(11);z=np.zeros((22,22))
 diag=[]
 for n in range(3):
  x=z.copy();x[:11,:11]=data['left'][n]
  if n==0:x[11:,11:]=data['far']
  diag.append(x)
 M=jm(data['inverse'],diag);pref=[1/(2*p),-1/(4*p**3),3/(16*p**5)]
 M=[sum(pref[i]*M[n-i] for i in range(n+1)) for n in range(3)]
 raw=[(-1,1,0,-1 if not swap else 1,[v*ident for v in pref])]
 for a in range(2):
  for b in range(2):
   sa=1 if a else -1;sb=1 if b else -1
   raw.append((sb if swap else sa,sa if swap else sb,a+b,sa,[v[a*11:(a+1)*11,b*11:(b+1)*11] for v in M]))
 out=[];qjet=[p,1/(2*p),-1/(8*p**3)]
 for sy,sz,c,first,aa in raw:
  if derivative:aa=[first*sum(qjet[i]*aa[n-i] for i in range(n+1)) for n in range(3)]
  if left_operator is not None:aa=[left_operator@v for v in aa]
  p0={(0,0):aa[0]};h0=poly_h(p0,sy,sz,c);hh0=poly_h(h0,sy,sz,c)
  p1=poly_add({(0,0):aa[1]},{k:qjet[1]*v for k,v in h0.items()})
  p2=poly_add({(0,0):aa[2]},
   {k:qjet[1]*v for k,v in poly_h({(0,0):aa[1]},sy,sz,c).items()},
   {k:qjet[2]*v for k,v in h0.items()}, {k:.5*qjet[1]**2*v for k,v in hh0.items()})
  out.append((sy,sz,c,[p0,p1,p2]))
 return out

def integrated_terms(p,aa,ia,bb,ib,right_a=None,right_b=None):
 out=0.
 for sy,sz,c,pa in aa:
  for ty,tz,d,pb in bb:
   fac=math.exp(-p*(c+d));a=p*(sy+ty);b=p*(sz+tz)
   for (m,n),A in pa[ia].items():
    if right_a is not None:A=A@right_a
    for (r,s),B in pb[ib].items():
     if right_b is not None:B=B@right_b
     out+=fac*triangle_moment(m+r,n+s,a,b)*float(np.einsum('ab,ba->',A,B))
 return out

def continuum_integrand_analytic(p,theta):
 zero=continuum_data(p,theta);one=continuum_data(p,theta,True);T=zero['T'];W=-T@T
 g0=[kernel_terms(zero,s) for s in [False,True]]
 g1=[kernel_terms(one,s) for s in [False,True]]
 d0=[kernel_terms(zero,s,True,-2*T) for s in [False,True]]
 scalar=t11=t12=t21=0.
 for s in range(2):
  scalar+=-.5*integrated_terms(p,d0[s],0,d0[1-s],1)-.5*p*p*integrated_terms(p,d0[s],0,d0[1-s],2)
  t11+=integrated_terms(p,g1[s],0,g0[1-s],0,T,-T)
  t12-=integrated_terms(p,g1[s],0,g0[1-s],1,T,-T)
  t21-=integrated_terms(p,g1[s],1,g0[1-s],0,T,-T)
 def diag_terms(terms):
  out=np.zeros(3)
  for sy,sz,c,polys in terms:
   for k,poly in enumerate(polys):
    for (m,n),A in poly.items():out[k]+=math.exp(-p*c)*phi(m+n,p*(sy+sz))*float(np.einsum('ab,ba->',W,A))
  return out
 U0=diag_terms(g0[0]);U1=diag_terms(g1[0])
 corr=.5*(-U1[1]+U0[1]-p*p*(U1[2]-U0[2]+t12-t21))-4*t11
 return dict(full=3*scalar+corr,scalar=scalar,correction=corr)

def explicit_uv_tail(Q,ell_min=.25):
 if Q<8/ell_min:raise ValueError('Q below the proved absolute-walk geometric-series range')
 D=11.;h=6.;c=1/(1-h*math.exp(-3.));a=.75
 A=4*D*D*h*c;B=8*D*D*(h+1)**2*c*c
 return math.exp(-a*Q)/(8*math.pi**2)*((13*A/2)/a+(63*B/4)*(Q/a+1/a**2))

def explicit_ir_tail(epsilon,sigma=.9):
 delta=(8/sigma+3/math.sqrt(2))**-2
 H=36/delta+12.75/math.sqrt(delta)
 return 19*H*epsilon**4/(16*math.pi**2*delta)

def momentum_quadrature_bound(a,b,order,sigma=.9):
 delta=(8/sigma+3/math.sqrt(2))**-2;c=(a+b)/2;hh=c*c+delta
 if 1.25*(b-a)>.999999*math.sqrt(hh):raise ValueError('Bernstein ellipse leaves the proved half-gap disc')
 Hc=36/(2*c*c+delta)+12.75/math.sqrt(2*c*c+delta)
 M=8416*(1.5**3)/(8*math.pi**2)*Hc*math.sqrt(hh)
 return 8*(b-a)*M*4.**(-order)

def analytic_band_diagnostic(order=24):
 delta=(8/.9+3/math.sqrt(2))**-2
 panels=[]
 def divide(a,b):
  c=(a+b)/2
  if 1.25*(b-a)>.999999*math.sqrt(c*c+delta):divide(a,c);divide(c,b)
  else:panels.append((a,b))
 breaks=[.001,.01,.05,.15,.4,1.,2.,4.,8.,12.,20.,30.,40.]
 for a,b in zip(breaks[:-1],breaks[1:]):divide(a,b)
 x,w=np.polynomial.legendre.leggauss(order);total=0.
 for a,b in panels:
  for node,weight in zip(x,w):
   p=(a+b)/2+(b-a)*node/2
   at=continuum_integrand_analytic(p,1.2);ref=continuum_integrand_analytic(p,math.pi/2)
   total+=(b-a)*weight/2*p**3/(8*math.pi**2)*(at['full']-ref['full'])
 return dict(order=order,panels=panels,relative_full=float(total),reference_matched_display=float(2+total),
  analytic_exact_node_quadrature_bound=sum(momentum_quadrature_bound(a,b,order) for a,b in panels),
  proved_IR_omission_bound=explicit_ir_tail(.001),proved_UV_omission_bound=explicit_uv_tail(40.),
  arithmetic_status='floating nodes/weights and matrix arithmetic have not been enclosed by directed intervals; analytic quadrature error does not bound that rounding error')

def continuum_diagnostic(spatial_order=12,momentum_order=8):
 nodes,weights=np.polynomial.legendre.leggauss(momentum_order)
 breaks=[.001,.01,.05,.15,.4,1.,2.,4.,8.,12.,20.,30.,40.]
 total=scalar=0.
 for a,b in zip(breaks[:-1],breaks[1:]):
  for x,w in zip(nodes,weights):
   q=(a+b)/2+(b-a)*x/2;fac=(b-a)*w/2*q**3/(8*math.pi**2)
   at=continuum_integrand(q,1.2,spatial_order);ref=continuum_integrand(q,math.pi/2,spatial_order)
   total+=fac*(at['full']-ref['full']);scalar+=fac*3*(at['scalar']-ref['scalar'])
 return dict(spatial_order=spatial_order,momentum_order=momentum_order,theta=1.2,theta_ref=math.pi/2,
  short_length_over_L=.25,long_length_over_L=1.,IR_cut=.001,UV_cut=40.,
  relative_full=float(total),relative_three_scalar=float(scalar),reference_matched_display=float(2+total),
  proved_IR_omission_bound=explicit_ir_tail(.001),proved_UV_omission_bound=explicit_uv_tail(40),
  finite_band_status='ordinary floating Gaussian quadrature; no rigorous finite-band quadrature enclosure yet')

def main():
 started=time.perf_counter()
 checks=[]
 def check(n,p,e):checks.append(dict(name=n,passed=bool(p),evidence=e))
 f=finite_checks()
 for key in ['resolvent_identity_defect','paired_reduction_defect','spin_mixing_coefficient_defect']:
  check(key,f[key]<1e-11,f[key])
 check('missing spin vertex is detected',f['omitted_spin_vertex_change']>1e-4,f['omitted_spin_vertex_change'])
 check('three scalar shortcut is detected',f['replacing_full_by_three_scalars_change']>1e-4,f['replacing_full_by_three_scalars_change'])
 check('E1 normalization',abs(f['E1_at_one']-.21938393439552027368)<1e-14,f['E1_at_one'])
 rows=[]
 for ns,nl in [(2,4),(3,8),(4,12)]:
  proj=reference_projection(ns,nl);d=proj['d'];v=proj['V'];theta=1.2;dt=d+(theta-proj['theta_ref'])*v
  check('reference projection '+str((ns,nl)),proj['reference_zero_modes']==1 and proj['V_norm']<=1+1e-10 and proj['Kcross_symmetry']<1e-10,
   {k:proj[k] for k in ['reference_zero_modes','V_norm','Kcross_symmetry']})
  for cutoff in [1.,2.,4.]:
   base=heat_residue(d,v,cutoff**-2,48);at=heat_residue(dt,v,cutoff**-2,48)
   row=dict(ns=ns,nl=nl,active_dimension=len(d),theta=theta,theta_ref=proj['theta_ref'],cutoff_times_L=cutoff,
    relative_full=at['full']-base['full'],relative_three_scalar=at['three_scalar']-base['three_scalar'],
    reference_matched_display=2+at['full']-base['full'],minimum_mass_squared=at['minimum_mass_squared'],
    reduction_defect=max(at['reduction_defect'],base['reduction_defect']))
   rows.append(row)
  # Quadrature refinement has a separate numerical status, not an interval proof.
  hi=heat_residue(dt,v,.25,96);lo=heat_residue(dt,v,.25,48)
  check('quadrature comparison '+str((ns,nl)),abs(hi['full']-lo['full'])<1e-7,float(abs(hi['full']-lo['full'])))
 for p in [.05,.5,2.,10.]:
  analytic=continuum_integrand_analytic(p,1.2);gauss=continuum_integrand(p,1.2,20)
  defect=max(abs(analytic[k]-gauss[k]) for k in analytic)
  check('independent continuum spatial integral '+str(p),defect<1e-8,defect)
 rho=np.concatenate([prior.arr['density_s'],prior.arr['density_l']])[prior.slots]
 S=prior.B/np.sqrt(rho[:,None]*rho[None,:]);ev,u=np.linalg.eigh(S);active=ev>1e-8
 Sinv=(u[:,active]/ev[active])@u[:,active].T;Pker=u[:,~active]@u[:,~active].T
 defects=[]
 for p in [.3,2.,5.+.4j]:
  R0=np.linalg.solve((p*np.eye(14)+S).T,(p*np.eye(14)-S).T).T
  R1=(p*np.eye(14)-p*p*Sinv)@np.linalg.inv(p*np.eye(14)+p*p*Sinv)-2*Pker
  defects.append(float(np.linalg.norm(R1+R0)))
 check('dynamic Goldstone Robin reflection',max(defects)<1e-10,defects)
 lower=Fraction(6,5)-Fraction(6,5)**3/6
 check('exact rational gap-angle lower bound',lower>Fraction(9,10),str(lower))
 out=dict(status='PASS_WITH_SCOPE' if all(x['passed'] for x in checks) else 'FAIL',
  theorem_scope='Full hybrid gauge-block relative residue on the fixed-length commuting Wilson ray; generic gapped arc and fixed positive Card coefficients.',
  checks=checks,passed=sum(x['passed'] for x in checks),total=len(checks),finite_algebra=f,finite_projection_diagnostics=rows,
  numerical_scope='Common paired Galerkin projection at fixed theta_ref and proper-time cutoff; no certified continuum or cutoff-removal numerical error.',
  normalization='The displayed 2+relative gauge correction is an explicitly imposed reference match in the gauge-only diagnostic, not a programme pole prediction.',
  explicit_bounds=dict(radial_UV_at_40=explicit_uv_tail(40),radial_UV_at_64=explicit_uv_tail(64),IR_at_point001=explicit_ir_tail(.001),
   UV_threshold=32,short_length_over_L=.25,long_length_over_L=1.,gap_sigma=.9),
  additional_runs=['--continuum','--analytic-band'],
  remaining_open=['directed-interval enclosure of numerical nodes, coefficients and arithmetic','full coupled programme residue and pole','large-W interchange for this residue','general varying boundary sigma and coefficient backgrounds'],
  wall_time_seconds=time.perf_counter()-started,
  provenance={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [prior.old.gp.CARD_PATH,Path(prior.__file__),Path(__file__),HERE/(PFX+'.md'),HERE/(PFX+'_REGISTRATION.md')]})
 (HERE/(PFX+'.json')).write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
 print(json.dumps(dict(passed=out['passed'],total=out['total'],diagnostics=rows),indent=2))
 if out['passed']!=out['total']:raise SystemExit(1)

if __name__=='__main__':
 if '--analytic-band' in sys.argv:
  result=analytic_band_diagnostic(24)
  (HERE/(PFX+'_ANALYTIC_BAND_DIAGNOSTIC.json')).write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
  print(json.dumps(result,indent=2))
 elif '--continuum' in sys.argv:
  result=[continuum_diagnostic(8,6),continuum_diagnostic(12,10)]
  (HERE/(PFX+'_CONTINUUM_DIAGNOSTIC.json')).write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
  print(json.dumps(result,indent=2))
 else:main()
