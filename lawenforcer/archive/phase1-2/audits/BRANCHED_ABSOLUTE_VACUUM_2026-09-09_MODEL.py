"""Full nonlocal branched Casimir functional, with explicit local ambiguity.

No import-time writes. Local densities and tensions are deliberately not fixed.
"""
import math
from functools import lru_cache
import numpy as np
import mpmath as mp
from scipy.integrate import quad

T=1.25
CM,CG=6/math.pi**2,3/(16*math.pi**2)
PANELS=[1e-6,.01,.05,.2,.5,1.,2.,4.,8.,16.,32.]

@lru_cache(None)
def coefficient(n):
    with mp.workdps(50):
        t=mp.mpf(n-1)/(n+1)
        return float(117/(32*mp.pi**2)*(mp.polylog(5,t)-mp.mpf(15)/16*(n-1)*mp.zeta(5)))

@lru_cache(None)
def quadrature(order):
    a,w=np.polynomial.legendre.leggauss(order)
    pp=[];ww=[]
    for lo,hi in zip(PANELS,PANELS[1:]):
        p=lo+(a+1)*(hi-lo)/2
        pp.extend(p);ww.extend(w*(hi-lo)/2*p**3)
    return np.array(pp),np.array(ww)

def base_data(p,n,delta,length=T):
    p=np.asarray(p,dtype=float)
    q=np.exp(-2*p*length);sm=-np.expm1(-2*p*length)
    h=np.tanh(p*delta);z=n*h
    r=(z-1)/(z+1);w=q*r
    fw=q*(1-r)/(sm*(1+w))
    return q,sm,h,z,w,fw

def remainder(p,n,delta,x,length=T):
    """Momentum kernels: energy, delta derivative, delta second derivative, V_x."""
    p=np.asarray(p,dtype=float)
    q,sm,h,z,w,fw=base_data(p,n,delta,length)
    dz=n*p*(1-h*h);ddz=-2*n*p*p*h*(1-h*h)
    dw=q*2*dz/(1+z)**2
    ddw=q*(2*ddz/(1+z)**2-4*dz*dz/(1+z)**3)
    c=1-2*x;y=4*x*(1-x);yp=4*(1-2*x)
    f=(1-x)*(1+w)**2+x*(1-w)**2
    lf=2*np.log1p(w)+np.log1p(-4*x*w/(1+w)**2)
    lf_w=2*(c+w)/f
    lf_ww=2/f-4*(c+w)**2/f**2
    lf_d=lf_w*dw;lf_dd=lf_ww*dw*dw+lf_w*ddw
    fw_w=-(1+q)/(sm*(1+w)**2)
    fw_ww=2*(1+q)/(sm*(1+w)**3)
    fw_d=fw_w*dw;fw_dd=fw_ww*dw*dw+fw_w*ddw
    lg=4*np.log1p(-q)+9*np.log1p(q)+12*np.log1p(w)
    lg_d=12*dw/(1+w);lg_dd=12*(ddw/(1+w)-dw*dw/(1+w)**2)
    gx=0*p
    for multiplicity,charge in [(2,1.),(1,1.6)]:
        aa=y*charge;den=1+aa*fw
        lg+=multiplicity*np.log1p(aa*fw)
        lg_d+=multiplicity*aa*fw_d/den
        lg_dd+=multiplicity*(aa*fw_dd/den-(aa*fw_d/den)**2)
        gx+=multiplicity*yp*charge*fw/den
    return np.array([-CM*lf+CG*lg,-CM*lf_d+CG*lg_d,
                     -CM*lf_dd+CG*lg_dd,4*CM*w/f+CG*gx,
                     -CM*lf,CG*lg])

def shape_kernel(v,n,delta,x,length=T):
    """Kernel in v=p delta, per sum eta_j^2 for sum eta_j=0."""
    v=np.asarray(v,dtype=float);p=v/delta
    q=np.exp(-2*p*length);ss=-np.expm1(-2*p*length);cc=1+q
    h=np.tanh(v);z=n*h
    aa=ss+z*cc;bb=cc+z*ss
    d=(1-x)*aa*aa+x*bb*bb
    ff=((1-x)*aa*(ss+(n-2)*h*cc)+x*bb*(cc+(n-2)*h*ss))/d
    yy=4*x*(1-x);fg=0*v
    for multiplicity,missing in [(9,0.),(2,.5*yy),(1,.8*yy)]:
        alpha=ss*ss+4*q*missing;beta=ss*cc
        fg+=multiplicity*(alpha+(n-2)*h*beta)/(alpha+n*h*beta)
    sech2=4*np.exp(-2*v)/(1+np.exp(-2*v))**2
    return v*v*sech2*(-2*CM*ff+CG*fg)/delta**6

def evaluate(n,delta,x,order=96,length=T):
    p,w=quadrature(order)
    # Scale the remainder with the core length, so the tail is always exp(-64).
    pp=p/length;ww=w/length**4
    rem=remainder(pp,n,delta,x,length)@ww
    a=coefficient(n)
    vals=rem.copy();vals[0]+=a/delta**4
    vals[1]+=-4*a/delta**5;vals[2]+=20*a/delta**6
    # The coefficient separates into fermion144 and gauge-27 pieces.
    vals[4]+=a*(144/117)/delta**4
    vals[5]-=a*(27/117)/delta**4
    shape=float(np.dot(w,shape_kernel(p,n,delta,x,length)))
    return dict(n=n,delta=delta,delta_over_T=delta/length,x=x,
        theta=2*math.asin(math.sqrt(x)),energy=float(vals[0]),
        V_delta=float(vals[1]),V_delta_delta=float(vals[2]),V_x=float(vals[3]),
        fermion_energy=float(vals[4]),gauge_energy=float(vals[5]),
        branch_only_energy=a/delta**4,remainder_energy=float(rem[0]),
        shape_coefficient=shape,required_epsilon_G=float(-vals[1]/n),
        angular_curvature=(float(vals[3]/2) if x==0 else float(-vals[3]/2) if x==1 else None),
        order=order)

def full_logs(p,lengths,x,length=T):
    """Complete normalized kernels for unequal branches, all caps retained."""
    n=len(lengths);p=np.asarray(p,dtype=float)
    b=np.exp(-2*np.asarray(lengths)*np.expand_dims(p,-1))
    load_deficit=2*np.sum(b/(1+b),axis=-1)
    z=n-load_deficit
    branch=np.sum(np.log1p(b),axis=-1)+np.log1p(-load_deficit/(n+1))
    q=np.exp(-2*p*length);sm=-np.expm1(-2*p*length)
    r=(z-1)/(z+1);w=q*r;fw=q*(1-r)/(sm*(1+w))
    lf=2*branch+2*np.log1p(w)+np.log1p(-4*x*w/(1+w)**2)
    yy=4*x*(1-x)
    lg=12*branch+4*np.log1p(-q)+9*np.log1p(q)+12*np.log1p(w)
    lg+=2*np.log1p(yy*fw)+np.log1p(1.6*yy*fw)
    return lf,lg

def direct_energy(lengths,x,length=T):
    def fun(p):
        lf,lg=full_logs(p,lengths,x,length)
        return p**3*(-CM*lf+CG*lg)
    return quad(fun,0,np.inf,epsabs=2e-10,epsrel=2e-11,limit=400)
