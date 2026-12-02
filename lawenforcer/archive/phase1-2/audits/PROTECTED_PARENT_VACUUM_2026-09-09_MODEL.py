"""New protected-weld full-tower factors. Import has no file side effects."""
import math
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq

LS, LL, NF = .25, 1., 24
PANELS = [1e-6,.01,.05,.2,.5,1.,2.,4.,8.,16.,32.]
CM, CG = NF/(4*math.pi**2), 3/(16*math.pi**2)

def response(p,L,k):
    z=p*k; e=np.exp(-2*p*L)
    w=e*(1-z)/(1+z)
    minus=-np.expm1(-2*p*L)+e*(2*z/(1+z))
    plus=1+w
    return minus/plus, w, minus*plus

def slope_q(p,eta,a,b,lam):
    p=np.asarray(p)
    rs,ws,ds=response(p,LS,a)
    rl,wl,dl=response(p,LL,b)
    g=lam*lam
    sp,sm=p*eta+rs,p*eta+1/rs
    lp,lm=p*eta+1/rl,p*eta+rl
    base=(sp*lp+g)*(sm*lm+g)
    delta=16*g*ws*wl/(ds*dl)
    return delta/base

def gauge_factors(p):
    e=np.exp(-2*(LS+LL)*np.asarray(p))
    fw=2*e/(-np.expm1(-2*(LS+LL)*np.asarray(p)))**2
    return fw,1.6*fw

def quadrature(order):
    x,w=np.polynomial.legendre.leggauss(order)
    pp=[];ww=[]
    for left,right in zip(PANELS,PANELS[1:]):
        p=left+(x+1)*(right-left)/2
        pp.extend(p);ww.extend(w*(right-left)/2*p**3)
    return np.array(pp),np.array(ww)

class Potential:
    def __init__(self,order=64):
        self.p,self.w=quadrature(order)
        self.fw,self.fz=gauge_factors(self.p)
        self.order=order

    def prepare(self,eta,a,b,lam):
        return slope_q(self.p,eta,a,b,lam)

    def jets(self,x,q):
        x=float(x); y=4*x*(1-x)
        den=1+x*q
        r=q/den
        m0=-CM*np.dot(self.w,np.log1p(x*q))
        m1=-CM*np.dot(self.w,r)
        m2=CM*np.dot(self.w,r*r)
        rw=self.fw/(1+y*self.fw);rz=self.fz/(1+y*self.fz)
        g0=CG*np.dot(self.w,2*np.log1p(y*self.fw)+np.log1p(y*self.fz))
        g1=CG*np.dot(self.w,2*rw+rz)
        g2=-CG*np.dot(self.w,2*rw*rw+rz*rz)
        yp=4*(1-2*x)
        return np.array([m0+g0,m1+yp*g1,m2-8*g1+yp*yp*g2,m0,g0])

    def slopes(self,eta,a,b,lam):
        q=self.prepare(eta,a,b,lam)
        return self.jets(0,q)[1],self.jets(1,q)[1]

    def classify(self,params,dense=False):
        eta,a,b,lam=params
        q=self.prepare(*params)
        mesh=np.unique(np.r_[np.linspace(0,1,1025 if dense else 257),
            [10.**-j for j in range(2,11)],[1-10.**-j for j in range(2,11)]])
        values=np.array([self.jets(x,q)[:2] for x in mesh])
        roots=[]
        for i in range(len(mesh)-1):
            lo,hi=mesh[i:i+2];fa,fb=values[i:i+2,1]
            if fa==0 and 0<lo<1 and (not roots or abs(lo-roots[-1])>1e-10):roots.append(float(lo))
            if fa*fb<0:
                r=brentq(lambda x:self.jets(x,q)[1],lo,hi,xtol=5e-15,rtol=1e-14)
                if r>1e-12 and r<1-1e-12 and (not roots or abs(r-roots[-1])>1e-10):roots.append(r)
        stationary=[]
        for x in roots:
            jet=self.jets(x,q);theta=2*math.asin(math.sqrt(x))
            stationary.append(dict(x=x,theta=theta,energy=float(jet[0]),
                curvature_theta=float(x*(1-x)*jet[2]),
                type='minimum' if jet[2]>0 else 'maximum',
                fermion_energy=float(jet[3]),gauge_energy=float(jet[4])))
        e0=self.jets(0,q);e1=self.jets(1,q)
        endpoints=[dict(theta=0.,energy=float(e0[0]),curvature_theta=float(e0[1]/2)),
                   dict(theta=math.pi,energy=float(e1[0]),curvature_theta=float(-e1[1]/2))]
        allpoints=endpoints+stationary
        best=min(allpoints,key=lambda r:r['energy'])
        return dict(eta=eta,a=a,b=b,lam=lam,endpoints=endpoints,stationary_points=stationary,
            lowest=best,interior_minima=sum(r['type']=='minimum' for r in stationary),
            energy_below_lower_endpoint=float(min(e0[0],e1[0])-best['energy']),
            mesh_minimum_energy=float(min(values[:,0])))

def physical_pair_matrix(p,theta,eta,a,b,lam):
    """8x8 full first-order matching, before eliminating any cap."""
    i2=np.eye(2,dtype=complex);z2=np.zeros((2,2),complex)
    pplus=np.diag([1.,0.]);pminus=i2-pplus
    def far(L,k,P):
        X=np.hstack([P,i2-P]);Y=np.hstack([-(i2-P),P])
        transfer=np.block([[np.cosh(p*L)*i2,1j*np.sinh(p*L)*i2],
                          [-1j*np.sinh(p*L)*i2,np.cosh(p*L)*i2]])
        return (Y-1j*p*k*X)@transfer
    c,s=math.cos(theta/2),math.sin(theta/2)
    rot=np.array([[c,-s],[s,c]])
    Ps=far(LS,a,pplus);Pl=far(LL,b,rot@pplus@rot.T)
    Js=np.hstack([-1j*p*eta*i2,-i2,z2,lam*i2])
    Jl=np.hstack([lam*i2,z2,i2,-1j*p*eta*i2])
    return np.vstack([Js,Jl,np.hstack([Ps,np.zeros((2,4))]),np.hstack([np.zeros((2,4)),Pl])])

@lru_cache(None)
def gauge_basis():
    pauli=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1.])]
    z=np.zeros((2,2));i2=np.eye(2);i4=np.eye(4)
    gamma=[np.block([[z,-1j*p],[1j*p,z]]) for p in pauli]
    gamma += [np.block([[z,i2],[i2,z]]),np.diag([1.,1.,-1.,-1.])]
    su=[];colour=[]
    for i in range(4):
        for j in range(i+1,4):
            e=np.zeros((4,4));e[i,j]=1
            pair=[(e+e.T)/2,(-1j*e+1j*e.T)/2]
            su.extend(pair)
            if j<3:colour.extend(pair)
    su += [np.diag([1,-1,0,0])/2,np.diag([1,1,-2,0])/(2*np.sqrt(3)),np.diag([1,1,1,-3])/(2*np.sqrt(6))]
    colour += su[-3:-1]
    spin=[];spin4=[]
    for i in range(5):
        for j in range(i+1,5):
            gen=1j*gamma[i]@gamma[j]/(2*np.sqrt(2))
            spin.append(gen)
            if j<4:spin4.append(gen)
    h=np.array([np.kron(t,i4) for t in su]+[np.kron(i4,t) for t in spin])
    gs=[np.kron(t,i4) for t in su]+[np.kron(i4,t) for t in spin4]
    SL=[np.block([[p/2,z],[z,z]]) for p in pauli]
    SR3=np.block([[z,z],[z,pauli[2]/2]])
    Y=np.kron(np.diag([1,1,1,-3]),i4)/6+np.kron(i4,SR3)
    gg=[np.kron(t,i4) for t in colour]+[np.kron(i4,t) for t in SL]+[Y/np.sqrt(5/3)]
    def coords(gens):
        return np.array([[.5*np.trace(a@b).real for b in gens] for a in h])
    return h,coords(gs),gg,np.kron(i4,gamma[3]@gamma[4])

def physical_gauge_matrix(p,theta):
    """58x58 unrestricted endpoint DtN restricted to actual weld/far values."""
    h,js,gg,rotgen=gauge_basis()
    rot=np.eye(16)*math.cos(theta/2)+rotgen*math.sin(theta/2)
    jl=np.array([[.5*np.trace(a@(rot@b@rot.conj().T)).real for b in gg] for a in h])
    cs,cl=1/math.tanh(p*LS),1/math.tanh(p*LL)
    ss,sl=1/math.sinh(p*LS),1/math.sinh(p*LL)
    return p*np.block([[(cs+cl)*np.eye(25),-ss*js,-sl*jl],
        [-ss*js.T,cs*js.T@js,np.zeros((21,12))],
        [-sl*jl.T,np.zeros((12,21)),cl*jl.T@jl]])
