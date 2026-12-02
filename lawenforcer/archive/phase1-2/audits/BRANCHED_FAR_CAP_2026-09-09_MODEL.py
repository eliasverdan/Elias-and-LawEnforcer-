"""Branched far-cap relative angular determinant; no import-time writes."""
import math
import numpy as np
from scipy.optimize import brentq

T = 1.25
CM, CG = 6/math.pi**2, 3/(16*math.pi**2)
PANELS = [1e-6,.01,.05,.2,.5,1.,2.,4.,8.,16.,32.]

def factors(p, n, delta, length=T):
    p = np.asarray(p, dtype=float)
    z = n*np.tanh(p*delta)
    # Exponentially scaled expressions avoid overflow at large momentum.
    e = np.exp(-2*p*length)
    sm = -np.expm1(-2*p*length)
    den = sm+z*(1+e)
    q = 4*e*(1-z*z)/den**2
    fw = 2*e/(sm*den)
    return q, fw, 1.6*fw

def quadrature(order):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    pp, ww = [], []
    for a,b in zip(PANELS,PANELS[1:]):
        p = a+(nodes+1)*(b-a)/2
        pp.extend(p)
        ww.extend(weights*(b-a)/2*p**3)
    return np.array(pp),np.array(ww)

class Potential:
    def __init__(self,n,delta,order=64,length=T):
        self.n,self.delta,self.length,self.order = n,delta,length,order
        self.p,self.w = quadrature(order)
        self.q,self.fw,self.fz = factors(self.p,n,delta,length)

    def jets(self,x):
        x = float(x)
        y,yp = 4*x*(1-x),4*(1-2*x)
        r = self.q/(1+x*self.q)
        vf = -CM*np.dot(self.w,np.log1p(x*self.q))
        vf1,vf2 = -CM*np.dot(self.w,r),CM*np.dot(self.w,r*r)
        rw,rz = self.fw/(1+y*self.fw),self.fz/(1+y*self.fz)
        vg = CG*np.dot(self.w,2*np.log1p(y*self.fw)+np.log1p(y*self.fz))
        vg1 = CG*np.dot(self.w,2*rw+rz)
        vg2 = -CG*np.dot(self.w,2*rw*rw+rz*rz)
        return np.array([vf+vg,vf1+yp*vg1,vf2-8*vg1+yp*yp*vg2,vf,vg])

    def classify(self,dense=False):
        mesh = np.unique(np.r_[np.linspace(0,1,1025 if dense else 257),
            [10.**-j for j in range(2,11)],[1-10.**-j for j in range(2,11)]])
        vals = np.array([self.jets(x)[:2] for x in mesh])
        roots = []
        for i in range(len(mesh)-1):
            a,b=mesh[i:i+2]; fa,fb=vals[i:i+2,1]
            if fa*fb<0:
                r=brentq(lambda x:self.jets(x)[1],a,b,xtol=5e-15,rtol=1e-14)
                if 1e-12<r<1-1e-12 and (not roots or abs(r-roots[-1])>1e-10):
                    roots.append(r)
        points=[]
        for x in roots:
            jet=self.jets(x)
            points.append(dict(x=x,theta=2*math.asin(math.sqrt(x)),energy=float(jet[0]),
                curvature_theta=float(x*(1-x)*jet[2]),
                type='minimum' if jet[2]>0 else 'maximum',
                fermion_energy=float(jet[3]),gauge_energy=float(jet[4])))
        j0,j1=self.jets(0),self.jets(1)
        ends=[dict(x=0.,theta=0.,energy=float(j0[0]),curvature_theta=float(j0[1]/2)),
              dict(x=1.,theta=math.pi,energy=float(j1[0]),curvature_theta=float(-j1[1]/2))]
        best=min(ends+points,key=lambda a:a['energy'])
        return dict(n=self.n,delta=self.delta,delta_over_T=self.delta/self.length,
            order=self.order,endpoints=ends,stationary_points=points,lowest=best,
            interior_minima=sum(v['type']=='minimum' for v in points),
            energy_below_lower_endpoint=float(min(j0[0],j1[0])-best['energy']),
            mesh_minimum_energy=float(np.min(vals[:,0])))

def endpoint_balance(n,order=64):
    assert n>1
    logratio=brentq(lambda l:Potential(n,T*math.exp(l),order).jets(1)[0],
        math.log(1e-6),math.log(100),xtol=1e-13,rtol=1e-13)
    return T*math.exp(logratio)
