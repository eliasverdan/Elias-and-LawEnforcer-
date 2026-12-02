"""Minimal positive gauge-density contrast; prior fermion operator is unchanged."""
from pathlib import Path
import importlib.util
import math
import numpy as np

spec=importlib.util.spec_from_file_location('protected_parent_vacuum',Path(__file__).with_name('PROTECTED_PARENT_VACUUM_2026-09-09_MODEL.py'))
old=importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)

def factors(p,densities=(1.,1.,1.,1.)):
    s4,s5,l4,l5=densities
    p=np.asarray(p)
    ts,tl=np.tanh(p*old.LS),np.tanh(p*old.LL)
    cs,cl=1/ts,1/tl
    es,el=np.exp(-2*p*old.LS),np.exp(-2*p*old.LL)
    # Stable coth-tanh at large momentum.
    aa_s=4*es/(-np.expm1(-4*p*old.LS))
    aa_l=4*el/(-np.expm1(-4*p*old.LL))
    A=s5*ts+l5*cl; B=s5*cs+l5*cl; C=s4*ts+l4*cl
    d5=(s5*ts+l5*tl)/A; d4=(s4*ts+l4*tl)/C
    fw=s5*l5*aa_s*aa_l/(2*B*(s5*ts+l5*tl))
    fz=fw*((2/3)*l4*d4+2*l5*d5)/((2/3)*l4*d4+l5*d5)
    return fw,fz

class Potential(old.Potential):
    def __init__(self,r=1.,order=64,densities=None):
        self.p,self.w=old.quadrature(order)
        self.densities=tuple(densities or (r,r,1.,1.))
        self.fw,self.fz=factors(self.p,self.densities)
        self.order=order

def physical_gauge_matrix(p,theta,densities):
    """Full endpoint form, without eliminating either far cap."""
    s4,s5,l4,l5=densities
    h,js,gg,rotgen=old.gauge_basis()
    rot=np.eye(16)*math.cos(theta/2)+rotgen*math.sin(theta/2)
    jl=np.array([[.5*np.trace(a@(rot@b@rot.conj().T)).real for b in gg] for a in h])
    rs=np.diag([s4]*15+[s5]*10);rl=np.diag([l4]*15+[l5]*10)
    cs,cl=1/math.tanh(p*old.LS),1/math.tanh(p*old.LL)
    ss,sl=1/math.sinh(p*old.LS),1/math.sinh(p*old.LL)
    return p*np.block([[cs*rs+cl*rl,-ss*rs@js,-sl*rl@jl],
       [-ss*js.T@rs,cs*js.T@rs@js,np.zeros((21,12))],
       [-sl*jl.T@rl,np.zeros((12,21)),cl*jl.T@rl@jl]])

def normalization(r,rho=1.):
    e5=rho*(r*old.LS+old.LL)
    f2=2*rho/(old.LS/r+old.LL)
    return dict(E5=e5,f2=f2,gW_squared=1/e5,gY_squared=3/(5*e5),sin2thetaW=3/8)
