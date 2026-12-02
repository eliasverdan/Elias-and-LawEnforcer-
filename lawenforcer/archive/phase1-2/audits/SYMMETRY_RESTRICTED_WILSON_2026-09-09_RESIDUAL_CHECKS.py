"""Registered stable-endpoint residual spectral freedom; no old writes."""
from pathlib import Path
import argparse, copy, hashlib, importlib.util, json, math, sys
from datetime import datetime, timezone
sys.dont_write_bytecode = True
parser=argparse.ArgumentParser(); parser.add_argument('--deps'); args=parser.parse_args()
if args.deps: sys.path.insert(0,args.deps)
import numpy as np
import mpmath as mp
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent; sys.path.insert(0,str(HERE))
BASE='SYMMETRY_RESTRICTED_WILSON_2026-09-09'; PFX=BASE+'_RESIDUAL'

def load(name,file):
    spec=importlib.util.spec_from_file_location(name,HERE/file)
    mod=importlib.util.module_from_spec(spec);sys.modules[name]=mod;spec.loader.exec_module(mod);return mod
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
protected=[PFX+'_REGISTRATION.md',BASE+'_REGISTRATION.md',BASE+'_RESULT.json',
           'GATE761A_SYNTHETIC_VALIDATION_CARD.json','NEUTRAL_DOMAIN_COMPLETION_2026-09-07_CHECKS.py']
before={n:sha(HERE/n) for n in protected};checks={}
def check(n,ok):
    checks[n]=bool(ok)
    if not ok:raise AssertionError(n)
cv=load('residual_cv','CHARGED_VACUUM_COMPLETION_2026-09-08_CHECKS.py')
nd=load('residual_nd','NEUTRAL_DOMAIN_COMPLETION_2026-09-07_CHECKS.py')
gauge=cv.gau;old=cv.ferm.old

def vfactor(p,lam,k=.1):
    z=p*k;t=np.tanh(p/4);alpha=z+(z+t)/(1+z*t);beta=z+lam*lam/alpha
    return (z-1)/(z+1)*np.exp(-2*p)*(1-beta)/(1+beta)
def quad(panels,order):
    x,w=np.polynomial.legendre.leggauss(order);p=[];ww=[]
    for a,b in zip(panels[:-1],panels[1:]):p.extend(a+(1+x)*(b-a)/2);ww.extend(w*(b-a)/2)
    p=np.array(p);return p,np.array(ww)*p**3
def gcoeff(p):
    v=np.zeros((14,3));v[7:10]=np.eye(3)/math.sqrt(2);v[10:13]=-np.eye(3)/math.sqrt(2)
    k0=gauge.B+np.diag(np.r_[gauge.arr['density_s']*p*math.tanh(p/4),np.full(7,p*math.tanh(p))])
    z=(4*p*math.exp(-2*p)/(-math.expm1(-4*p)))*v.T@np.linalg.solve(k0,v)
    return z[0,0],z[2,2]
class Pot:
    def __init__(self,mo,go):
        self.p,self.mw=quad([1e-4,.001,.01,.1,.5,1,2,4,8,12,18,24],mo)
        self.mw/=4*math.pi**2
        gp,self.gw=quad([0,.01,.1,.5,1,2,4,8,12,18],go);self.gw*=3/(16*math.pi**2)
        self.ac,self.an=np.array([gcoeff(p) for p in gp]).T
    def pair(self,theta,left,right):
        x=math.sin(theta/2)**2;v1,v2=vfactor(self.p,left),vfactor(self.p,right)
        a=(1-v1)*(1-v2);b=(1+v1)*(1+v2);f=(1-x)*a+x*b
        return -np.sum(self.mw*(np.log(f)-np.log(a))),-np.sum(self.mw*2*(v1+v2)/f)
    def g(self,theta):
        y=math.sin(theta)**2
        return np.sum(self.gw*(2*np.log1p(self.ac*y)+np.log1p(self.an*y)))
    def energy(self,theta,up):return float(15*self.pair(theta,1,1)[0]+9*self.pair(theta,1,up)[0]+self.g(theta))
    def curvature_pi(self,up):
        dx=15*self.pair(math.pi,1,1)[1]+9*self.pair(math.pi,1,up)[1]
        return float(-dx/2+2*np.sum(self.gw*(2*self.ac+self.an)))
    def common(self,theta,lam):return float(24*self.pair(theta,lam,lam)[0]+self.g(theta))
low,high=Pot(32,32),Pot(64,48)
saved=json.loads((HERE/(BASE+'_RESULT.json')).read_text())
common_one=next(r for r in saved['parameter_rows'] if r['kappa']==.1 and r['lam']==1.)
check('independent_mixed_formula_recovers_registered_common_slice',
      abs(high.energy(math.pi,1)-common_one['grid_energies'][-1])<2e-9)

# Full physical timelike 24-source matrix, with no Euclidean square-root helper.
def physical_matrix(m,left,right,theta=math.pi):
    I=np.eye(3);zero=np.zeros((3,3));ns=[];ds=[];K=.1*I
    for pol in [old.left_polarization,old.right_polarization]:
        t=pol(1)@nd.physical_transfer(m,zero,.25)@pol(-1).conj().T
        ns.append(t[3:,:3]-m*K@t[:3,:3]);ds.append(t[3:,3:]-m*K@t[:3,3:])
    nh,dh=old.block_diagonal(*ns),old.block_diagonal(*ds)
    raw=nd.repeat_internal(nd.physical_transfer(m,zero,1.))
    pj,pf=old.long_polarizations(theta);t=pf@raw@pj.conj().T;K6=.1*np.eye(6)
    nl=t[6:,:6]-m*K6@t[:6,:6];dl=t[6:,6:]-m*K6@t[:6,6:]
    bridge=old.block_diagonal(left*I,right*I);z=np.zeros((6,6));eye=np.eye(6)
    return np.block([[nh,z,dh,z],[z,nl,z,dl],[-m*K6,bridge,eye,z],[bridge.T,-m*K6,z,eye]])

mp.mp.dps=80;kmp=mp.mpf('0.1')
def bisect_mp(fn,lo,hi):
    a,b=mp.mpf(lo),mp.mpf(hi);fa=fn(a)
    for _ in range(300):
        mid=(a+b)/2
        if mid==a or mid==b:break
        fm=fn(mid)
        if fa*fm<=0:b=mid
        else:a=mid;fa=fm
    return (a+b)/2
cap=bisect_mp(lambda m:1-m*kmp*mp.tan(m),mp.mpf('1e-20'),mp.pi/2-mp.mpf('1e-30'))
def response(m,L):
    z=m*kmp;t=mp.tan(m*L);return z+(z+t)/(1-z*t)
def pole(lam):
    ll=mp.mpf(str(lam))
    return bisect_mp(lambda m:response(m,mp.mpf('.25'))*response(m,mp.mpf(1))-ll*ll,
                     mp.mpf(0),cap*(1-mp.mpf('1e-40')))
poles={str(lam):pole(lam) for lam in [.75,1.,1.25]}
timelike=[]
for up in [.75,1.,1.25]:
    for root in sorted(set([poles['1.0'],poles[str(up)]])):
        mat=physical_matrix(float(root),1,up)
        sv=np.linalg.svd(mat,compute_uv=False)
        timelike.append(dict(up=up,m=float(root),relative_min_singular_value=float(sv[-1]/sv[0]),
                             small_singular_values=int(np.sum(sv/sv[0]<1e-10))))
check('exact_channel_poles_match_full_timelike_characteristic',
      max(r['relative_min_singular_value'] for r in timelike)<2e-12)

rows=[]
for up in [.75,1.,1.25]:
    grid=[high.energy(float(t),up) for t in np.linspace(0,math.pi,17)]
    first=min(poles[str(up)],poles['1.0'])
    rows.append(dict(lambda_u=up,grid_energies=grid,lowest_sample_theta=float(np.linspace(0,math.pi,17)[np.argmin(grid)]),
                     energy_pi=grid[-1],energy_order_change=high.energy(math.pi,up)-low.energy(math.pi,up),
                     curvature_pi=high.curvature_pi(up),curvature_order_change=high.curvature_pi(up)-low.curvature_pi(up),
                     first_up_pole_mp=mp.nstr(first,60),first_lepton_pole_mp=mp.nstr(poles['1.0'],60),
                     first_up_over_lepton=float(first/poles['1.0']),
                     right_channel_up_pole_mp=mp.nstr(poles[str(up)],60),
                     lightest_up_family_multiplicity=6 if up==1. else 3,
                     lightest_lepton_family_and_channel_multiplicity=6))
check('same_pi_endpoint_locally_stable_for_registered_deformations',all(r['curvature_pi']>0 for r in rows))
check('same_pi_endpoint_is_lowest_registered_sample',all(r['lowest_sample_theta']==math.pi for r in rows))
check('unused_first_pole_ratio_changes',abs(rows[0]['first_up_over_lepton']-rows[1]['first_up_over_lepton'])>.05)
check('residual_quadrature_diagnostic',max(abs(r['energy_order_change']) for r in rows)<2e-8
      and max(abs(r['curvature_order_change']) for r in rows)<2e-7)
cross=brentq(lambda lam:high.common(math.pi,float(lam)),.5,.75,xtol=1e-12)
cross_lo=brentq(lambda lam:low.common(math.pi,float(lam)),.5,.75,xtol=1e-12)
crossing=dict(common_lambda=cross,order_change=cross-cross_lo,energy_pi=high.common(math.pi,cross),
              energy_pi_over2=high.common(math.pi/2,cross),global_phase_boundary_certificate=False)
for name in protected:check('preserved_'+name,sha(HERE/name)==before[name])
out=dict(status='SAME_LOCALLY_STABLE_ENDPOINT_WITH_VARIABLE_CHARGED_SPECTRAL_RATIO',
         generated_utc=datetime.now(timezone.utc).isoformat(),checks=checks,check_count=len(checks),
         timelike_characteristic_checks=timelike,first_long_cap_singularity_mp=mp.nstr(cap,60),
         pole_equation='lambda²=a_short(m)*a_long(m), before first positive cap singularity',
         numerical_pole_values_are_directed_enclosures=False,parameter_rows=rows,endpoint_energy_crossing=crossing,
         scope=dict(full_graph_characteristic=True,local_static_stability_diagnostic=True,
                    global_vacuum_certificate=False,full_quantum_poles=False,realistic_flavour=False),
         inputs_sha256=before,source_sha256=sha(Path(__file__)))
(HERE/(PFX+'_RESULT.json')).write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(check_count=len(checks),rows=rows,crossing=crossing),indent=2),flush=True)
