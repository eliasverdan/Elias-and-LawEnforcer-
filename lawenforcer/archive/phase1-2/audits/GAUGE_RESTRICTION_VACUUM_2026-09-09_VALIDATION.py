"""Independent algebra and adaptive checks of preserved contrast results."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,json,math,sys,importlib.util
sys.dont_write_bytecode=True
parser=argparse.ArgumentParser();parser.add_argument('--deps');args=parser.parse_args()
if args.deps:sys.path.insert(0,args.deps)
import numpy as np
import sympy as sy
import mpmath as mp
from scipy.integrate import quad
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent;PFX='GAUGE_RESTRICTION_VACUUM_2026-09-09'
spec=importlib.util.spec_from_file_location('contrast_validation_model',HERE/(PFX+'_MODEL.py'))
model=importlib.util.module_from_spec(spec);spec.loader.exec_module(model)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
names=[PFX+'_REGISTRATION.md',PFX+'_VALIDATION_REGISTRATION.md',PFX+'_MODEL.py',PFX+'_CHECKS.py',PFX+'_RESULT.json','PROTECTED_PARENT_VACUUM_2026-09-09_MODEL.py']
before={n:sha(HERE/n) for n in names};checks={}
def check(name,value):
    checks[name]=bool(value)
    if not value:raise AssertionError(name)

u,v,r=sy.symbols('u v r',positive=True)
chi=4*r/(1+r)**2
direct=r*(1-u*u)*(1-v*v)/(2*(r*v+u)*(r*u+v))
contrast=chi*(1-u*u)*(1-v*v)/(2*((u+v)**2-(1-chi)*(v-u)**2))
check('exact_general_Spin5_contrast_identity',sy.factor(direct-contrast)==0)
check('reciprocal_contrast_invariance',sy.factor(direct-direct.subs(r,1/r))==0)
check('contrast_monotone_for_r_above_one',sy.factor(sy.diff(direct,r)-((1-u*u)*(1-v*v)*u*v*(1-r*r)/(2*(r*v+u)**2*(r*u+v)**2)))==0)
z5lo=sum(sy.Rational(1,k**5) for k in range(1,6))
z3hi=sum(sy.Rational(1,k**3) for k in range(1,11))+sy.Rational(1,200)
margin=sy.Rational(85653,8192)*z5lo-9*z3hi
check('homogeneous_Spin5_exact_positive_margin',margin>0)
h1=sy.Rational(93,64);hhalf=sy.Rational(1581,2048)
check('homogeneous_Spin5_multiplicity_coefficient',sy.Rational(9,4)*hhalf+6*h1==sy.Rational(85653,8192))
mp.mp.dps=50
hm=mp.quad(lambda t:t**3*mp.log(1+mp.mpf('.5')/mp.sinh(t)**2),[0,.1,1,4,mp.inf])
check('half_argument_integral_series_identity',abs(hm-mp.mpf(1581)/2048*mp.zeta(5))<mp.mpf('1e-45'))
h,_,_,_=model.old.gauge_basis()
gram=np.array([[np.trace(a@b).real for b in h] for a in h])
check('existing_R_trace_gives_equal_ideal_norms',np.max(abs(gram-2*np.eye(25)))<1e-12)
e=sy.symbols('e',positive=True)
gW2=1/e;gY2=1/(sy.Rational(5,3)*e)
check('common_trace_aligned_tree_weak_angle',sy.simplify(gY2/(gW2+gY2))==sy.Rational(3,8))

result=json.loads((HERE/(PFX+'_RESULT.json')).read_text())
witnesses=[row for row in result['cases'] if 0<row['lowest']['theta']<math.pi]
adaptive=[];normalizations=[]
for row in witnesses:
    r=row['r'];params=[row[k] for k in ['eta','a','b','lam']]
    pot=model.Potential(r,128);q=pot.prepare(*params)
    for x in [0.,.5,1.]+[s['x'] for s in row['stationary_points']]:
        panel=pot.jets(x,q)
        def integrand(p,index):
            if p==0:return 0.
            qq=float(model.old.slope_q(p,*params));fw,fz=model.factors(p,(r,r,1,1))
            y=4*x*(1-x);yp=4*(1-2*x);rr=qq/(1+x*qq)
            rw=fw/(1+y*fw);rz=fz/(1+y*fz)
            cm=model.old.CM;cg=model.old.CG
            values=[-cm*np.log1p(x*qq)+cg*(2*np.log1p(y*fw)+np.log1p(y*fz)),
              -cm*rr+cg*yp*(2*rw+rz),cm*rr**2-8*cg*(2*rw+rz)-cg*yp**2*(2*rw**2+rz**2)]
            return p**3*float(values[index])
        for index in range(2 if x in [0.,1.] else 3):
            val,err=quad(lambda p:integrand(p,index),0,32,epsabs=2e-12,epsrel=2e-12,points=[.01,.05,.2,.5,1,2,4,8,16],limit=300)
            adaptive.append(dict(r=r,x=x,derivative_x=index,panel=float(panel[index]),adaptive=val,reported_error=err,difference=val-float(panel[index])))
    norm=model.normalization(r)
    norm.update(r=r,curvature_mass_squared=row['lowest']['curvature_theta']/norm['f2'])
    normalizations.append(norm)
    stored=row['lowest'];fresh=pot.jets(stored['x'],q)
    check('stored_witness_energy_'+str(r),abs(fresh[0]-stored['energy'])<1e-12)
    check('stored_witness_curvature_'+str(r),abs(stored['x']*(1-stored['x'])*fresh[2]-stored['curvature_theta'])<1e-12)
check('adaptive_original_grid_witnesses',len(witnesses)==2 and max(abs(a['difference']) for a in adaptive)<1e-8)
check('reciprocal_witness_same_potential',abs(witnesses[0]['lowest']['theta']-witnesses[1]['lowest']['theta'])<1e-12)

thresholds=[]
for diag in result['balanced_diagnostics']:
    b=diag['b_equal'];params=[.1,.1,b,1.]
    for endpoint in [0,1]:
        roots=[]
        for order in [64,128]:
            def curvature(logr):
                pot=model.Potential(math.exp(logr),order);q=pot.prepare(*params)
                return (1 if endpoint==0 else -1)*pot.jets(endpoint,q)[1]/2
            mesh=np.linspace(0,math.log(256),65)
            rr=[]
            for left,right in zip(mesh,mesh[1:]):
                if curvature(left)*curvature(right)<0:rr.append(math.exp(brentq(curvature,left,right,xtol=1e-12)))
            roots.append(rr)
        check('balanced_endpoint_threshold_convergence_'+str(endpoint),len(roots[0])==len(roots[1]) and all(abs(a-b)<1e-8 for a,b in zip(*roots)))
        thresholds.append(dict(b_equal=b,endpoint_theta=endpoint*math.pi,order64=roots[0],order128=roots[1],scope='Local angular stability threshold only; not a global coexistence claim.'))
for name,expected in before.items():check('preserved_'+name,sha(HERE/name)==expected)
output=dict(status='ADDITIONAL_VALIDATION_PASSED',generated_utc=datetime.now(timezone.utc).isoformat(),checks=checks,check_count=len(checks),rational_homogeneous_Spin5_margin=str(margin),half_argument_integral=str(hm),adaptive_comparisons=adaptive,adaptive_max_error=max(abs(a['difference']) for a in adaptive),witness_normalizations=normalizations,balanced_endpoint_thresholds=thresholds,inputs_sha256=before,source_sha256=sha(Path(__file__)))
(HERE/(PFX+'_VALIDATION.json')).write_text(json.dumps(output,indent=2),encoding='utf-8')
print(json.dumps({k:output[k] for k in ['status','check_count','rational_homogeneous_Spin5_margin','adaptive_max_error','witness_normalizations','balanced_endpoint_thresholds']},indent=2))
