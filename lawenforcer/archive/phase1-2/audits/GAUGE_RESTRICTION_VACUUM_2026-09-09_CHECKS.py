"""Registered contrast experiment; writes only this successor's result."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,json,math,sys,importlib.util
sys.dont_write_bytecode=True
parser=argparse.ArgumentParser();parser.add_argument('--deps');args=parser.parse_args()
if args.deps:sys.path.insert(0,args.deps)
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent
PFX='GAUGE_RESTRICTION_VACUUM_2026-09-09'
OLD='PROTECTED_PARENT_VACUUM_2026-09-09'
spec=importlib.util.spec_from_file_location('contrast_model',HERE/(PFX+'_MODEL.py'))
model=importlib.util.module_from_spec(spec);spec.loader.exec_module(model)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
names=[PFX+'_REGISTRATION.md',PFX+'_MODEL.py',OLD+'_MODEL.py',OLD+'_CHECKS.py',OLD+'_RESULT.json',OLD+'_VALIDATION.py',OLD+'_VALIDATION.json',OLD+'_GAUGE.md',OLD+'_FERMIONS.md','PROTECTED_PARENT_JUNCTION_2026-09-09_DOMAIN.md','PROTECTED_PARENT_JUNCTION_2026-09-09_COEFFICIENTS.md']
before={n:sha(HERE/n) for n in names}
checks={}
def check(name,value):
    checks[name]=bool(value)
    if not value:raise AssertionError(name)
def packed(row):
    vals=[]
    for e in row['endpoints']:vals.extend([e['energy'],e['curvature_theta']])
    for s in row['stationary_points']:vals.extend([s['theta'],s['energy'],s['curvature_theta']])
    return np.array(vals)
def classification(row):
    return [s['type'] for s in row['stationary_points']], row['lowest']['theta'] in [0.,math.pi],row['interior_minima']

print('Checking independent weighted endpoint determinants.',flush=True)
matrix=[]
for densities in [(1,1,1,1),(4,4,1,1),(1/16,1/16,1,1),(3,.2,.7,5),(256,256,1,1)]:
    for p in [.07,.7,2.3]:
        for theta in [.4,1.1,2.5]:
            fw,fz=model.factors(p,densities);y=math.sin(theta)**2
            predicted=2*np.log1p(y*fw)+np.log1p(y*fz)
            actual=np.linalg.slogdet(model.physical_gauge_matrix(p,theta,densities))[1]-np.linalg.slogdet(model.physical_gauge_matrix(p,0,densities))[1]
            matrix.append(dict(densities=densities,p=p,theta=theta,error=float(actual-predicted)))
check('weighted_full58_matrix_ratios',max(abs(x['error']) for x in matrix)<2e-9)
p=np.geomspace(1e-6,32,1000)
fw,fz=model.factors(p)
ow,oz=model.old.gauge_factors(p)
check('homogeneous_full_tower_limit',max(np.max(abs(fw/ow-1)),np.max(abs(fz/oz-1)))<1e-12)
factor_controls=[]
for r in [1/256,1/64,1/16,1/4,1,4,16,64,256]:
    w,z=model.factors(p,(r,r,1,1))
    chi=4*r/(1+r)**2
    factor_controls.append(float(np.max(abs(z/w-1.6))))
    check('positive_factors_r_'+str(r),bool(np.all(w>0) and np.all(z>w) and np.all(z<2*w)))
    check('contrast_envelope_r_'+str(r),bool(np.all(w>=chi*ow*(1-1e-12)) and np.all(w<=ow*(1+1e-12))))
check('common_trace_neutral_multiplier',max(factor_controls)<1e-12)
saved=json.loads((HERE/(OLD+'_RESULT.json')).read_text())
oldcases=saved['baseline']+saved['contrast']
check('old_input_case_count',len(oldcases)==206)
contrasts=[1/256,1/64,1/16,1/4,1,4,16,64,256]
records=[];summary=[];maxdiff=0.;agree=True;old_error=0.
for r in contrasts:
    hi=model.Potential(r,128);lo=model.Potential(r,64)
    group=[]
    for prev in oldcases:
        params=[prev[k] for k in ['eta','a','b','lam']]
        row=hi.classify(params);low=lo.classify(params)
        same=classification(row)==classification(low) and len(packed(row))==len(packed(low))
        agree=agree and same
        err=float(np.max(abs(packed(row)-packed(low)))) if same else math.inf
        maxdiff=max(maxdiff,err)
        if r==1:old_error=max(old_error,float(np.max(abs(packed(row)-packed(prev)))))
        row.update(r=r,order64_max_error=err,order64_classification_agrees=same)
        group.append(row);records.append(row)
    report=dict(r=r,cases=len(group),interior_lowest=sum(0<z['lowest']['theta']<math.pi for z in group),interior_local_minima=sum(z['interior_minima'] for z in group),theta0_lowest=sum(z['lowest']['theta']==0 for z in group),thetapi_lowest=sum(z['lowest']['theta']==math.pi for z in group))
    summary.append(report);print(json.dumps(report),flush=True)
check('all1854_registered_cases',len(records)==1854)
check('every_case_quadrature_classification_agrees',agree)
check('every_case_quadrature_values_agree',maxdiff<1e-8)
check('r1_reproduces_preserved_experiment',old_error<1e-8)

print('Locating explicitly energy-balanced fermion diagnostics.',flush=True)
hp=model.Potential(1,128)
def endpoint_difference(logb):
    q=hp.prepare(.1,.1,math.exp(logb),1)
    return hp.jets(1,q)[0]
bb=np.linspace(math.log(.01),math.log(30),257)
roots=[]
for a,b in zip(bb,bb[1:]):
    if endpoint_difference(a)*endpoint_difference(b)<0:
        roots.append(math.exp(brentq(endpoint_difference,a,b,xtol=1e-14)))
balanced=[];adaptive=[]
def adaptive_test(r,params,x):
    pot=model.Potential(r,128);q=pot.prepare(*params)
    panel=pot.jets(x,q)[:3]
    def integrand(p,index):
        if p==0:return 0.
        qq=float(model.old.slope_q(p,*params));fw,fz=model.factors(p,(r,r,1,1))
        y=4*x*(1-x);yp=4*(1-2*x);rr=qq/(1+x*qq)
        rw=fw/(1+y*fw);rz=fz/(1+y*fz)
        cg=model.old.CG;cm=model.old.CM
        values=[-cm*np.log1p(x*qq)+cg*(2*np.log1p(y*fw)+np.log1p(y*fz)),
          -cm*rr+cg*yp*(2*rw+rz),cm*rr*rr-8*cg*(2*rw+rz)-cg*yp*yp*(2*rw*rw+rz*rz)]
        return p**3*float(values[index])
    # Endpoint second x derivative has the usual IR log; theta curvature needs only first x derivative.
    for index in range(2 if x in [0.,1.] else 3):
        val,error=quad(lambda p:integrand(p,index),0,32,epsabs=2e-12,epsrel=2e-12,points=[.01,.05,.2,.5,1,2,4,8,16],limit=300)
        adaptive.append(dict(r=r,params=params,x=x,derivative_x=index,panel=float(panel[index]),adaptive=val,reported_error=error,difference=val-float(panel[index])))

for bstar in roots:
    params=[.1,.1,bstar,1.]
    rs=list(contrasts)
    data=[dict(r=r,**model.Potential(r,128).classify(params,dense=True)) for r in rs]
    if not any(0<d['lowest']['theta']<math.pi for d in data):
        for k in range(5,13):
            for r in [4.**(-k),4.**k]:
                data.append(dict(r=r,**model.Potential(r,128).classify(params,dense=True)))
            if any(0<d['lowest']['theta']<math.pi for d in data):break
    data.sort(key=lambda d:d['r'])
    # A stationary branch is refined only where its minimum is present and changes sign.
    transitions=[]
    def interior_energy(logr):
        row=model.Potential(math.exp(logr),128).classify(params)
        minima=[s for s in row['stationary_points'] if s['type']=='minimum']
        if not minima:raise ValueError('Interior minimum branch absent')
        return min(s['energy'] for s in minima)
    for left,right in zip(data,data[1:]):
        lm=[s['energy'] for s in left['stationary_points'] if s['type']=='minimum']
        rm=[s['energy'] for s in right['stationary_points'] if s['type']=='minimum']
        changed=(0<left['lowest']['theta']<math.pi)!=(0<right['lowest']['theta']<math.pi)
        if changed:
            transition=dict(contrast_bracket=[left['r'],right['r']],refined_r=None)
            if lm and rm and min(lm)*min(rm)<0:
                try:transition['refined_r']=math.exp(brentq(interior_energy,math.log(left['r']),math.log(right['r']),xtol=1e-10))
                except ValueError:pass
            transitions.append(transition)
    candidates=[d for d in data if 0<d['lowest']['theta']<math.pi]
    witness=min(candidates,key=lambda d:abs(math.log(d['r']))) if candidates else None
    perturbations=[]
    if witness:
        r=witness['r']
        for scale in [.99,1.,1.01]:
            pp=[.1,.1,bstar*scale,1.]
            row=model.Potential(r,128).classify(pp,dense=True)
            low=model.Potential(r,64).classify(pp,dense=True)
            check('witness_quadrature_'+str(r)+'_'+str(scale),len(packed(row))==len(packed(low)) and np.max(abs(packed(row)-packed(low)))<1e-8)
            row.update(b_scale=scale,r=r,normalization=model.normalization(r))
            row['curvature_mass_squared']=row['lowest']['curvature_theta']/row['normalization']['f2']
            perturbations.append(row)
            for x in [0.,.5,1.]+[s['x'] for s in row['stationary_points']]:adaptive_test(r,pp,x)
    balanced.append(dict(b_equal=bstar,endpoint_energy_residual=endpoint_difference(math.log(bstar)),contrast_results=data,transitions=transitions,witness=witness,perturbations=perturbations))
    print(json.dumps(dict(b_equal=bstar,transitions=transitions,witness_r=witness['r'] if witness else None,witness_lowest=witness['lowest'] if witness else None)),flush=True)

check('balanced_endpoint_residual',all(abs(d['endpoint_energy_residual'])<1e-10 for d in balanced))
check('adaptive_positive_witness_agreement',bool(adaptive) and max(abs(d['difference']) for d in adaptive)<1e-8)
for name,expected in before.items():check('preserved_'+name,sha(HERE/name)==expected)
result=dict(status='CONTRAST_RESTRICTIONS_TESTED',generated_utc=datetime.now(timezone.utc).isoformat(),checks=checks,check_count=len(checks),matrix_controls=matrix,summary=summary,cases=records,quadrature_max_error=maxdiff,old_r1_max_error=old_error,balanced_diagnostics=balanced,adaptive_comparisons=adaptive,adaptive_max_error=max(abs(d['difference']) for d in adaptive) if adaptive else None,omitted_energy_bounds=saved['omitted_energy_bounds'],tail_scope='Gauge factors are bounded by the previous homogeneous factors in this common-trace contrast family, and fermions are unchanged; previous absolute energy tail bounds apply.',inputs_sha256=before,source_sha256=sha(Path(__file__)),scope='Leading real one-loop angular energy, massless registered grid; positive witnesses are numerical, not directed global certificates. Common trace does not determine edge contrast. No observed input or full coupled vacuum.')
(HERE/(PFX+'_RESULT.json')).write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(dict(status=result['status'],checks=len(checks),max_quadrature_error=maxdiff,max_adaptive_error=result['adaptive_max_error'])),flush=True)
