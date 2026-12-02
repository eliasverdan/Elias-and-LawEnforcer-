"""Frozen protected-weld angular experiment. Writes only new-prefix outputs."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,json,math,sys,importlib.util
sys.dont_write_bytecode=True
parser=argparse.ArgumentParser();parser.add_argument('--deps');args=parser.parse_args()
if args.deps:sys.path.insert(0,args.deps)
import numpy as np
import mpmath as mp
from scipy.integrate import quad
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
PFX='PROTECTED_PARENT_VACUUM_2026-09-09'
spec=importlib.util.spec_from_file_location('protected_vacuum_model',HERE/(PFX+'_MODEL.py'))
model=importlib.util.module_from_spec(spec);spec.loader.exec_module(model)
protected=[PFX+'_REGISTRATION.md','PROTECTED_PARENT_JUNCTION_2026-09-09_REGISTRATION.md',
    'PROTECTED_PARENT_JUNCTION_2026-09-09_CHECKS.py','PROTECTED_PARENT_JUNCTION_2026-09-09_RESULT.json',
    'PROTECTED_PARENT_JUNCTION_2026-09-09_DOMAIN.md','PROTECTED_PARENT_JUNCTION_2026-09-09_COEFFICIENTS.md',
    'GATE761A_SYNTHETIC_VALIDATION_CARD.json','GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json']
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
before={n:sha(HERE/n) for n in protected};checks={}
def check(name,condition):
    checks[name]=bool(condition)
    if not condition:raise AssertionError(name)
def logabs(m):return float(np.linalg.slogdet(m)[1])

print('Checking new full physical transfer and welded gauge matrices.',flush=True)
fermion_matrix_controls=[];gauge_matrix_controls=[]
for params in [(.1,.1,.1,1),(.1,.1,1,1),(1,1,.1,.5)]:
    for p in [.07,.7,2.3]:
        for theta in [.4,1.1,2.5]:
            predicted=float(np.log1p(math.sin(theta/2)**2*model.slope_q(p,*params)))
            actual=logabs(model.physical_pair_matrix(p,theta,*params))-logabs(model.physical_pair_matrix(p,0,*params))
            fermion_matrix_controls.append(dict(params=params,p=p,theta=theta,error=actual-predicted))
for p in [.07,.7,2.3]:
    for theta in [.4,1.1,2.5]:
        fw,fz=model.gauge_factors(p);y=math.sin(theta)**2
        predicted=2*np.log1p(y*fw)+np.log1p(y*fz)
        actual=logabs(model.physical_gauge_matrix(p,theta))-logabs(model.physical_gauge_matrix(p,0))
        gauge_matrix_controls.append(dict(p=p,theta=theta,error=float(actual-predicted)))
check('new_8x8_physical_pair_characteristic_matches_reduction',max(abs(r['error']) for r in fermion_matrix_controls)<1e-9)
check('new_58x58_gauge_characteristic_matches_reduction',max(abs(r['error']) for r in gauge_matrix_controls)<2e-9)

mp.mp.dps=80;mp_anchors=[]
for ptxt,xtxt,params in [('.0003','.37',(.1,.1,.1,1)),('.7','.23',(.1,.1,1,1)),('24','.71',(1,1,.1,.5))]:
    pp=mp.mpf(ptxt);xx=mp.mpf(xtxt);eta,a,b,lam=map(lambda v:mp.mpf(str(v)),params)
    rs=(mp.tanh(pp/4)+pp*a)/(1+pp*a*mp.tanh(pp/4))
    rl=(mp.tanh(pp)+pp*b)/(1+pp*b*mp.tanh(pp))
    sp,sm=pp*eta+rs,pp*eta+1/rs;lp,lm=pp*eta+1/rl,pp*eta+rl
    qmp=lam**2*(sp-sm)*(lm-lp)/((sp*lp+lam**2)*(sm*lm+lam**2))
    qfloat=float(model.slope_q(float(pp),*params))
    relative=float(abs((mp.mpf(qfloat)-qmp)/qmp))
    mp_anchors.append(dict(p=ptxt,x=xtxt,params=params,q=mp.nstr(qmp,35),relative_error=relative))
check('infrared_and_ultraviolet_reflection_anchors',max(r['relative_error'] for r in mp_anchors)<2e-10)

low,high=model.Potential(64),model.Potential(128)
baseline=[];contrast=[];refined=[];transitions=[]
print('Integrating 14 common cases and 192 registered remote-contrast cases.',flush=True)
for k in [.1,1.]:
    for lam in [0.,.1,.25,.5,1.,2.,4.]:
        row=high.classify((k,k,k,lam));baseline.append(row)
check('common_far_global_endpoint_theorem_matches_registered_cases',all(r['lowest']['theta']==math.pi if r['lam']>0 else abs(r['endpoints'][1]['energy'])<1e-12 for r in baseline))
bs=[.01,.03,.1,.3,1.,3.,10.,30.]
for eta in [.1,1.]:
    for a in [.1,1.]:
        for lam in [.1,.25,.5,1.,2.,4.]:
            rows=[]
            for b in bs:
                row=high.classify((eta,a,b,lam));contrast.append(row);rows.append(row)
            slopes=np.array([[2*r['endpoints'][0]['curvature_theta'],-2*r['endpoints'][1]['curvature_theta']] for r in rows])
            roots=[]
            for side in [0,1]:
                for j in range(len(bs)-1):
                    if slopes[j,side]*slopes[j+1,side]<0:
                        lb=brentq(lambda z:high.slopes(eta,a,math.exp(z),lam)[side],math.log(bs[j]),math.log(bs[j+1]),xtol=1e-12)
                        root=math.exp(lb);roots.append(root)
                        transitions.append(dict(eta=eta,a=a,lam=lam,endpoint=side,b_bracket=bs[j:j+2],root_b=root))
            boundaries=sorted(set([bs[0],bs[-1]]+roots))
            for left,right in zip(boundaries,boundaries[1:]):
                b=math.sqrt(left*right);s0,s1=high.slopes(eta,a,b,lam)
                if s0<0 and s1>0:
                    row=high.classify((eta,a,b,lam));row['refinement_interval']=[left,right];refined.append(row)

allrows=baseline+contrast+refined
candidates=[r for r in allrows if r['lowest']['theta']>0 and r['lowest']['theta']<math.pi and r['lowest'].get('type')=='minimum'
            and r['energy_below_lower_endpoint']>1e-10]
print(json.dumps(dict(contrast_cases=len(contrast),transition_brackets=len(transitions),refinement_cases=len(refined),
    interior_lowest_cases=len(candidates),interior_local_minimum_cases=sum(r['interior_minima']>0 for r in allrows)),indent=2),flush=True)
selected=None;validation=None;nearby=[]
if candidates:
    selected=sorted(candidates,key=lambda r:(-r['energy_below_lower_endpoint'],r['eta'],r['a'],r['b'],r['lam']))[0]
    params=tuple(selected[k] for k in ['eta','a','b','lam'])
    dense=high.classify(params,dense=True);coarse=low.classify(params,dense=True)
    x=dense['lowest']['x'];theta=dense['lowest']['theta']
    qh=high.prepare(*params);ql=low.prepare(*params)
    adaptive={};adaptive_errors={}
    def integrand(p,xx,order):
        if p==0:return 0.
        q=float(model.slope_q(p,*params));fw,fz=model.gauge_factors(p);y=4*xx*(1-xx)
        if order==0:
            return p**3*(-model.CM*math.log1p(xx*q)+model.CG*(2*math.log1p(y*fw)+math.log1p(y*fz)))
        r=q/(1+xx*q);rw=fw/(1+y*fw);rz=fz/(1+y*fz)
        if order==1:return p**3*(-model.CM*r+4*(1-2*xx)*model.CG*(2*rw+rz))
        return p**3*(model.CM*r*r-8*model.CG*(2*rw+rz)-16*(1-2*xx)**2*model.CG*(2*rw*rw+rz*rz))
    for label,xx,order in [('energy',x,0),('slope_x',x,1),('curvature_x',x,2),('endpoint0_slope_x',0.,1),('endpoint1_slope_x',1.,1),('endpoint1_energy',1.,0)]:
        value,error=quad(lambda p:integrand(p,xx,order),0.,32.,epsabs=2e-11,epsrel=2e-11,points=[.01,.05,.2,.5,1,2,4,8,16],limit=300)
        adaptive[label]=value;adaptive_errors[label]=error
    validation=dict(dense=dense,order64=coarse,order128_jets=high.jets(x,qh).tolist(),order64_jets=low.jets(x,ql).tolist(),
        adaptive=adaptive,adaptive_error_estimates=adaptive_errors,
        canonical_f_squared=1.6,curvature_mass_squared=dense['lowest']['curvature_theta']/1.6,
        scope='Static one-loop potential curvature divided by the tree Wilson metric; not a quantum pole.')
    check('selected_minimum_survives_quadrature_and_dense_mesh',abs(dense['lowest']['theta']-coarse['lowest']['theta'])<2e-7
        and abs(dense['lowest']['energy']-coarse['lowest']['energy'])<2e-9 and dense['lowest']['curvature_theta']>0)
    check('selected_independent_adaptive_quadrature_agrees',abs(adaptive['energy']-dense['lowest']['energy'])<2e-9
        and abs(adaptive['slope_x'])<2e-8 and abs(adaptive['curvature_x']-high.jets(x,qh)[2])<2e-7)
    for scale in [.99,1.01]:
        pars=(params[0],params[1],params[2]*scale,params[3]);nearby.append(high.classify(pars,dense=True))
    check('selected_b_one_percent_neighbours_remain_broken_minima',all(r['lowest'].get('type')=='minimum' and r['energy_below_lower_endpoint']>0 for r in nearby))
    print('Selected interior case: '+json.dumps({k:selected[k] for k in ['eta','a','b','lam','lowest','energy_below_lower_endpoint']}),flush=True)
else:
    print('No numerically lowest interior point found in the registered families.',flush=True)

eps,Q=1e-6,32.;totalL=model.LS+model.LL;c=2*totalL
tail=math.exp(-c*Q)*(Q**3/c+3*Q**2/c**2+6*Q/c**3+6/c**4)
matter_uv=model.CM*4*tail/((1-math.exp(-2*Q*model.LS))**2*(1-math.exp(-2*Q*model.LL))**2)
gauge_uv=model.CG*7.2*tail/(1-math.exp(-2*Q*totalL))**2
matter_ir=model.NF*eps**4/(8*math.pi**2)*(math.log(2/(eps*model.LL))+.25)
gauge_ir=3*model.CG*eps**4/4*(math.log1p(.8/(totalL**2*eps**2))+.5)
tail_bounds=dict(IR_energy_bound=matter_ir+gauge_ir,UV_energy_bound=matter_uv+gauge_uv,
    scope='Analytic absolute omitted angular-energy bounds; floating quadrature/node errors remain separate.')
check('analytic_omitted_energy_bounds_are_small',tail_bounds['IR_energy_bound']<1e-20 and tail_bounds['UV_energy_bound']<1e-25)
check('all_registered_cases_completed',len(baseline)==14 and len(contrast)==192)
for n in protected:check('preserved_'+n,sha(HERE/n)==before[n])
out=dict(status='BROKEN_INTERIOR_MINIMUM_FOUND_IN_REGISTERED_REMOTE_CONTRAST' if selected else 'NO_BROKEN_LOWEST_MINIMUM_IN_REGISTERED_SCAN',
    generated_utc=datetime.now(timezone.utc).isoformat(),checks=checks,check_count=len(checks),
    baseline=baseline,contrast=contrast,transitions=transitions,refined=refined,selected=selected,selected_validation=validation,nearby=nearby,
    summary=dict(baseline_cases=len(baseline),contrast_cases=len(contrast),refined_cases=len(refined),interior_lowest_cases=len(candidates),
        cases_with_interior_local_minima=sum(r['interior_minima']>0 for r in allrows)),
    full_matrix_controls=dict(fermion=fermion_matrix_controls,gauge=gauge_matrix_controls),multiprecision_anchors=mp_anchors,
    omitted_energy_bounds=tail_bounds,inputs_sha256=before,
    source_sha256=sha(Path(__file__)),model_sha256=sha(HERE/(PFX+'_MODEL.py')),
    scope=dict(full_tower=True,common_far_global_theorem=True,contrast_global_interval_certificate=False,
        selected_stability='One-loop static physical angular minimum only.',complete_coupled_vacuum=False,observed_fit=False,
        primitive_angular_selector=False,Gate762_opened=False))
(HERE/(PFX+'_RESULT.json')).write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(status=out['status'],check_count=len(checks),summary=out['summary'],energy_tail_bounds=tail_bounds),indent=2),flush=True)
