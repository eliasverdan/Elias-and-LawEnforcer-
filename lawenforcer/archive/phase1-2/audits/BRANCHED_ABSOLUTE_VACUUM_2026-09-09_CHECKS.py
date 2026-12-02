"""Run the registered absolute-energy and shape-stability diagnostics."""
import argparse,importlib.util,json,math,pathlib,sys,warnings
parser=argparse.ArgumentParser();parser.add_argument('--deps');args=parser.parse_args()
if args.deps:sys.path.insert(0,args.deps)
import numpy as np
from scipy.integrate import IntegrationWarning
HERE=pathlib.Path(__file__).resolve().parent
def module(name,filename):
    spec=importlib.util.spec_from_file_location(name,HERE/filename)
    out=importlib.util.module_from_spec(spec);spec.loader.exec_module(out);return out
m=module('absolute','BRANCHED_ABSOLUTE_VACUUM_2026-09-09_MODEL.py')
old=module('relative','BRANCHED_FAR_CAP_2026-09-09_MODEL.py')
checks=[]
def check(name,error,tol,detail=None):
    checks.append(dict(name=name,error=float(error),tolerance=float(tol),passed=bool(error<=tol),detail=detail))
def scaled_error(a,b,delta,degree):
    return abs(a-b)*delta**degree/max(1.,abs(a)*delta**degree)

grid=[m.evaluate(n,r*m.T,x) for n in [2,3,4,8] for r in [1/16,1/4,1,4,16] for x in [0,.5,1]]
zeta5=float(m.mp.zeta(5))
for row in grid:
    n,delta,x=row['n'],row['delta'],row['x']
    if n>=3:
        bound=(96-39*n)/(4*n*math.pi**2)*225*zeta5/(32*delta**6)
        check('negative_shape_upper_bound',max((row['shape_coefficient']-bound)*delta**6,0),2e-9,
              dict(n=n,ratio=row['delta_over_T'],x=x,bound=bound))
    elif x in [0,1]:
        check('N2_endpoint_negative_shape',max(row['shape_coefficient']*delta**6,0),0,
              dict(ratio=row['delta_over_T'],x=x))

asymptotic=[]
for n in [2,4,8]:
    for r in [1/32,1/64,1/128]:
        for x in [0,.5,1]:
            row=m.evaluate(n,r*m.T,x)
            scaled=row['energy']*row['delta']**4
            err=abs(scaled-m.coefficient(n))
            check('collapse_coefficient_limit',err,1e-4,dict(n=n,ratio=r,x=x))
            asymptotic.append(dict(n=n,ratio=r,x=x,scaled_energy=scaled,coefficient=m.coefficient(n),error=err))

determinants=[]
for n in [1,2,4]:
    for p in [.05,.5,2.]:
        for ratio in [.1,1.]:
            delta=ratio*m.T;S,C=math.sinh(p*m.T),math.cosh(p*m.T)
            sd,cd=math.sinh(p*delta),math.cosh(p*delta)
            for theta in [0,.7,math.pi]:
                x=math.sin(theta/2)**2
                D=cd**(2*n-2)*((S*cd+n*C*sd)**2+(cd*cd-n*n*sd*sd)*x)
                lf=math.log(D)-(2*p*(m.T+n*delta)+2*math.log(n+1)-(2*n+2)*math.log(2))
                fw=1/(2*S*(S+n*math.tanh(p*delta)*C))
                yy=math.sin(theta)**2
                lg=4*math.log(S)+9*math.log(C)+12*math.log(S*cd+n*C*sd)+12*(n-1)*math.log(cd)
                lg+=2*math.log1p(yy*fw)+math.log1p(1.6*yy*fw)
                lg-=p*(25*m.T+12*n*delta)+12*math.log(n+1)-(25+12*n)*math.log(2)
                lf2,lg2=m.full_logs(p,[delta]*n,x)
                err=max(abs(lf-lf2),abs(lg-lg2))
                check('absolute_caps_and_Weyl_normalization',err,2e-10,dict(n=n,p=p,ratio=ratio,theta=theta))
                determinants.append(dict(n=n,p=p,ratio=ratio,theta=theta,error=err))
                if n==1:
                    complete=math.sinh(p*(m.T+delta))**2+x
                    check('N1_entire_fermion',abs(D/complete-1),2e-12)

anchors=[];derivatives=[];shape_checks=[];all_warnings=[]
for n in [2,4]:
    for ratio in [.25,1.,4.]:
        delta=ratio*m.T
        for theta in [0,.7,math.pi]:
            x=math.sin(theta/2)**2
            row=m.evaluate(n,delta,x);refined=m.evaluate(n,delta,x,192)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter('always',IntegrationWarning)
                direct,err=m.direct_energy([delta]*n,x)
            all_warnings.extend(str(w.message) for w in caught)
            tolerance=2e-8+2e-9*abs(direct)
            check('direct_absolute_integration',abs(row['energy']-direct),tolerance,dict(n=n,ratio=ratio,theta=theta))
            check('absolute_quadrature_refinement',abs(row['energy']-refined['energy']),tolerance)
            rel_old=old.Potential(n,delta,128).jets(x)[0]
            rel_new=row['energy']-m.evaluate(n,delta,0)['energy']
            check('recover_previous_angular_potential',abs(rel_new-rel_old),2e-9)
            anchors.append(dict(n=n,ratio=ratio,theta=theta,direct=direct,adaptive_error=err,
                decomposition=row['energy'],difference=row['energy']-direct,
                refinement_difference=row['energy']-refined['energy'],relative_difference=rel_new-rel_old))
            # Finite differences use one common quadrature for complete normalized kernels.
            base_p,base_w=m.quadrature(192);scale=min(m.T,delta)
            p=base_p/scale;w=base_w/scale**4
            def kernels(lengths):
                lf,lg=m.full_logs(p,lengths,x)
                return -m.CM*lf+m.CG*lg
            f0=kernels([delta]*n)
            for step in [1e-3,5e-4]:
                h=delta*step
                fm2=kernels([delta-2*h]*n);fm1=kernels([delta-h]*n)
                fp1=kernels([delta+h]*n);fp2=kernels([delta+2*h]*n)
                first=float(np.dot(w,(fm2-8*fm1+8*fp1-fp2)/(12*h)))
                second=float(np.dot(w,(-fp2+16*fp1-30*f0+16*fm1-fm2)/(12*h*h)))
                e1=scaled_error(row['V_delta'],first,delta,5)
                e2=scaled_error(row['V_delta_delta'],second,delta,6)
                check('length_first_derivative',e1,2e-6,dict(n=n,ratio=ratio,theta=theta,step=step))
                check('length_second_derivative',e2,2e-4,dict(n=n,ratio=ratio,theta=theta,step=step))
                derivatives.append(dict(n=n,ratio=ratio,theta=theta,step=step,first=first,second=second,
                    first_analytic=row['V_delta'],second_analytic=row['V_delta_delta'],errors=[e1,e2]))
                plus=[delta+h,delta-h]+[delta]*(n-2)
                minus=[delta-h,delta+h]+[delta]*(n-2)
                # Sum eta^2=2, so divide the directional second derivative by two.
                shape=float(np.dot(w,(kernels(plus)+kernels(minus)-2*f0)/(2*h*h)))
                es=scaled_error(row['shape_coefficient'],shape,delta,6)
                check('volume_preserving_shape_derivative',es,2e-4,dict(n=n,ratio=ratio,theta=theta,step=step))
                shape_checks.append(dict(n=n,ratio=ratio,theta=theta,step=step,numerical=shape,
                    analytic=row['shape_coefficient'],scaled_error=es))
check('adaptive_integration_warnings',len(all_warnings),0)
out=dict(registration='BRANCHED_ABSOLUTE_VACUUM_2026-09-09_REGISTRATION.md',
    passed=sum(c['passed'] for c in checks),total=len(checks),checks=checks,
    coefficients={str(n):m.coefficient(n) for n in [1,2,3,4,8]},grid=grid,
    asymptotic=asymptotic,determinants=determinants,anchors=anchors,
    derivative_checks=derivatives,shape_checks=shape_checks,warnings=all_warnings,
    scope='Off-shell fixed-background diagnostics; matching coefficients remain unspecified.')
(HERE/'BRANCHED_ABSOLUTE_VACUUM_2026-09-09_RESULT.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
eligible=[r for r in grid if r['angular_curvature'] is not None and r['angular_curvature']>0 and r['V_delta_delta']>0]
print(json.dumps(dict(passed=out['passed'],total=out['total'],coefficients=out['coefficients'],
    determinant_max=max(r['error'] for r in determinants),
    direct_max=max(abs(r['difference']) for r in anchors),
    derivative_errors=[max(r['errors'][i] for r in derivatives) for i in [0,1]],
    shape_error=max(r['scaled_error'] for r in shape_checks),
    restricted_stationarity_candidates=eligible,warnings=all_warnings,
    failed=[c for c in checks if not c['passed']]),indent=2))
if out['passed']!=out['total']:sys.exit(1)
