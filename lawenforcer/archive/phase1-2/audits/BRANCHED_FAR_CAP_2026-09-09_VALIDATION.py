"""Registered independent matrix, spectral and adaptive-integration checks."""
import argparse,importlib.util,json,math,pathlib,sys,warnings
parser=argparse.ArgumentParser();parser.add_argument('--deps');args=parser.parse_args()
if args.deps:sys.path.insert(0,args.deps)
import numpy as np
from scipy.integrate import quad,IntegrationWarning
HERE=pathlib.Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('branched',HERE/'BRANCHED_FAR_CAP_2026-09-09_MODEL.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
checks=[]
def check(name,value,tolerance,detail=None):
    checks.append(dict(name=name,error=float(value),tolerance=float(tolerance),
                       passed=bool(value<=tolerance),detail=detail))

def matrix(n,p,delta,theta):
    s,c=math.sin(theta/2),math.cos(theta/2)
    S,C=math.sinh(p*m.T),math.cosh(p*m.T)
    sd,cd=math.sinh(p*delta),math.cosh(p*delta)
    P=np.array([[-s*C,c*S],[c*S,s*C]])
    Q=np.array([[-s*S,c*C],[c*C,s*S]])
    out=np.zeros((4*n+2,4*n+2));out[:2,:2]=P
    for j in range(n):
        b=2+4*j
        out[:2,b+2:b+4]=-np.eye(2)
        out[b:b+2,:2]=-Q
        out[b:b+2,b:b+2]=np.eye(2)
        out[b+2:b+4,b:b+2]=sd*np.eye(2)
        out[b+2:b+4,b+2:b+4]=cd*np.eye(2)
    return out

matrix_errors=[];n1_errors=[];response_errors=[]
for n in [1,2,3,4]:
    for p in [.03,.4,1.7]:
        for delta in [.08,.4]:
            S,C=math.sinh(p*m.T),math.cosh(p*m.T)
            sd,cd=math.sinh(p*delta),math.cosh(p*delta)
            z=n*math.tanh(p*delta)
            for theta in [0,.7,math.pi]:
                x=math.sin(theta/2)**2
                sign,ld=np.linalg.slogdet(matrix(n,p,delta,theta))
                entire=cd**(2*n-2)*((S*cd+n*C*sd)**2+(cd*cd-n*n*sd*sd)*x)
                matrix_errors.append(abs(ld-math.log(entire)))
                check('fermion_matrix_sign',abs(sign+1),0,dict(n=n,p=p,delta=delta,theta=theta))
                if n==1:n1_errors.append(abs(entire/(math.sinh(p*(m.T+delta))**2+x)-1))
            q,fw,fz=m.factors(p,n,delta)
            response_errors.append(abs(2*fw*S*S*(1+z*C/S)-1))
check('full_fermion_log_determinant_72_cases',max(matrix_errors),2e-10)
check('N1_entire_interval_identity_18_cases',max(n1_errors),2e-12)
check('linked_gauge_fermion_response_24_cases',max(response_errors),2e-12)

pole_details=[]
for n in [1,2,4]:
    for delta in [.1,.4]:
        for p in [.1,1,4]:
            count=10000;idx=np.arange(count)
            masses=(idx+.5)*math.pi/delta
            finite=float(np.sum((2*n/delta)/(p*p+masses*masses)))
            exact=n*math.tanh(p*delta)/p
            # For a positive decreasing f, sum from count to infinity is
            # bounded by integral from count-1 to infinity of (t+.5)^-2.
            bound=2*n*delta/(math.pi**2*(count-.5))
            residual=exact-finite
            check('positive_pole_remainder',max(-residual,residual-bound,0),2e-14,
                  dict(n=n,delta=delta,p=p,remainder=residual,bound=bound))
            pole_details.append(dict(n=n,delta=delta,p=p,remainder=residual,bound=bound))

data=json.loads((HERE/'BRANCHED_FAR_CAP_2026-09-09_RESULT.json').read_text())
adaptive=[];midpoints=[];warning_messages=[]
for bal in data['endpoint_balances']:
    n=bal['n'];delta=bal['refined_delta'];pot=m.Potential(n,delta,128)
    check('balance_length_order_convergence',abs(delta-bal['delta']),2e-10,dict(n=n))
    original=bal['cases'][1]['lowest']['energy']
    check('balance_lowest_energy_order_convergence',abs(bal['refined']['lowest']['energy']-original),2e-10,dict(n=n))
    midpoints.append(dict(n=n,delta_over_T=delta/m.T,jets=pot.jets(.5).tolist(),
        stationary_points=bal['refined']['stationary_points']))
    if n not in [2,4,64]:continue
    for x in [0,.25,.5,.75,1]:
        y,yp=4*x*(1-x),4*(1-2*x)
        def integrand(p,derivative):
            q,fw,fz=m.factors(p,n,delta)
            if derivative:
                return p**3*(-m.CM*q/(1+x*q)+m.CG*yp*(2*fw/(1+y*fw)+fz/(1+y*fz)))
            return p**3*(-m.CM*np.log1p(x*q)+m.CG*(2*np.log1p(y*fw)+np.log1p(y*fz)))
        results=[];errors=[]
        for derivative in [False,True]:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter('always',IntegrationWarning)
                value,err=quad(lambda p:integrand(p,derivative),0,np.inf,epsabs=2e-11,epsrel=2e-11,limit=400)
            warning_messages.extend(str(w.message) for w in caught)
            results.append(value);errors.append(err)
        diff=np.abs(np.array(results)-pot.jets(x)[:2])
        check('adaptive_energy_and_slope',float(max(diff)),2e-9,dict(n=n,x=x))
        adaptive.append(dict(n=n,x=x,values=results,error_estimates=errors,panel_difference=diff.tolist()))

lower=61423/1114112
small=[]
for n in [1,2,4,16,64]:
    delta=m.T/(16*n)
    def positive_integral(u):
        e=math.exp(-2*u);z=n*math.tanh(u*delta/m.T)
        return u**3*4*e*(1-z*z)/(1+e+z*(1-e))**2
    integral,err=quad(positive_integral,0,np.inf,epsabs=2e-11,epsrel=2e-11)
    check('small_branch_symmetric_theorem',max(lower-integral,0),0,dict(n=n,integral=integral,bound=lower))
    small.append(dict(n=n,delta_over_T=delta/m.T,dimensionless_integral=integral,
                      fermion_Vx_at_1=-m.CM*integral/m.T**4,error_estimate=err))
check('adaptive_integration_warnings',len(warning_messages),0)
out=dict(registration='BRANCHED_FAR_CAP_2026-09-09_VALIDATION_REGISTRATION.md',
    passed=sum(c['passed'] for c in checks),total=len(checks),checks=checks,
    matrix_comparisons=len(matrix_errors),matrix_max_log_error=max(matrix_errors),
    adaptive=adaptive,midpoints=midpoints,pole_remainders=pole_details,
    small_branch_region=small,integration_warnings=warning_messages,
    scope='Numerical validation supports exact identities; finite scans are not all-parameter exclusions.')
(HERE/'BRANCHED_FAR_CAP_2026-09-09_VALIDATION.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(passed=out['passed'],total=out['total'],matrix_error=out['matrix_max_log_error'],
    adaptive_max_error=max(max(r['panel_difference']) for r in adaptive),midpoints=midpoints,
    warnings=warning_messages),indent=2))
if out['passed']!=out['total']:sys.exit(1)
