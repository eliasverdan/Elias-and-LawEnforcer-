"""CC2012 control and explicitly limited decoupling diagnostics.
Source: arXiv:1208.1030 Eqs (13)-(20),(22),(35).
No PS beta functions, dynamical Majorana Yukawa, or precision pole matching.
Execute from scripts/, with all stdout/stderr saved in results/.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent / '_deps'))
import json
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

OUT = Path('../results')
MZ, V, LOW = 91.1876, 246.22, 172.6
INV_ALPHA, SW2, AS = 127.951, 0.23121, 0.118
LOOP = 16 * math.pi**2
BGAUGE = np.array([41/6, -19/6, -7.])
GZ = np.sqrt(4*math.pi*np.array([1/(INV_ALPHA*(1-SW2)), 1/(INV_ALPHA*SW2), AS]))
RECORD = {'scope': __doc__, 'inputs': dict(MZ=MZ,v=V,low_scale=LOW,inv_alpha=INV_ALPHA,sin2_theta=SW2,alpha_s=AS), 'root_trials': [], 'controls': [], 'diagnostics': []}

def clean(obj):
    if isinstance(obj, dict): return {str(k):clean(v) for k,v in obj.items()}
    if isinstance(obj, (list,tuple,np.ndarray)): return [clean(v) for v in obj]
    if isinstance(obj, (float,np.floating)): return float(obj) if np.isfinite(obj) else None
    if isinstance(obj, (int,np.integer)): return int(obj)
    if isinstance(obj, np.bool_): return bool(obj)
    return obj

def save():
    OUT.joinpath('canonical_higgs_running.json').write_text(json.dumps(clean(RECORD), indent=2, allow_nan=False), encoding='utf-8')

def gauge(mu):
    return 1/np.sqrt(1/GZ**2-2*BGAUGE*math.log(mu/MZ)/LOOP)

def boundary(n, cutoff):
    gs = gauge(cutoff)
    g = gs[1]  # Declared choice; no exact unification assumed.
    return np.r_[gs, 2*g/math.sqrt(3+n), 2*g*math.sqrt(n/(3+n)), 4*g*g*(3+n*n)/(3+n)**2, 8*g*g*n/(3+n), 8*g*g]

def beta(t, z):
    gy,g2,g3,yt,yn,h,p,s = z
    y2, n2 = yt*yt, yn*yn
    gauge_scalar = 3*gy*gy+9*g2*g2
    return np.r_[BGAUGE*np.array([gy,g2,g3])**3,
        yt*(4.5*y2+n2-17/12*gy*gy-9/4*g2*g2-8*g3*g3),
        yn*(3*y2+2.5*n2-3/4*gy*gy-9/4*g2*g2),
        (12*y2+4*n2-gauge_scalar)*h+24*h*h+2*p*p+3/8*(gy**4+2*gy*gy*g2*g2+3*g2**4)-6*y2*y2-2*n2*n2,
        p*(6*y2+2*n2-gauge_scalar/2+12*h+6*s+8*p),
        8*p*p+18*s*s]/LOOP

def beta_sm_explicit(z):
    gy,g2,g3,yt,h = z
    return np.r_[BGAUGE*np.array([gy,g2,g3])**3,
        yt*(4.5*yt*yt-17/12*gy*gy-9/4*g2*g2-8*g3*g3),
        24*h*h+(12*yt*yt-3*gy*gy-9*g2*g2)*h-6*yt**4+3/8*(gy**4+2*gy*gy*g2*g2+3*g2**4)]/LOOP

def integrate(z,hi,lo,method='DOP853',tol=2e-11):
    sol=solve_ivp(beta,(math.log(hi),math.log(lo)),z,method=method,rtol=tol,atol=tol/100,dense_output=True,max_step=0.3)
    if not sol.success: raise RuntimeError(sol.message)
    return sol

def effective(z): return float(z[5]-z[6]**2/z[7])
def mh_of(lam): return math.sqrt(2*V*V*lam) if lam>=0 else float('nan')

def summary(sol, full=True):
    z=sol.y[:,-1]
    samples=sol.sol(np.linspace(sol.t[0],sol.t[-1],501))
    lam=effective(z) if full else z[5]
    alpha_s=z[2]**2/(4*math.pi)
    r={'endpoint':z,'lambda_effective':lam,'higgs_running_tree_proxy_GeV':mh_of(lam),
       'top_running_proxy_GeV':V*z[3]/math.sqrt(2),
       'top_leading_QCD_pole_proxy_GeV':V*z[3]/math.sqrt(2)*(1+4*alpha_s/(3*math.pi)),
       'max_abs_coupling':float(np.max(np.abs(samples))),
       'analytic_gauge_max_error':float(np.max(np.abs(z[:3]-gauge(math.exp(sol.t[-1])))))}
    if full:
        h,p,s=samples[5:8]
        r.update(min_lambda_h=float(h.min()),min_lambda_hs=float(p.min()),min_lambda_s=float(s.min()),
            min_copositivity_margin=float(np.min(p+np.sqrt(np.maximum(h*s,0)))),
            endpoint_mixed_determinant=float(z[5]*z[7]-z[6]**2),
            min_formal_effective_quartic=float(np.min(h-p*p/s)),
            mass_reduction_factor=math.sqrt(lam/z[5]) if lam>=0 and z[5]>0 else None)
    else: r['min_SM_quartic']=float(samples[5].min())
    return r

def run_control(n,u,lo=MZ,method='DOP853',tol=2e-11):
    cutoff=MZ*math.exp(u)
    z0=boundary(n,cutoff)
    sol=integrate(z0,cutoff,lo,method,tol)
    return sol,dict(n=n,u=u,cutoff_GeV=cutoff,initial=z0,**summary(sol))

def find_roots(fn,target,tag):
    target_lam=target**2/(2*V*V)
    trials=[]
    def value(n):
        try:
            lam=fn(float(n))
        except RuntimeError as exc:
            trials.append({'n':float(n),'status':'INTEGRATION FAILED; no finite endpoint', 'reason':str(exc)})
            return float('nan')
        trials.append({'n':float(n),'lambda_low':float(lam)})
        return lam-target_lam
    grid=np.linspace(.1,5.,50)
    vals=[value(n) for n in grid]
    roots=[]
    for a,b,fa,fb in zip(grid[:-1],grid[1:],vals[:-1],vals[1:]):
        if np.isfinite(fa) and np.isfinite(fb) and fa*fb<0:
            roots.append(float(brentq(value,a,b,xtol=2e-12)))
    RECORD['root_trials'].append(dict(tag=tag,target_GeV=target,trials=trials,roots=roots))
    save()
    return roots

def decoupled(n,u,threshold,match_factor=1.):
    cutoff=MZ*math.exp(u)
    matching=threshold*match_factor
    if not LOW < matching < cutoff: raise ValueError('Threshold outside EFT interval')
    upper=integrate(boundary(n,cutoff),cutoff,matching)
    at=upper.y[:,-1].copy()
    below=at.copy(); below[5]=effective(at); below[4]=0.; below[6:8]=0.
    lower=integrate(below,matching,LOW)
    w=threshold/math.sqrt(2*at[7])
    r=dict(n=n,u=u,threshold_GeV=threshold,matching_scale_GeV=matching,match_factor=match_factor,
        upper=summary(upper),lower=summary(lower,False),
        w_leading_GeV=w,required_Majorana_yukawa_if_MN_equals_Ms=threshold/w,
        mixing_angle_leading=at[6]*V/(at[7]*w) if effective(at)>0 else None,
        local_matching_mixed_vacuum_positive=bool(effective(at)>0),
        tree_matching_jump=float(at[6]**2/at[7]))
    r['passes_necessary_stability_diagnostics']=bool(r['local_matching_mixed_vacuum_positive'] and r['lower']['min_SM_quartic']>0 and r['upper']['min_lambda_h']>0 and r['upper']['min_lambda_s']>0 and r['upper']['min_copositivity_margin']>0)
    return r

def report(tag,r):
    print(tag,json.dumps(clean(r),sort_keys=True),flush=True)

def main():
    print(__doc__,flush=True)
    print('INPUTS',json.dumps(RECORD['inputs']),flush=True)
    checks={}
    z=np.array([.36,.65,1.1,.94,0.,.13,0.,0.])
    err=np.max(np.abs(beta(0,z)[[0,1,2,3,5]]-beta_sm_explicit(z[[0,1,2,3,5]])))
    checks['SM_beta_reduction_error']=float(err)
    checks['SM_beta_reduction_PASS']=bool(err<1e-14)
    fitted=[]
    for u in [25.,30.,35.]:
        roots=find_roots(lambda n:effective(run_control(n,u)[0].y[:,-1]),125.5,f'CC2012_u{u}')
        print('B1_ROOTS',u,roots,flush=True)
        for n in roots:
            sol,r=run_control(n,u)
            gs=boundary(n,r['cutoff_GeV'])[:3]
            r['gauge_GUT_normalized_cutoff']=[math.sqrt(5/3)*gs[0],gs[1],gs[2]]
            r['gauge_max_relative_mismatch']=float((max(r['gauge_GUT_normalized_cutoff'])-min(r['gauge_GUT_normalized_cutoff']))/gs[1])
            r['B1_PASS']=bool(abs(r['higgs_running_tree_proxy_GeV']-125.5)<1e-4 and r['endpoint_mixed_determinant']>0 and min(r['min_lambda_h'],r['min_lambda_hs'],r['min_lambda_s'])>0)
            RECORD['controls'].append(r); fitted.append(r);report('B1',r);save()
            np.savez(OUT/f'canonical_higgs_control_u{int(u)}.npz',log_mu=np.linspace(sol.t[0],sol.t[-1],501),states=sol.sol(np.linspace(sol.t[0],sol.t[-1],501)))
        for n in [1.,2.07]:
            sol,r=run_control(n,u)
            reduced0=boundary(n,r['cutoff_GeV']);reduced0[5]=effective(reduced0);reduced0[6:8]=0.
            reduced=integrate(reduced0,r['cutoff_GeV'],MZ)
            r['early_match_reduced_proxy']=summary(reduced,False)
            RECORD['diagnostics'].append(r);report('B2',r);save()
    checks['B1_all_three_scales_PASS']=bool(len(fitted)==3 and all(r['B1_PASS'] for r in fitted))
    if fitted:
        chosen=min(fitted,key=lambda r:abs(r['u']-30))
        a,ra=run_control(chosen['n'],chosen['u'])
        b,rb=run_control(chosen['n'],chosen['u'],method='RK45',tol=2e-12)
        checks['solver_endpoint_max_error']=float(np.max(np.abs(a.y[:,-1]-b.y[:,-1])))
        checks['solver_higgs_mass_error_GeV']=abs(ra['higgs_running_tree_proxy_GeV']-rb['higgs_running_tree_proxy_GeV'])
        checks['solver_PASS']=checks['solver_endpoint_max_error']<1e-7 and checks['solver_higgs_mass_error_GeV']<1e-4
        checks['gauge_error']=max(r['analytic_gauge_max_error'] for r in fitted)
        checks['gauge_PASS']=checks['gauge_error']<1e-8
    RECORD['thresholds']=[]
    for threshold in [1e3,1e6,1e9,1e12,4.23e13]:
        roots=find_roots(lambda n:decoupled(n,30.,threshold)['lower']['lambda_effective'],125.20,f'decoupling_M{threshold}')
        print('C1_ROOTS',threshold,roots,flush=True)
        if not roots: RECORD['thresholds'].append(dict(threshold_GeV=threshold,status='NO ROOT IN FROZEN RANGE'))
        for n in roots:
            r=decoupled(n,30.,threshold);RECORD['thresholds'].append(r);report('C1',r);save()
            if threshold==1e9:
                RECORD['matching_variation']=[]
                for factor in [.5,1.,2.]:
                    varied=decoupled(n,30.,threshold,factor)
                    RECORD['matching_variation'].append(varied);report('C2',varied);save()
    RECORD['checks']=checks;save();report('CHECKS',checks)
    print('NO PS FIT; NO POLE-MASS PREDICTION; NO COMPLETE VACUUM-STABILITY CERTIFICATE',flush=True)
    if not all(v for k,v in checks.items() if k.endswith('PASS')): raise SystemExit('A FROZEN CONTROL FAILED: inspect saved results')

if __name__=='__main__': main()



