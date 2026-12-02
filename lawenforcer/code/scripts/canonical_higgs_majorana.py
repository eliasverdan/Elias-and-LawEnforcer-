"""Dynamical-Majorana extension; conditional one-loop SM+real-singlet EFT.
Source: arXiv:1608.00087 Eqs (1),(19),(39)-(44), translated explicitly.
Common-scale tree matching; no PS evolution or precision pole matching.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'_deps'))
import json,math
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq,least_squares
import canonical_higgs_running as C

OUT=Path('../results')
R={'scope':__doc__,'checks':{},'fits':[],'failed_trials':[],'root_trials':[]}

def save():OUT.joinpath('canonical_higgs_majorana.json').write_text(json.dumps(C.clean(R),indent=2,allow_nan=False),encoding='utf-8')
def say(tag,r):print(tag,json.dumps(C.clean(r),sort_keys=True),flush=True)

def beta(t,z):
    base=C.beta(t,z[:8]);yn,p,s,f=z[4],z[6],z[7],z[8]
    base[4]+=yn*f*f/2/C.LOOP
    base[6]+=(2*p*f*f-4*f*f*yn*yn)/C.LOOP
    base[7]+=(4*s*f*f-4*f**4)/C.LOOP
    return np.r_[base,f*(4*f*f+2*yn*yn)/C.LOOP]

def exact_controls():
    gy,g2,g3,yt,yn,h,p,s,f=sp.symbols('gy g2 g3 yt yn h p s f',real=True)
    gauge=3*gy*gy+9*g2*g2
    ccH=(12*yt*yt+4*yn*yn-gauge)*h+24*h*h+2*p*p+sp.Rational(3,8)*(gy**4+2*gy*gy*g2*g2+3*g2**4)-6*yt**4-2*yn**4
    ccP=p*(6*yt*yt+2*yn*yn-gauge/2+12*h+6*s+8*p)
    ccS=8*p*p+18*s*s
    ccN=yn*(3*yt*yt+sp.Rational(5,2)*yn*yn-sp.Rational(3,4)*gy*gy-sp.Rational(9,4)*g2*g2)
    LH,LP,LS,Y=sp.symbols('LH LP LS Y',real=True)
    convert={LH:2*h,LP:2*p,LS:2*s,Y:f/2}
    sourceH=LH*(12*LH-gauge+12*yt*yt+4*yn*yn)+sp.Rational(9,4)*g2**4+sp.Rational(3,2)*g2*g2*gy*gy+sp.Rational(3,4)*gy**4-12*yt**4+LP*LP-4*yn**4
    sourceP=LP*(6*LH-gauge/2+6*yt*yt+4*LP+3*LS+2*yn*yn+8*Y*Y)-32*Y*Y*yn*yn
    sourceS=LS*(9*LS+16*Y*Y)+4*LP*LP-128*Y**4
    sourceN=ccN+2*Y*Y*yn
    sourceY=Y*(16*Y*Y+2*yn*yn)
    expected=[ccH,ccP+2*p*f*f-4*f*f*yn*yn,ccS+4*s*f*f-4*f**4,ccN+yn*f*f/2,f*(4*f*f+2*yn*yn)]
    converted=[sourceH.subs(convert)/2,sourceP.subs(convert)/2,sourceS.subs(convert)/2,sourceN.subs(convert),2*sourceY.subs(convert)]
    residuals=[sp.simplify(a-b) for a,b in zip(converted,expected)]
    R['source_conversion_residuals']=list(map(str,residuals))
    R['checks']['source_conversion_PASS']=all(r==0 for r in residuals)
    z=np.array([.36,.65,1.1,.94,.5,.2,.1,.3,0.])
    err=float(np.max(np.abs(beta(0,z)[:8]-C.beta(0,z[:8]))))
    R['checks']['zero_Majorana_reduction_error']=err
    R['checks']['zero_Majorana_reduction_PASS']=err<1e-14
    eff=h-p*p/s
    chain=ccH-2*p/s*ccP+p*p/s**2*ccS
    reduced=ccH.subs(p,0).subs(h,eff)
    R['E4_effective_beta_minus_early_reduced_beta_times_16pi2']=str(sp.factor(chain-reduced))
    R['E4_Majorana_addition_to_effective_beta_times_16pi2']=str(sp.factor(-2*p/s*(2*p*f*f-4*f*f*yn*yn)+p*p/s**2*(4*s*f*f-4*f**4)))
    say('E1_SYMBOLIC',R['source_conversion_residuals']);say('E4', {k:v for k,v in R.items() if k.startswith('E4')});save()

def evolve(n,MS,u=30.,method='DOP853',tol=2e-11,with_trajectory=False):
    cutoff=C.MZ*math.exp(u)
    if not C.LOW<MS<cutoff:raise RuntimeError('scale outside interval')
    z=C.boundary(n,cutoff);z=np.r_[z,2*z[1]]
    upper=solve_ivp(beta,(math.log(cutoff),math.log(MS)),z,method=method,rtol=tol,atol=tol/100,dense_output=True,max_step=.3)
    if not upper.success:raise RuntimeError('upper: '+upper.message)
    at=upper.y[:,-1]
    if at[7]<=0:raise RuntimeError('nonpositive singlet quartic: cannot infer radial mass and vev')
    w=MS/math.sqrt(2*at[7]);MN=at[8]*w
    if MN<=0:raise RuntimeError('nonpositive Majorana mass')
    leff=C.effective(at)
    low0=at[:8].copy();low0[5]=leff;low0[4]=0.;low0[6:8]=0.
    lower=C.integrate(low0,MS,C.LOW,method=method,tol=tol)
    low=C.summary(lower,False)
    samples=upper.sol(np.linspace(upper.t[0],upper.t[-1],501));hs,ps,ss=samples[5:8]
    cp=ps+np.sqrt(np.maximum(hs*ss,0))
    report={'n':n,'u':u,'cutoff_GeV':cutoff,'scalar_mass_GeV':MS,'initial':z,'matching_couplings':at,
        'w_GeV':w,'Majorana_mass_GeV':MN,'MN_over_MS':MN/MS,'log_MN_over_MS':math.log(MN/MS),
        'matching_lambda_SM':leff,'matching_tree_determinant':at[5]*at[7]-at[6]**2,
        'min_lambda_h_above':float(hs.min()),'min_lambda_s_above':float(ss.min()),'min_copositivity_margin_above':float(cp.min()),
        'max_abs_coupling_above':float(np.max(np.abs(samples))),
        'lower':low,'seesaw_matching_proxy_eV':at[4]**2*C.V*C.V/(2*MN)*1e9,
        'necessary_stability_diagnostics_pass':bool(leff>0 and low['min_SM_quartic']>0 and hs.min()>0 and ss.min()>0 and cp.min()>0),
        'mixing_angle_leading_if_local_vacuum_positive':float(at[6]*C.V/(at[7]*w)) if leff>0 else None}
    if with_trajectory:
        np.savez(OUT/'canonical_higgs_majorana_joint_trajectory.npz',above_log_mu=np.linspace(upper.t[0],upper.t[-1],501),above_states=samples,
            below_log_mu=np.linspace(lower.t[0],lower.t[-1],501),below_states=lower.sol(np.linspace(lower.t[0],lower.t[-1],501)))
    return report

def massroot(MS):
    trials=[];target=125.20**2/(2*C.V*C.V)
    def fn(n):
        try:
            r=evolve(float(n),MS);val=r['lower']['lambda_effective']-target
            trials.append({'n':float(n),'residual_lambda':val})
            return val
        except RuntimeError as exc:
            fail={'n':float(n),'MS':MS,'reason':str(exc)}
            R['failed_trials'].append(fail);trials.append(fail);return float('nan')
    grid=np.linspace(.1,5.,50);values=[fn(n) for n in grid];roots=[]
    for a,b,fa,fb in zip(grid[:-1],grid[1:],values[:-1],values[1:]):
        if np.isfinite(fa) and np.isfinite(fb) and fa*fb<0:roots.append(float(brentq(fn,a,b,xtol=2e-12)))
    R['root_trials'].append({'MS':MS,'trials':trials,'roots':roots});save()
    return roots

def main():
    print(__doc__,flush=True);exact_controls()
    for MS in [1e3,1e6,1e9,1e12,4.23e13]:
        roots=massroot(MS);print('E2_ROOTS',MS,roots,flush=True)
        for n in roots:
            r=evolve(n,MS);R['fits'].append(r);say('E2',r);save()
    # Test integrator consistency at a successful fitted point.
    if R['fits']:
        chosen=R['fits'][min(2,len(R['fits'])-1)]
        a=evolve(chosen['n'],chosen['scalar_mass_GeV'])
        b=evolve(chosen['n'],chosen['scalar_mass_GeV'],method='RK45',tol=2e-12)
        err=max(float(np.max(np.abs(np.array(a['matching_couplings'])-np.array(b['matching_couplings'])))),float(np.max(np.abs(np.array(a['lower']['endpoint'])-np.array(b['lower']['endpoint'])))))
        merr=abs(a['lower']['higgs_running_tree_proxy_GeV']-b['lower']['higgs_running_tree_proxy_GeV'])
        R['checks'].update(solver_endpoint_max_error=err,solver_mass_error_GeV=merr,solver_PASS=bool(err<1e-7 and merr<1e-4))
    trials=[]
    target=125.20**2/(2*C.V*C.V)
    def joint(x):
        n,logM=x
        try:
            r=evolve(float(n),math.exp(float(logM)))
            vals=[(r['lower']['lambda_effective']-target)/target,math.log(r['seesaw_matching_proxy_eV']/.05)]
            trials.append(dict(n=float(n),logM=float(logM),residuals=vals))
            return vals
        except RuntimeError as exc:
            trials.append(dict(n=float(n),logM=float(logM),failure=str(exc)))
            return [100.,100.]
    fit=least_squares(joint,[2.,math.log(1e14)],bounds=([.1,math.log(1e3)],[5.,math.log(.8*C.MZ*math.exp(30))]),xtol=1e-11,ftol=1e-11,gtol=1e-11,max_nfev=100)
    result=evolve(float(fit.x[0]),math.exp(float(fit.x[1])),with_trajectory=True)
    result['optimizer_success']=bool(fit.success);result['optimizer_message']=str(fit.message)
    result['higgs_residual_GeV']=result['lower']['higgs_running_tree_proxy_GeV']-125.20
    result['log_neutrino_residual']=math.log(result['seesaw_matching_proxy_eV']/.05)
    result['both_targets_fitted']=bool(abs(result['higgs_residual_GeV'])<1e-3 and abs(result['log_neutrino_residual'])<1e-4)
    R['joint_fit']=result;R['joint_fit_trials']=trials
    say('E3_JOINT',result);say('CHECKS',R['checks']);save()
    print('Conditional one-loop EFT only. Mass fit and stability are separate. No PS embedding or precision mass prediction.',flush=True)
    if not all(v for k,v in R['checks'].items() if k.endswith('PASS')):raise SystemExit('E1 control failed')

if __name__=='__main__':main()
