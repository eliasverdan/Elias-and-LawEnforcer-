"""Independent algebra and convergence validation; preserves the original scan."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,importlib.util,json,math,sys
sys.dont_write_bytecode=True
parser=argparse.ArgumentParser();parser.add_argument('--deps');args=parser.parse_args()
if args.deps:sys.path.insert(0,args.deps)
import numpy as np
import sympy as s
import mpmath as mp
from scipy.integrate import quad
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent;PFX='PROTECTED_PARENT_VACUUM_2026-09-09'
spec=importlib.util.spec_from_file_location('protected_vacuum_validation_model',HERE/(PFX+'_MODEL.py'))
model=importlib.util.module_from_spec(spec);spec.loader.exec_module(model)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
protected=[PFX+suf for suf in ['_REGISTRATION.md','_VALIDATION_REGISTRATION.md','_MASS_EXTENSION_REGISTRATION.md','_MODEL.py','_CHECKS.py','_RESULT.json']]
before={n:sha(HERE/n) for n in protected};checks={}
def check(n,v):
    checks[n]=bool(v)
    if not v:raise AssertionError(n)

# Exact algebra behind the written endpoint-envelope and barrier proof.
g,P,U,V=s.symbols('g P U V',positive=True)
ratio=(g*g+V*g+P)/(g*g+U*g+P)
check('endpoint_ratio_derivative_optimizer_identity',s.simplify(s.diff(ratio,g)-(V-U)*(P-g*g)/(g*g+U*g+P)**2)==0)
u,v=s.symbols('u v',positive=True)
f=(u+v)/(1+u*v)
check('envelope_corner_monotonicity_transcription',s.simplify(s.diff(f,u)-(1-v*v)/(1+u*v)**2)==0 and s.simplify(s.diff(f,v)-(1-u*u)/(1+u*v)**2)==0)
x,a=s.symbols('x a',positive=True)
j=s.log(1+x*a)-x*s.log(1+a)
check('Jensen_gap_exact_derivative',s.simplify(s.diff(j,a)-x*(1-x)*a/((1+a)*(1+x*a)))==0)
R=s.symbols('R',positive=True)
jr=lambda rr,xx:s.log(1-xx+xx*rr)-xx*s.log(rr)
check('Jensen_reciprocal_endpoint_identity',s.simplify(s.expand_log(jr(1/R,x)-jr(R,1-x),force=True))==0)
h1=s.Rational(3,2)*(1-s.Rational(1,2)**5)
check('geometric_series_integral_constant',h1==s.Rational(93,64))
gauge_h1=s.Rational(3,16)*(2*s.Rational(1,2)+s.Rational(4,5))*4
check('gauge_concavity_lower_bound_coefficient',gauge_h1==s.Rational(27,20))
net_zeta5=(gauge_h1+6)*h1
check('fermion_gauge_multiplicity_combination',net_zeta5==s.Rational(13671,1280))
lower=net_zeta5*s.Rational(33,32)-9*s.Rational(263,216)
check('strict_barrier_has_positive_rational_lower_bound',lower==s.Rational(6869,122880) and lower>0)

# Massive transfer and response identities (no massive vacuum scan).
pp,mm,kk,sh,ch,z=s.symbols('p M k sinh cosh z',positive=True)
aa=ch+mm*sh/kk;dd=ch-mm*sh/kk;tt=pp*sh/kk
check('massive_transfer_determinant_identity',s.simplify((aa*dd-tt*tt).subs(kk**2,pp**2+mm**2)-(ch*ch-sh*sh))==0)
A,T=s.symbols('A T',positive=True);D=(1+T*T)/A
responses=[(T+z*A)/(D+z*T),(A+z*T)/(T+z*D),(T+z*D)/(A+z*T),(D+z*T)/(T+z*A)]
derivatives=[1/(D+z*T)**2,-1/(T+z*D)**2,1/(A+z*T)**2,-1/(T+z*A)**2]
check('four_massive_polarized_response_derivatives',all(s.simplify(s.diff(rr,z)-der)==0 for rr,der in zip(responses,derivatives)))
check('massive_response_ranges_transcription',[(s.simplify(rr.subs(z,0)),s.simplify(s.limit(rr,z,s.oo))) for rr in responses]
    ==[(T/D,A/T),(A/T,T/D),(T/A,D/T),(D/T,T/A)])
check('massive_condition_number_identity',s.simplify(A*D/T**2-(1+1/T**2))==0)
c_massless=s.sqrt(1+T*T)
r_massless=(T+z*c_massless)/(c_massless+z*T)
check('registered_massless_transfer_and_response_limits',
    s.simplify(aa.subs(mm,0).subs(kk,pp)-ch)==0 and s.simplify(dd.subs(mm,0).subs(kk,pp)-ch)==0
    and s.simplify(tt.subs(kk,pp)-sh)==0
    and all(s.simplify(rr.subs(A,c_massless)-expected)==0 for rr,expected in zip(responses,[r_massless,1/r_massless,r_massless,1/r_massless])))

saved=json.loads((HERE/(PFX+'_RESULT.json')).read_text(encoding='utf-8'))
low,high=model.Potential(64),model.Potential(128)
comparisons=[]
print('Comparing orders64/128 for all206 saved cases.',flush=True)
for row in saved['baseline']+saved['contrast']:
    params=tuple(row[k] for k in ['eta','a','b','lam'])
    lo=low.classify(params)
    differences=[abs(row['endpoints'][i][key]-lo['endpoints'][i][key]) for i in [0,1] for key in ['energy','curvature_theta']]
    same_stationary=len(lo['stationary_points'])==len(row['stationary_points'])
    if same_stationary:
        differences += [abs(a[key]-b[key]) for a,b in zip(row['stationary_points'],lo['stationary_points']) for key in ['theta','energy','curvature_theta']]
    comparisons.append(dict(params=params,max_error=max(differences),same_stationary_count=same_stationary,
        same_lowest_endpoint=lo['lowest']['theta']==row['lowest']['theta']))
check('all206_quadrature_comparisons_agree',len(comparisons)==206 and all(r['same_stationary_count'] and r['same_lowest_endpoint'] for r in comparisons)
    and max(r['max_error'] for r in comparisons)<2e-8)

adaptive=[]
for params in [(.1,.1,.1,1),(.1,.1,1,1),(1,1,.1,.5)]:
    qh=high.prepare(*params)
    for xx in [0.,.5,1.]:
        for order in [0,1]:
            def integrand(p):
                if p==0:return 0.
                q=float(model.slope_q(p,*params));fw,fz=model.gauge_factors(p);y=4*xx*(1-xx)
                if order==0:return p**3*(-model.CM*math.log1p(xx*q)+model.CG*(2*math.log1p(y*fw)+math.log1p(y*fz)))
                return p**3*(-model.CM*q/(1+xx*q)+4*(1-2*xx)*model.CG*(2*fw/(1+y*fw)+fz/(1+y*fz)))
            value,error=quad(integrand,0.,32.,epsabs=2e-11,epsrel=2e-11,points=[.01,.05,.2,.5,1,2,4,8,16],limit=300)
            difference=value-high.jets(xx,qh)[order]
            adaptive.append(dict(params=params,x=xx,derivative_order=order,value=value,error_estimate=error,difference=float(difference)))
check('independent_adaptive_integrals_include_omitted_IR',max(abs(r['difference']) for r in adaptive)<2e-9)

mp.mp.dps=70;polylog_checks=[]
for theta in [.4,1.1,math.pi/2,2.5]:
    tt=mp.mpf(str(theta));y=mp.sin(tt)**2
    aw=mp.acos(1-y);az=mp.acos(1-mp.mpf('1.6')*y)
    S5=lambda angle:mp.zeta(5)-mp.re(mp.polylog(5,mp.exp(1j*angle)))
    exact=9*(2*S5(aw)+S5(az))/(64*mp.pi**2*mp.mpf('1.25')**4)
    x=math.sin(theta/2)**2
    approximate=high.jets(x,np.zeros_like(high.p))[0]
    polylog_checks.append(dict(theta=theta,exact=mp.nstr(exact,35),difference=float(exact)-approximate))
check('independent_gauge_polylog_integral_agrees',max(abs(r['difference']) for r in polylog_checks)<1e-11)

transition_checks=[]
for row in saved['transitions']:
    eta,a,lam,side=row['eta'],row['a'],row['lam'],row['endpoint']
    left,right=map(math.log,row['b_bracket'])
    root=math.exp(brentq(lambda bb:low.slopes(eta,a,math.exp(bb),lam)[side],left,right,xtol=1e-12))
    transition_checks.append(dict(params=(eta,a,lam),endpoint=side,order128_root=row['root_b'],order64_root=root,difference=root-row['root_b']))
check('six_endpoint_thresholds_converge',len(transition_checks)==6 and max(abs(r['difference']) for r in transition_checks)<2e-8)

figure_path=None;figure_error=None
try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    theta=np.linspace(0,math.pi,401);xx=np.sin(theta/2)**2
    fig,axes=plt.subplots(1,2,figsize=(10.4,4.2),constrained_layout=True)
    examples=[((.1,.1,.1,1),'Equal far kinetics: a=b=0.1'),((.1,.1,1.,1),'Remote contrast: a=0.1, b=1'),((.1,.1,3.,1),'Remote contrast: a=0.1, b=3')]
    for params,label in examples:
        q=high.prepare(*params);values=np.array([high.jets(x,q)[0] for x in xx]);end=values[-1]
        axes[0].plot(theta/math.pi,values,label=label,lw=2)
        axes[1].plot(theta/math.pi,values-xx*end,lw=2)
    bound=float((mp.mpf(13671)/1280*mp.zeta(5)-9*mp.zeta(3))/(mp.pi**2*mp.mpf('1.25')**4))
    axes[1].plot(theta/math.pi,bound*xx*(1-xx),'k--',lw=1.5,label='Analytic lower bound, all allowed inputs')
    for ax in axes:
        ax.axhline(0,color='#888888',lw=.7);ax.set_xlabel(r'$\theta/\pi$');ax.grid(alpha=.2)
    axes[0].set_ylabel(r'$[V(\theta)-V(0)]L_0^4$');axes[0].set_title('Registered examples');axes[0].legend(fontsize=8)
    axes[1].set_ylabel(r'$[V(x)-(1-x)V(0)-xV(1)]L_0^4$');axes[1].set_title('Every interior point is above the endpoint chord');axes[1].legend(fontsize=8)
    fig.suptitle('Protected junction: the minimum stays at an electroweak-symmetric endpoint',fontsize=11)
    figure_path=HERE/(PFX+'_POTENTIAL.png');fig.savefig(figure_path,dpi=180);plt.close(fig)
except ImportError as exc:figure_error=str(exc)

for name in protected:check('preserved_'+name,sha(HERE/name)==before[name])
out=dict(status='ANALYTIC_NO_INTERIOR_GLOBAL_VACUUM_AND_NUMERICAL_SCAN_VALIDATED',generated_utc=datetime.now(timezone.utc).isoformat(),
    checks=checks,check_count=len(checks),quadrature_comparisons=comparisons,adaptive_controls=adaptive,gauge_polylog_controls=polylog_checks,
    transition_controls=transition_checks,
    theorem=dict(coefficient='[(13671/1280) zeta(5) - 9 zeta(3)] / (pi^2 T^4)',
        rigorous_lower_coefficient='6869 / (122880 pi^2 T^4)',
        coefficient_at_T_1_25=mp.nstr((mp.mpf(13671)/1280*mp.zeta(5)-9*mp.zeta(3))/(mp.pi**2*mp.mpf('1.25')**4),30),
        scope='All positive boundary kinetic lengths and finite universal complex bridge, arbitrary real constant H/family-scalar bulk masses, three families, homogeneous gauge densities and minimal welded gauge action. Excludes interior global minima; not all metastable local minima.'),
    figure_path=str(figure_path) if figure_path else None,figure_error=figure_error,
    inputs_sha256=before,source_sha256=sha(Path(__file__)))
(HERE/(PFX+'_VALIDATION.json')).write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(status=out['status'],check_count=len(checks),max_quadrature_error=max(r['max_error'] for r in comparisons),
    max_adaptive_difference=max(abs(r['difference']) for r in adaptive),theorem=out['theorem'],figure_path=out['figure_path'],figure_error=figure_error),indent=2),flush=True)
