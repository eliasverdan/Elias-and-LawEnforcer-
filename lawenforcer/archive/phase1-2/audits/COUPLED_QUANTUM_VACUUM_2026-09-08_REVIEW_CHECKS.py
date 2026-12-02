"""Independent exact integration/normalization and positivity controls."""
from pathlib import Path
import importlib.util,json,math,sys
import numpy as np
import sympy as s
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
spec=importlib.util.spec_from_file_location('cv_review_target',HERE/'COUPLED_QUANTUM_VACUUM_2026-09-08_CHECKS.py')
cv=importlib.util.module_from_spec(spec);spec.loader.exec_module(cv)
p=s.symbols('p',positive=True)
u=s.symbols('u',real=True)
checks={}
def exact(name,x):checks[name]=bool(s.simplify(s.expand_trig(x))==0)
# Integrate the scalar functions in the opposite coordinate u=1-r.
dP=s.sinh(p*u)/(p*s.cosh(p));dN=s.cosh(p*u)/(p*s.sinh(p))
intP=(s.cosh(p)-s.cosh(p*u))/(p*p*s.cosh(p))
intN=(s.sinh(p)-s.sinh(p*u))/(p*p*s.sinh(p))
targets=[(1-1/s.cosh(p))**2/(2*p**4),
         (s.Rational(1,2)-1/s.cosh(p)+p/(2*s.cosh(p)*s.sinh(p)))/p**4,
         (s.Rational(1,2)-p/(2*s.cosh(p)*s.sinh(p)))/p**4,
         1/(2*p**4)]
for name,fun,target in zip(['PP','PN','NP','NN'],[dP*intP,dP*intN,dN*intP,dN*intN],targets):
    exact('triangle_integral_'+name,s.integrate(fun,(u,0,1))-target)
theta,kap,wstar,cut,mu=s.symbols('theta kappa wstar Lambda mu',real=True)
W=s.cos(theta);U=kap*(W-wstar)**2
mass=s.diff(U,theta,2)/2
exact('fixed_target_harmonic_mass',mass.subs(wstar,W)-kap*s.sin(theta)**2)
exact('fixed_target_harmonic_mass_derivative',s.diff(mass,theta).subs(wstar,W)-3*kap*s.sin(theta)*s.cos(theta))
counter=kap*W*(W-wstar)*cut**2/(16*s.pi**2)
exact('counterterm_cancels_tadpole',s.diff(counter,theta).subs(wstar,W)
      +kap*s.sin(theta)*s.cos(theta)*cut**2/(16*s.pi**2))
dk=kap*cut**2/(16*s.pi**2);dw=-wstar*cut**2/(32*s.pi**2)
exact('parameter_counterterm_jet',dk*(W-wstar)**2-2*kap*dw*(W-wstar)-counter)
x=s.symbols('x',positive=True)
cw=x*x*(s.log(x/mu**2)-s.Rational(3,2))/(64*s.pi**2)
exact('real_scalar_CW_derivative',s.diff(cw,x)-x*(s.log(x/mu**2)-1)/(32*s.pi**2))

maxsupport=0.;maxfar=0.;maxbound=0.;minC=1e9
for angle in [.3,1.,1.4,2.6]:
    data=cv.setup(angle)
    maxfar=max(maxfar,abs(np.trace(data['P']@data['K'].conj().T)))
    for pp in [.05,.3,1.,4.,20.]:
        C=cv.Cmatrix(pp,data)
        maxsupport=max(maxsupport,abs(np.trace(C@data['K'].conj().T)))
        eig=np.linalg.eigvalsh(C)
        minC=min(minC,float(eig[0]))
        maxbound=max(maxbound,float(eig[-1])-pp/math.tanh(pp))
checks['far_projector_cancellation_multiangle']=maxfar<1e-13
checks['near_supported_C_cancellation_multiangle']=maxsupport<1e-13
checks['positive_C_multiangle']=minC>-1e-12
checks['Loewner_C_upper_bound_multiangle']=maxbound<1e-12
full=cv.setup(full=True);charged=cv.setup()
W=cv.g.W[7:,2:]
harm=np.zeros(11);harm[9]=1
checks['full_physical_trace']=abs(np.trace(full['K'])+2*math.cos(1))<1e-13
checks['charged_Hessian_is_full_restriction']=np.linalg.norm(W.conj().T@full['K']@W-charged['K'])<1e-12
checks['harmonic_K_has_only_own_component']=np.linalg.norm(full['K']@harm+math.cos(1)*harm/2)<1e-12 and np.linalg.norm(full['K'].T@harm+math.cos(1)*harm/2)<1e-12
restr=[];harmvals=[]
for pp in [.3,1.,4.]:
    G=cv.green(pp,.3,.7,full)
    restr.append(np.linalg.norm(W.conj().T@G@W-cv.green(pp,.3,.7,charged)))
    # The harmonic integral is independently checked by simple scalar integration.
    import scipy.integrate
    hvalue=scipy.integrate.quad(lambda tt:float(harm@cv.green(pp,.3,tt,full).real@harm),0,1,epsabs=1e-11,points=[.3])[0]
    harmvals.append(abs(hvalue-1/pp**2))
checks['full_Green_restricts_to_charged']=max(restr)<1e-10
checks['harmonic_resolvent_exact_pole']=max(harmvals)<1e-10
result=json.loads((HERE/'COUPLED_QUANTUM_VACUUM_2026-09-08_RESULT.json').read_text())
coef=result['retained_MSbar_muL1_tadpole_minimum']
aa=coef['kappa_squared_log_coefficient'];bb=coef['kappa_squared_constant_coefficient'];dd=coef['linear_kappa'];cc=coef['constant_term']
minimum=brentq(lambda kk:dd+kk*(2*aa*math.log(kk)+aa+2*bb),.01,20,xtol=1e-13)
minval=cc+dd*minimum+minimum**2*(aa*math.log(minimum)+bb)
checks['independent_bracketed_kappa_minimum']=abs(minimum-coef['kappa'])<1e-11
checks['retained_minimum_positive_margin']=minval>.1
out={'status':'PASS' if all(checks.values()) else 'FAIL','control_count':len(checks),
     'checks':{k:bool(v) for k,v in checks.items()},'sample_count':20,'max_near_support_trace':float(maxsupport),
     'max_far_projector_trace':float(maxfar),'minimum_C_eigenvalue':minC,
     'max_C_minus_bound_eigenvalue':maxbound,
     'full_to_charged_Green_max_error':max(restr),'harmonic_pole_max_error':max(harmvals),
     'independent_kappa_minimum':minimum,'independent_retained_minimum':minval,
     'scope':'Exact scalar kernel integrals and fixed-target jets; independent positivity/cancellation, full/charged and harmonic checks. Does not certify quadrature rounding.'}
(HERE/'COUPLED_QUANTUM_VACUUM_2026-09-08_REVIEW_RESULT.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(out,indent=2));assert all(checks.values()),checks
