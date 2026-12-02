"""Actual charged-selector vacuum insertion on the coupled A1 resolvent."""
from pathlib import Path
import hashlib,importlib.util,json,math,sys
import numpy as np
import sympy as sp
from scipy.special import lambertw
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
spec=importlib.util.spec_from_file_location('cqv_scalar',HERE/'SCALAR_PHOTON_COMPLETION_2026-09-08_CHECKS.py')
old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
g=old.g

def setup(theta=1.,Bscale=1.,full=False):
    dat=old.data(theta)
    if full:
        U=g.gauge.long_wilson_rotation(theta)
        F=U[:,list(range(6))+[10]];P=F@F.T;N=np.eye(11)-P
        basis=g.gauge.so5_basis();T=g.gauge.antisymmetric_generator(3,4)
        W=old.expm(-theta*T);e5=np.eye(5)[:,4]
        K=np.zeros((11,11))
        K[:10,:10]=np.array([[e5@W@a@bb@e5/2 for bb in basis] for a in basis])
        return {'theta':theta,'P':P,'N':N,'K':K,'Jl':g.R[7:],'Js':g.R[:7],
                'Bc':g.B*Bscale,'rho_s':np.diag(g.arr['density_s'])}
    P=dat['far']@dat['far'].conj().T;N=np.eye(3)-P
    return {'theta':theta,'P':P,'N':N,'K':dat['Kplus'],'Jl':g.J[2:],'Js':g.J[:2],'Bc':g.Bc*Bscale,'rho_s':4*np.eye(2)}

def Cmatrix(p,d):
    P,N,Jl,Js,B=d['P'],d['N'],d['Jl'],d['Js'],d['Bc']
    D0=(math.tanh(p)*P+N/math.tanh(p))/p
    M=(math.tanh(p/4)/p)*(Js.conj().T@d['rho_s']@Js)+Jl.conj().T@D0@Jl+B/p**2
    return Jl@np.linalg.solve(M,Jl.conj().T)

def trace_remainder(p,d):
    """T(p)+cos(theta)/(2p²), written without its UV cancellation."""
    P,N,K=d['P'],d['N'],d['K'];C=Cmatrix(p,d)
    em=math.exp(-p);sech=2*em/(1+em*em)
    q=2*p*em*em/(1-em**4) # p/(2 cosh(p)sinh(p))
    coeff=[-sech+.5*sech**2,-sech+q,-q]
    val=coeff[0]*(P@C@P)+coeff[1]*(P@C@N)+coeff[2]*(N@C@P)
    return -2*np.trace(val@K.conj().T).real/p**4

def integral(d,order=48,Pmax=30.):
    x,w=np.polynomial.legendre.leggauss(order);total=0.
    bounds=[0.,.01,.1,.5,1.,2.,4.,8.,16.,Pmax]
    for lo,hi in zip(bounds,bounds[1:]):
        for xx,ww in zip(x,w):
            p=(xx+1)*(hi-lo)/2+lo
            total+=ww*(hi-lo)/2*p**3*trace_remainder(float(p),d)
    return float(total)

def integral_tail(P,dim=3):
    return 4*dim/math.tanh(P)*(math.exp(-P)+(P/2+.25)*math.exp(-2*P)/(1-math.exp(-4*P)))

def Dmatrix(p,r,d):
    e=math.exp(-p);ep=math.exp(-p*r);em=math.exp(-p*(2-r))
    return (ep-em)/(p*(1+e*e))*d['P']+(ep+em)/(p*(1-e*e))*d['N']

def green(p,r,t,d):
    # Stable Neumann-near, mixed far base plus exact sigma/junction response.
    rr=max(r,t);tt=min(r,t)
    # cosh(pt) D(rr), multiply the exponential ratios directly.
    e=math.exp(-p)
    z1=math.exp(-p*(rr-tt))+math.exp(-p*(rr+tt))
    z2=math.exp(-p*(2-rr-tt))+math.exp(-p*(2-rr+tt))
    base=(z1-z2)/(2*p*(1+e*e))*d['P']+(z1+z2)/(2*p*(1-e*e))*d['N']
    return base-Dmatrix(p,r,d)@Cmatrix(p,d)@Dmatrix(p,t,d)

def direct_triangle(p,d,order=32):
    x,w=np.polynomial.legendre.leggauss(order);x=(x+1)/2;w=w/2
    return 2*sum(wr*wt*r*np.trace(green(p,r,r*t,d)@d['K'].conj().T).real
                 for r,wr in zip(x,w) for t,wt in zip(x,w))

def direct_boundary_green(p,r,t,d):
    """Independent seven-variable hyperbolic ODE boundary solve."""
    val,vec=np.linalg.eigh(d['P']);F=vec[:,val>.5];n=vec[:,val<.5]
    Jl,Js=d['Jl'],d['Js'];cp=math.cosh(p);sh=math.sinh(p)
    M=np.block([[cp*F.conj().T,(sh/p)*F.conj().T@Jl],
                [p*sh*n.conj().T,cp*n.conj().T@Jl],
                [Jl.conj().T,-math.tanh(p/4)/p*(Js.conj().T@d['rho_s']@Js)-d['Bc']/p**2]])
    rhs=np.vstack([math.sinh(p*(1-t))/p*F.conj().T,
                   math.cosh(p*(1-t))*n.conj().T,np.zeros((Jl.shape[1],Jl.shape[0]),complex)])
    za=np.linalg.solve(M,rhs)
    nn=Jl.shape[0]
    return math.cosh(p*r)*za[:nn]+math.sinh(p*r)/p*Jl@za[nn:]-math.sinh(p*max(r-t,0))/p*np.eye(nn)

def main():
    d=setup();checks={}
    def check(k,ok):checks[k]=bool(ok);assert ok,k
    T=g.gauge.antisymmetric_generator(3,4)
    check('actual_physical_cocharacter_Gram_two',-np.trace(T@T)==2)
    check('Hessian_trace_minus_cos_over2',abs(np.trace(d['K']).real+math.cos(1)/2)<1e-14)
    check('far_projector_cancels_pminus3',abs(np.trace(d['P']@d['K'].conj().T))<1e-14)
    check('near_support_kills_all_algebraic_reflections',all(abs(np.trace(Cmatrix(p,d)@d['K'].conj().T))<1e-13 for p in [.1,1,10,30]))
    for p in [.3,1.,4.]:
        tr=trace_remainder(p,d)-math.cos(1)/(2*p*p)
        check('direct_triangle_at_'+str(p),abs(tr-direct_triangle(p,d))<2e-10)
        check('Green_Hermitian_at_'+str(p),np.linalg.norm(green(p,.3,.7,d)-green(p,.7,.3,d).conj().T)<1e-10)
        check('independent_full_joint_boundary_solve_at_'+str(p),max(np.linalg.norm(green(p,r,t,d)-direct_boundary_green(p,r,t,d)) for r,t in [(.3,.7),(.8,.2)])<2e-10)
        check('actual_far_value_row_at_'+str(p),np.linalg.norm(d['P']@green(p,1.,.4,d))<1e-10)
        h=1e-5
        check('actual_far_normal_row_at_'+str(p),np.linalg.norm(d['N']@(green(p,1.,.4,d)-green(p,1-h,.4,d))/h)<3e-5)
    zero=trace_remainder(.003,d)-math.cos(1)/(2*.003**2)
    check('zero_resolvent_recovers_soft_trace',abs(zero-old.data(1.)['trace'])<2e-4)
    vals={str(n):integral(d,n) for n in [24,48,96]}
    check('quadrature_stability',abs(vals['48']-vals['96'])<2e-10)
    check('analytic_finite_tail_small',integral_tail(30.)<1.2e-12)
    Bchange=(integral(setup(Bscale=1.001),48)-integral(setup(Bscale=.999),48))/.002
    check('finite_momentum_sigma_response_nonzero',abs(Bchange)>1e-6)
    theta=sp.symbols('theta',real=True);kap,wstar,cut=sp.symbols('kappa wstar Lambda',positive=True)
    w=sp.cos(theta)
    Vdiv=-kap*w*(w-wstar)*cut**2/(16*sp.pi**2)
    check('local_counterterm_divergent_tadpole',sp.simplify(sp.diff(Vdiv,theta).subs(wstar,w)-kap*sp.sin(theta)*w*cut**2/(16*sp.pi**2))==0)
    U=kap*(w-wstar)**2;mass=sp.diff(U,theta,2)/2
    check('unpaired_harmonic_tree_mass',sp.simplify(mass.subs(wstar,w)-kap*sp.sin(theta)**2)==0)
    check('unpaired_same_fixed_action_mass_derivative',sp.simplify(sp.diff(mass,theta).subs(wstar,w)-3*kap*sp.sin(theta)*w)==0)
    full=setup(full=True)
    check('full_EW_Hessian_trace',abs(np.trace(full['K'])+2*math.cos(1))<1e-14)
    check('full_EW_far_projector_UV_cancellation',abs(np.trace(full['P']@full['K'].T))<1e-14)
    check('full_EW_near_support_UV_cancellation',all(abs(np.trace(Cmatrix(p,full)@full['K'].T))<1e-13 for p in [.1,1.,10.]))
    check('full_EW_joint_domain_independent_solve',np.linalg.norm(green(1.,.3,.7,full)-direct_boundary_green(1.,.3,.7,full))<1e-10)
    check('full_EW_Hessian_norm',np.linalg.norm(full['K'],2)<=.5+1e-14)
    harmonic=np.eye(11)[:,9]  # auxiliary E_9=M45; actual unit coordinate is E_9/sqrt2.
    check('harmonic_satisfies_Neumann_joint_and_far_rows',np.linalg.norm(full['P']@harmonic)+np.linalg.norm(full['Jl'].T@harmonic)<1e-14)
    check('exact_harmonic_Hessian_projection',np.linalg.norm(full['K']@harmonic+math.cos(1)/2*harmonic)+np.linalg.norm(full['K'].T@harmonic+math.cos(1)/2*harmonic)<1e-14)
    fullvals={str(n):integral(full,n) for n in [24,48,96]}
    check('full_EW_quadrature_stability',abs(fullvals['48']-fullvals['96'])<2e-10)
    csel=-math.sin(1)/(8*math.pi**2)*fullvals['96']
    Ah=3*math.sin(1)**3*math.cos(1)/(32*math.pi**2)
    Bh=Ah*(math.log(math.sin(1)**2)-1)
    minimal=json.loads((HERE/'CHARGED_VACUUM_COMPLETION_2026-09-08_RESULT.json').read_text())['minimal_retained_sum_theta_tadpole']
    shift=(Ah+2*Bh)/(2*Ah)
    kmin=math.exp(float(lambertw((-csel/(2*Ah))*math.exp(shift)).real)-shift)
    fmin=minimal+csel*kmin+kmin*kmin*(Ah*math.log(kmin)+Bh)
    check('retained_tadpole_unique_minimum_derivative',abs(csel+kmin*(2*Ah*math.log(kmin)+Ah+2*Bh))<1e-14)
    check('retained_tadpole_strict_positive_minimum',fmin>.1)
    pref=-math.sin(1)/(4*math.pi**2)
    out={'status':'PASS','checks':checks,'count':len(checks),
         'registration':{'theta_star':1.,'b':1.,'L0':'free positive; displayed values in L0 units','kappa':'free positive, coefficients per kappa only',
                         'base':'zero Poisson image/local R4','sigma':'same physical Bc and joint domain',
                         'subtraction':'charged complex trace: subtract -cos(theta)/(2p²); full massive real EW trace: subtract -3cos(theta)/(2p²), after exact harmonic pole projection; independent finite potential coefficients unassigned'},
         'finite_dimensionless_integral':vals['96'],'quadrature':vals,
         'selector_finite_theta_tadpole_per_kappa_L0minus4':pref*vals['96'],
         'selector_quadratic_divergence_coefficient_per_kappa_Lambda2_L0minus4':math.sin(1)*math.cos(1)/(16*math.pi**2),
         'analytic_integral_tail_P30':integral_tail(30.),'analytic_tadpole_tail_P30_per_kappa':abs(pref)*integral_tail(30.),
         'finite_integral_Bscale_derivative_diagnostic':Bchange,
         'trace_samples':{str(p):{'renormalized_trace':trace_remainder(p,d),'full_trace':trace_remainder(p,d)-math.cos(1)/(2*p*p)} for p in [.003,.1,1.,4.,10.,20.,30.]},
         'unpaired_harmonic_MSbar_tadpole':'3*kappa^2*sin(theta)^3*cos(theta)/(32*pi^2*L0^4) * [log(kappa*sin(theta)^2/(mu*L0)^2)-1]',
         'harmonic_MSbar_kappa_squared_logkappa_coefficient_muL1':3*math.sin(1)**3*math.cos(1)/(32*math.pi**2),
         'harmonic_MSbar_kappa_squared_constant_muL1':3*math.sin(1)**3*math.cos(1)/(32*math.pi**2)*(math.log(math.sin(1)**2)-1),
         'all_real_EW_renormalized_integral':fullvals['96'],'all_real_EW_quadrature':fullvals,
         'all_massive_EW_selector_finite_tadpole_per_kappa':csel,
         'neutral_massive_EW_selector_finite_tadpole_per_kappa':csel-pref*vals['96'],
         'all_massive_EW_selector_quadratic_divergence_per_kappa_Lambda2':3*math.sin(1)*math.cos(1)/(32*math.pi**2),
         'all_massive_EW_selector_finite_tadpole_tail_P30_per_kappa':math.sin(1)/(8*math.pi**2)*integral_tail(30.,11),
         'retained_MSbar_muL1_tadpole_minimum':{'kappa':kmin,'minimum_L0minus4':fmin,'constant_term':minimal,'linear_kappa':csel,'kappa_squared_log_coefficient':Ah,'kappa_squared_constant_coefficient':Bh,
             'scope':'Numerical minimum for estimated retained coefficients; analytic positivity theorem in note is conditional on explicit broad coefficient bounds. No certified enclosure of inherited full coefficients, no exact-S2 numerical exclusion or full-theory claim.'},
         'arithmetic':'ordinary binary64 quadrature and matrix solves, analytic omitted-integral bound excludes rounding; no KK truncation',
         'hashes':{n:hashlib.sha256((HERE/n).read_bytes()).hexdigest() for n in [Path(__file__).name,'SCALAR_PHOTON_COMPLETION_2026-09-08_CHECKS.py','PHOTON_GAUGE_MATCHING_2026-09-08_CHECKS.py']}}
    (HERE/'COUPLED_QUANTUM_VACUUM_2026-09-08_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
