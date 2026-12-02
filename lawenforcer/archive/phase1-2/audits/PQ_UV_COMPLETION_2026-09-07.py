"""Exact finite Gaussian PQ transfer, negative controls, and scoped UV obstructions."""
from pathlib import Path
import hashlib, json, math
import numpy as np

P=Path(__file__).resolve().parent
PREFIX='PQ_UV_COMPLETION_2026-09-07'
PI=math.pi

def green(N,x,t):
    beta=2*math.asinh(math.sqrt(x/t)/2)
    den=-math.expm1(-2*N*beta)
    h=math.exp(-N*beta)/(t*math.tanh(beta/2)*den)
    f=(1+math.exp(-(2*N-1)*beta))/(t*math.expm1(beta)*den)
    return f,h,beta

def chain(N,x,t):
    A=np.diag([x+t]+[x+2*t]*(N-2)+[x+t])
    return A-np.diag([t]*(N-1),1)-np.diag([t]*(N-1),-1)

def integrated_h2_bound(N,m,t,pmin=0.):
    assert N>=2 and m>0 and t>0
    beta=2*math.asinh(math.sqrt((pmin*pmin+m*m)/t)/2)
    den=(-math.expm1(-2*N*beta))**2
    def F(k):return math.exp(-(2*N-k)*beta)/(2*N-k)
    return ((F(2)-F(-2))/4+(F(1)-F(-1))/2)/(4*PI*PI*den)

def point(n=200,gap=1.,r=.1):
    ell=1e-5; cutoff=2e7; m=1.6e7*gap; a=ell/n; t=1/a**2
    J=.1*cutoff**2.5; j=J/math.sqrt(a); N=n+1
    f,h,beta=green(N,m*m,t)
    tree=2*j*j*h/(1-r)**2
    b=r*m*m
    det=2*b*b*integrated_h2_bound(N,m,t)/(1-r*r)**2
    no_b_tree=2*j*j*h
    return {'links':n,'sites':N,'mass_gap_factor':gap,'endpoint_b_over_m2':r,
      'a_GeV_inverse':a,'a_times_prior_cutoff':a*cutoff,
      'hopping_t_GeV2':t,'transfer_exponent':N*beta,'continuum_exponent':m*ell,
      'linear_only_exact_amplitude_GeV4':no_b_tree,
      'all_harmonic_tree_bound_GeV4':tree,'all_harmonic_Gaussian_determinant_bound_GeV4':det,
      'momentum_tail_above_prior_cutoff_GeV4':2*b*b*integrated_h2_bound(N,m,t,cutoff)/(1-r*r)**2,
      'new_strong_angle_bound':(tree+det)/(3*.070**4),
      'equal_colour_site_instanton_action_optimistic':8*PI**2/(N*.10146522145577923),
      'at_least_one_site_action_upper_same_matching':8*PI**2/(N*.10146522145577923)}

def validation():
    residuals=[]; determinant_residuals=[]
    rng=np.random.default_rng(712601)
    for N in (2,3,5,9,17):
        for x,t in ((1.,1.),(.17,2.3),(7.,.12)):
            f,h,beta=green(N,x,t); A=chain(N,x,t); G=np.linalg.inv(A)
            residuals += [abs(f-G[0,0])/f,abs(h-G[0,-1])/h]
        for _ in range(8):
            x=float(rng.uniform(.5,2.));t=float(rng.uniform(.3,2.))
            f,h,_=green(N,x,t);A=chain(N,x,t)
            b0=.2*x*np.exp(1j*rng.uniform(-PI,PI))
            b1=.15*x*np.exp(1j*rng.uniform(-PI,PI));theta=float(rng.uniform(-PI,PI))
            B=np.zeros_like(A,dtype=complex);B[0,0]=b0;B[-1,-1]=b1*np.exp(-2j*theta)
            O=np.block([[A,B.conj().T],[B,A]])
            exact=np.linalg.det(O)/np.linalg.det(A)**2
            form=1-f*f*(abs(b0)**2+abs(b1)**2)-2*h*h*np.real(b0*np.conj(b1)*np.exp(2j*theta))+abs(b0*b1)**2*(f*f-h*h)**2
            determinant_residuals.append(abs(exact-form))
            assert np.linalg.eigvalsh(O)[0] >= .8*x-1e-12
    assert max(residuals)<1e-11 and max(determinant_residuals)<1e-11
    # Published (5.76) diagonal formula is not the inverse of its printed (5.47)
    # Neumann chain, already at N=2,x=t=1. Exact rational values: f=2/3,h=1/3.
    f,h,beta=green(2,1.,1.)
    printed=h*math.cosh(beta)
    assert abs(f-2/3)<1e-15 and abs(printed-.5)<1e-15
    large_x=1e6;large_N=3
    large_h=green(large_N,large_x,1.)[1]
    asymptotic_ratio=large_h*large_x**large_N
    assert abs(asymptotic_ratio-1)<1e-5
    # Independent quadrature is a diagnostic of the proved all-p bound.
    quadrature=[]
    for N in (2,5,12):
        z,w=np.polynomial.legendre.leggauss(180)
        u=(z+1)/2; pp=u/(1-u);jac=1/(1-u)**2
        integral=sum(wi*pi**3*green(N,pi*pi+.7**2,1.)[1]**2*ji/2 for wi,pi,ji in zip(w,pp,jac))/(8*PI**2)
        bound=integrated_h2_bound(N,.7,1.)
        assert integral<bound
        quadrature.append({'sites':N,'quadrature_h2':integral,'analytic_h2_bound':bound})
    # Exact all-harmonic factorization at an intentionally unsuppressed test.
    d=1.;c=.7;zeta=c/(d+math.sqrt(d*d-c*c))
    coeff_bound=c/(d-c)
    assert 2*zeta/(1-zeta)<coeff_bound
    # Omitting coercivity is a real failure: a sufficiently negative endpoint
    # quadratic source makes the complete Nambu matrix indefinite.
    A=chain(3,1.,1.);B=np.diag([4.,0.,4.])
    negative_eig=float(np.linalg.eigvalsh(np.block([[A,B],[B,A]]))[0])
    assert negative_eig<0
    return {'max_relative_Green_residual':max(residuals),'max_determinant_residual':max(determinant_residuals),
      'published_diagonal_formula_negative_control':{'actual_f':f,'printed_formula_f':printed,'absolute_error':abs(f-printed)},
      'large_momentum_negative_control':{'h_times_x_to_N_over_t_to_N_minus1':asymptotic_ratio,
          'correct_limit':1.,'printed_5_83_limit':2.**(large_N-1)},
      'continuous_integral_diagnostics':quadrature,
      'boundary_coercivity_negative_control_min_eigenvalue':negative_eig,
      'Fourier_geometric_sum':2*zeta/(1-zeta),'Fourier_bound':coeff_bound}

def main():
    checks=validation()
    nominal=point();stress=point(gap=.8,r=.2)
    assert stress['new_strong_angle_bound']<1e-10
    rows=[point(n=n,gap=.8,r=.2) for n in range(2,201)]
    first=next(x['links'] for x in rows if x['new_strong_angle_bound']<1e-10)
    max_dilute=math.floor(8*PI**2/(25*.10146522145577923))-1
    joint=[x['links'] for x in rows if x['new_strong_angle_bound']<1e-10 and x['links']<=max_dilute]
    # A zero quadratic-source slice is a lower bound on the phase-independent
    # guarantee required of the enlarged source class. Enumerate every allowed
    # integer site number, not a sample of a continuous parameter.
    max_nominal=point(n=max_dilute,gap=.8,r=0.)
    linear_allowed=[point(n=n,gap=.8,r=0.) for n in range(2,max_dilute+1)]
    assert all(x['new_strong_angle_bound']>1e-10 for x in linear_allowed)
    assert not joint
    criterion_sensitivity=[]
    for gs2 in (.08,.095,.10146522145577923,.12):
        for required_action in (20.,25.,30.):
            cap=math.floor(8*PI**2/(required_action*gs2))-1
            allowed=[x['links'] for x in rows if x['new_strong_angle_bound']<1e-10 and x['links']<=cap]
            criterion_sensitivity.append({'matched_gs2':gs2,'required_site_action':required_action,
              'max_links_from_matching':cap,'joint_passing_coarse_links':allowed})
    fa=1e11; n=200;v=3*fa*math.sqrt(n);Mp=2.435e18
    log_gravity=math.log10(2)+4*math.log10(Mp)+n*math.log10(v/(math.sqrt(2)*Mp))
    # Gauge-invariant operator coefficient can be chosen independently: its
    # derivative amplitude A=chi moves the strong angle to -pi/4 in this example.
    theta_min=-PI/4
    result={'status':'GAUSSIAN_UV_BOUND_DERIVED_FULL_GAUGE_GRAVITY_COMPLETION_NOT_ESTABLISHED',
      'scope':'finite Gaussian messenger theory on fixed link/gauge backgrounds; not all interacting UV sectors',
      'checks':checks,'nominal':nominal,'stressed':stress,
      'link_tradeoff':{'first_links_passing_stressed_Gaussian_bound':first,'max_links_all_site_actions_at_least_25':max_dilute,
        'joint_passing_integer_links':joint,'largest_dilute_linear_only_negative_control':max_nominal,
        'all_allowed_integer_linear_slices_fail':True,
        'minimum_linear_angle_amplitude_in_allowed_integer_set':min(x['new_strong_angle_bound'] for x in linear_allowed),
        'gs2_upper_necessary_for_first_stressed_passing_chain_at_action25':8*PI**2/(25*(first+1)),
        'criterion_sensitivity_not_physical_parameter_prediction':criterion_sensitivity,
        'rows':[rows[n-2] for n in (12,20,26,30,32,34,36,40,64,100,200)]},
      'gravity_operator':{'link_VEV_parameter_GeV':v,'cutoff_assumed_for_this_polynomial_only_GeV':Mp,
        'coefficient_abs_1_amplitude_log10_GeV4':log_gravity,
        'coefficient_is_free_not_universally_bounded':True},
      'parent_phase_negative_control':{'IR_angle_at_minimum':theta_min,'extra_amplitude_over_chi':1.,'misalignment':PI/2},
      'sources':{'deconstruction':'https://arxiv.org/html/2606.02728v1','5D_axion':'https://arxiv.org/abs/hep-ph/0308024'},
      'not_closed':['gauge/radial interacting correlation and instanton measure','independent parent theta matching',
        'quantum-gravity Wilson coefficients and nonpolynomial effects','actual common graph high-scale thresholds']}
    result['provenance']={name:hashlib.sha256((P/name).read_bytes()).hexdigest() for name in
      [PREFIX+'.md',PREFIX+'_REGISTRATION.md',Path(__file__).name,'PQ_PHYSICAL_WINDOW_2026-09-07.md']}
    (P/(PREFIX+'_RESULT.json')).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'status':result['status'],'checks':checks,'nominal':nominal,'stressed':stress,'link_tradeoff':result['link_tradeoff'],'gravity':result['gravity_operator']},indent=2))

if __name__=='__main__':main()
