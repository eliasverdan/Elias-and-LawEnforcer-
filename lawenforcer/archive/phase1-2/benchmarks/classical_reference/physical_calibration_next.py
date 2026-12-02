"""Registered empirical calibration/holdout and actual S2 photon probe.

Requires SymPy for the finite analytic controls; numerical propagation uses
the frozen standard-library directed arithmetic without changing its files.
"""
from pathlib import Path
import hashlib
import json
import sympy as sp
import radion_messenger as rm

HERE=Path(__file__).resolve().parent
I=rm.interval


def main():
    input_path=HERE/'physical_calibration_next_input_2026-09-08.json'
    cfg=json.loads(input_path.read_text())
    old_path=HERE/'radion_messenger_result.json'
    old=json.loads(old_path.read_text())
    pi=rm.pi_interval()
    G0=I(cfg['calibration']['G_SI'])
    Gu=I(cfg['calibration']['G_standard_uncertainty_SI'])
    G=rm.Interval((G0-Gu).lo,(G0+Gu).hi)
    obs0=I(cfg['holdout']['inverse_alpha_zero'])
    obsu=I(cfg['holdout']['standard_uncertainty'])
    obs=rm.Interval((obs0-obsu).lo,(obs0+obsu).hi)
    h=I(cfg['exact_SI']['h_J_s']);c=I(cfg['exact_SI']['c_m_s'])
    charge=I(cfg['exact_SI']['elementary_charge_C'])
    hb=h/(2*pi)
    Mkg=(hb*c/(8*pi*G)).sqrt()
    MGeV=Mkg*c.square()/(charge*10**9)
    Lmet=hb/(Mkg*c)
    z0=I(17)/3
    inv_tree=4*pi*z0
    required_Z=obs/(4*pi)
    deltaZ=required_Z-z0
    required_b=required_Z/z0
    eta=deltaZ/z0
    light=rm.Interval(old['main']['full_mass_L0']['lower'],old['main']['full_mass_L0']['upper'])
    weight=rm.Interval(old['main']['canonical_radion_spectral_weight']['lower'],old['main']['canonical_radion_spectral_weight']['upper'])
    A=I('1.5')*MGeV.square()
    mr=I('0.6')*MGeV
    coupling=(weight/A).sqrt()
    coefficient=1/(32*A*mr.square())

    # Written monotonicity proof for each positive exponential in E_Q.
    x,k=sp.symbols('x k',positive=True)
    R=1-k*x+k*k*x*x/2-sp.exp(-k*x)
    F=sp.expand((x+1)*sp.diff(R,x)-2*R)
    exact={
        'exponential_force_initial_zero':sp.simplify(F.subs(x,0))==0,
        'exponential_force_slope_initial_zero':sp.simplify(sp.diff(F,x).subs(x,0))==0,
        'exponential_force_second_derivative_positive_formula':sp.simplify(sp.diff(F,x,2)-k**3*(x+1)*sp.exp(-k*x))==0,
    }
    b,t=sp.symbols('b t',positive=True)
    exact['barrier_derivative_positive_formula']=sp.simplify(sp.diff(t*(b-1)**4/b**4,b)-4*t*(b-1)**3/b**5)==0
    beta,f,Avar,m2=sp.symbols('beta f A m2',positive=True)
    # Eliminating a static beta with L=-A m2 beta²/2-beta f/4.
    lag=-Avar*m2*beta**2/2-beta*f/4
    eliminated=sp.simplify(lag.subs(beta,-f/(4*Avar*m2)))
    exact['four_photon_static_schur_factor']=sp.simplify(eliminated-f*f/(32*Avar*m2))==0
    exact['photon_current_source_normalization']=sp.diff(-beta*f/4,beta)==-f/4
    checks={
        'alpha_holdout_fails_tree': inv_tree.hi<obs.lo,
        'required_radius_greater_than_one':required_b.lo>1,
        'relative_inverse_coupling_correction_exceeds_0p9':eta.lo>rm.D('0.9'),
        'conditional_M_positive':MGeV.lo>0,
        'light_photon_probe_positive':coupling.lo>0,
        'low_frequency_scalar_exchange_positive':coefficient.lo>0,
    }
    assert all(exact.values()) and all(checks.values())
    result={
        'status':'PASS_CALIBRATION_WITH_TREE_HOLDOUT_FAILURE_AND_CONDITIONAL_MATCHING_REQUIREMENT',
        'uncertainty_scope':cfg['uncertainty_scope'],
        'source':cfg['primary_source'],
        'tree_inverse_alpha':inv_tree.out(),
        'measured_inverse_alpha_standard_uncertainty_band':obs.out(),
        'required_total_delta_inverse_e_squared':deltaZ.out(),
        'required_relative_delta_inverse_e_squared':eta.out(),
        'nonstationary_radius_that_would_fit_tree_alpha':required_b.out(),
        'conditional_gravitational_matching':{'M_GeV':MGeV.out(),'L0_metres_if_ML0_equals_one':Lmet.out(),
            'benchmark_light_mass_GeV':(light*MGeV).out(),
            'benchmark_g_light_gamma_gamma_GeV_inverse':coupling.out(),
            'benchmark_scalar_exchange_F4_coefficient_GeV_minus4':coefficient.out()},
        'exact_checks':exact,'exact_check_count':len(exact),'numerical_checks':checks,
        'numerical_check_count':len(checks),
        'input_sha256':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in
                        [input_path,old_path,HERE/'radion_messenger.py',Path(__file__)]},
        'nonclaims':['No observed radion detection','No exact physical error enclosure','No total quantum exclusion',
                    'No fitted gauge coefficient','No stationary fit from varying b','No UV validity of Planck-scale tower']
    }
    output=HERE/'physical_calibration_next_result_2026-09-08.json'
    output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({key:result[key] for key in ['status','tree_inverse_alpha',
        'required_total_delta_inverse_e_squared','required_relative_delta_inverse_e_squared',
        'nonstationary_radius_that_would_fit_tree_alpha','conditional_gravitational_matching',
        'exact_check_count','numerical_check_count']},indent=2))


if __name__=='__main__':main()
