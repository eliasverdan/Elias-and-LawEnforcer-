"""Successor Wilson-relative vacuum determinants; no old outputs are written."""
from pathlib import Path
import hashlib, importlib.util, json, math, sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
def load(name,file):
    spec=importlib.util.spec_from_file_location(name,HERE/file)
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    return mod
ferm=load('cv_ferm','PHOTON_FERMION_MATCHING_2026-09-08_CHECKS.py')
gau=load('cv_gau','PHOTON_GAUGE_MATCHING_2026-09-08_CHECKS.py')
CFG=ferm.configurations()
COL={'lepton':1,'up':3,'down':3}

def full_ew_boundary(p,theta,b=1.):
    """28 real endpoint variables; all 18 EW bulk components retained."""
    U=np.eye(18);U[7:,7:]=gau.gauge.long_wilson_rotation(theta)
    # Same allowed Spin(4)+X far support as the physical charged engine.
    F=U@gau.R
    cs,ss=gau.dt_coeff(p,b/4);cl,sl=gau.dt_coeff(p,b)
    rho=np.concatenate([gau.arr['density_s'],gau.arr['density_l']])
    C=np.diag(np.r_[np.full(7,cs),np.full(11,cl)]*rho)
    S=np.diag(np.r_[np.full(7,ss),np.full(11,sl)]*rho)
    H=np.zeros((28,28))
    H[:14,:14]=gau.B+gau.R.T@C@gau.R
    H[14:,14:]=F.T@C@F
    H[:14,14:]=-gau.R.T@S@F
    H[14:,:14]=H[:14,14:].T
    return H

def ratio(p,theta=1.,b=1.,ref=math.pi/2):
    f={s:ferm.logdet(p,theta,c,b)-ferm.logdet(p,ref,c,b) for s,c in CFG.items()}
    gc=gau.safe_logdet(gau.boundary_matrix(p,theta,b))-gau.safe_logdet(gau.boundary_matrix(p,ref,b))
    gr=gau.safe_logdet(full_ew_boundary(p,theta,b))-gau.safe_logdet(full_ew_boundary(p,ref,b))
    return np.array([f['lepton'],f['up'],f['down'],gc,gr-2*gc,gr])

def integrated(theta=1.,b=1.,order=48,cutoff=18.,ref=math.pi/2):
    # Fixed Jordan momentum. b^-2 includes Einstein four-volume conversion.
    x,w=np.polynomial.legendre.leggauss(order)
    bounds=[0.,.01,.1,.5,1.,2.,4.,8.,12.,cutoff]
    out=np.zeros(6)
    for lo,hi in zip(bounds,bounds[1:]):
        if hi<=lo:continue
        pp=(x+1)*(hi-lo)/2+lo;ww=w*(hi-lo)/2
        for p,wi in zip(pp,ww):out+=wi*p**3*ratio(float(p),theta,b,ref)
    # fermion one Dirac per signed pair: -2; gauge massive real: +3/2.
    factors=np.array([-1/(4*math.pi**2)]*3+[3/(8*math.pi**2),3/(16*math.pi**2),3/(16*math.pi**2)])
    return out*factors/b**2

def record(v):
    return dict(zip(['lepton_one_colour','up_one_colour','down_one_colour','charged_minimal_gauge','neutral_minimal_EW_gauge','all_minimal_EW_gauge'],map(float,v)))

def gauge_energy_tail(P,b=1.,long_real_dimension=11):
    # Contractive positive-Robin near reflection, orthogonal ND far reflection.
    # Two-angle log ratio <= 2d exp(-2bp)/(1-exp(-2bp)).
    a=2*b
    moment=math.exp(-a*P)*(P**3/a+3*P**2/a**2+6*P/a**3+6/a**4)
    return 3/(16*math.pi**2*b*b)*2*long_real_dimension*moment/(1-math.exp(-a*P))

def main():
    vals={}
    for n in [24,48,96]:vals[str(n)]=integrated(order=n)
    derivatives={}
    for h in [.002,.001,.0005]:
        dt=(integrated(theta=1+h)-integrated(theta=1-h))/(2*h)
        db=(integrated(b=1+h)-integrated(b=1-h))/(2*h)
        derivatives[str(h)]={'theta':record(dt),'b_relative':record(db)}
    shell=integrated(order=48,cutoff=22.)-integrated(order=48,cutoff=18.)
    total=lambda a:a[0]+3*a[1]+3*a[2]+a[5]
    checks={
        'frozen_card_hash':hashlib.sha256(ferm.CARD.read_bytes()).hexdigest()=='b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65',
        'all_EW_endpoint_dimension_28':full_ew_boundary(.1,1.).shape==(28,28),
        'full_endpoint_positive':min(np.linalg.eigvalsh(full_ew_boundary(.01,1.)))>0,
        'reference_relative_zero':np.max(np.abs(ratio(.5,theta=math.pi/2)))<1e-12,
        'quadrature_48_96_stability':np.max(np.abs(vals['48']-vals['96']))<2e-8,
        'high_momentum_shell_diagnostic':np.max(np.abs(shell))<2e-8,
        'gauge_real_complex_accounting':abs(vals['96'][3]+vals['96'][4]-vals['96'][5])<1e-12,
        'radius_derivative_step_stability':max(abs(derivatives['0.001']['b_relative'][k]-derivatives['0.0005']['b_relative'][k]) for k in record(vals['96']))<3e-6,
        'angular_derivative_step_stability':max(abs(derivatives['0.001']['theta'][k]-derivatives['0.0005']['theta'][k]) for k in record(vals['96']))<3e-6,
        'gauge_tail_below_4e_minus13':gauge_energy_tail(18.)<4e-13,
    }
    # Separate high-precision anchor; ordinary binary64 high-p ratio can round to zero.
    ferm.mp.mp.dps=40
    mp_anchors={}
    for p in [8,12,16]:
        a=ferm.mp_logdet(ferm.mp.mpf(p),ferm.mp.mpf(1),CFG['lepton'])
        bb=ferm.mp_logdet(ferm.mp.mpf(p),ferm.mp.pi/2,CFG['lepton'])
        mp_anchors[str(p)]=str(a-bb)
    checks['high_precision_decay_anchor']=abs(float(mp_anchors['16']))<abs(float(mp_anchors['12']))<abs(float(mp_anchors['8']))
    allv=vals['96'];dt=derivatives['0.0005']['theta'];db=derivatives['0.0005']['b_relative']
    sum_record=lambda r:r['lepton_one_colour']+3*r['up_one_colour']+3*r['down_one_colour']+r['all_minimal_EW_gauge']
    out={'status':'PASS' if all(checks.values()) else 'FAIL','checks':{k:bool(v) for k,v in checks.items()},'count':len(checks),
         'registration':{'theta':1.,'theta_ref':'pi/2','b':1.,'L0_units':1.,'base':'zero-temperature local R4 / zero Poisson image',
                         'held_fixed':'physical bulk masses, K, bridges, gauge density and sigma B',
                         'vacuum_colour_weights':COL,'no_charge_squared_weights':True,'minimal_gauge_selector_omitted':True,
                         'neutral_Real_fermion_Pfaffian_omitted':True,'numerical_errors_not_directed':True},
         'relative_energy_L0_minus4':record(allv),'minimal_retained_sum_relative_energy':float(total(allv)),
         'derivatives':derivatives,'minimal_retained_sum_theta_tadpole':sum_record(dt),'minimal_retained_sum_b_relative_derivative':sum_record(db),
         'quadrature':{k:record(v) for k,v in vals.items()},'cutoff18_to22_energy_change':record(shell),
         'high_momentum_logratio':{str(p):record(ratio(p)) for p in [8.,12.,16.,20.]},
         'all_real_EW_analytic_energy_tail_beyond18':gauge_energy_tail(18.),
         'lepton_high_momentum_40digit_logratio':mp_anchors,
         'fermion_energy_tail':'Analytic exponential convergence; no evaluated numerical constant. Cutoff and multiprecision checks are diagnostics only.',
         'hashes':{n:hashlib.sha256((HERE/n).read_bytes()).hexdigest() for n in [Path(__file__).name,'PHOTON_FERMION_MATCHING_2026-09-08_CHECKS.py','PHOTON_GAUGE_MATCHING_2026-09-08_CHECKS.py']}}
    target=HERE/'CHARGED_VACUUM_COMPLETION_2026-09-08_RESULT.json';target.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
    if not all(checks.values()):raise SystemExit(1)
if __name__=='__main__':main()
