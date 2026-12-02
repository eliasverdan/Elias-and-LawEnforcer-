"""Two-input calibration and tau holdout of a declared localization candidate.

The eight-dimensional characteristic is exact for one complete interval
family. It is not an eight-mode graph truncation. Old S2/Card files are read
only for independent transcription checks, and are never modified.
"""
from pathlib import Path
import importlib.util
import json
import hashlib
import sys
import mpmath as mp
import numpy as np

HERE=Path(__file__).resolve().parent
REG=HERE/'FLAVOUR_RESTRICTION_REGISTRATION_2026-09-08.json'


def block(rows):
    out=mp.matrix(sum(row[0].rows for row in rows),sum(t.cols for t in rows[0]))
    i=0
    for row in rows:
        j=0
        for t in row:out[i:i+t.rows,j:j+t.cols]=t;j+=t.cols
        i+=row[0].rows
    return out


def diag(a,b):return block([[a,mp.zeros(a.rows,b.cols)],[mp.zeros(b.rows,a.cols),b]])


def transfer(lam,mass,length):
    k=mp.sqrt(mass*mass-lam*lam)
    S=mp.sinh(length*k)/k if k else length
    C=mp.cosh(length*k)
    return mp.matrix([[C+mass*S,lam*S],[-lam*S,C-mass*S]])


def matching(lam,x,epsilon,theta=mp.mpf(1)):
    ell=mp.mpf(1)/4
    left=transfer(lam,x/ell,ell)*mp.diag([1,-1])
    right=mp.matrix([[0,1],[-1,0]])*transfer(lam,-x/ell,ell)*mp.matrix([[0,1],[1,0]])
    ns=[];ds=[]
    for t in (left,right):
        ns.append(t[1,0]-lam*t[0,0]);ds.append(t[1,1]-lam*t[0,1])
    nh=mp.diag(ns);dh=mp.diag(ds)
    t=transfer(lam,mp.mpf(0),mp.mpf(1));a,b,c,d=t[0,0],t[0,1],t[1,0],t[1,1]
    raw=mp.matrix([[a,0,b,0],[0,a,0,b],[c,0,d,0],[0,c,0,d]])
    pj=mp.matrix([[0,0,1,0],[0,1,0,0],[1,0,0,0],[0,0,0,-1]])
    pf0=mp.matrix([[1,0,0,0],[0,0,0,1],[0,0,1,0],[0,-1,0,0]])
    co,si=mp.cos(theta/2),mp.sin(theta/2)
    rotation=mp.matrix([[co,si],[-si,co]])
    tl=pf0*diag(rotation,rotation)*raw*pj.T
    nl=tl[2:,:2]-lam*tl[:2,:2]
    dl=tl[2:,2:]-lam*tl[:2,2:]
    I=mp.eye(2);Z=mp.zeros(2);B=epsilon*I
    return block([[nh,Z,dh,Z],[Z,nl,Z,dl],[-lam*I,B,I,Z],[B,-lam*I,Z,I]])


def norm(x):
    return 1+mp.exp(2*x)+mp.expm1(2*x)/(8*x) if x else mp.mpf(9)/4


def mass(x,epsilon,theta=mp.mpf(1)):
    estimate=epsilon**2*mp.tan(theta/2)/norm(x)
    zero=mp.det(matching(0,x,epsilon,theta))
    fun=lambda z:mp.re(mp.det(matching(z,x,epsilon,theta))/zero)
    answer=mp.findroot(fun,(estimate*mp.mpf('.8'),estimate*mp.mpf('1.2')),tol=mp.mpf(10)**(-mp.mp.dps+12))
    if answer<=0:raise ValueError('Expected positive light pole')
    return answer


def calibration(eps,reg):
    selected=reg['actual_graph_localization_test']
    x0=mp.mpf(str(selected['x0']))
    target=mp.mpf(str(reg['calibration']['muon_electron_ratio']))
    middle=mass(x0,eps)
    guess=mp.log(target)/2
    split=mp.findroot(lambda a:mp.log(middle/mass(x0+a,eps))-mp.log(target),(guess*mp.mpf('.98'),guess*mp.mpf('1.02')),tol=mp.mpf(10)**(-mp.mp.dps+15))
    ms=[mass(x0+split,eps),middle,mass(x0-split,eps)]
    me=mp.mpf(str(reg['calibration']['electron_mass_MeV']))
    scale=me/ms[0]
    return split,ms,scale


def main():
    reg=json.loads(REG.read_text());mp.mp.dps=40
    eps=mp.mpf(str(reg['actual_graph_localization_test']['left_and_right_junction_bridge_epsilon']))
    a40,m40,scale40=calibration(eps,reg)
    mp.mp.dps=65
    eps=mp.mpf(str(reg['actual_graph_localization_test']['left_and_right_junction_bridge_epsilon']))
    aa,ms,scale=calibration(eps,reg)
    aa2,ms2,scale2=calibration(eps/2,reg)
    x0=mp.mpf(str(reg['actual_graph_localization_test']['x0']))
    xs=[x0+aa,x0,x0-aa]
    leading=[eps**2*mp.tan(mp.mpf('.5'))/norm(x) for x in xs]
    det_residuals=[abs(mp.det(matching(m,x,eps))/mp.det(matching(0,x,eps))) for m,x in zip(ms,xs)]
    # Independent 24x24 prior assembly used on new, explicitly replaced arrays.
    sys.path.insert(0,str(HERE))
    spec=importlib.util.spec_from_file_location('flavour_old_photon',HERE/'PHOTON_FERMION_MATCHING_2026-09-08_CHECKS.py')
    old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
    cc=old.configurations()['lepton']
    for key in list(cc):
        if key.startswith('Z_'):cc[key]=np.eye(3,dtype=complex)
    cc['M_Psi_L']=np.diag([4*float(x) for x in xs]).astype(complex)
    cc['M_Psi_R']=-cc['M_Psi_L']
    cc['M_Lm']=np.zeros((3,3),complex)
    cc['lambda_ell']=cc['lambda_e']=float(eps)*np.eye(3,dtype=complex)
    transcription=[]
    for p in (mp.mpf('.03'),mp.mpf('.1')):
        joined=sum(mp.log(abs(mp.det(matching(1j*p,x,eps)))) for x in xs)
        full=old.mp_logdet(p,mp.mpf(1),cc)
        transcription.append(abs(joined-full))
    nquad=[mp.quad(lambda r:mp.exp(2*x*r),[0,1])/4+1+mp.exp(2*x) for x in xs]
    observed=mp.mpf(str(reg['unused_tau_comparison']['mass_MeV']))
    me=mp.mpf(str(reg['calibration']['electron_mass_MeV']))
    ratio=mp.mpf(str(reg['calibration']['muon_electron_ratio']))
    geometric=me*ratio**2
    qobserved=observed/geometric
    repair=(1-mp.sqrt(qobserved))/(1+mp.sqrt(qobserved))
    xmin=min(xs)
    delta=1/(8*xmin)+mp.exp(-2*xmin)
    checks={
        'calibration_stable_40_65_digits':abs(a40-aa)<mp.mpf('1e-27'),
        'positive_ordered_poles':0<ms[0]<ms[1]<ms[2],
        'calibrated_muon_electron_ratio':abs(ms[1]/ms[0]-ratio)<mp.mpf('1e-45'),
        'candidate_tau_disagrees_by_factor_above_ten':ms[2]*scale>10*observed,
        'normalized_characteristic_roots':max(det_residuals)<mp.mpf('1e-45'),
        'independent_full24_matrix_factorization':max(transcription)<mp.mpf('1e-11'),
        'full_profile_norm_matches_integral':max(abs(n-v) for n,v in zip(nquad,map(norm,xs)))<mp.mpf('1e-40'),
        'registered_localization_region_retained':xmin>3,
        'profile_correction_bound_below_five_percent':delta<mp.mpf('.05'),
        'weak_bridge_prediction_refinement_below_one_per_mille':abs(ms[2]*scale/(ms2[2]*scale2)-1)<mp.mpf('.001'),
        'geometric_holdout_requires_large_mass_correction':repair>mp.mpf('.55'),
    }
    form=lambda x:mp.nstr(x,45)
    out={
        'status':'PASS_CONDITIONAL_CANDIDATE_TEST__HOLDOUT_FAILS' if all(checks.values()) else 'FAIL',
        'checks':{k:bool(v) for k,v in checks.items()},'count':len(checks),
        'registered_input_sha256':hashlib.sha256(REG.read_bytes()).hexdigest(),
        'candidate_calibration':{'epsilon':form(eps),'x0':form(x0),'fitted_a':form(aa),'x_values_light_to_heavy':[form(x) for x in xs],
            'pole_masses_L0_units':[form(x) for x in ms],'inverse_L0_MeV':form(scale),'predicted_masses_MeV':[form(x*scale) for x in ms]},
        'refinement':{'epsilon':form(eps/2),'fitted_a':form(aa2),'tau_holdout_MeV':form(ms2[2]*scale2)},
        'leading_localization':{'norm':'1+exp(2x)+(exp(2x)-1)/(8x)',
            'leading_mass':'epsilon^2*tan(theta/2)/norm(x)',
            'relative_pole_vs_leading':[form(m/l-1) for m,l in zip(ms,leading)],
            'uniform_norm_relative_correction_bound':form(delta),
            'geometric_tau_prediction_MeV':form(geometric),'measured_geometric_closure_mtau_me_over_mmu_squared':form(qobserved),
            'minimum_uniform_relative_mass_repair_in_geometric_limit':form(repair)},
        'numerical_error':{'precision_digits':[40,65],'a_precision_difference':form(abs(a40-aa)),
            'max_unreduced_root_residual':form(max(det_residuals)),'max_full24_transcription_difference':form(max(transcription)),
            'directed_interval_enclosure':False,'global_pole_count_certified':False},
        'scope':'Declared successor localization ansatz using existing graph and physical source rows. Entire tower in characteristic; root/fit calculations are multiprecision diagnostics. Symmetry protection of evenly spaced localization masses is NOT established. No tau data used in fitting a or L0. No full quantum errors or stationary vacuum claimed.',
        'source_code_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    (HERE/'FLAVOUR_GRAPH_LOCALIZATION_2026-09-08_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2));assert all(checks.values()),checks


if __name__=='__main__':main()
