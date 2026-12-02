"""Registered tree-level pole holdouts; no finite mass matching is silently fitted."""
from pathlib import Path
import hashlib,importlib.util,inspect,json,math,sys
import numpy as np
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
spec=importlib.util.spec_from_file_location('pcw_ferm',HERE/'PHOTON_FERMION_MATCHING_2026-09-08_CHECKS.py')
f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f)

def entire_transfer(p,mass,length):
    """Extend the real-Euclidean helper onto the physical spectral axis.
    The old helper's k>epsilon branch was only defined for real positive k.
    Absolute value is essential when k is imaginary in an oscillatory channel.
    """
    w,u=np.linalg.eigh(mass);k=np.sqrt(np.asarray(p*p+w*w,dtype=complex))
    s=np.empty_like(k);nz=np.abs(k)>1e-12
    s[nz]=np.sinh(k[nz]*length)/k[nz];s[~nz]=length
    cc=np.cosh(k*length);ff=lambda v:(u*v)@u.conj().T
    return np.block([[ff(cc+w*s),1j*ff(p*s)],[-1j*ff(p*s),ff(cc-w*s)]])

original_Euclidean_transfer=f.transfer
f.transfer=entire_transfer  # Runtime-only analytic extension; historical file unchanged.

# Reuse the independently implemented arbitrary-precision matrix assembly,
# retaining its determinant rather than its logarithmic absolute value.
# The checked literal replacement affects no boundary/transfer row.
mp_source=inspect.getsource(f.mp_logdet)
assert mp_source.count('return mp.log(abs(mp.det(mat)))')==1
mp_source=mp_source.replace('def mp_logdet(', 'def mp_characteristic(').replace('return mp.log(abs(mp.det(mat)))','return mp.det(mat)')
exec(compile(mp_source,'<physical_mp_characteristic>','exec'),f.__dict__)

# Registered before pole evaluation. These are external input/holdout roles,
# not a declaration that the selected theta1 background is a quantum vacuum.
REGISTER={'theta':1.,'b':1.,'Card_dimensionless_entries':'unchanged selected charged lepton Card',
          'alpha_inverse_Thomson_input':137.035999177,'electron_mass_MeV_input':.51099895069,
          'muon_over_electron_mass_holdout':206.7682827,
          'muon_over_electron_standard_uncertainty':.0000046,
          'source':'https://physics.nist.gov/cuu/pdf/all.pdf (2022 CODATA, checked 2026-09-08)',
          'mass_matching':'tree pole calibration only; no independent finite fermion mass counterterms adjusted',
          'vacuum':'conditional b1 theta1; complete interacting stationary vacuum not established',
          'pole_search':'positive real spectral lambda; two logarithmic scans plus singular-vector residuals'}

def characteristic(lam,c,theta=1.):
    # p=-i lambda is the actual physical self-adjoint real spectral axis.
    mat=f.matching(-1j*lam,theta,c)
    sign,lg=np.linalg.slogdet(mat)
    return sign*np.exp(lg)

def poles(c,points=1000,maximum=2.,theta=1.):
    xs=np.geomspace(1e-6,maximum,points)
    vals=[characteristic(x,c,theta) for x in xs]
    phase=characteristic(0.,c,theta);phase=phase/abs(phase)
    real=np.array([(v/phase).real for v in vals]);imag=max(abs((v/phase).imag)/(1+abs(v)) for v in vals)
    out=[]
    for lo,hi,a,b in zip(xs,xs[1:],real,real[1:]):
        if a*b<0:
            rr=brentq(lambda x:(characteristic(x,c,theta)/phase).real,lo,hi,xtol=2e-15,rtol=1e-14)
            if not out or abs(rr-out[-1])>1e-9:out.append(rr)
    return out,imag

def main():
    c=f.configurations()['lepton'];p1,phase1=poles(c,1200);p2,phase2=poles(c,2400)
    residuals=[float(np.linalg.svd(f.matching(-1j*x,1.,c),compute_uv=False)[-1]) for x in p2]
    me=REGISTER['electron_mass_MeV_input'];muon=REGISTER['muon_over_electron_mass_holdout']
    predicted=[x/p2[0]*me for x in p2]
    ratio=p2[1]/p2[0]
    f.mp.mp.dps=55
    mp_roots=[]
    for root in p2[:3]:
        r=f.mp.mpf(str(root))
        refined=f.mp.findroot(lambda lam:f.mp_characteristic(-1j*lam,f.mp.mpf(1),c),(r*f.mp.mpf('.99999'),r*f.mp.mpf('1.00001')),tol=f.mp.mpf('1e-45'))
        assert abs(f.mp.im(refined))<f.mp.mpf('1e-40')
        mp_roots.append(f.mp.re(refined))
    scales={'L0_inverse_MeV':me/p2[0],
            'L0_inverse_GeV':me/(1000*p2[0]),
            'L0_metre':p2[0]/me*197.3269804e-15,
            'ML0_if_reduced_Planck_mass_2p4353e18GeV':2.4353e18*p2[0]/(me/1000),
            'old_ML0_equals1_implied_M_GeV':me/(1000*p2[0])}
    # For fractional pole shifts |delta m_i/m_i|<=eta, the maximal ratio is
    # Rtree(1+eta)/(1-eta); invert the necessary repair threshold.
    eta=(muon-ratio)/(muon+ratio)
    checks={'same_roots_nested_scans':len(p1)==len(p2) and max(abs(a-b) for a,b in zip(p1,p2))<1e-12,
            'at_least_three_light_poles':len(p2)>=3,
            'real_characteristic_phase':max(phase1,phase2)<1e-10,
            'physical_matching_singular_residual':max(residuals)<1e-10,
            'large_muon_ratio_mismatch':ratio<muon/10,
            'small_corrections_cannot_repair':eta>.9,
            'Euclidean_extension_matches_original':max(np.linalg.norm(entire_transfer(p,c['M_Psi_L'],.25)-original_Euclidean_transfer(p,c['M_Psi_L'],.25)) for p in [.01,.3,2.])<1e-12,
            'zero_mass_oscillatory_transfer':abs(entire_transfer(-1j*.7,np.zeros((3,3)),.25)[0,0]-math.cos(.7*.25))<1e-14}
    checks['independent_multiprecision_first3_poles']=max(abs(float(a)-bb) for a,bb in zip(mp_roots,p2))<2e-14
    checks={k:bool(v) for k,v in checks.items()}
    out={'status':'PASS' if all(checks.values()) else 'FAIL','checks':checks,'count':len(checks),'registration':REGISTER,
         'positive_poles_lambdaL0_below2':p2,'root_singular_values':residuals,
         'multiprecision_first_three_poles':[str(x) for x in mp_roots],
         'multiprecision_second_over_first':str(mp_roots[1]/mp_roots[0]),
         'predicted_poles_MeV_after_electron_scale':predicted,'second_over_first':ratio,
         'third_over_first':p2[2]/p2[0],'scales':scales,
         'necessary_uniform_fractional_mass_repair_eta':eta,
         'muon_mass_holdout_MeV':muon*me,
         'alpha_loop_parameter':1/(4*math.pi*REGISTER['alpha_inverse_Thomson_input']),
         'absolute_photon_inverse_coupling_matching_required':REGISTER['alpha_inverse_Thomson_input']/(4*math.pi)-17/3,
         'scope':'Exact characteristic matrices retain all tower modes, but root scans and residuals are floating diagnostics and do not certify omitted-zero counts. No quantum mass matching or stationary vacuum has been fitted.',
         'hashes':{n:hashlib.sha256((HERE/n).read_bytes()).hexdigest() for n in [Path(__file__).name,'GATE761A_SYNTHETIC_VALIDATION_CARD.json','PHOTON_FERMION_MATCHING_2026-09-08_CHECKS.py']}}
    (HERE/'PREDICTION_CALIBRATION_WINDOW_2026-09-08_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2));assert all(checks.values())
if __name__=='__main__':main()
