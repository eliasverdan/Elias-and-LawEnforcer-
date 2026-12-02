"""New diagnostic lepton thresholds and subtraction-independent one-loop cut.

Registration: unchanged accepted S2, b=alpha=s=L0_units=1, theta*=1.
No empirical input or unknown higher-derivative coefficient is set to zero
as a full-theory assertion. The plotted/evaluated curve is the minimal
charged-lepton one-loop contribution, with EFT qualifications in the note.
"""
from pathlib import Path
import importlib.util, sys, json, math, hashlib
import numpy as np
import sympy as sp
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
spec=importlib.util.spec_from_file_location('photon_holdout_physical',HERE/'PHOTON_FERMION_MATCHING_2026-09-08_CHECKS.py')
f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f)
euclidean_transfer=f.transfer

def entire_transfer(p,mass,length):
    """Physical continuation: test abs(k), not ordering a complex k.
    The prior helper's real-axis branch is correct on its original domain.
    """
    w,u=np.linalg.eigh(mass);k=np.sqrt(np.asarray(p*p+w*w,dtype=complex))
    S=np.empty_like(k);nonzero=np.abs(k)>1e-12
    S[nonzero]=np.sinh(length*k[nonzero])/k[nonzero];S[~nonzero]=length
    C=np.cosh(length*k)
    fun=lambda a:(u*a)@u.conj().T
    return np.block([[fun(C+w*S),1j*fun(p*S)],[-1j*fun(p*S),fun(C-w*S)]])

# Runtime-only successor binding; the original source file is untouched.
f.transfer=entire_transfer
c=f.configurations()['lepton']
sg0,ld0=np.linalg.slogdet(f.matching(0.,1.,c))

def characteristic(lam):
    sg,ld=np.linalg.slogdet(f.matching(-1j*lam,1.,c))
    z=sg/sg0*np.exp(ld-ld0)
    return float(z.real),float(abs(z.imag))

def roots(grid_count):
    grid=np.geomspace(1e-6,.1,grid_count)
    values=[characteristic(x)[0] for x in grid]
    out=[]
    for x,y,fx,fy in zip(grid,grid[1:],values,values[1:]):
        if fx*fy<0:
            root=brentq(lambda t:characteristic(t)[0],x,y,xtol=2e-15,rtol=1e-14)
            out.append({'root':root,'scan_bracket':[float(x),float(y)]})
    return out

def R_one(s,m):
    return math.sqrt(1-4*m*m/s)*(1+2*m*m/s) if s>4*m*m else 0.

def main():
    checks={}
    def check(name,ok):checks[name]=bool(ok);assert ok,name
    check('Entire_extension_preserves_existing_Euclidean_axis',max(np.linalg.norm(entire_transfer(p,np.diag([-1.2,0,1.2]),.25)-euclidean_transfer(p,np.diag([-1.2,0,1.2]),.25)) for p in [0.,.01,.1,1.])<1e-12)
    lam=.7;length=.25
    zero=np.zeros((1,1));anchor=np.array([[math.cos(lam*length),math.sin(lam*length)],[-math.sin(lam*length),math.cos(lam*length)]])
    check('Physical_massless_sine_anchor',np.linalg.norm(entire_transfer(-1j*lam,zero,length)-anchor)<1e-13)
    check('Old_helper_not_claimed_valid_on_timelike_axis',np.linalg.norm(euclidean_transfer(-1j*lam,zero,length)-anchor)>1e-5)
    coarse=roots(1200);fine=roots(2400)
    check('Two_scans_same_low_roots',len(coarse)==len(fine) and len(fine)>=3)
    check('Numerical_root_stability',max(abs(x['root']-y['root']) for x,y in zip(coarse,fine))<1e-12)
    masses=[x['root'] for x in fine]
    check('Root_matrix_singular_values',max(np.linalg.svd(f.matching(-1j*m,1.,c),compute_uv=False)[-1] for m in masses)<1e-11)
    check('Real_characteristic_on_physical_axis',max(characteristic(x)[1] for x in [.001,.005,.02,.05])<1e-5)
    x,beta=sp.symbols('x beta',real=True)
    integral=sp.integrate(x*(1-x),(x,(1-beta)/2,(1+beta)/2))
    check('Exact_cut_integral',sp.simplify(integral-beta*(3-beta**2)/12)==0)
    # Real local photon polynomials are entire: their upper/lower boundary
    # values agree, regardless of coefficients, at every finite EFT order.
    ss,a0,a1,a2=sp.symbols('s a0 a1 a2',real=True)
    poly=a0-a1*ss+a2*ss**2
    check('Local_photon_polynomial_no_discontinuity',sp.im(poly)==0)
    rows=[]
    for multiplier in [2.2,2.5,3.,3.5,4.]:
        energy=multiplier*masses[0]
        RR=sum(R_one(energy*energy,m) for m in masses)
        rows.append({'sqrt_s_over_m_lepton1':multiplier,'sqrt_s_L0':energy,
                     'open_scanned_lepton_channels':sum(energy>2*m for m in masses),
                     'R_lepton_minimal':RR,'rho_charge_current':RR/(12*math.pi**2)})
    check('Positive_cut_above_first_threshold',all(r['R_lepton_minimal']>0 for r in rows))
    check('Exact_no_first_channel_below_threshold',R_one((1.99*masses[0])**2,masses[0])==0)
    # A finite-difference alternative kills F² and F box F but not F box² F.
    h,z=sp.symbols('h z',real=True)
    pp=lambda zz:a0+a1*zz+a2*zz**2
    check('Spacelike_second_difference_retains_unknown_dim8',sp.expand(pp(z+h)-2*pp(z)+pp(z-h))==2*a2*h*h)
    qq=sp.symbols('q',real=True)
    check('Doubled_momentum_difference_retains_12_dim8',sp.expand((pp(4*qq**2)-pp(0))-4*(pp(qq**2)-pp(0)))==12*a2*qq**4)
    aa,bb,uu,eps=sp.symbols('a b u eps',real=True,nonzero=True)
    normalized=((1+eps*aa+eps*bb)**2+2*uu*(1+eps*aa+eps*bb/(4*uu))**2)/(1+2*uu)
    check('Exact_linear_matter_current_correction',sp.simplify(sp.diff(normalized,eps).subs(eps,0)-(2*aa+3*bb/(1+2*uu)))==0)
    out={'status':'PASS_NUMERICAL_DIAGNOSTICS__NO_CERTIFIED_ROOT_COUNT',
         'registration':{'theta':1,'b':1,'alpha':1,'s':1,'L0_units':1,
             'sector':'actual charged lepton determinant, one complex Dirac per signed pair',
             'root_scan_interval':[1e-6,.1],'no_physical_fit':True,
             'scope':'minimal one-loop spectral contribution; local pure-photon polynomial independent; higher matter-current operators retained as unknown EFT error'},
         'checks':checks,'count':len(checks),'low_mass_roots':fine,
         'mass_ratios_to_lightest':[m/masses[0] for m in masses],
         'first_pair_thresholds_L0':[2*m for m in masses],
         'diagnostic_first_channel_window_sqrt_s_L0':[2*masses[0],2*masses[1]],
         'mass_scan_coarse_fine_max_difference':max(abs(x['root']-y['root']) for x,y in zip(coarse,fine)),
         'rows':rows,
         'input_sha256':{n:hashlib.sha256((HERE/n).read_bytes()).hexdigest() for n in
            ['GATE761A_SYNTHETIC_VALIDATION_CARD.json','PHOTON_FERMION_MATCHING_2026-09-08_CHECKS.py']}}
    (HERE/'PREDICTION_PHOTON_OBSERVABLE_2026-09-08_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
