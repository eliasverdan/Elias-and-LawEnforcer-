#!/usr/bin/env python3
"""Physical charged one-loop successor: no historical outputs are overwritten."""
import copy, hashlib, json, math
from pathlib import Path
import numpy as np
import mpmath as mp
import GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE as old
import GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2 as v2

HERE = Path(__file__).resolve().parent
CARD = HERE / 'GATE761A_SYNTHETIC_VALIDATION_CARD.json'
WEIGHTS = {'lepton': 1., 'up': 4./3, 'down': 1./3}

def configurations():
    c = old.load_configuration(json.loads(CARD.read_text()))
    out = {'lepton': c, 'up': copy.deepcopy(c), 'down': copy.deepcopy(c)}
    out['up']['lambda_e'] = .05*np.diag([1,2,3]).astype(complex)
    out['down']['lambda_e'] = .02*np.array([[3,1,1j],[1,4,1],[-1j,1,5]],complex)
    return out

def transfer(p, mass, length):
    """D=(-i tau2)d/dr-tau1 M; spectral parameter lambda=i p."""
    w,u=np.linalg.eigh(mass); k=np.sqrt(p*p+w*w)
    s=np.empty_like(k); nz=k>1e-12
    s[nz]=np.sinh(k[nz]*length)/k[nz]; s[~nz]=length
    c=np.cosh(k*length)
    f=lambda v:(u*v)@u.conj().T
    return np.block([[f(c+w*s),1j*f(p*s)],[-1j*f(p*s),f(c-w*s)]])

def nd(t,p,K):
    n=t.shape[0]//2
    return t[n:,:n]-1j*p*K@t[:n,:n],t[n:,n:]-1j*p*K@t[:n,n:]

def matching(p,theta,c,b=1.):
    # Borrow only the published geometric polarizations, not the old Euclidean rows.
    ns=[];ds=[]
    for name,chir,K in [('Psi_L','L',c['Z_short_PsiL']),('Psi_R','R',c['Z_short_PsiR'])]:
        pol=old.left_polarization if chir=='L' else old.right_polarization
        t=pol(1)@transfer(p,c['M_'+name],b*c['short_length'])@pol(-1).conj().T
        n,d=nd(t,p,K);ns.append(n);ds.append(d)
    nh,dh=old.block_diagonal(*ns),old.block_diagonal(*ds)
    t=transfer(p,c['M_Lm'],b*c['long_length']);a,bb,cc,d=t[:3,:3],t[:3,3:],t[3:,:3],t[3:,3:]
    z=np.zeros((3,3),complex)
    raw=np.block([[a,z,bb,z],[z,a,z,bb],[cc,z,d,z],[z,cc,z,d]])
    pj,pf=old.long_polarizations(theta)
    nl,dl=nd(pf@raw@pj.conj().T,p,old.block_diagonal(c['Z_long_Lm_2_1'],c['Z_long_Lm_1_2']))
    kh=old.block_diagonal(c['Z_junction_high_ell'],c['Z_junction_high_e'])
    kl=old.block_diagonal(c['Z_junction_long_ell'],c['Z_junction_long_e'])
    bridge=old.block_diagonal(c['lambda_ell'],c['lambda_e']);z=np.zeros((6,6));eye=np.eye(6)
    return np.block([[nh,z,dh,z],[z,nl,z,dl],[-1j*p*kh,bridge,eye,z],[bridge.conj().T,-1j*p*kl,z,eye]])

def logdet(p,theta,c,b=1.):
    return float(np.linalg.slogdet(matching(p,theta,c,b))[1])

def mp_matrix(a):
    return mp.matrix([[mp.mpc(str(complex(x).real),str(complex(x).imag)) for x in row] for row in a])

def mp_block(rows):
    out=mp.matrix(sum(row[0].rows for row in rows),sum(x.cols for x in rows[0]));rr=0
    for row in rows:
        cc=0
        for x in row:
            out[rr:rr+x.rows,cc:cc+x.cols]=x;cc+=x.cols
        rr+=row[0].rows
    return out

def mp_transfer(p,mass,length):
    # Actual selected bulk masses are diagonal; no boundary diagonalization.
    w=[mass[i,i] for i in range(3)]
    kval=[mp.sqrt(p*p+x*x) for x in w]
    sv=[mp.sinh(length*k)/k if k else length for k in kval]
    cv=[mp.cosh(length*k) for k in kval]
    return mp_block([[mp.diag([cv[i]+w[i]*sv[i] for i in range(3)]),mp.diag([1j*p*x for x in sv])],
                     [mp.diag([-1j*p*x for x in sv]),mp.diag([cv[i]-w[i]*sv[i] for i in range(3)])]])

def mp_logdet(p,theta,c,b=1):
    cs={k:mp_matrix(v) if isinstance(v,np.ndarray) else mp.mpf(str(v)) for k,v in c.items()}
    def diag(a,bb): return mp_block([[a,mp.zeros(a.rows,bb.cols)],[mp.zeros(bb.rows,a.cols),bb]])
    def nn(t,K):
        n=t.rows//2
        return t[n:,:n]-1j*p*K*t[:n,:n],t[n:,n:]-1j*p*K*t[:n,n:]
    ns=[];ds=[]
    for name,chir,K in [('Psi_L','L',cs['Z_short_PsiL']),('Psi_R','R',cs['Z_short_PsiR'])]:
        pol=old.left_polarization if chir=='L' else old.right_polarization
        t=mp_matrix(pol(1))*mp_transfer(p,cs['M_'+name],b*cs['short_length'])*mp_matrix(pol(-1)).H
        n,d=nn(t,K);ns.append(n);ds.append(d)
    nh,dh=diag(*ns),diag(*ds)
    t=mp_transfer(p,cs['M_Lm'],b*cs['long_length']);a,bb,cc,d=t[:3,:3],t[:3,3:],t[3:,:3],t[3:,3:];z=mp.zeros(3)
    raw=mp_block([[a,z,bb,z],[z,a,z,bb],[cc,z,d,z],[z,cc,z,d]])
    pj=mp_matrix(old.long_polarizations(0)[0]);pf0=mp_matrix(old.long_polarizations(0)[1])
    csn,snn=mp.cos(theta/2),mp.sin(theta/2);I=mp.eye(3)
    rot=mp_block([[csn*I,snn*I],[-snn*I,csn*I]])
    pf=pf0*diag(rot,rot)
    nl,dl=nn(pf*raw*pj.H,diag(cs['Z_long_Lm_2_1'],cs['Z_long_Lm_1_2']))
    kh=diag(cs['Z_junction_high_ell'],cs['Z_junction_high_e']);kl=diag(cs['Z_junction_long_ell'],cs['Z_junction_long_e'])
    bridge=diag(cs['lambda_ell'],cs['lambda_e']);z=mp.zeros(6);I=mp.eye(6)
    mat=mp_block([[nh,z,dh,z],[z,nl,z,dl],[-1j*p*kh,bridge,I,z],[bridge.H,-1j*p*kl,z,I]])
    return mp.log(abs(mp.det(mat)))

def slope(c,theta=1,b=1):
    # d/d Q_E^2 log det M(i sqrt(b) Q_E), including Einstein mass conversion.
    return b*mp.diff(lambda p:mp_logdet(p,mp.mpf(theta),c,mp.mpf(b)),mp.mpf(0),2)/2

def momentum_shift(c,Q=.1,theta=1,b=1,n=128):
    xs,ws=np.polynomial.legendre.leggauss(n);xs=(xs+1)/2;ws=ws/2
    zero=logdet(0,theta,c,b)
    return -sum(w*x*(1-x)*(logdet(math.sqrt(b*x*(1-x))*Q,theta,c,b)-zero)
                for x,w in zip(xs,ws))/(2*math.pi**2)

def main():
    cfg=configurations();checks={};results={}
    checks['frozen_card_hash']=hashlib.sha256(CARD.read_bytes()).hexdigest()=='b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65'
    mp.mp.dps=35
    for name,c in cfg.items():
        s35=slope(c);mp.mp.dps=55;s55=slope(c);mp.mp.dps=35
        low=momentum_shift(c,n=64);high=momentum_shift(c,n=128)
        angular=logdet(0,1,c)-logdet(0,math.pi/2,c)
        target=6*math.log(math.sin(.5)/math.sin(math.pi/4))
        checks[name+'_exact_zero_angle']=abs(angular-target)<1e-11
        checks[name+'_positive_monotonic']=all(logdet(p,1,c)>logdet(0,1,c) for p in [.0001,.01,.1,1,10])
        checks[name+'_even']=abs(logdet(.13,1,c)-logdet(-.13,1,c))<1e-12
        checks[name+'_precision']=abs(s35-s55)<mp.mpf('1e-25')
        checks[name+'_quadrature']=abs(low-high)<1e-10
        checks[name+'_transcription']=abs(float(mp_logdet(mp.mpf('.13'),mp.mpf(1),c))-logdet(.13,1,c))<1e-11
        signed=copy.deepcopy(c)
        for k in v2.RIGHT_HANDED_WENTZELL_KEYS:signed[k]=-signed[k]
        checks[name+'_existing_v2_equivalence']=max(abs(logdet(p,t,c)-old.direct_log_determinant(p,t,signed)) for p in [.01,.1,1,10] for t in [1,math.pi/2])<1e-11
        results[name]={'sum_inverse_Einstein_mass_squared_L0_units':str(s55),'unweighted_DeltaZ_Q0p1L0':high,
                       'quadrature_64_128_difference':abs(low-high),'zero_angle_logdet_ratio':angular}
    wmp={'lepton':mp.mpf(1),'up':mp.mpf(4)/3,'down':mp.mpf(1)/3}
    sf=sum(wmp[n]*mp.mpf(results[n]['sum_inverse_Einstein_mass_squared_L0_units']) for n in cfg)
    dz=sum(WEIGHTS[n]*results[n]['unweighted_DeltaZ_Q0p1L0'] for n in cfg)
    angular=-4/(3*mp.pi**2)*mp.log(mp.sin(mp.mpf('.5'))/mp.sin(mp.pi/4))
    derivative=-2/(3*mp.pi**2)*mp.cot(mp.mpf('.5'))
    # Exact all-tower angular identity and finite momentum subtraction are separate outputs.
    legacy_drop=old.direct_log_determinant(.1,math.pi/2,cfg['lepton'])-old.direct_log_determinant(0,math.pi/2,cfg['lepton'])
    checks['legacy_nonpositive_product_detected']=legacy_drop<0
    # Exact Card tiny-bare anchor: no K/B, M=0; paired short zero modes and two long towers.
    bare=old.zero_contacts_and_bridges(cfg['lepton'])
    for k in ['M_Psi_L','M_Psi_R','M_Lm']:bare[k]=np.zeros((3,3),complex)
    p=.3;pref=.2;t=1.
    expected=6*math.log(math.sinh(p*.25)/math.sinh(pref*.25))+3*math.log((math.sinh(p)**2+math.cos(t/2)**2)/(math.sinh(pref)**2+math.cos(t/2)**2))
    checks['full_tower_bare_spin_count_anchor']=abs(logdet(p,t,bare)-logdet(pref,t,bare)-expected)<1e-11
    momentum_table={}
    for Q in [.01,.1,.5,1.]:
        v256=sum(WEIGHTS[n]*momentum_shift(c,Q=Q,n=256) for n,c in cfg.items())
        v512=sum(WEIGHTS[n]*momentum_shift(c,Q=Q,n=512) for n,c in cfg.items())
        momentum_table[str(Q)]={'DeltaZ':v512,'quadrature_256_512_difference':abs(v512-v256)}
    checks['extended_momentum_quadrature']=max(v['quadrature_256_512_difference'] for v in momentum_table.values())<1e-8
    radius_derivatives={}
    for h in [.001,.0001]:
        radius_derivatives[str(h)]=sum(WEIGHTS[n]*(momentum_shift(c,b=1+h,n=128)-momentum_shift(c,b=1-h,n=128))/(2*h) for n,c in cfg.items())
    checks['fixed_physical_parameter_radius_convergence']=abs(radius_derivatives['0.001']-radius_derivatives['0.0001'])<3e-8
    checks={k:bool(v) for k,v in checks.items()}
    out={'status':'PASS' if all(checks.values()) else 'FAIL','checks':checks,'checks_passed':sum(checks.values()),
         'inputs':{'theta':1,'theta_reference':'pi/2','b':1,'L0_units':1,'Q_E_L0':.1,'angles_are_new_conditional_inputs':True,
                   'quark_overrides':'compact reference equations (2),(4), copied lepton kinetics and lambda_ell',
                   'bulk_masses_K_fixed_under_b':True,'Einstein_masses':'m_E=m_J/sqrt(b)',
                   'rounding_is_not_directed':True,'spectral_truncation':None},
         'sectors':results,'momentum_table':momentum_table,'fixed_parameter_radius_derivative_at_QE0p1L0':radius_derivatives,
         'total':{'charge_weighted_inverse_mass_squared':str(sf),'DeltaZ_derivative_wrt_QE_squared_L0_units':str(-sf/(60*mp.pi**2)),
                 'DeltaZ_QE0p1L0':dz,'relative_Thomson_DeltaZ_theta1_vs_pi_over2':str(angular),
                 'theta_derivative_relative_Thomson_at1':str(derivative),'b_derivative_relative_Thomson':0},
         'historical_engine_monotonicity_counterexample':{'theta':'pi/2','p':.1,'logdet_p_minus_logdet_0':legacy_drop},
         'hashes':{str(CARD.name):hashlib.sha256(CARD.read_bytes()).hexdigest(),Path(__file__).name:hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                   Path(v2.__file__).name:hashlib.sha256(Path(v2.__file__).read_bytes()).hexdigest()}}
    target=HERE/'PHOTON_FERMION_MATCHING_2026-09-08_RESULT.json';target.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
    if not all(checks.values()):raise SystemExit(1)
if __name__=='__main__':main()
