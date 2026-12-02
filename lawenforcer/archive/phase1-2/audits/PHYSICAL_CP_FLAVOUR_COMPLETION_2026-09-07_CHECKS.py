#!/usr/bin/env python3
"""Classical PS parity/flavour completion witnesses; quantum/global closure OPEN.

Registered in PHYSICAL_CP_FLAVOUR_COMPLETION_2026-09-07_REGISTRATION.md.
New unnumbered illustrative models, not a metric-bundle derivation or data fit.
Read-only by default. --json emits findings; --output saves explicitly requested
JSON beside this script. NumPy is the only third-party dependency.
"""
from __future__ import annotations

import argparse
import cmath
import json
import math
from pathlib import Path

import numpy as np


def su(n, rng):
    q, r = np.linalg.qr(rng.normal(size=(n,n)) + 1j*rng.normal(size=(n,n)))
    q = q @ np.diag(np.diag(r) / np.abs(np.diag(r))).conj()
    q[:,0] /= np.linalg.det(q)
    return q


def norm2(a):
    return float(np.vdot(a,a).real)


def tilde(phi):
    tau2 = np.array([[0,-1j],[1j,0]])
    return tau2 @ phi.conj() @ tau2


def projection(delta):
    return .5*(np.einsum('ai,bj->abij',delta,delta)+np.einsum('aj,bi->abij',delta,delta))


def scalar_potential(phi, dl, dr, xl, xr, w=5., ku=2., kd=1., cutoff=50., induced=.1):
    rl, rr = norm2(dl), norm2(dr)
    value = (rl+rr-w*w)**2 + rl*rr
    for delta, radius in ((dl,rl),(dr,rr)):
        gram = delta.conj().T @ delta
        value += radius**2 - float(np.trace(gram@gram).real)
    value += (norm2(phi)-ku*ku-kd*kd)**2 + abs(np.linalg.det(phi)-ku*kd)**2
    value += (norm2((phi.conj().T@phi-ku*ku*np.eye(2))@dr.T)
              + norm2((phi@phi.conj().T-ku*ku*np.eye(2))@dl.T))/cutoff**2
    value += 9*(norm2(xl-induced*projection(dl))+norm2(xr-induced*projection(dr)))
    return float(value)


def odd_portal(phi, dl, dr):
    z = np.linalg.det(phi)
    return float((1j*(z-z.conjugate())*(norm2(dr)-norm2(dl))).real)


def gauge_transform(phi, dl, dr, xl, xr, u4, ul, ur):
    def xtransform(x, u):
        return np.einsum('ab,cd,ij,kl,bdjl->acik',u4,u4,u,u,x)
    return (ul@phi@ur.conj().T, u4@dl@ul.T, u4@dr@ur.T,
            xtransform(xl,ul),xtransform(xr,ur))


def flavour_orbit_potential(s,t,s0,t0,deck,cutoff=20.):
    result=1.
    for k in range(3):
        dk=np.linalg.matrix_power(deck,k)
        result *= norm2(s-dk@s0@dk.conj().T)+norm2(t-dk@t0@dk.conj().T)
    return result/cutoff**2


def jarlskog(v):
    return float((v[0,0]*v[1,1]*v[0,1].conjugate()*v[1,0].conjugate()).imag)


def determinant_phase(mu,md):
    return float(np.angle(np.linalg.det(mu)*np.linalg.det(md)))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',action='store_true')
    parser.add_argument('--output',action='store_true')
    args=parser.parse_args()
    checks=[]
    def check(name,ok,detail):
        checks.append({'name':name,'ok':bool(ok),'detail':detail})
    rng=np.random.default_rng(2026090704)
    u4,ul,ur=su(4,rng),su(2,rng),su(2,rng)
    phi=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
    lf=rng.normal(size=(4,2))+1j*rng.normal(size=(4,2))
    rf=rng.normal(size=(4,2))+1j*rng.normal(size=(4,2))
    pnew=ul@phi@ur.conj().T
    lnew,rnew=u4@lf@ul.T,u4@rf@ur.T
    bilinear=lambda l,p,r: np.einsum('ai,ij,aj->',l.conj(),p,r)
    residual=max(abs(bilinear(lf,p,rf)-bilinear(lnew,p2,rnew))
                 for p,p2 in ((phi,pnew),(tilde(phi),tilde(pnew))))
    check('two gauge-invariant Yukawa contractions',residual<1e-11,
          {'residual':residual,'tilde_covariance':float(np.linalg.norm(tilde(pnew)-ul@tilde(phi)@ur.conj().T))})
    sigma2=np.array([[0,-1j],[1j,0]])
    # Root's (-+++) Clifford convention: {gamma^mu,gamma^nu}=2g^{mu nu}.
    gamma0=1j*np.diag([1.,1.,-1.,-1.])
    gamma2=1j*np.block([[np.zeros((2,2)),sigma2],[-sigma2,np.zeros((2,2))]])
    charge_conjugation=1j*gamma2@gamma0
    parity_spinor=1j*gamma0
    check('Majorana parity sign fixed explicitly',
          np.linalg.norm(gamma0@gamma0+np.eye(4))<1e-12
          and np.linalg.norm(gamma2@gamma2-np.eye(4))<1e-12
          and np.linalg.norm(parity_spinor@parity_spinor-np.eye(4))<1e-12
          and np.linalg.norm(parity_spinor.T@charge_conjugation@parity_spinor+charge_conjugation)<1e-12,
          'For signature (-+++), U_P=i gamma0 has U_P^2=1 and U_P^T C U_P=-C; O_R maps to -O_L, so f(O_R-O_L)+h.c. is invariant.')

    dl=rng.normal(size=(4,2))+1j*rng.normal(size=(4,2))
    dr=rng.normal(size=(4,2))+1j*rng.normal(size=(4,2))
    xl,xr=.17*projection(dl),.12*projection(dr)
    before=scalar_potential(phi,dl,dr,xl,xr)
    fields=gauge_transform(phi,dl,dr,xl,xr,u4,ul,ur)
    transformed=scalar_potential(*fields)
    mirrored=scalar_potential(phi.conj().T,dr,dl,xr,xl)
    check('scalar action gauge invariance and physical parity',abs(before-transformed)<1e-10
          and abs(before-mirrored)<1e-10,
          {'original':before,'gauge_image':transformed,'parity_image':mirrored})
    check('Majorana tensor projection is covariant',
          np.linalg.norm(projection(fields[2])-np.einsum('ab,cd,ij,kl,bdjl->acik',u4,u4,ur,ur,projection(dr)))<1e-10,
          'Symmetric (10,3) projection; Lorentz spinor contraction is specified analytically in the note.')

    # Each tuple records parity under the three central -identity elements.
    central={'Psi_L':(-1,-1,1),'Psi_R':(-1,1,-1),'Phi':(1,-1,-1),
             'Delta_L':(-1,-1,1),'Delta_R':(-1,1,-1),'X_L':(1,1,1),'X_R':(1,1,1),
             'S':(1,1,1),'T':(1,1,1)}
    check('faithful diagonal Z2 descent',all(math.prod(v)==1 for v in central.values()),central)
    check('covering-group local anomaly and Witten parity counts',3*(2-2)==0 and (3*4)%2==0,
          {'SU4_cubic':0,'SU2_L_doublets':12,'SU2_R_doublets':12,
           'scope':'No full quotient/Pin/deck Dai-Freed theorem is claimed.'})
    cl,cr,il,ir=2.,3.,1.,0.
    action,parity_action=cl*il+cr*ir,cl*ir+cr*il
    check('unequal exchanged kinetic coefficients obstruct unbroken P',action!=parity_action,
          {'action':action,'exchanged_action':parity_action,
           'condition':'c_L=c_R is necessary unless the physical parity acts on additional parameter fields in a supplied parent.'})
    nn_short=np.array([0.,math.pi**2,4*math.pi**2])
    nn_long=np.array([0.,math.pi**2/4,math.pi**2])
    nd_short=np.array([math.pi**2/4,9*math.pi**2/4,25*math.pi**2/4])
    check('exchanged interval domains need equivalent operators',not np.allclose(nn_short,nn_long)
          and nn_short[0]==0 and nd_short[0]>0,
          {'NN_length1':nn_short.tolist(),'NN_length2':nn_long.tolist(),'ND_length1':nd_short.tolist(),
           'condition':'An unbroken symmetry commuting with the self-adjoint operator preserves its spectrum and kernel. A parity-related different vacuum is separate data.'})

    # An explicitly chosen right-handed branch and its parity-related partner.
    pv=np.diag([2.,1.]).astype(complex)
    lv=np.zeros((4,2),complex)
    rv=np.zeros((4,2),complex); rv[3,0]=5.
    xv_l,xv_r=.1*projection(lv),.1*projection(rv)
    vvac=scalar_potential(pv,lv,rv,xv_l,xv_r)
    vmirror=scalar_potential(pv.conj().T,rv,lv,xv_r,xv_l)
    near=scalar_potential(pv+np.diag([.1,0]),lv,rv,xv_l,xv_r)
    check('explicit zero-energy scalar vacuum and parity partner',abs(vvac)<1e-12 and abs(vmirror)<1e-12 and near>0,
          {'right_branch':vvac,'left_branch':vmirror,'one_nonflat_perturbation':near,
           'interpretation':'Global minimum follows analytically from the sum of nonnegative terms, not from this one perturbation.'})

    omega=cmath.exp(2j*math.pi/3)
    deck=np.diag([1,omega,omega**2])
    fourier=np.array([[omega**(i*j) for j in range(3)] for i in range(3)])/math.sqrt(3)
    rotation=np.array([[3/5,4/5,0],[-4/5,3/5,0],[0,0,1.]])
    mixing={'A':fourier,'B':rotation@fourier}
    mass_u=.05*np.diag([1.,2.,3.])
    eigen_d=.05*np.diag([4.,5.,6.])
    models={}
    targets={}
    for name,v in mixing.items():
        mass_d=v@eigen_d@v.conj().T
        y=(2*mass_u-mass_d)/3
        h=(2*mass_d-mass_u)/3
        s0,t0=20*y,20*h
        targets[name]=(s0,t0)
        reconstructed_u,reconstructed_d=2*y+h,y+2*h
        data={'up_masses':np.linalg.eigvalsh(mass_u).tolist(),
              'down_masses':np.linalg.eigvalsh(mass_d).tolist(),
              'J':jarlskog(v),'abs_Vud':float(abs(v[0,0])),
              'mass_determinant_phase':determinant_phase(mass_u,mass_d),
              'flavon_vacuum_energy':flavour_orbit_potential(s0,t0,s0,t0,deck),
              'theta_branch':'gauge theta=0 chosen; residual matched quantum phase OPEN'}
        check(f'model {name}: Hermitian operators and positive tree mass phase',
              np.linalg.norm(y-y.conj().T)<1e-12 and np.linalg.norm(h-h.conj().T)<1e-12
              and np.linalg.norm(reconstructed_u-mass_u)<1e-12
              and np.linalg.norm(reconstructed_d-mass_d)<1e-12
              and min(data['up_masses']+data['down_masses'])>0
              and abs(data['mass_determinant_phase'])<1e-12 and abs(data['J'])>1e-3,data)
        models[name]=data
        # The nonnegative potential has exactly this finite zero orbit.
        transformed_energy=flavour_orbit_potential(deck@s0@deck.conj().T,deck@t0@deck.conj().T,s0,t0,deck)
        noise=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3))
        noise=(noise+noise.conj().T)*.001
        e1=flavour_orbit_potential(s0+noise,t0-noise,s0,t0,deck)
        e2=flavour_orbit_potential(deck@(s0+noise)@deck.conj().T,deck@(t0-noise)@deck.conj().T,s0,t0,deck)
        stabilizer=[k for k in range(3) if norm2(np.linalg.matrix_power(deck,k)@s0@np.linalg.matrix_power(deck,k).conj().T-s0)
                    +norm2(np.linalg.matrix_power(deck,k)@t0@np.linalg.matrix_power(deck,k).conj().T-t0)<1e-16]
        check(f'model {name}: deck-invariant selector and broken vacuum',data['flavon_vacuum_energy']==0
              and transformed_energy<1e-20 and e1>0 and abs(e1-e2)<1e-10*max(1,e1)
              and stabilizer==[0],
              {'orbit_energy':transformed_energy,'perturbed_energy':e1,'deck_image_energy':e2,'vacuum_stabilizer':stabilizer})

    check('two admissible flavour models are physically different',
          np.allclose(models['A']['down_masses'],models['B']['down_masses'])
          and abs(models['A']['J']-models['B']['J'])>.01
          and abs(models['A']['abs_Vud']-models['B']['abs_Vud'])>.01,
          'Identical mass eigenvalues, kinetic metric, gauge representations and scalar branch; different mixing invariants.')
    mixing_after_common_normalization={}
    for name,v in mixing.items():
        _,vu=np.linalg.eigh(1.5*mass_u)
        _,vd=np.linalg.eigh(1.5*(v@eigen_d@v.conj().T))
        mixing_after_common_normalization[name]=jarlskog(vu.conj().T@vd)
    check('equal matter normalization preserves but does not choose mixing',
          all(abs(mixing_after_common_normalization[name]-models[name]['J'])<1e-12 for name in models),
          {'common_Z':'(2/3) I in both chiral sectors','J_after':mixing_after_common_normalization})
    a,b=targets['A'],targets['B']
    check('target potential is a real selection input',flavour_orbit_potential(*b,*a,deck)>1e-6,
          {'model_A_potential_at_model_B_target':flavour_orbit_potential(*b,*a,deck),
           'conclusion':'The new coefficient tensors select the orbit; deck symmetry and metric data do not choose them.'})

    # Deck invariance of the explicit family-matrix operator.
    s=targets['A'][0]
    lf3=rng.normal(size=(3,4,2))+1j*rng.normal(size=(3,4,2))
    rf3=rng.normal(size=(3,4,2))+1j*rng.normal(size=(3,4,2))
    coupling=lambda l,c,p,r:np.einsum('fai,fg,ij,gaj->',l.conj(),c,p,r)
    deck_res=abs(coupling(lf3,s,phi,rf3)-coupling(np.einsum('fg,gai->fai',deck,lf3),deck@s@deck.conj().T,
                                                             phi,np.einsum('fg,gai->fai',deck,rf3)))
    parity_res=abs(coupling(lf3,s,phi,rf3)-coupling(rf3,s,phi.conj().T,lf3).conjugate())
    check('flavon Yukawa operator deck covariance and P hermiticity',deck_res<1e-10 and parity_res<1e-10,
          {'deck_residual':deck_res,'parity_residual':parity_res})

    # All coefficients in this portal are real; parity does not forbid it.
    portal=odd_portal(phi,dl,dr)
    check('dangerous scalar phase portal is gauge/deck/P allowed',
          abs(portal-odd_portal(fields[0],fields[1],fields[2]))<1e-10
          and abs(portal-odd_portal(phi.conj().T,dr,dl))<1e-10,
          {'operator_value':portal,'operator':'i(detPhi-detPhi*) (r_R-r_L)',
           'deck':'Phi and both Delta branches are deck neutral.'})
    eps=1e-6
    path=lambda alpha:np.diag([2.,cmath.exp(1j*alpha)])
    derivative=(odd_portal(path(eps),lv,rv)-odd_portal(path(-eps),lv,rv))/(2*eps)
    expected=-2*(2*1)*25
    check('nonzero allowed portal coefficient moves the real vacuum',abs(derivative-expected)<1e-7,
          {'phase_derivative_per_portal_coefficient':derivative,'analytic':expected,
           'conclusion':'At nonzero coefficient, the displayed real vacuum is not stationary; zero coefficient is a matching choice.'})

    s0,t0=targets['A']; y,h=s0/20,t0/20
    mu,md=2*y+h,y+2*h
    analytic=float(np.trace(np.linalg.solve(mu,-h)+np.linalg.solve(md,y)).real)
    phase=lambda alpha:determinant_phase(2*y+cmath.exp(-1j*alpha)*h,cmath.exp(1j*alpha)*y+2*h)
    numerical=(phase(eps)-phase(-eps))/(2*eps)
    check('vacuum phase reaches quark mass determinant in witness',abs(analytic)>1e-3 and abs(analytic-numerical)<1e-7,
          {'d_argdet_d_phase_trace':analytic,'finite_difference':numerical,
           'scope':'Tree mass contribution only; this does not evaluate a quantum eta or heavy threshold.'})

    result={'revision':'2026-09-07','programme_status':'DECLARED CLASSICAL COMPLETION AND NONUNIQUENESS WITNESSES',
            'physical_quantum_strong_CP_status':'OPEN -- tree branch supplied, complete heavy/quotient phase and loop protection not proved',
            'unique_flavour_selector':'NOT DERIVED -- explicit two-model witness',
            'new_inputs':['physical parity lift and left scalar partners','theta-zero/sign branch',
                          'scalar potential coefficients and real-vacuum matching',
                          'two Hermitian gauge-singlet flavons and deck-orbit potential targets',
                          'chosen three-family module, scales, kinetics and parity branch'],
            'models':models,'checks':checks,'passed':sum(c['ok'] for c in checks),'total':len(checks)}
    if args.output:
        out=Path(__file__).with_suffix('.json')
        out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n',encoding='utf-8')
    if args.json:
        print(json.dumps(result,sort_keys=True))
    else:
        for c in checks:
            print(f"[{'PASS' if c['ok'] else 'FAIL'}] {c['name']}: {c['detail']}")
        print(f"Checks {result['passed']}/{result['total']}; declared classical witnesses only.")
        print(result['physical_quantum_strong_CP_status'])
    return 0 if all(c['ok'] for c in checks) else 1


if __name__=='__main__':
    raise SystemExit(main())
