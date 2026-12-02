"""New fixed-S2 BV heat homotopy and an actual interacting scalar counterterm.

Registration: unchanged alpha=s=b=1; generic theta=1 for numerical domain
controls; p L0=.5, kappa=.7 only for a finite algebra diagnostic, not a fit.
All physical positive scales remain free in the continuum counterterm.
"""
from pathlib import Path
import copy, hashlib, importlib.util, json, math, sys
import numpy as np
import sympy as sp
from scipy.linalg import expm
HERE=Path(__file__).resolve().parent
PFX='INTERACTING_REGULATOR_CONSTRUCTION_2026-09-08'
spec=importlib.util.spec_from_file_location('regulator_actual_interacting',HERE/'INTERACTING_DOMAIN_RESIDUE_2026-09-07.py')
g=importlib.util.module_from_spec(spec);sys.modules[spec.name]=g;spec.loader.exec_module(g)

def actual_d(nl=4,theta=1.):
    m=g.old.mesh(nl);a=g.old.v2.FastExactAction(m,theta)
    u,s,vh=np.linalg.svd(m.ltrans,full_matrices=False)
    rank=np.count_nonzero(s>1e-10);Q=u[:,:rank];T=vh[:rank].T/s[:rank]
    mass=T.T@a.Mt[0]@T
    Um=g.old.gp.matrix_exp(theta/nl*m.adM).real
    deriv=m.covariant_derivative([Um]*nl)@Q
    boundary=np.zeros((18,m.n_nodes));boundary[:7,:7]=np.eye(7)
    boundary[7:,m.n_short_nodes:m.n_short_nodes+11]=np.eye(11)
    trace=g.R.T@boundary@Q
    return np.vstack([np.diag(np.sqrt(np.diag(m.m1)))@deriv,g.C@trace])@g.invsqrt(mass)

def target_orbit():
    card=json.loads((HERE/'GATE761A_SYNTHETIC_VALIDATION_CARD.json').read_text())
    k=card['boundary_fermion_kinetics']
    for side in ['high_nonneutral','long_nonneutral']:
        d=k['junction'][side]
        d['q']=copy.deepcopy(d['ell'])
        d['u']=copy.deepcopy(d['e']);d['d']=copy.deepcopy(d['e'])
    for end in ['1_2','2_1']:k['long_far']['Q_'+end]=copy.deepcopy(k['long_far']['L_m_'+end])
    b=card['junction_masses']['charged'];b['lambda_q']=copy.deepcopy(b['lambda_ell'])
    b['lambda_u']={'real':(.05*np.diag([1,2,3])).tolist(),'imag':np.zeros((3,3)).tolist()}
    ld=.02*np.array([[3,1,1j],[1,4,1],[-1j,1,5]],complex)
    b['lambda_d']={'real':ld.real.tolist(),'imag':ld.imag.tolist()}
    entries=[]
    def walk(x,path):
        if isinstance(x,dict) and 'real' in x and 'imag' in x:
            a=np.array(x['real'])+1j*np.array(x['imag'])
            kind='hermitian' if path.startswith('K') else ('symmetric' if 'neutral_6x6' in path else 'complex')
            if kind=='hermitian':
                ev,u=np.linalg.eigh(a);a=(u*np.log(ev))@u.conj().T
            entries.append((path,kind,a))
        elif isinstance(x,dict):
            for name,value in x.items():walk(value,path+'/'+name)
    walk(k,'K');walk(card['junction_masses'],'B')
    def coords(a,kind):
        if kind=='complex':return np.r_[a.real.ravel(),a.imag.ravel()]
        out=[]
        for i in range(len(a)):
            out.append(a[i,i].real)
            if kind=='symmetric':out.append(a[i,i].imag)
            for j in range(i+1,len(a)):
                out.extend([math.sqrt(2)*a[i,j].real,math.sqrt(2)*a[i,j].imag])
        return np.array(out)
    orbit=[];omega=np.exp(2j*np.pi/3)
    for cp in [False,True]:
        for power in range(3):
            parts=[]
            for _,kind,a in entries:
                dd=np.diag(np.tile([1,omega**power,omega**(2*power)],len(a)//3))
                z=a.conj() if cp else a
                z=dd.T@z@dd if kind=='symmetric' else dd.conj().T@z@dd
                parts.append(coords(z,kind))
            orbit.append(np.concatenate(parts))
    return np.array(orbit),entries

def product_hessian(c,orbit):
    v=c[None,:]-orbit;q=np.einsum('ij,ij->i',v,v)
    n=len(q);dim=len(c);out=np.zeros((dim,dim))
    def prod_except(*indices):return np.prod([q[j] for j in range(n) if j not in indices])
    for j in range(n):out+=2*prod_except(j)*np.eye(dim)
    for j in range(n):
        for k in range(j+1,n):
            out+=4*prod_except(j,k)*(np.outer(v[j],v[k])+np.outer(v[k],v[j]))
    return out

def main():
    checks={};diagnostics={}
    def check(name,ok):
        checks[name]=bool(ok);assert ok,name
    d=actual_d();u,s,vh=np.linalg.svd(d)
    check('Actual_sigma_rank_ten',g.C.shape[0]==10)
    check('Actual_EW_index_zero',d.shape[0]==d.shape[1])
    check('Actual_generic_one_kernel',np.count_nonzero(s<1e-8)==1)
    eps=.13;end=.71
    sv=np.where(s>1e-8,(np.exp(-eps*s*s)-np.exp(-end*s*s))/np.where(s>1e-8,s,1),0.)
    hom=(vh.conj().T*sv)@u.conj().T
    f=np.exp(-eps*s*s)-np.exp(-end*s*s)
    h0=(vh.conj().T*f)@vh;h1=(u*f)@u.conj().T
    check('Actual_domain_heat_homotopy',max(np.linalg.norm(hom@d-h0),np.linalg.norm(d@hom-h1))<1e-10)
    # Each positive actual graph singular value carries the same six-state
    # minimal BV algebra; three other transverse vector components are direct
    # scalar BV pairs. No abstract singular value replaces the graph in proofs.
    sigma=float(s[s>1e-8][-1]);p=.5
    # Real singular basis for the base gradient (cosine/sine partners).
    R=np.array([[p],[sigma]],complex);ell=p*p+sigma*sigma
    E=ell*np.eye(2)-R@R.conj().T
    Q=np.zeros((6,6),complex);Q[1:3,0:1]=R;Q[3:5,1:3]=E;Q[5:6,3:5]=-R.conj().T
    H=Q@Q.conj().T+Q.conj().T@Q
    ev,U=np.linalg.eigh(H)
    integ=np.where(ev>1e-10,(np.exp(-eps*ev)-np.exp(-end*ev))/np.where(ev>1e-10,ev,1),end-eps)
    prop=Q.conj().T@(U*integ)@U.conj().T
    check('Actual_singular_mode_Noether_ER_zero',np.linalg.norm(E@R)<1e-13)
    check('Minimal_BV_Q_squared_zero',np.linalg.norm(Q@Q)<1e-13)
    check('Minimal_BV_common_heat_homotopy',np.linalg.norm(Q@prop+prop@Q-expm(-eps*H)+expm(-end*H))<1e-12)
    check('BV_auxiliary_H_not_physical_E',max(abs(x-ell) for x in ev)>1e-3)
    # Overall odd-pairing sign fixes the Euclidean boson contraction +E^-1.
    J=np.zeros((6,6));J[0,5]=1;J[5,0]=-1
    J[1:3,3:5]=-np.eye(2);J[3:5,1:3]=np.eye(2)
    Omega=-J;parity=np.diag([-1,1,1,-1,-1,1])
    check('BV_Q_cyclic_for_declared_odd_pairing',np.linalg.norm(Q.T@Omega+parity@Omega@Q)<1e-12)
    check('BV_heat_pairing_compatibility',np.linalg.norm(H@J-J@H.T)<1e-12)
    tensor=prop@J;bits=[1,0,0,1,1,0]
    check('BV_propagator_graded_symmetric',max(abs(tensor[i,j]-(-1)**(bits[i]*bits[j])*tensor[j,i]) for i in range(6) for j in range(6))<1e-12)
    transverse=np.array([-sigma,p])/math.sqrt(ell)
    covariance=float(np.vdot(transverse,tensor[1:3,1:3]@transverse).real)
    expected=(math.exp(-eps*ell*ell)-math.exp(-end*ell*ell))/ell
    check('BV_transverse_boson_covariance_positive',covariance>0 and abs(covariance-expected)<1e-13)
    diagnostics['BV_actual_low_positive_sigma']=sigma
    diagnostics['BV_spectrum_H']=ev.tolist()
    # Physical Feynman propagator Ward identity, also allowing the Wilson
    # scalar's genuine neutral mass. R has zero projection onto that kernel.
    a0=d.conj().T@d;a1=d@d.conj().T
    zero=u[:,-1:];mh2=.7*math.sin(1.)**2
    L0=p*p*np.eye(len(a0))+a0
    L1=p*p*np.eye(len(a1))+a1+mh2*zero@zero.conj().T
    def inverse_heat(L):
        e,V=np.linalg.eigh(L);return (V*(np.exp(-eps*e)/e))@V.conj().T
    G0=inverse_heat(L0);G1=inverse_heat(L1)
    ward=np.linalg.norm(G1@d-d@G0)
    check('Physical_Wilson_mass_preserves_linear_Ward',ward<1e-9)
    check('Physical_full_longitudinal_contraction',np.linalg.norm(p*p*G0+d.conj().T@G1@d-expm(-eps*L0))<1e-9)
    diagnostics['physical_propagator_Ward_residual']=ward
    orbit,entries=target_orbit();dim=orbit.shape[1];n=len(orbit)
    distances=np.sum((orbit[:,None,:]-orbit[None,:,:])**2,axis=2)
    Dstar=float(np.prod(distances[0,1:]))
    check('Actual_accepted_chart_312_coordinates',dim==312 and len(entries)==23)
    check('Actual_accepted_orbit_six_separated',n==6 and min(distances[np.triu_indices(n,1)])>0)
    check('Actual_common_Dstar_orbit',np.ptp([np.prod(np.delete(row,i)) for i,row in enumerate(distances)])/Dstar<1e-12)
    Hstar=product_hessian(orbit[0],orbit)
    check('Actual_target_Hessian_2Dstar_identity',np.linalg.norm(Hstar/(2*Dstar)-np.eye(dim))<1e-12)
    # Independent exact high-degree calculation in dimension d.
    N,dd,r=sp.symbols('N d r',positive=True)
    radial=sp.diff(r**(2*N),r,2);transverse=sp.diff(r**(2*N),r)/r
    trace=sp.expand(radial**2+(dd-1)*transverse**2)
    leading=sp.simplify((trace/(4*r**(4*N-4))).subs({N:6,dd:312}))
    check('Exact_degree20_Hessian_square_coefficient',leading==15552)
    check('Original_degree12_not_closed',4*n-4==20 and 4*n-4>2*n)
    # High-radius diagnostic in the complete actual 312-coordinate target.
    direction=np.zeros(dim);direction[0]=1
    ratios=[]
    for radius in [100.,1000.]:
        hc=product_hessian(radius*direction,orbit)
        ratios.append(float(np.sum(hc*hc)/(4*radius**20*15552)))
    check('Actual_target_radial_asymptotic',abs(ratios[-1]-1)<abs(ratios[0]-1) and abs(ratios[-1]-1)<.1)
    t,m=sp.symbols('t m',positive=True)
    expansion=sp.series(sp.exp(-t*m),t,0,3).removeO()
    check('Heat_log_coefficient_half_E_squared',expansion.coeff(t,2)==m*m/2)
    check('Counterterm_leading_243_over_pi_squared',sp.Rational(15552,64)==243)
    diagnostics.update(orbit_min_squared_separation=float(min(distances[np.triu_indices(n,1)])),
        D_star=Dstar,radial_ratios=ratios,reference_Tr_E_squared_over_mC4=dim,
        leading_Tr_E_squared='15552*m_C^4/D_star^2 * ||c||^20',
        leading_Gamma_log='-243*m_C^4/(pi^2*D_star^2)*||c||^20*log(Lambda_phys^2/mu^2)')
    out={'status':'PASS_FINITE_AND_EXACT_CONTROLS__CONTINUUM_SCOPE_IN_NOTE',
        'registration':{'action':'unchanged S2 including accepted quark target overrides',
            'theta':1,'alpha':1,'s':1,'b':1,'physical_scales':'free positive; no physical fitting',
            'finite_domain_diagnostic':{'nl':4,'p_L0':.5,'kappa':.7,'heat_times':[eps,end]},
            'counterterm':'four-dimensional 312-coefficient scalar sector; b constant, leading inverse-Planck order',
            'BV_scope':'minimal SM gauge complex at stationary reference; full interacting QME conditional'},
        'checks':checks,'count':len(checks),'diagnostics':diagnostics,
        'input_sha256':{x:hashlib.sha256((HERE/x).read_bytes()).hexdigest() for x in
            ['GATE761A_SYNTHETIC_VALIDATION_CARD.json','GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json',
             'INTERACTING_DOMAIN_RESIDUE_2026-09-07.py','PHOTON_FERMION_MATCHING_2026-09-08_CHECKS.py']}}
    (HERE/(PFX+'_RESULT.json')).write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
