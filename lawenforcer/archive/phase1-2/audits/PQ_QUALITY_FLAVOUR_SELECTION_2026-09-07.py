"""Exact arithmetic and finite transcription checks for the companion proof.

No sample replaces the all-bundle index/AHSS proof or the nonnegative-potential
vacuum proof. The model is a declared finite-cutoff gauge EFT, not a prediction.
"""
from __future__ import annotations
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations_with_replacement
import hashlib, json, math
import numpy as np

HERE=Path(__file__).resolve().parent
PREFIX='PQ_QUALITY_FLAVOUR_SELECTION_2026-09-07'


def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest().upper()


def pack(a,copies=1):
    # Physical L/R charges; convert chirality explicitly in anomaly sums.
    fields=[]
    for kind,dim,Y,sgn,V in [('D1',3,F(-1,3),1,1),('D2',3,F(-1,3),1,1),
                            ('D3',3,F(-1,3),1,-1),('E',1,F(-1),-1,1)]+[
                            (f'N{i}',1,F(0),-1,1) for i in range(8)]:
        fields.append({'name':kind,'copies':copies,'dim':dim,'Y':Y,
                       'XL':F(sgn*a),'XR':F(-sgn*a),'V':F(V),'pq_sign':sgn})
    return fields


def anomaly_checks(N):
    fields=pack(1,N)+pack(-N)
    cubic={}
    for names in combinations_with_replacement(('Y','X','V'),3):
        value=F(0)
        for f in fields:
            def prod(chirality):
                out=F(1)
                for name in names: out*=f['X'+chirality] if name=='X' else f[name]
                return out
            value+=f['copies']*f['dim']*(prod('L')-prod('R'))
        cubic[''.join(names)]=value
    linear={name:sum((f['copies']*f['dim']*((f['XL']-f['XR']) if name=='X' else 0)
                     for f in fields),F(0)) for name in ('Y','X','V')}
    su3x=sum((f['copies']*(f['XL']-f['XR']) for f in fields if f['name'].startswith('D')),F(0))
    assert all(v==0 for v in cubic.values()) and all(v==0 for v in linear.values()) and su3x==0
    B={}
    for x,y in combinations_with_replacement(('Y','X','V'),2):
        value=F(0)
        for f in fields:
            for lr in ('L','R'):
                xx=f['X'+lr] if x=='X' else f[x]
                yy=f['X'+lr] if y=='X' else f[y]
                value+=F(2,3)*f['copies']*f['dim']*xx*yy
        if x==y=='X': value+=F(4+4*N*N,3)
        B[x+y]=value
    assert B['YV']==-F(8*(N+1),3) and B['VV']==24*(N+1)
    assert B['YY']==F(8*(N+1),3) and B['XX']==24*N*(N+1)+F(4*(1+N*N),3)
    assert B['YX']==B['XV']==0
    # PQ charges in an ordinary pack: L=sign/2, R=-sign/2.
    pq={}
    for x,y in combinations_with_replacement(('Y','X','V'),2):
        value=F(0)
        for f in pack(1):
            for lr,sign in (('L',1),('R',-1)):
                xx=f['X'+lr] if x=='X' else f[x]
                yy=f['X'+lr] if y=='X' else f[y]
                qpq=F(sign*f['pq_sign'],2)
                value+=sign*f['dim']*qpq*xx*yy
        pq[x+y]=value
    assert all(v==0 for v in pq.values())
    return {'N':N,'Abelian_cubic_anomalies':{k:str(v) for k,v in cubic.items()},
            'linear_gravitational_anomalies':{k:str(v) for k,v in linear.items()},
            'SU3_squared_X_anomaly':str(su3x),'weak_doublets_added':0,
            'PQ_Abelian_squared_or_mixed_anomalies_per_ordinary_pack':{k:str(v) for k,v in pq.items()},
            'one_loop_charge_normalized_B_new':{k:str(v) for k,v in B.items()},
            'QCD_b0_above_all_new_thresholds':5-2*N,
            'QCD_b0_between_ordinary_and_mirror_thresholds':7-2*N,
            'lowest_PQ_breaking_polynomial_dimension':N+1}


def rank2(matrix):
    a=[list(map(lambda x:int(x)%2,row)) for row in matrix]
    rank=0
    if not a:return 0
    for col in range(len(a[0])):
        pivot=next((i for i in range(rank,len(a)) if a[i][col]),None)
        if pivot is None:continue
        a[rank],a[pivot]=a[pivot],a[rank]
        for i in range(len(a)):
            if i!=rank and a[i][col]:a[i]=[x^y for x,y in zip(a[i],a[rank])]
        rank+=1
    return rank


def ahss_check():
    h4=['a2','b2','c2line','ab','ac','bc','C2']
    h6=['a3','b3','c3line','a2b','ab2','a2c','ac2','b2c','bc2','abc','aC2','bC2','cC2','C3']
    sq={key:[] for key in h4}
    sq.update(ab=['a2b','ab2'],ac=['a2c','ac2'],bc=['b2c','bc2'],C2=['aC2','C3'])
    incoming=np.array([[int(h in sq[k]) for h in h6] for k in h4],dtype=int)
    outgoing=np.zeros((3,7),dtype=int);outgoing[:,:3]=np.eye(3,dtype=int)
    assert np.all((outgoing@incoming)%2==0)
    assert rank2(outgoing)==3 and rank2(incoming)==4
    assert 7-rank2(outgoing)-rank2(incoming)==0
    return {'target':'BU(3) x BU(1)_X x BU(1)_V','H4_mod2_basis':h4,'H6_integral_basis':h6,
            'd2_incoming_rank':4,'d2_outgoing_rank':3,'E3_4_1_dimension':0,
            'conclusion':'Omega_5^Spin(target)=0; all other total-degree-five entries vanish'}


# Gaussian rational arithmetic for exact flavour witnesses.
class C:
    def __init__(self,r=0,i=0): self.r,self.i=F(r),F(i)
    def __add__(self,o):
        if not isinstance(o,C):o=C(o)
        return C(self.r+o.r,self.i+o.i)
    __radd__=__add__
    def __neg__(self):return C(-self.r,-self.i)
    def __sub__(self,o):return self+-o if isinstance(o,C) else self+C(-o)
    def __mul__(self,o):
        if not isinstance(o,C):o=C(o)
        return C(self.r*o.r-self.i*o.i,self.r*o.i+self.i*o.r)
    __rmul__=__mul__
    def conj(self):return C(self.r,-self.i)
    def data(self):return {'real':str(self.r),'imag':str(self.i)}


def mm(a,b):return [[sum((a[i][k]*b[k][j] for k in range(len(b))),C()) for j in range(len(b[0]))] for i in range(len(a))]
def madd(a,b):return [[x+y for x,y in zip(row,br)] for row,br in zip(a,b)]
def scale(a,k):return [[k*x for x in row] for row in a]
def det3(a):return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-
                   a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+
                   a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))
def comm(a,b):return madd(mm(a,b),scale(mm(b,a),-1))
def adjoint(a):return [[a[j][i].conj() for j in range(len(a))] for i in range(len(a[0]))]


def flavour_checks():
    aa=[[C(10),C(1),C(1)],[C(1),C(20),C(1)],[C(1),C(1),C(30)]]
    bb=[[C(40),C(0,1),C(3)],[C(0,-1),C(50),C(2)],[C(3),C(2),C(60)]]
    a,b=scale(aa,F(1,10)),scale(bb,F(1,10))
    i2=(a[0][1]*b[1][0]).i
    cab=comm(a,b);cube=mm(mm(cab,cab),cab)
    i6=sum((cube[i][i].i for i in range(3)),F(0))/6
    assert i2==-F(1,100) and i6==F(89,20000)
    mu,md=madd(scale(a,2),b),madd(a,scale(b,2))
    physical_cp=det3(comm(mm(mu,mu),mm(md,md)))
    assert physical_cp.r==0 and physical_cp.i!=0
    for m in (a,b,mu,md):
        for i in range(3):
            assert m[i][i].i==0
            assert m[i][i].r>sum((abs(m[i][j].r)+abs(m[i][j].i) for j in range(3) if j!=i),F(0))
    # Exact distinct CP/deck orbit lower bound and Hessian bound.
    assert 2*F(1,10)**2*3==F(3,50)
    assert 2*F(2,10)**2==F(2,25)>F(3,50)
    hessian_lower=2*F(3,50)**5
    # Explicit phase-shifted positive-square vacuum: w=1, ku=2, kd=1, eta=1.
    determinant_target=C(2,i2)
    modulus2=determinant_target.r**2+determinant_target.i**2
    assert modulus2<F(16) and modulus2>0
    phase_hessian=2*modulus2
    shifted_mu=madd(scale(a,2),scale(b,C(1,F(1,200))))
    shifted_md=madd(scale(a,C(1,-F(1,200))),scale(b,2))
    shifted_cp=det3(comm(mm(shifted_mu,adjoint(shifted_mu)),mm(shifted_md,adjoint(shifted_md))))
    assert shifted_cp.r==0 and shifted_cp.i!=0
    shifted_det_product=det3(shifted_mu)*det3(shifted_md)
    omega=np.exp(2j*np.pi/3);deck=np.diag([1,omega,omega**2])
    af=np.array([[complex(float(z.r),float(z.i)) for z in row] for row in a])
    bf=np.array([[complex(float(z.r),float(z.i)) for z in row] for row in b])
    orbit=[]
    for cp in (False,True):
        for k in range(3):
            dk=np.linalg.matrix_power(deck,k)
            orbit.append((dk@(af.conj() if cp else af)@dk.conj().T,
                          dk@(bf.conj() if cp else bf)@dk.conj().T))
    def potential(x,y):return float(np.prod([np.linalg.norm(x-u)**2+np.linalg.norm(y-v)**2 for u,v in orbit]))
    test_a=af+.017*np.eye(3);test_b=bf-.023*np.eye(3)
    values=[potential(test_a,test_b),potential(deck@test_a@deck.conj().T,deck@test_b@deck.conj().T),potential(test_a.conj(),test_b.conj())]
    assert max(values)-min(values)<1e-18
    assert all(potential(x,y)<1e-65 for x,y in orbit)
    fourier=np.array([[omega**(i*j) for j in range(3)] for i in range(3)])/math.sqrt(3)
    rotation=np.array([[.6,.8,0],[-.8,.6,0],[0,0,1]])
    mixing=[]
    for V in (fourier,rotation@fourier):
        J=float(np.imag(V[0,0]*V[1,1]*np.conj(V[0,1]*V[1,0])))
        mixing.append({'J':J,'J_squared':J*J,'abs_Vud':float(abs(V[0,0]))})
    assert abs(mixing[0]['J_squared']-1/108)<1e-15
    assert abs(mixing[1]['J_squared']-49/67500)<1e-15
    # For R(c,s)F, J=(c²-s²)sqrt(3)/18, so these squares are rational.
    exact_j2=[F(1,108),(F(3,5)**2-F(4,5)**2)**2/F(108)]
    assert exact_j2==[F(1,108),F(49,67500)]
    return {'I2_12':str(i2),'I6_AB':str(i6),'det_commutator_physical_Hu_Hd':physical_cp.data(),
            'Mu_determinant':det3(mu).data(),'Md_determinant':det3(md).data(),
            'six_point_CP_deck_orbit_squared_distance_lower':str(F(3,50)),
            'flavon_Hessian_lower_in_units_lambda_MF_squared':str(hessian_lower),
            'stable_complex_detPhi_target':determinant_target.data(),
            'phase_Hessian_in_units_rho':str(phase_hessian),
            'shifted_phase_actual_det_commutator_Hu_Hd':shifted_cp.data(),
            'shifted_phase_actual_det_Mu_times_det_Md':shifted_det_product.data(),
            'same_mass_inequivalent_CP_symmetric_selectors':mixing,
            'same_mass_selector_exact_J_squared':[str(x) for x in exact_j2],
            'invariance_point_checks_role':'transcription diagnostics; analytic orbit permutation is the invariance proof'}


def running_and_quality_checks():
    # Supplied dimensionless illustration, not an inferred physical QCD match.
    eps,chi_ratio,gs2,c=1e-10,1e-40,.4,1.
    rows=[]
    for N in (6,8,10,12):
        Lmin=(math.log(c/(3*eps*chi_ratio))-(N-1)*math.log(2)/2)/(N-3)
        Lmax=8*math.pi**2/((2*N-5)*gs2)
        assert Lmin>Lmax
        rows.append({'N':N,'quality_min_log_M_over_f':Lmin,
                     'optimistic_one_loop_Landau_max_log_M_over_f':Lmax,
                     'joint_window':'EMPTY_FOR_THESE_SUPPLIED_INPUTS',
                     'colour_multiplicity_loop_at_f':3*(N+1)*gs2/(16*math.pi**2)})
    # Internally perturbative gauge EFT point; make thresholds active too early
    # to overestimate one-loop running. ln200<6 and 8pi²>72 are rigorous coarse
    # constants. This example is explicitly NOT a PQ-quality solution.
    N=6
    inv_gs_lower=F(5,2)-F(7,12)
    assert inv_gs_lower==F(23,12)
    gs_upper=1/inv_gs_lower
    colour_loop_upper=F(3*(N+1),144)*gs_upper
    assert colour_loop_upper<F(77,1000)
    byy=F(41,6)+F(8*(N+1),3)
    byv=-F(8*(N+1),3);bvv=F(24*(N+1))
    bxx=F(24*N*(N+1))+F(4*(1+N*N),3)
    kyy_lower=10-byy/12;kvv_lower=10000-bvv/12;kyv_upper=abs(byv)/12
    assert kyy_lower>kyv_upper and kvv_lower>kyv_upper
    kxx_lower=1000000-bxx/12
    assert kxx_lower>999911
    # A bound on the largest Y/V loop eigenvalue follows from K>=min K I,
    # but a rescaled Gershgorin estimate better preserves the tiny V coupling.
    # Here conservative ||K^-1|| bound still suffices (<0.24); report a sharper
    # diagonal-rescaled bound using K>=diag(kyy-|off|,kvv-|off|).
    diagy=kyy_lower-kyv_upper;diagv=kvv_lower-kyv_upper
    # trace of K^-1 B bounds the positive semidefinite beta loop eigenvalue.
    abelian_loop_upper=(byy/diagy+bvv/diagv)/144
    x_loop_upper=bxx/kxx_lower/144
    yukawa_loop_upper=F(18*(N+1),144)*F(2,100)**2
    assert abelian_loop_upper<F(3,100) and x_loop_upper<F(1,10000)
    assert yukawa_loop_upper<F(1,1000)
    mass_ratios={'ordinary_and_mirror_D_E_N':.02/math.sqrt(2),
                 'radial_S_and_T':math.sqrt(.002),
                 'massive_X':2*math.sqrt(1e-6*(1+N*N))}
    assert all(.01<x<2 for x in mass_ratios.values())
    witness_abs_c=1e-6
    breaking_ratio=witness_abs_c*2**(-(N-1)/2)*2**(-(N-3))
    assert breaking_ratio>3*eps # fails phase-independent test for chi/f4<=1
    assert N*(N-2)*breaking_ratio<1e-6 # harmless radial Hessian perturbation
    radial_diag_s=.002-N*(N-2)*breaking_ratio
    radial_diag_t=.002+breaking_ratio
    radial_offdiag=N*breaking_ratio
    assert min(radial_diag_s,radial_diag_t)>.001999 and radial_offdiag<1.33e-7
    return {'joint_necessary_condition_F_equals_f':
             'For a phase-independent leading quality guarantee: A_N/(N-3) <= 8pi²[gs(f)^-2-gmax^-2]/(2N-5), with A_N=log(|c|f^4/(3epsilon chi))-(N-1)log2/2; actual threshold running also required; aligned phases may evade the quality requirement',
            'illustration_inputs':{'g_s_squared_at_f':gs2,'chi_over_f4':chi_ratio,
                'epsilon':eps,'abs_c':c,'F_over_f':1,'interpretation':'supplied dimensionless exclusion example, not a measured or self-consistent QCD fit'},
            'simultaneous_quality_and_running_table':rows,
            'internally_perturbative_gauge_EFT_witness':{
                'N':N,'F_over_f':1,'M_over_f':2,'mu0_over_f':.01,
                'all_heavy_Yukawas':.02,'lambdaS_lambdaT':.001,
                'supplied_abs_c':witness_abs_c,
                'initial_g_squared':{'SU3':.4,'Y':.1,'X':1e-6,'V':1e-4},
                'mass_ratios_to_f':mass_ratios,
                'one_loop_gs_inverse_squared_lower':str(inv_gs_lower),
                'colour_loop_parameter_upper':str(colour_loop_upper),
                'YV_kinetic_KYY_lower':str(kyy_lower),'YV_kinetic_KVV_lower':str(kvv_lower),
                'YV_kinetic_abs_offdiagonal_upper':str(kyv_upper),'X_kinetic_lower':str(kxx_lower),
                'YV_loop_eigenvalue_upper':str(abelian_loop_upper),'X_loop_upper':str(x_loop_upper),
                'heavy_Yukawa_multiplicity_loop_upper':str(yukawa_loop_upper),
                'breaking_amplitude_over_f4':breaking_ratio,
                'matched_radial_Hessian_in_f_squared_units':[[radial_diag_s,-radial_offdiag],[-radial_offdiag,radial_diag_t]],
                'quality_status':'FAILS phase-independent epsilon=1e-10 test whenever chi<=f^4; an aligned phase could evade it; gauge-consistency witness only'},
            'physical_quality_status':'NO_OBSERVED_VIABLE_POINT_ESTABLISHED; susceptibility, thresholds, running, coefficients and phenomenology must be matched jointly'}


def main():
    old_indices=[-3,2]
    assert math.gcd(*old_indices)==1
    # New V assignment cancels both extra bundle terms in the phase index.
    vd=[1,1,-1];ve=1;vn=[1]*8
    assert sum(vd)-ve==0
    assert 3*sum(v*v for v in vd)-ve*ve-sum(v*v for v in vn)==0
    # Charge-counting identity Q=pS+ro/2=-N(pT+rm/2).
    count_checks=0
    for N in (6,10,12):
        for a in range(-3,4):
            for b in range(-3,4):
                for pt in range(-2,3):
                    ro,rm=2*a,2*b;ps=-a-N*(b+pt)
                    assert ro+N*rm+2*ps+2*N*pt==0
                    assert ps+F(ro,2)==-N*(pt+F(rm,2))
                    count_checks+=1
    sources=['PROTECTED_PHASE_MATCHING_2026-09-07.md',
             'PHYSICAL_CP_FLAVOUR_COMPLETION_2026-09-07.md',
             PREFIX+'.md',PREFIX+'_REGISTRATION.md',Path(__file__).name]
    result={'result':'PROVED_OLD_DISCRETE_OBSTRUCTION_AND_CONSTRUCTED_ANOMALY_FREE_GAUGED_PQ_QUALITY_EFT_WITH_STABLE_CP_SELECTORS',
            'scope':{'category':'closed oriented spin four-manifolds; faithful SM quotient times U1_X times U1_V',
                     'N':'every even integer N>=6','global_gauge_anomalies_new_sector':'cancelled, including representation-factorization bordism check',
                     'UV_claim':'finite-cutoff gauge EFT; no quantum-gravity completion or acceptable phenomenology is claimed',
                     'quality':'all gauge-invariant local polynomial PQ breaking has dimension at least N+1; Wilson coefficients/cutoff are supplied',
                     'flavour':'explicit stable CP-invariant selectors and rigorous nonuniqueness, not a numerical prediction'},
            'old_spectrum_no_go':{'index_witnesses':old_indices,'gcd':1,'allowed_existing_PQ_gauge_subgroup_order':1,
                                  'quotient_witness':'S2 x S2; E=L+1+1, F=L^-1+1, c1(L)=a+b, integral c1^2=2'},
            'global_check':ahss_check(),'charge_tables_and_local_checks':[anomaly_checks(N) for N in (6,10,12)],
            'pure_colour_mass_phase_index':{'formula':'c1(E_D)^2-3c2(E_D)=3Q3',
                'V_charges_D':vd,'V_charge_E':ve,'V_charges_N':vn,
                'c1E_c1V_coefficient':0,'c1V_squared_coefficient':0},
            'quality':{'physical_angle':'psi=N arg S - arg T, period2pi',
                'axion_kinetic_coefficient':'f_psi^2=f^2 F^2/(f^2+N^2 F^2)',
                'mass_X_squared':'4g_X^2(f^2+N^2F^2)',
                'radial_masses_squared_without_portal':'2lambda_S f^2 and 2lambda_T F^2',
                'first_breaking_operator':'c S^N T^dagger / M^(N-3)+h.c.',
                'breaking_amplitude':'2|c| M^4 [f/(sqrt2 M)]^N [F/(sqrt2 M)]',
                'leading_strong_angle_displacement_bound':'Lambda_b^4/(3 chi), plus |kappa_CP|/chi',
                'charge_identity_diagnostic_count':count_checks,
                'no_bare_or_renormalizable_cross_masses':'even N and V charges protect ordinary/mirror separation; proof in note'},
            'joint_running_and_quality':running_and_quality_checks(),
            'flavour':flavour_checks(),'provenance':{name:sha(HERE/name) for name in sources}}
    path=HERE/(PREFIX+'_RESULT.json')
    path.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(json.dumps({k:result[k] for k in ('result','old_spectrum_no_go','global_check','quality','flavour')},indent=2))


if __name__=='__main__':main()
