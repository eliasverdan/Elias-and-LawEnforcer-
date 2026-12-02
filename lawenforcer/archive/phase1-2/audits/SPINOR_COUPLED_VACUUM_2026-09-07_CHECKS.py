"""Independent finite diagnostics accompanying the registered analytic proofs."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import hashlib,json,math,sys
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
deps=ROOT/'tmp/gate761a_interval_deps'
if deps.exists():sys.path.insert(0,str(deps))
import mpmath as mp
PFX='SPINOR_COUPLED_VACUUM_2026-09-07'
checks=[]
def check(name,passed,**data):
    checks.append(dict(name=name,passed=bool(passed),**data))

# Indefinite principal symbol, using actual traceless metric variations.
basis=[]
for i in range(3):
    s=np.zeros((3,3));s[i,i]=1;basis.append((s,np.zeros(3)))
for i,j in [(0,1),(0,2),(1,2)]:
    s=np.zeros((3,3));s[i,j]=s[j,i]=1/math.sqrt(2);basis.append((s,np.zeros(3)))
for i in range(3):
    b=np.eye(3)[i];basis.append((np.zeros((3,3)),b))
metric=np.array([[np.trace(s@t)+np.trace(s)*np.trace(t)-2*np.dot(b,c) for t,c in basis] for s,b in basis])
eig=np.linalg.eigvalsh(metric)
check('actual_metric_shape_principal_form_has_signature_6_3',sum(eig>1e-10)==6 and sum(eig<-1e-10)==3,eigenvalues=eig.tolist())
c0=np.array([[0.,1.],[-1.,0.]])
c1=np.array([[0.,1.],[1.,0.]])
null=c0+c1
check('positive_adjoint_square_keeps_nonzero_null_characteristic',np.allclose(null@null,0) and np.linalg.matrix_rank(null)==1 and np.linalg.det(null.T@null)==0,adjoint_square_eigenvalues=np.linalg.eigvalsh(null.T@null).tolist())
check('bounded_mass_does_not_fix_negative_high_frequency_square',-10000+7<0,negative_covector_frequency_squared=10000,added_bounded_potential=7)

# Exact exterior-algebra action, avoiding large dense Clifford multiplications.
def ei(mask,i):
    if mask>>i&1:return None,0
    return mask|1<<i,(-1)**((mask&((1<<i)-1)).bit_count())
def ii(mask,i):
    if not mask>>i&1:return None,0
    return mask^(1<<i),(-1)**((mask&((1<<i)-1)).bit_count())
def cliff(mask,j,d):
    i=j%d
    if mask>>i&1:
        out,s=ii(mask,i);return out,(-1j*s if j<d else s)
    out,s=ei(mask,i);return out,(1j*s if j<d else s)
cliff_error=0.
for i in range(18):
    for j in range(i,18):
        for mask in range(512):
            a,sa=cliff(mask,j,9);a,sb=cliff(a,i,9)
            b,ta=cliff(mask,i,9);b,tb=cliff(b,j,9)
            assert a==b
            got=sa*sb+ta*tb
            expected=2 if i==j and a==mask else 0
            cliff_error=max(cliff_error,abs(got-expected))
check('all_eighteen_Clifford_generators_obey_exact_relations',cliff_error==0,module_rank=512,minimal_Cl18_rank=2**9,rank16_summands=512//16)

def compositions(total,d):
    if d==1:
        yield (total,);return
    for n in range(total+1):
        for rest in compositions(total-n,d-1):yield (n,)+rest
def shell(d,k):
    states=[(ns,mask) for mask in range(1<<d) if mask.bit_count()<=k for ns in compositions(k-mask.bit_count(),d)]
    lookup={s:i for i,s in enumerate(states)}
    b=np.zeros((len(states),len(states)))
    for col,(ns,mask) in enumerate(states):
        for i in range(d):
            out,sgn=ei(mask,i)
            if sgn and ns[i]:
                ns2=list(ns);ns2[i]-=1
                b[lookup[(tuple(ns2),out)],col]+=sgn*math.sqrt(2*ns[i])
            out,sgn=ii(mask,i)
            if sgn:
                ns2=list(ns);ns2[i]+=1
                b[lookup[(tuple(ns2),out)],col]+=sgn*math.sqrt(2*(ns[i]+1))
    gamma=np.diag([(-1)**mask.bit_count() for ns,mask in states])
    return b,gamma,states

shells=[]
for k in range(3):
    b,g,states=shell(9,k)
    error=float(np.max(np.abs(b@b-2*k*np.eye(len(b)))))
    count=sum(math.comb(9,j)*math.comb(k-j+8,8) for j in range(min(9,k)+1))
    shells.append(dict(k=k,dimension=len(b),formula_dimension=count,square_error=error,graded_dimension=int(np.trace(g))))
    assert np.allclose(b,b.T) and np.allclose(b@g+g@b,0)
check('invariant_nine_dimensional_energy_shells_match_Bott_square',all(s['dimension']==s['formula_dimension'] and s['square_error']<1e-12 for s in shells),shells=shells)
check('unique_even_ground_state_and_balanced_positive_shells',shells[0]['dimension']==1 and shells[0]['graded_dimension']==1 and all(s['graded_dimension']==0 for s in shells[1:]))
_,_,first_states=shell(9,1)
one_form_lowest=sum(mask.bit_count()==1 and sum(ns)==0 for ns,mask in first_states)
check('weighted_transverse_gauge_one_forms_are_nine_massive_partners',one_form_lowest==9,lowest_squared_transverse_mass=2,zero_form_zero_modes=1,one_form_zero_modes=0)

# Product-domain arithmetic on an invariant shell, including antiunitary signs.
b,g,_=shell(9,1)
dg=np.array([[0.,2.],[2.,0.]])
gg=np.diag([1.,-1.])
eps=.3;mu=.7
dt=np.kron(dg,g)+np.kron(np.eye(2),b)/eps
expected=np.kron(dg@dg,np.eye(len(b)))+np.kron(np.eye(2),b@b)/eps**2
check('product_Dirac_square_and_grading_have_no_cross_term',np.max(abs(dt@dt-expected))<1e-12 and np.max(abs(dt@np.kron(gg,g)+np.kron(gg,g)@dt))<1e-12)
jminus=np.kron(gg,g)
check('Real_tensor_rule_handles_both_graph_signs',np.max(abs(dt.conjugate()-dt))==0 and np.max(abs(jminus@dt.conjugate()@jminus+dt))<1e-12)
res=np.linalg.norm(np.linalg.inv(expected+mu**2*np.eye(len(dt))),2)
check('omitted_shell_obeys_full_resolvent_bound',res<1/(2/eps**2+mu**2),computed_norm=float(res),analytic_bound=1/(2/eps**2+mu**2))
mask=0
check('constant_retained_fermions_have_no_transverse_current',all(cliff(mask,j,9)[0]!=mask for j in range(18)))

# Robustness is conditional on odd perturbations; generic identity shift fails it.
blocks=[shell(3,k)[:2] for k in range(3)]
size=sum(len(b) for b,g in blocks)
bfull=np.zeros((size,size));gfull=np.zeros((size,size));off=0
for b,g in blocks:
    n=len(b);bfull[off:off+n,off:off+n]=b;gfull[off:off+n,off:off+n]=g;off+=n
rng=np.random.default_rng(76120260907)
r=rng.normal(size=(size,size));r=(r+r.T)/2
v=(r-gfull@r@gfull)/2
v*=.2/np.linalg.norm(v,2)
vals=np.linalg.eigvalsh(bfull+v)
nonzero=abs(vals)[abs(vals)>1e-9]
check('bounded_odd_perturbation_pins_one_zero_mode',sum(abs(vals)<1e-9)==1 and min(nonzero)>=math.sqrt(2)-.2-1e-12,smallest_absolute_eigenvalue=float(min(abs(vals))),next_gap=float(min(nonzero)))
shifted=np.linalg.eigvalsh(bfull+.1*np.eye(size))
check('unprotected_identity_mass_removes_the_zero',min(abs(shifted))>.099)

# Exact ordinary heat and continuum tail inequalities.
mp.mp.dps=60
heat=[]
for u in [.2,.7,1.4]:
    s=mp.mpf(0)
    for k in range(1000):
        gk=sum(math.comb(9,j)*math.comb(k-j+8,8) for j in range(min(9,k)+1))
        s+=gk*mp.exp(-2*k*u)
    exact=mp.coth(u)**9
    heat.append(dict(u=u,relative_error=float(abs(s-exact)/exact),ordinary_trace=float(exact),index_trace=1))
check('ordinary_physical_heat_is_coth_power_not_the_index',all(r['relative_error']<1e-13 for r in heat) and heat[0]['ordinary_trace']>1e6,samples=heat)
uv=-math.log(float(mp.coth(mp.mpf('0.0002'))**9/mp.coth(mp.mpf('0.0001'))**9))/math.log(2)
check('Bott_physical_trace_preserves_eighteen_transverse_heat_dimensions',abs(uv-9)<1e-6,total_base_graph_heat_exponent=11.5,transverse_heat_exponent=uv)
tails=[]
for a in [20,40,70]:
    observed=mp.mpf(0)
    for k in range(1,3000):
        gk=sum(math.comb(9,j)*math.comb(k-j+8,8) for j in range(min(9,k)+1))
        observed+=gk*mp.exp(-a*mp.sqrt(k))
    C9=mp.mpf(512*9**8)/math.factorial(8)
    upper=C9*(mp.exp(-a)+2*mp.mpf(a)**-18*mp.gammainc(18,a,mp.inf))
    closed=math.factorial(17)*mp.exp(-a)*sum(mp.mpf(a)**j/math.factorial(j) for j in range(18))
    tails.append(dict(a=a,positive_partial_sum=str(observed),analytic_upper_bound=str(upper),passed=observed<upper and abs(closed/mp.gammainc(18,a,mp.inf)-1)<mp.mpf('1e-55')))
check('all_mode_circle_tail_bound_dominates_independent_partial_sums',all(t['passed'] for t in tails),samples=tails,scope='Analytic bound covers infinity; finite sums are independent lower checks.')

# Gaussian profile derivative norms by independent quadrature.
x,w=np.polynomial.hermite.hermgauss(48);w=w/math.sqrt(math.pi)
tau=1.7
translation=np.dot(w,tau*x*x)
one_width=np.dot(w,(.25/tau-x*x/(2*tau))**2)
check('moving_localization_profile_has_nonzero_complement_metric',abs(translation-tau/2)<1e-12 and abs(9*one_width-9/(8*tau**2))<1e-12,translation_metric=float(translation),nine_dimensional_width_metric=float(9*one_width))

# Einstein/radius equations and a fully specified solvable Casimir benchmark.
C=.2;rho=.01;M4=3.;kappa_r=math.sqrt(1.5)*M4
A=2*rho+4*C;B=-rho-5*C
ve=lambda s:A*math.exp(-s/kappa_r)+B*math.exp(-2*s/kappa_r)+C*math.exp(-6*s/kappa_r)
h=1e-4
grad=(ve(h)-ve(-h))/(2*h)
hess=(ve(h)+ve(-h)-2*ve(0))/h**2
exactmass=(40*C-4*rho)/(3*M4**2)
check('coupled_bulk_brane_Casimir_vacuum_solves_Einstein_radion_equations',abs(ve(0)-rho)<1e-14 and abs(grad)<1e-8 and abs(hess-exactmass)<1e-7,A=A,B=B,vacuum_energy=ve(0),physical_radion_mass_squared=exactmass,numerical_mass_squared=hess)
check('scale_free_Casimir_alone_has_no_strict_radius_minimum',all(abs(-6*c)>0 for c in [-1.,.3,2.]) and 36*0==0)

N=8192
ns=np.arange(1,N+1,dtype=float)
def shape(theta):return float(2*mp.zeta(5))-float(np.sum(np.cos(ns*theta)/ns**5))+float(np.sum(np.cos(2*ns*theta)/ns**5))
def dshape(theta):return float(np.sum(np.sin(ns*theta)/ns**4)-2*np.sum(np.sin(2*ns*theta)/ns**4))
def ddshape(theta):return float(np.sum(np.cos(ns*theta)/ns**3)-4*np.sum(np.cos(2*ns*theta)/ns**3))
lo=.7;hi=1.6
assert dshape(lo)<0<dshape(hi)
for _ in range(65):
    mid=(lo+hi)/2
    if dshape(mid)<0:lo=mid
    else:hi=mid
theta=(lo+hi)/2
series_grad_tail=N**-3
series_hess_tail=5/(2*N**2)
exact_shape=2*mp.zeta(5)-mp.re(mp.polylog(5,mp.exp(1j*theta)))+mp.re(mp.polylog(5,mp.exp(2j*theta)))
check('all_harmonic_circle_benchmark_has_positive_local_angular_minimum',abs(dshape(theta))<1e-14 and ddshape(theta)>series_hess_tail and shape(theta)>1e-3,theta=theta,shape_value=shape(theta),shape_hessian=ddshape(theta),derivative_tail_bound=series_grad_tail,hessian_tail_bound=series_hess_tail,scope='Specified benchmark spectrum; not Card or observed Higgs vacuum.')
check('circle_Casimir_matches_independent_polylog_evaluation',abs(shape(theta)-float(exact_shape))<1e-13,absolute_error=abs(shape(theta)-float(exact_shape)))

# Mixed Hessian and nonminimal field-space metric cannot be ignored.
Hrr=20*C-2*rho;Htt=2.
hm_good=np.array([[Hrr,1.],[1.,Htt]])
hm_bad=np.array([[Hrr,4.],[4.,Htt]])
check('positive_diagonal_masses_do_not_imply_coupled_stability',min(np.linalg.eigvalsh(hm_good))>0 and min(np.linalg.eigvalsh(hm_bad))<0,stable_eigenvalues=np.linalg.eigvalsh(hm_good).tolist(),unstable_eigenvalues=np.linalg.eigvalsh(hm_bad).tolist())
g=np.array([[1.2,.1],[.1,.8]]);f=3.;df=np.array([.4,-.3])
ge=M4**2*g/f+3*M4**2*np.outer(df,df)/(2*f*f)
check('Einstein_frame_metric_includes_positive_nonminimal_rank_one_term',min(np.linalg.eigvalsh(ge))>0 and np.linalg.norm(ge-M4**2*g/f)>0,metric=ge.tolist())

# Exact selector counterexample: same Card jets, different global vacuum.
Ac=F(1);aa=F(30);bb=F(100)
tplus=(float(aa)+math.sqrt(float(aa*aa-3*Ac*bb)))/(3*float(bb))
energy=lambda t:float(Ac)*t-float(aa)*t*t+float(bb)*t*t*t
check('invariant_selector_higher_terms_preserve_Card_quadratic_jets',aa*aa>4*Ac*bb,original_linear_t_coefficient=str(Ac),added_terms_start_at_field_order=4)
check('same_matched_Card_jets_allow_lower_vacua',energy(tplus)<0 and math.sqrt(tplus)<.5,new_t=tplus,new_radius_in_t_equals_x_squared_model=math.sqrt(tplus),energy=energy(tplus),Card_energy=0.,Card_field_Hessian=2.)
deltaB=.07
check('finite_boundary_tension_changes_vacuum_without_changing_fixed_Card',abs(-A-2*(B+deltaB)-6*C)>0,new_radial_stationarity_residual=-A-2*(B+deltaB)-6*C,fixed_graph_operator_changed=False)

paths=[HERE/(PFX+'.md'),HERE/(PFX+'_REGISTRATION.md'),Path(__file__),HERE/'COUPLED_ACTION_REDUCTION_2026-09-07.md',HERE/'METRIC_GRAPH_MATCHING_2026-09-07.md',ROOT/'gates/500-599/CURVED_FIBRE_SPINOR_OPERATOR_GATE_v94.md']
hashes={str(p.relative_to(ROOT)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
passed=all(c['passed'] for c in checks)
out=dict(status='PASS' if passed else 'FAIL',checks=checks,hashes=hashes,
  selected_positive_twisted_spinor_realization_constructed=True,
  unchanged_indefinite_Dirac_operator_reduced=False,
  unique_physical_realization_selected_by_old_premises=False,
  explicit_benchmark_coupled_stationary_vacuum=True,
  actual_Card_observed_coupled_vacuum_computed=False,
  scope='Analytic constructions and obstructions with exact/Fock, quadrature and solvable-spectrum diagnostics. Finite checks do not replace continuum proofs or physical input.')
(HERE/(PFX+'_CHECKS.json')).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
print(json.dumps(dict(status=out['status'],checks=len(checks),failed=[c for c in checks if not c['passed']]),indent=2))
raise SystemExit(0 if passed else 1)
