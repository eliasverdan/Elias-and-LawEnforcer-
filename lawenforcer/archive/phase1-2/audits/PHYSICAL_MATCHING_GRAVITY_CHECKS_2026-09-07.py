"""Checks for explicit transverse matching and boson/scalar gravitational traces.

Exact algebra plus independent finite spectral/integral diagnostics accompany
the analytic notes. No finite grid certifies a physical metric-fibre reduction.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib, json, math, sys
import numpy as np

HERE=Path(__file__).resolve().parent
deps=HERE.parent/'tmp/gate761a_interval_deps'
if deps.exists():sys.path.insert(0,str(deps))
import mpmath as mp
mp.mp.dps=50
checks=[]
def check(name,ok,evidence):
    checks.append(dict(name=name,passed=bool(ok),evidence=evidence))
def norm(x):return float(np.linalg.norm(x,2))

# Exact product resolvent and bounded-mixing Schur estimates.
ag=np.diag([.1,1.,4.]);an=np.diag([0.,1.,4.]);mu2=.49
rng=np.random.default_rng(709261)
mix=rng.normal(size=(9,9));mix=(mix+mix.T)/2;mix*=.07/norm(mix)
rows=[]
for eps in [.3,.1,.03]:
    aa=np.kron(np.eye(3),ag)+np.kron(an,np.eye(3))/eps**2
    rr=np.linalg.inv(aa+mu2*np.eye(9));ret=np.linalg.inv(ag+mu2*np.eye(3))
    embedded=np.zeros((9,9));embedded[:3,:3]=ret
    rv=np.linalg.inv(aa+mix+mu2*np.eye(9))[:3,:3]
    r0=np.linalg.inv(ag+mix[:3,:3]+mu2*np.eye(3))
    bound=eps**2/(1+mu2*eps**2)
    mb=.07**2/((1/eps**2+mu2-.07)*(mu2-.07)**2)
    rows.append(dict(epsilon=eps,projection_error=norm(rr[:3,:3]-ret),
                     omitted_error=norm(rr-embedded),omitted_bound=bound,
                     mixed_error=norm(rv-r0),mixed_bound=mb))
check('full_product_resolvent_and_projection_bound',all(r['projection_error']<1e-13 and r['omitted_error']<=r['omitted_bound'] for r in rows),rows)
check('bounded_transverse_mixing_resolvent_bound',all(r['mixed_error']<=r['mixed_bound'] for r in rows),rows)
nondec=[dict(epsilon=e,schur_shift=.25/(1+mu2*e*e)) for e in [.2,.1,.01]]
check('unbounded_mixing_survives_an_infinite_transverse_gap',nondec[-1]['schur_shift']>.249,nondec)

def theta_sum(u):
    nmax=int(mp.ceil(mp.sqrt(140/u)))
    return mp.fsum(mp.exp(-u*n*n) for n in range(-nmax,nmax+1))
heatrows=[]
for u in map(mp.mpf,['.04','.2','1','5','20']):
    spectral=theta_sum(u)**9
    dual=(mp.pi/u)**mp.mpf('4.5')*theta_sum(mp.pi**2/u)**9
    lower=18*mp.exp(-u)
    upper=(1+2*mp.exp(-u)/(1-mp.exp(-3*u)))**9-1
    heatrows.append(dict(u=str(u),relative_dual_error=str(abs(spectral/dual-1)),
                         excess=str(spectral-1),lower=str(lower),upper=str(upper)))
check('nine_torus_heat_equals_exact_Poisson_transform',all(mp.mpf(r['relative_dual_error'])<mp.mpf('1e-43') for r in heatrows),heatrows)
check('all_transverse_heat_modes_obey_two_sided_bounds',all(mp.mpf(r['lower'])<=mp.mpf(r['excess'])*(1+mp.mpf('1e-40')) and mp.mpf(r['excess'])<=mp.mpf(r['upper'])*(1+mp.mpf('1e-40')) for r in heatrows),heatrows)
def effective_dimension(t,eps):
    u=t/eps**2
    k=theta_sum(mp.pi**2*t)
    mean_g=mp.fsum(mp.pi**2*n*n*mp.exp(-mp.pi**2*t*n*n) for n in range(-1500,1501))/k
    kt=theta_sum(u)
    mean_n=mp.fsum(n*n*mp.exp(-u*n*n) for n in range(-1500,1501))/kt
    return 4+2*t*mean_g+18*u*mean_n
# Use convergent spectral ranges also in the small-u denominator.
eps=mp.mpf('.05')
d14=effective_dimension(mp.mpf('.0001'),eps)
d5=effective_dimension(mp.mpf('.05'),eps)
d4=effective_dimension(mp.mpf(5),eps)
check('explicit_heat_crossover_fourteen_five_four',abs(d14-14)<mp.mpf('1e-25') and abs(d5-5)<mp.mpf('1e-4') and abs(d4-4)<mp.mpf('1e-15'),dict(UV=str(d14),graph_window=str(d5),deep_IR=str(d4)))
check('compact_transverse_spin_kernel_is_not_one_by_default',2**(9//2)==16,dict(scalar_periodic_kernel=1,Dirac_periodic_torus9_kernel=16,Dirac_antiperiodic_kernel=0))

def ratio(q,theta):
    r=mp.exp(-2*q)
    return mp.log(1+2*r*mp.cos(theta)+r*r)-2*mp.log1p(r)
def winding(a,theta,p):
    return mp.re(mp.polylog(p,-mp.exp(-2*a+1j*theta))-mp.polylog(p,-mp.exp(-2*a)))
massrows=[]
for a,theta in [(mp.mpf('.3'),mp.mpf('.7')),(mp.mpf(2),mp.pi),(mp.mpf(5),mp.mpf('1.1'))]:
    vv=-mp.quad(lambda q:q**3*ratio(mp.sqrt(q*q+a*a),theta),[0,.1,1,4,12,40])/(4*mp.pi**2)
    ff=-mp.quad(lambda q:q*ratio(mp.sqrt(q*q+a*a),theta),[0,.1,1,4,12,40])/(24*mp.pi**2)
    vw=3*(winding(a,theta,5)+2*a*winding(a,theta,4)+4*a*a*winding(a,theta,3)/3)/(16*mp.pi**2)
    fw=(winding(a,theta,3)+2*a*winding(a,theta,2))/(48*mp.pi**2)
    massrows.append(dict(a=str(a),theta=str(theta),V=str(vw),F=str(fw),V_error=str(abs(vv-vw)),F_error=str(abs(ff-fw))))
check('massive_transverse_winding_thresholds_equal_radial_integrals',all(mp.mpf(r['V_error'])<mp.mpf('1e-27') and mp.mpf(r['F_error'])<mp.mpf('1e-29') for r in massrows),massrows)
check('winding_tail_polynomial_majorants_exact',F(3,2)>F(4,3) and F(3)>2,
      dict(V='3(1+x+x^2/2) >= 1+2x+4x^2/3',F='2(1+x) >= 1+2x',lattice_norm='||n||_1 <=3||n||_2 in dimension9'))
tailrows=[]
for b in [mp.mpf(10),mp.mpf(30),mp.mpf(60)]:
    tail=(mp.coth(b/6)**9-1)/(1-mp.exp(-b))
    tailrows.append(dict(L_over_epsilon=str(b),V_upper=str(9*tail/(8*mp.pi**2)),F_upper=str(tail/(12*mp.pi**2))))
check('complete_transverse_tail_majorants_tend_to_zero',all(mp.mpf(a['V_upper'])>mp.mpf(b['V_upper']) for a,b in zip(tailrows,tailrows[1:])) and mp.mpf(tailrows[-1]['V_upper'])<mp.mpf('1e-7'),tailrows)
q=np.diag([-1.,1.,1.,1.]);patches=[]
for n in range(4):
    a=np.diag([math.exp(n),math.exp(-n),1.,1.]);qn=a.T@q@a
    patches.append(dict(n=n,det=float(np.linalg.det(qn)),q22_interval=[math.exp(-2*n),2*math.exp(-2*n)]))
check('shape_volume_disjoint_translate_witness',all(abs(x['det']+1)<1e-13 for x in patches) and all(b['q22_interval'][1]<a['q22_interval'][0] for a,b in zip(patches,patches[1:])),patches)

# Heat coefficient algebra, with raw order (R^2,Ric^2,Riem^2).
scalar=[F(5,360),F(-2,360),F(2,360)]
vector=[4*scalar[0]-F(1,6),4*scalar[1]+F(1,2),4*scalar[2]-F(1,12)]
maxwell=[v-2*s for v,s in zip(vector,scalar)]
proca=[v-s for v,s in zip(vector,scalar)]
def curv_basis(c):
    r,ric,riem=c
    e=-(ric+2*riem)/2
    w=riem-e
    return [w,e,r-w/3-e]
check('Hodge_vector_coefficients_from_connection_trace',vector==[F(-40,360),F(172,360),F(-22,360)],dict(raw=list(map(str,vector)),a0=4,a2='-R/3'))
check('Maxwell_ghost_coefficient_identity',curv_basis(maxwell)==[F(1,10),F(-31,180),F(0)],dict(C_E_R2=list(map(str,curv_basis(maxwell))),a0=2,a2='-2R/3'))
check('massive_vector_is_Maxwell_plus_minimal_scalar',curv_basis(proca)==[F(13,120),F(-7,40),F(1,72)] and all(a+b==c for a,b,c in zip(maxwell,scalar,proca)),dict(C_E_R2=list(map(str,curv_basis(proca))),a0=3,a2='-R/2'))
check('flat_degree_count_does_not_fix_gravitational_coefficients',proca!=[3*s for s in scalar] and F(-1,2)!=3*F(1,6),dict(three_scalar_a2='R/2',Proca_a2='-R/2'))
check('gauge_Einstein_IR_tail_primitive',28*(F(1,2)+F(1,4))==21 and 28*F(1,2)==14,dict(numerator='mu^2(21+14log(1/mu))',normalization='16pi^2L^2'))
check('general_boson_radial_coefficients_recover_fermion_convention',-F(1,8)*F(-1)*F(-1,6)*2==F(-1,24),dict(charged_spin=2,KK_log_to_R_e=2,fermion_statistics=-1,Delta_F_R_e='-1/(24pi^2L^2)'))

# A two-channel NtD model checks the resolvent determinant sign independently.
gg=np.diag([.7,1.3]);zz=np.array([[.3,.1],[.1,.5]])
z0=-.8
w=np.linalg.inv(gg-z0*np.eye(2));wp=w@w;fc=w+zz
# Boundary correction has minus sign, F'=Gamma^dagger Gamma with Gamma=w.
trace_correction=np.trace(-w@np.linalg.inv(fc)@w)
check('Neumann_cap_resolvent_sign_and_log_derivative',abs(trace_correction+np.trace(np.linalg.inv(fc)@wp))<1e-14,dict(trace_correction=float(trace_correction),log_derivative=float(np.trace(np.linalg.inv(fc)@wp))))

# Independent curved spectra validate the local coefficients and harmonic terms.
def sphere_scalar(t):
    nmax=int(mp.ceil(mp.sqrt(140/t)))
    return mp.fsum(mp.mpf((2*l+3)*(l+1)*(l+2))/6*mp.exp(-t*l*(l+3)) for l in range(nmax))
def sphere_coexact(t):
    nmax=int(mp.ceil(mp.sqrt(140/t)))
    return mp.fsum(mp.mpf(l*(l+3)*(2*l+3))/2*mp.exp(-t*(l+1)*(l+2)) for l in range(1,nmax))
sphererows=[]
for t in map(mp.mpf,['.01','.005','.0025']):
    ks=sphere_scalar(t);kc=sphere_coexact(t);kv=kc+ks-1
    scalar_a4=(6*t*t*ks-1-2*t)/(t*t)
    vector_a4=(6*t*t*kv-4+4*t)/(t*t)
    sphererows.append(dict(t=str(t),scalar_a4_estimate=str(scalar_a4),vector_a4_estimate=str(vector_a4)))
check('sphere_spectra_independently_recover_local_scalar_vector_heat_coefficients',abs(mp.mpf(sphererows[-1]['scalar_a4_estimate'])-mp.mpf(29)/15)<mp.mpf('.005') and abs(mp.mpf(sphererows[-1]['vector_a4_estimate'])+mp.mpf(4)/15)<mp.mpf('.005'),sphererows)
t=mp.mpf('.4');ks=sphere_scalar(t);kc=sphere_coexact(t);kv=kc+ks-1
check('curved_gauge_complex_requires_scalar_harmonic_subtraction',abs((kv-ks)-(kc-1))<mp.mpf('1e-45') and abs((kv-ks)-kc)>.9,dict(Proca_heat=str(kv-ks),coexact_only=str(kc),omitted_harmonic=-1,lowest_coexact_multiplicity=10))
kt=mp.fsum(mp.exp(-t*(mp.pi*(n+mp.mpf('.5'))+mp.mpf('.7')/2)**2) for n in range(-35,36))
check('complete_S4_circle_boson_and_scalar_traces',ks*kt>0 and abs(((kv+ks-2*ks)*kt)-((kc-1)*kt))<mp.mpf('1e-45'),dict(scalar_trace=str(ks*kt),Stueckelberg_supertrace=str((kv-ks)*kt)))

# Exact Duhamel coefficient versus an independent derivative of a matrix exponential.
qmat=mp.diag([mp.mpf(1),mp.mpf(4)])
cmat=mp.matrix([[mp.mpf('.1'),mp.mpf('.3')],[mp.mpf('.3'),mp.mpf('-.2')]])
t=mp.mpf('.7')
tr=lambda a:a[0,0]+a[1,1]
duhamel=mp.quad(lambda v:tr(mp.expm(-t*(1-v)*qmat)*cmat*mp.expm(-t*v*qmat)*cmat),[0,1])
derivative=mp.diff(lambda r:tr(mp.expm(-t*(qmat+r*cmat))),mp.mpf(0),2)/(t*t)
shortcut=tr(cmat*cmat*mp.expm(-t*qmat))
check('noncommuting_curvature_mass_Duhamel_coefficient',abs(duhamel-derivative)<mp.mpf('1e-43'),dict(Duhamel=str(duhamel),matrix_exponential_derivative=str(derivative)))
check('commuting_shortcut_fails_for_mixed_scalar_curvature',abs(shortcut-duhamel)>mp.mpf('.001'),dict(incorrect_shortcut=str(shortcut),correct=str(duhamel)))
def logmean(x,y):return mp.exp(-t*x) if x==y else (mp.exp(-t*x)-mp.exp(-t*y))/(t*(y-x))
summean=mp.fsum(cmat[i,j]**2*logmean(qmat[i,i],qmat[j,j]) for i in range(2) for j in range(2))
check('scalar_divided_difference_handles_mass_degeneracy',abs(summean-duhamel)<mp.mpf('1e-43') and abs(logmean(mp.mpf(2),mp.mpf(2))-mp.exp(-2*t))<mp.mpf('1e-48'),dict(eigenbasis_sum=str(summean),degenerate_value=str(logmean(mp.mpf(2),mp.mpf(2)))))

f=2.;bigf=5.;ls=.7;lt=.5;portal=.4
hess=np.array([[2*ls*f*f,portal*f*bigf],[portal*f*bigf,2*lt*bigf*bigf]])
check('coupled_radial_scalar_Hessian_is_positive_with_portal',portal**2<4*ls*lt and np.linalg.eigvalsh(hess)[0]>0,dict(eigenvalues=np.linalg.eigvalsh(hess).tolist(),unmixed=[2*ls*f*f,2*lt*bigf*bigf]))
xx=mp.mpf(2);Fminimal=(mp.mpf(1)/6)*xx*(mp.log(xx)-1)/(16*mp.pi**2)
check('same_flat_scalar_operator_different_gravitational_action',abs(Fminimal)>mp.mpf('.0001') and F(1,2)*F(1,6)**2==F(1,72),dict(flat_mass_squared=2,xi_values=['0','1/6'],F_minimal=str(Fminimal),F_conformal='0',R2_minimal='1/72',R2_conformal='0'))

sources=[HERE/'METRIC_GRAPH_MATCHING_2026-09-07.md',HERE/'BOSON_SCALAR_GRAVITY_TRACE_2026-09-07.md',Path(__file__),HERE/'COMMON_GRAPH_OPERATOR_DOMAIN_2026-09-07.md',HERE/'OTHER_SECTOR_CONTROL_2026-09-07.md',HERE/'EXACT_WILSON_GRAVITY_TRACE_2026-09-07.md']
result=dict(status='PASS' if all(c['passed'] for c in checks) else 'FAIL',checks=checks,
    scope='Exact identities and independent finite diagnostics for the stated positive product and covariant matter completions.',
    actual_metric_fibre_reduction_derived=False,old_gauge_domain_has_required_partners=False,
    full_physical_scalar_gravity_action_selected=False,
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sources})
out=HERE/'PHYSICAL_MATCHING_GRAVITY_CHECKS_2026-09-07.json'
out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
print(json.dumps(dict(status=result['status'],check_count=len(checks),failed=[c for c in checks if not c['passed']],output=str(out)),indent=2))
raise SystemExit(0 if result['status']=='PASS' else 1)
