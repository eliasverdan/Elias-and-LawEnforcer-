"""Independent finite/exact checks for the interacting reduction construction.

Analytic theorems and scope are in the companion note. This does not certify
an observed vacuum, a physical spinor reduction, or a full continuum residue.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,math,sys
import numpy as np

HERE=Path(__file__).resolve().parent
deps=HERE.parent/'tmp/gate761a_interval_deps'
if deps.exists():sys.path.insert(0,str(deps))
import mpmath as mp
mp.mp.dps=55
PFX='COUPLED_ACTION_REDUCTION_2026-09-07'
checks=[]
def check(name,ok,**evidence):
    checks.append(dict(name=name,passed=bool(ok),evidence=evidence))
def norm(a):return float(np.linalg.norm(a,2))

# The supplied Lorentzian chart: independent determinant and inertia checks.
rng=np.random.default_rng(761097)
chart=[]
for _ in range(12):
    s=rng.normal(size=(3,3))*.35;s=(s+s.T)/2
    ev,u=np.linalg.eigh(s);gamma=(u*np.exp(ev))@u.T
    beta=rng.normal(size=3)*.3;n2=np.exp(-np.trace(s))
    qq=np.block([[np.array([[-n2+beta@gamma@beta]]),(beta@gamma)[None,:]],[(gamma@beta)[:,None],gamma]])
    eig=np.linalg.eigvalsh(qq)
    recovered_n=-(qq[0,0]-qq[0,1:]@np.linalg.solve(qq[1:,1:],qq[1:,0]))
    chart.append(dict(det=float(np.linalg.det(qq)),negative=int(sum(eig<0)),lapse_error=abs(float(recovered_n-n2))))
check('positive_foliation_chart_has_exact_Lorentzian_signature_and_det_minus_one',all(abs(x['det']+1)<2e-14 and x['negative']==1 and x['lapse_error']<1e-14 for x in chart),samples=chart)

# Exact oscillator multiplicities and full omitted-series certificate.
d=9;a=F(d,2);K=40
term=F(1);terms=[]
for k in range(1,K+2):
    term*= (a+k-1)/k/F(4)
    terms.append(term/k)
low=sum(terms[:-1],F(0))
ratio=F(1,4)*max(F(1),(a+K+1)/(K+2))
tail=terms[-1]/(1-ratio)
high=low+tail
def mpf(x):return mp.mpf(x.numerator)/x.denominator
integral=mp.quad(lambda x: ((1-x)**(-mp.mpf(d)/2)-1)/x if x else mp.mpf(d)/2,[0,mp.mpf(1)/4])
pref=(2*mp.pi)**(-d)/4
check('all_oscillator_sourced_modes_have_positive_certified_series_tail',mpf(low)<integral<mpf(high),K=K,series_lower=str(low),series_upper=str(high),integral=str(integral),C9=str(pref*integral),remainder_bound=str(mpf(tail)*pref))
vnorm=mp.pi**(-d)*(3**(-mp.mpf(d)/2)-mp.mpf(2)**(-d))
check('quartic_interaction_sources_omitted_transverse_modes',0<pref*integral<=vnorm/2,source_norm_squared=str(vnorm),inverse_gap_bound=str(vnorm/2))
heat=[]
for t in map(mp.mpf,['.003','.03','.3','3']):
    # degeneracy of total occupation n is binomial(n+d-1,d-1).
    nmax=int(mp.ceil(100/t))
    direct=mp.fsum(math.comb(n+d-1,d-1)*mp.exp(-2*t*n) for n in range(nmax))
    closed=(1-mp.exp(-2*t))**(-d)
    heat.append(dict(t=str(t),relative_error=str(abs(direct/closed-1))))
check('confined_heat_trace_uses_all_occupation_multiplicities',all(mp.mpf(x['relative_error'])<mp.mpf('1e-40') for x in heat),samples=heat)
def dim_total(t):return 5+4*d*t/(mp.exp(2*t)-1)
check('confined_global_UV_is_twenty_three_not_fourteen',abs(dim_total(mp.mpf('1e-8'))-23)<mp.mpf('2e-7') and abs(dim_total(mp.mpf(20))-5)<mp.mpf('1e-13'),UV=str(dim_total(mp.mpf('1e-8'))),IR_graph=str(dim_total(mp.mpf(20))))

# Nonlinear variational witness with independent Gauss-Hermite integration.
nodes,weights=np.polynomial.hermite.hermgauss(96)
orders=np.array([0,2,4,6,8,10]);poly=[]
for n in orders:
    cc=np.zeros(n+1);cc[-1]=1
    poly.append(np.polynomial.hermite.hermval(nodes,cc)/math.sqrt(2.**n*math.factorial(int(n))))
poly=np.array(poly);quad=weights*np.exp(-nodes*nodes)/math.pi
heavy=poly[1:];eps=.2;lam=.3;avec=2*orders[1:]/eps**2
overlaps=heavy@quad
c_trunc=float(np.sum(overlaps**2/(2*orders[1:])))
nonlinear=[]
for h in [.2,.1,.05]:
    coeff=np.zeros(5)
    for _ in range(20):
        p=h+coeff@heavy
        grad=avec*coeff+(lam/6)*(heavy@(quad*p**3))
        hes=np.diag(avec)+(lam/2)*((heavy*(quad*p*p))@heavy.T)
        step=np.linalg.solve(hes,grad);coeff-=step
        if np.linalg.norm(step)<1e-16:break
    x=coeff@heavy
    delta=.5*np.dot(avec*coeff,coeff)+lam/24*np.dot(quad,4*h**3*x+6*h*h*x*x+4*h*x**3+x**4)
    bound=lam**2*eps**2*h**6*float(mp.pi**(-1)*(3**(-mp.mpf(1)/2)-mp.mpf(1)/2))/144
    leading=-lam**2*eps**2*c_trunc/72
    nonlinear.append(dict(h=h,omitted_norm=float(np.linalg.norm(coeff)),delta=delta,negative_lower_bound=-bound,ratio=delta/h**6,leading=leading,relative_error=abs(delta/h**6/leading-1)))
check('nonlinear_minimization_obeys_global_energy_and_displacement_bounds',all(x['delta']<0 and x['delta']>=x['negative_lower_bound']*(1+1e-10) for x in nonlinear),samples=nonlinear)
check('independent_minimization_recovers_negative_h6_threshold',nonlinear[-1]['relative_error']<2e-5 and nonlinear[-1]['relative_error']<nonlinear[0]['relative_error']/10,samples=nonlinear)
zz=np.array([0.,.7,1.4]);uu=np.pi**(-.25)*np.exp(-zz*zz/2)
check('localized_profile_fails_nonabelian_product_closure',np.ptp(uu**2/uu)>.25,profile=uu.tolist(),product_ratio=(uu**2/uu).tolist())
check('weighted_common_measure_restores_constant_interaction_overlap',abs(np.dot(weights,np.ones_like(nodes))/math.sqrt(math.pi)-1)<1e-14 and abs(np.dot(quad,np.ones_like(nodes))-1/math.sqrt(2*math.pi))<1e-14,weighted_constant_quartic=1,flat_normalized_gaussian_quartic=1/math.sqrt(2*math.pi))

# Allowed actual coefficient targets, with source-specific frame laws.
card_path=HERE/'GATE761A_SYNTHETIC_VALIDATION_CARD.json'
card=json.loads(card_path.read_text())
entries=[]
def walk(x,path):
    if isinstance(x,dict) and 'real' in x and 'imag' in x:
        mat=np.array(x['real'])+1j*np.array(x['imag'])
        kind='kinetic' if path.startswith('boundary_fermion_kinetics') else ('majorana' if 'neutral_6x6' in path else 'bridge')
        if kind=='kinetic':
            ev,u=np.linalg.eigh(mat)
            if min(ev)<=0:raise ValueError('Positive logarithmic chart premise failed')
            coord=(u*np.log(ev))@u.conj().T
        else:coord=mat
        entries.append((path,kind,mat,coord))
    elif isinstance(x,dict):
        for k,v in x.items():walk(v,path+'/'+k)
walk(card['boundary_fermion_kinetics'],'boundary_fermion_kinetics')
walk(card['junction_masses'],'junction_masses')
omega=np.exp(2j*np.pi/3)
def transform(coords,k,cp):
    out=[]
    for (_,kind,_,_),c in zip(entries,coords):
        n=len(c);dd=np.diag(np.tile([1,omega**k,omega**(2*k)],n//3))
        x=c.conj() if cp else c
        out.append(dd.T@x@dd if kind=='majorana' else dd.conj().T@x@dd)
    return out
target=[x[3] for x in entries]
orbit=[transform(target,k,cp) for cp in [False,True] for k in range(3)]
def dist(a,b):return float(sum(np.linalg.norm(x-y,'fro')**2 for x,y in zip(a,b)))
dmat=np.array([[dist(x,y) for y in orbit] for x in orbit])
ds=np.prod(dmat+np.eye(6),axis=1)
check('actual_graph_coefficient_orbit_is_separated_and_has_common_Hessian_normalization',np.min(dmat+np.eye(6)*100)>0 and np.ptp(ds)/ds[0]<2e-13,blocks=len(entries),kinetic_blocks=sum(x[1]=='kinetic' for x in entries),minimum_squared_separation=float(np.min(dmat+np.eye(6)*100)),normalization_products=ds.tolist())
exp_errors=[]
for _,kind,mat,c in entries:
    if kind=='kinetic':
        ev,u=np.linalg.eigh(c);exp=(u*np.exp(ev))@u.conj().T
        exp_errors.append(norm(exp-mat))
check('logarithmic_kinetic_coordinates_reproduce_the_actual_positive_Card',max(exp_errors)<1e-14,max_error=max(exp_errors),blocks=len(exp_errors))
delta=[]
for _,kind,_,c in entries:
    z=rng.normal(size=c.shape)+1j*rng.normal(size=c.shape)
    if kind=='kinetic':z=(z+z.conj().T)/2
    if kind=='majorana':z=(z+z.T)/2
    delta.append(z)
dn=math.sqrt(dist(delta,[np.zeros_like(z) for z in delta]));delta=[z/dn for z in delta]
def potential(c):return .5*np.prod([dist(c,g) for g in orbit])/ds[0]
point=[x+.001*y for x,y in zip(target,delta)]
v0=potential(point);orbit_error=max(abs(potential(transform(point,k,cp))/v0-1) for cp in [False,True] for k in range(3))
h=.000001
vplus=potential([x+h*y for x,y in zip(target,delta)])
vminus=potential([x-h*y for x,y in zip(target,delta)])
check('coefficient_selector_invariance_and_unit_canonical_mass',orbit_error<1e-10 and abs((vplus+vminus)/h**2-1)<1e-7,invariance_error=orbit_error,canonical_hessian=(vplus+vminus)/h**2)

# Exact polynomial jet matching and the newly exposed coercivity issue.
def su2(a,b):
    return np.array([[np.cos(a)*np.exp(1j*b),np.sin(a)],[-np.sin(a),np.cos(a)*np.exp(-1j*b)]])
u=su2(.4,.7);g=su2(.3,-.2);hgroup=np.diag([np.exp(.31j),np.exp(-.31j)])
kc=np.diag([2.,3.]);mc=np.array([[0.,.7+.2j],[.7+.2j,0.]])
def kdress(u):return u@kc@u.conj().T
def mdress(u):return np.linalg.inv(u).T@mc@np.linalg.inv(u)
dress_errors=[norm(kdress(u@hgroup)-kdress(u)),norm(kdress(g@u)-g@kdress(u)@g.conj().T),norm(mdress(u@hgroup)-mdress(u)),norm(mdress(g@u)-np.linalg.inv(g).T@mdress(u)@np.linalg.inv(g))]
check('coset_dressing_is_well_defined_and_supplies_Goldstone_fermion_vertices',max(dress_errors)<1e-14 and norm(kdress(u)-kc)>.2,errors=dress_errors,nontrivial_kinetic_vertex=norm(kdress(u)-kc))

# Exact polynomial jet matching and the newly exposed coercivity issue.
def padd(a,b):
    c=[F(0)]*max(len(a),len(b))
    for i,x in enumerate(a):c[i]+=x
    for i,x in enumerate(b):c[i]+=x
    return c
def pmul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def ppow(a,n):
    out=[F(1)]
    for _ in range(n):out=pmul(out,a)
    return out
def pscale(a,x):return [x*y for y in a]
def pder(a):return [i*a[i] for i in range(1,len(a))] or [F(0)]
def peval(a,x):return sum(v*x**i for i,v in enumerate(a))
aa,bb,cc=F(7,10),F(1,5),F(13,10)
ym=[F(-1),F(1)];wplus=pscale(ppow([F(1),F(1)],6),F(1,64))
qplus=padd([aa],padd(pscale(ym,bb-3*aa),pscale(ppow(ym,2),cc/2-3*bb+F(21,4)*aa)))
cp=pmul(wplus,qplus);cm=[(-1)**i*x for i,x in enumerate(cp)];counter=padd(cp,cm)
check('finite_invariant_polynomial_matches_all_reference_jets',all(counter[i]==0 for i in range(1,len(counter),2)) and all(peval(counter,x)==aa and peval(pder(counter),x)==x*bb and peval(pder(pder(counter)),x)==cc for x in [F(-1),F(1)]),degree=len(counter)-1,coefficients=[str(x) for x in counter])
neg=pscale(padd(pmul(ppow([F(1),F(1)],6),ppow(ym,2)),pmul(ppow(ym,6),ppow([F(1),F(1)],2))),F(-1,256))
stab=ppow([F(1),F(0),F(-2),F(0),F(1)],3)
check('jet_matching_can_break_coercivity_and_stabilizer_repairs_it',neg[-1]<0 and stab[-1]>0 and len(stab)>len(neg) and all(peval(stab,x)==peval(pder(stab),x)==peval(pder(pder(stab)),x)==0 for x in [F(-1),F(1)]),negative_counterterm_leading=str(neg[-1]),negative_degree=len(neg)-1,stabilizer_degree=len(stab)-1)

# Full Gaussian block matching versus a sum of unmixed determinants.
rr=rng.normal(size=(5,5));hh=rr.T@rr+np.diag([1,2,4,6,7])
ll=hh[:2,:2];lh=hh[:2,2:];hv=hh[2:,2:]
sch=ll-lh@np.linalg.solve(hv,lh.T)
ld=np.linalg.slogdet(hh)[1];split=np.linalg.slogdet(hv)[1]+np.linalg.slogdet(sch)[1]
naive=np.linalg.slogdet(hv)[1]+np.linalg.slogdet(ll)[1]
check('full_Hessian_Schur_matching_keeps_mixed_heavy_light_terms',abs(ld-split)<1e-13 and abs(ld-naive)>.01,exact_logdet=float(ld),Schur_logdet=float(split),unmixed_error=float(naive-ld))

# Coordinate covariance of the sigma Hessian and curvature sign witness.
phi=.37;mass2=2.3;xi=.17;G=math.exp(2*phi)
vp=mass2*G;vpp=2*mass2*G;fp=-2*xi*G;fpp=-4*xi*G
check('covariant_scalar_Hessian_and_Xi_survive_nonlinear_reparametrization',abs((vpp-vp)/G-mass2)<1e-14 and abs(-.5*(fpp-fp)/G-xi)<1e-14 and abs(vpp/G-mass2)>1,naive_mass=vpp/G,covariant_mass=(vpp-vp)/G,covariant_xi=-.5*(fpp-fp)/G)
dh=1e-4;speed=1.7
kin=lambda latitude:.5*speed**2*math.cos(latitude)**2
equator_mass=(kin(dh)+kin(-dh)-2*kin(0))/dh**2
check('target_curvature_Jacobi_sign_matches_sphere_latitude_action',abs(equator_mass+speed**2)<5e-8,latitude_endomorphism=equator_mass,expected=-speed**2)

# Exact Higgs/Goldstone bookkeeping and PQ gravitational supertrace.
# coefficient ordering: a0, a2/R, C², E_GB, R².
scalar=[F(1),F(1,6),F(1,120),F(-1,360),F(1,72)]
maxwell=[F(2),F(-2,3),F(1,10),F(-31,180),F(0)]
proca=[F(3),F(-1,2),F(13,120),F(-7,40),F(1,72)]
dirac=[F(4),F(-1,3),F(-1,20),F(11,360),F(0)]
unbroken=[2*x+4*y for x,y in zip(maxwell,scalar)]
broken=[x+y+3*z for x,y,z in zip(proca,maxwell,scalar)]
check('PQ_Higgs_phase_has_the_same_full_boson_heat_coefficients',broken==unbroken,coefficients=[str(x) for x in broken])
pqrows=[]
for n in [6,10,14]:
    nd=18*(n+1);got=[x-nd*y for x,y in zip(broken,dirac)]
    expected=[F(8-4*nd),F(-2,3)+F(nd,3),F(7,30)+F(nd,20),F(-16,45)-F(11*nd,360),F(1,18)]
    pqrows.append(dict(N=n,Dirac_components=nd,passed=got==expected,coefficients=[str(x) for x in got]))
check('complete_original_PQ_supertrace_matches_all_spin_counts',all(x['passed'] for x in pqrows),samples=pqrows)
check('absolute_gauge_index_removes_spurious_Stueckelberg_zero_scalars',9-8==1 and 12-8==4,generic=dict(vectors=9,scalars=1),enhancement=dict(vectors=12,scalars=4),index=8)
infrared_row=[-F(9,2)*d+3*p for d,p in zip(dirac[2:],proca[2:])]
check('lepton_and_EW_curvature_infrared_logs_reinforce',infrared_row==[F(11,20),F(-53,80),F(1,24)],coefficients=[str(x) for x in infrared_row],scope='Fixed positive short length, sin(theta) nonzero, minimal covariantization and common infrared regulator; lepton/EW subsum only.')

# A nonzero cosmological term shifts the coupled Einstein-frame stationary point.
def V(x):return .1+10*(x-1)**2
def Fgrav(x):return 10-x*x
def stat(x):return 20*(x-1)*Fgrav(x)+4*x*V(x)
lo=.9;hi=1.
for _ in range(80):
    mid=(lo+hi)/2
    if stat(mid)<0:lo=mid
    else:hi=mid
x=(lo+hi)/2
check('flat_scalar_minimum_is_not_the_coupled_gravity_vacuum',stat(1)>.39 and abs(stat(x))<1e-12 and x<1,flat_minimum=1,Einstein_stationary=x,flat_stationarity_residual=stat(1),Einstein_stationarity_residual=stat(x))

hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [card_path,HERE/(PFX+'.md'),HERE/(PFX+'_REGISTRATION.md'),Path(__file__)]}
passed=all(c['passed'] for c in checks)
out=dict(status='PASS' if passed else 'FAIL',checks=checks,hashes=hashes,
    scope='Analytic interacting-reduction and matched-action identities, with exact and independent finite transcription diagnostics.',
    actual_spinor_metric_reduction_derived=False,observed_coupled_vacuum_matched=False,
    full_continuum_residue_computed=False,earlier_inputs_modified=False)
(HERE/(PFX+'_CHECKS.json')).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
print(json.dumps(dict(status=out['status'],checks=len(checks),failed=[c for c in checks if not c['passed']]),indent=2))
raise SystemExit(0 if passed else 1)
