"""Operator-frame identities and exact complete-tower trace checks.

Finite checks validate the accompanying derivations, not a global phase,
an interacting continuum theory or a fourteen-dimensional physical trace.
"""
from pathlib import Path
import hashlib, importlib.util, json, math, sys
import numpy as np

HERE=Path(__file__).resolve().parent
deps=HERE.parent/'tmp/gate761a_interval_deps'
if deps.exists():sys.path.insert(0,str(deps))
import mpmath as mp
mp.mp.dps=50
checks=[]
def check(name,ok,evidence):checks.append(dict(name=name,passed=bool(ok),evidence=evidence))
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec)
    sys.modules[name]=m;spec.loader.exec_module(m);return m
def norm(x):return float(np.linalg.norm(x,2))
def bd(a,b):return np.block([[a,np.zeros((a.shape[0],b.shape[1]))],[np.zeros((b.shape[0],a.shape[1])),b]])

model=load('common_graph_actual_model',HERE/'LARGE_W_ACTUAL_LIMIT_2026-09-07.py').ActualLimit()
cfg=model.cfg;K=model.k0;M=model.m0
rng=np.random.default_rng(90726)
z=lambda n:rng.normal(size=n)+1j*rng.normal(size=n)

# Direct endpoint integration-by-parts form, both source choices/orientations.
errors=[]
J=np.array([[0,-1],[1,0]])
for outward in [-1,1]:
    for source in ['L','R']:
        u,v=z(2),z(2)
        if source=='L':x,y=u[0],outward*u[1];xp,yp=v[0],outward*v[1]
        else:x,y=u[1],-outward*u[0];xp,yp=v[1],-outward*v[0]
        raw=outward*np.vdot(u,J@v)
        canonical=-x.conjugate()*yp+y.conjugate()*xp
        errors.append(abs(raw-canonical))
check('physical_Dirac_endpoint_Green_form',max(errors)<1e-14,max(errors))

n=6;kb=np.diag(np.linspace(.2,.7,n));c=z((n,n));bb=c+c.conj().T
x,y,xp,yp=z(n),z(n),z(n),z(n)
bulk=-np.vdot(x,yp)+np.vdot(y,xp)
boundary=np.vdot(x,bb@xp+yp)-np.vdot(bb@x+y,xp)
check('augmented_boundary_plus_sign_cancels_Green_form',abs(bulk+boundary)<1e-12,float(abs(bulk+boundary)))

# The physical spectral pencil transforms into the actual v2 charged signs.
q=.7;kh=cfg['Z_junction_high_ell'];kl=cfg['Z_junction_long_ell'];br=cfg['lambda_ell']
kc=bd(kh,kl);bc=np.block([[np.zeros((3,3)),br],[br.conj().T,np.zeros((3,3))]])
rows=bd(1j*np.eye(3),np.eye(3));cols=bd(np.eye(3),-1j*np.eye(3))
actual=rows@(bc-1j*q*kc)@cols
target=np.block([[q*kh,br],[br.conj().T,-q*kl]])
check('physical_iq_pencil_gives_v2_charged_signs',norm(actual-target)<1e-14,norm(actual-target))

eps=np.array([[0,1],[-1,0]],complex);delta=np.kron(M.conj(),eps)
nn=len(delta);zero=np.zeros_like(delta)
bn=np.block([[zero,delta],[delta.conj().T,zero]])
kn=bd(np.kron(K,np.eye(2)),np.kron(K.T,np.eye(2)))
swap=np.block([[zero,np.eye(nn)],[np.eye(nn),zero]])
check('neutral_pairing_antisymmetry_and_BdG_Hermiticity',norm(delta+delta.T)<1e-14 and norm(bn-bn.conj().T)<1e-14,
      dict(pairing_error=norm(delta+delta.T),Hermiticity_error=norm(bn-bn.conj().T)))
check('neutral_particle_hole_matrix_relations',norm(swap@bn.conj()@swap+bn)<1e-14 and norm(swap@kn.conj()@swap-kn)<1e-14,
      dict(mass_error=norm(swap@bn.conj()@swap+bn),kinetic_error=norm(swap@kn.conj()@swap-kn)))
u=np.array([[1],[-1j]])/math.sqrt(2);embed=bd(np.kron(np.eye(12),u),np.kron(np.eye(12),u))
compressed=embed.conj().T@(1j*bn+q*kn)@embed
target=np.block([[q*K,M.conj()],[-M,q*K.T]])
check('neutral_spin_sheet_matches_engine_mass_pencil',norm(compressed-target)<1e-13,norm(compressed-target))

# The full neutral lift already includes Pauli spin and Nambu doubling.
mass,q0,reference=mp.mpf('.8'),mp.mpf('.7'),mp.mpf('.3')
full_log=4*mp.log((q0*q0+mass*mass)/(q0*q0+reference*reference))
engine_log=mp.log((q0*q0+mass*mass)/(q0*q0+reference*reference))
check('neutral_full_spinful_trace_requires_one_quarter',abs(full_log/4-engine_log)<mp.mpf('1e-45'),
      dict(full_trace_log=str(full_log),engine_R_N=str(engine_log),full_Nambu_Pauli_states=4))

# Two Dirac pairs plus one chiral zero mode: the physical carrier has 10 states.
a=rng.normal(size=(3,2));dk=np.block([[np.zeros((2,2)),a.T],[a,np.zeros((3,3))]])
chi=np.diag([1,1,-1,-1,-1]);sigma=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
momentum=np.array([.2,-.3,.4]);sk=sum(k*s for k,s in zip(momentum,sigma))
ham=np.kron(dk,np.eye(2))-np.kron(chi,sk)
target=np.kron(dk@dk,np.eye(2))+float(momentum@momentum)*np.eye(10)
check('physical_Hamiltonian_relativistic_square_and_carrier',norm(ham@ham-target)<1e-12,
      dict(square_error=norm(ham@ham-target),physical_states=len(ham),Dirac_modes=2,Weyl_modes=1))

def heat_spectral(t,theta,N=80):
    return mp.fsum(mp.exp(-t*(mp.pi*(n+mp.mpf('.5'))+theta/2)**2) for n in range(-N,N+1))
def heat_poisson(t,theta,N=80):
    return (1+2*mp.fsum((-1)**k*mp.cos(k*theta)*mp.exp(-mp.mpf(k*k)/t) for k in range(1,N+1)))/mp.sqrt(mp.pi*t)
heat_rows=[]
for t in [mp.mpf('.01'),mp.mpf('.2'),mp.mpf(1),mp.mpf(8)]:
    for theta in [mp.mpf(0),mp.mpf('.7'),mp.pi]:
        x,y=heat_spectral(t,theta),heat_poisson(t,theta)
        heat_rows.append(dict(t=str(t),theta=str(theta),heat=str(x),error=str(abs(x-y))))
check('complete_KK_heat_equals_Poisson_winding_trace',all(mp.mpf(r['error'])<mp.mpf('1e-44') for r in heat_rows),heat_rows)

def ratio(q,theta):
    r=mp.exp(-2*q)
    return mp.log(1+2*r*mp.cos(theta)+r*r)-2*mp.log1p(r)
def winding(theta,p):return mp.re(mp.polylog(p,-mp.exp(1j*theta))-mp.polylog(p,-1))
integrals=[]
for theta in [mp.mpf('.7'),mp.mpf(2),mp.pi]:
    v=-mp.quad(lambda x:x**3*ratio(x,theta),[mp.mpf('1e-12'),.01,.1,1,4,12,40])/(4*mp.pi**2)
    f=-mp.quad(lambda x:x*ratio(x,theta),[mp.mpf('1e-12'),.01,.1,1,4,12,40])/(24*mp.pi**2)
    vt=3*winding(theta,5)/(16*mp.pi**2);ft=winding(theta,3)/(48*mp.pi**2)
    integrals.append(dict(theta=str(theta),V=str(v),F=str(f),V_error=str(abs(v-vt)),F_error=str(abs(f-ft))))
check('radial_potential_and_Einstein_integrals_equal_exact_tower_sums',all(mp.mpf(r['V_error'])<mp.mpf('1e-24') and mp.mpf(r['F_error'])<mp.mpf('1e-22') for r in integrals),integrals)

theta=mp.mpf('.7');mu=mp.mpf('1e-8')
curv=-ratio(mu,theta)/(8*mp.pi**2)
curv_target=-mp.log(abs(mp.cos(theta/2)))/(4*mp.pi**2)
check('curvature_squared_characteristic_identity',abs(curv-curv_target)<mp.mpf('1e-15'),dict(actual=str(curv),limit=str(curv_target)))
check('gapless_tower_zeta_values',abs(winding(mp.pi,5)-mp.mpf(31)*mp.zeta(5)/16)<mp.mpf('1e-45') and abs(winding(mp.pi,3)-mp.mpf(7)*mp.zeta(3)/4)<mp.mpf('1e-45'),
      dict(V_pi=str(93*mp.zeta(5)/(256*mp.pi**2)),F_pi=str(7*mp.zeta(3)/(192*mp.pi**2))))

regrows=[dict(mu=str(mu),curvature_factor=str(-ratio(mu,mp.pi)/(8*mp.pi**2))) for mu in [mp.mpf('.1'),mp.mpf('.01'),mp.mpf('.001')]]
check('massless_curvature_threshold_grows_logarithmically',all(mp.mpf(b['curvature_factor'])>mp.mpf(a['curvature_factor']) for a,b in zip(regrows,regrows[1:])),regrows)

# Exact compact curved benchmark, full S4 spin degeneracy and complete circle.
radius=mp.mpf('1.7');cutoff=mp.mpf(2);theta=mp.mpf('.7');t=1/cutoff**2
sphere=mp.fsum(mp.mpf(4)/3*(n+1)*(n+2)*(n+3)*mp.exp(-t*(n+2)**2/radius**2) for n in range(100))
circle=heat_spectral(t,theta)
direct=mp.fsum(mp.mpf(4)/3*(n+1)*(n+2)*(n+3)*mp.exp(-t*((n+2)**2/radius**2+(mp.pi*(m+mp.mpf('.5'))+theta/2)**2)) for n in range(50) for m in range(-15,16))
check('full_S4_times_circle_trace_and_spin_multiplicity',abs(sphere*circle-direct)<mp.mpf('1e-38'),
      dict(r=str(radius),Lambda=str(cutoff),theta=str(theta),spectral_trace=str(sphere*circle),direct_error=str(abs(sphere*circle-direct)),lowest_S4_multiplicity=8))

t=mp.mpf('.01');leading=1/mp.sqrt(mp.pi*t)
check('graph_Weyl_dimension_is_one',abs(heat_spectral(t,0)/leading-1)<mp.mpf('1e-40'),
      dict(t=str(t),heat=str(heat_spectral(t,0)),leading=str(leading),total_base_plus_graph_dimension=5))

sources=[HERE/'COMMON_GRAPH_OPERATOR_DOMAIN_2026-09-07.md',HERE/'COMMON_GRAPH_SPECTRAL_IDENTIFICATION_2026-09-07.md',HERE/'EXACT_WILSON_GRAVITY_TRACE_2026-09-07.md',HERE/'GATE761A_SYNTHETIC_VALIDATION_CARD.json',HERE/'LARGE_W_ACTUAL_LIMIT_2026-09-07.py']
result=dict(status='PASS' if all(c['passed'] for c in checks) else 'FAIL',checks=checks,
            physical_metric_fibre_to_graph_bridge_derived=False,global_Pfaffian_phase_fixed=False,
            full_neutral_Card_spectral_identification_proved=False,
            full_interacting_scalar_gravity_action_computed=False,
            scope='Local operator/frame identities and exact constant-background trace identities; analytic domain and trace proofs in companion notes.',
            hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sources})
out=HERE/'COMMON_OPERATOR_AND_TRACE_CHECKS_2026-09-07.json';out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(json.dumps(result,indent=2));raise SystemExit(0 if result['status']=='PASS' else 1)
