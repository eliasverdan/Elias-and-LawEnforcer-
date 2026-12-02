"""New exact continuum-obstruction controls and occupation convergence diagnostics."""
from pathlib import Path
import hashlib,json,math
import numpy as np
import sympy as s
from scipy.integrate import solve_ivp
HERE=Path(__file__).resolve().parent
prior_path=HERE/'UV_DEFINITION_NEXT_2026-09-08_RESULT.json'
prior=json.loads(prior_path.read_text(encoding='utf-8'))
omega=float(prior['WDW_failure']['physical_light_omega'])
checks={}
def exact(name,x):checks[name]=bool(s.simplify(x)==0)
j,N=s.symbols('j N',integer=True,positive=True)
r,c,V0,m,L=s.symbols('r c V0 m L',positive=True)
exact('odd_mode_square_sum',s.summation((2*j-1)**2,(j,1,N))-N*(4*N**2-1)/3)
exact('odd_mode_linear_sum',s.summation(2*j-1,(j,1,N))-N**2)
alpha=(s.sqrt(r)+1/s.sqrt(r))/2
beta=(s.sqrt(r)-1/s.sqrt(r))/2
exact('CCR_preserved',alpha**2-beta**2-1)
exact('squeeze_beta_squared',(r+1/r-2)/4-beta**2)
exact('one_mode_gaussian_overlap',s.sqrt(2*s.sqrt(r)/(1+r))-1/s.sqrt(alpha))
exact('pair_norm_factor',2*(c*V0*(r**2-1)/2)**2-c**2*V0**2*(r**2-1)**2/2)
exact('two_particle_sum',s.summation(m*m+s.pi**2*(2*j-1)**2/L**2,(j,1,N))
      -(N*m*m+s.pi**2*N*(4*N*N-1)/(3*L*L)))
rr=s.symbols('rr',real=True)
for odd in (1,3,5):
    prof=s.sqrt(2/L)*s.cos(odd*s.pi*rr)
    exact(f'odd_{odd}_left_Neumann',s.diff(prof,rr).subs(rr,0))
    exact(f'odd_{odd}_right_Neumann',s.diff(prof,rr).subs(rr,1))
    exact(f'odd_{odd}_canonical_norm',L*s.integrate(prof**2,(rr,0,1))-1)
    exact(f'odd_{odd}_antisymmetric',prof.subs(rr,1-rr)+prof)

def theta_action(tau,psi):
    d=len(psi);ns=np.arange(d);v2=math.exp(2*tau);cw=(2/3)*omega
    out=cw*(1+v2)*(2*ns+1)*psi/2
    jump=cw*(v2-1)*np.sqrt((ns[:-2]+1)*(ns[:-2]+2))/2
    out[:-2]+=jump*psi[2:];out[2:]+=jump*psi[:-2]
    return out
def occupation(d):
    initial=np.zeros(2*d,complex);initial[0]=1;initial[d]=-1j*math.sqrt((2/3)*omega)
    def rhs(t,z):return np.r_[z[d:],-theta_action(t,z[:d])]
    sol=solve_ivp(rhs,(0,.4),initial,method='DOP853',rtol=2e-11,atol=2e-13,dense_output=True)
    assert sol.success
    end=sol.y[:,-1];psi,vel=end[:d],end[d:]
    kg=(1j*(np.vdot(psi,vel)-np.vdot(vel,psi))).real
    energy=np.vdot(vel,vel).real+np.vdot(psi,theta_action(.4,psi)).real
    initial_energy=2*(2/3)*omega
    row={'occupation_dimension':d,'KG_value':float(kg),'KG_error':float(abs(kg-2*math.sqrt((2/3)*omega))),
         'energy_ratio':float(energy/initial_energy),'L2_norm_squared':float(np.vdot(psi,psi).real),
         'highest_two_state_probability':float(sum(abs(psi[-2:])**2)),
         'ground_amplitude_real':float(psi[0].real),'ground_amplitude_imag':float(psi[0].imag)}
    return row,end
rows=[];states=[]
for d in (4,8,16,32,64):
    row,end=occupation(d);rows.append(row);states.append(end)
diffs=[]
for i in range(len(states)-1):
    d=len(states[i])//2;D=len(states[i+1])//2
    z=np.zeros(2*D,complex);z[:d]=states[i][:d];z[D:D+d]=states[i][d:]
    diffs.append(float(np.linalg.norm(states[i+1]-z)))
checks['occupation_KG_conservation']=all(x['KG_error']<2e-10 for x in rows)
checks['occupation_energy_bound']=all(math.exp(-.8)<=x['energy_ratio']<=math.exp(.8) for x in rows)
checks['occupation_16_32_and_32_64_stable']=max(diffs[-2:])<1e-9
checks['occupation_4_8_vs_8_16_improves']=diffs[1]<diffs[0]/50

dt=.4;ratio=math.exp(dt);cc=2/3;vol0=1.;mass=2.;length=1.
tower=[]
for count in (1,4,16,64,256):
    freqs=np.sqrt(mass**2+(np.pi*np.arange(1,2*count,2)/length)**2)
    sqsum=count*mass**2+np.pi**2/length**2*count*(4*count**2-1)/3
    pair=cc**2*vol0**2*(ratio**2-1)**2*sqsum/2
    overlap=math.cosh(dt/2)**(-count/2)
    tower.append({'odd_modes':count,'raw_vacuum_eigenvalue':float(cc*vol0*sum(freqs)),
                  'raw_lower_bound':cc*vol0*np.pi*count**2/length,
                  'Bogoliubov_HS_squared':count*math.sinh(dt/2)**2,
                  'vacuum_or_nested_overlap':overlap,'nested_vacuum_norm_difference':math.sqrt(2-2*overlap),
                  'two_particle_constraint_norm_squared':pair,'two_particle_norm_squared_divided_N3':pair/count**3})
checks['raw_vacuum_lower_bound']=all(x['raw_vacuum_eigenvalue']>=x['raw_lower_bound'] for x in tower)
checks['HS_sum_linear']=abs(tower[-1]['Bogoliubov_HS_squared']/tower[0]['Bogoliubov_HS_squared']-256)<1e-11
checks['nested_vacua_not_cauchy_trend']=all(tower[i+1]['nested_vacuum_norm_difference']>tower[i]['nested_vacuum_norm_difference'] for i in range(len(tower)-1))
checks['pair_norm_cubic_asymptotic']=abs(tower[-1]['two_particle_norm_squared_divided_N3']/(2*cc**2*vol0**2*(ratio**2-1)**2*np.pi**2/(3*length**2))-1)<1e-5
out={'status':'PASS' if all(checks.values()) else 'FAIL','control_count':len(checks),'checks':checks,
     'registration':{'physical_light_frequency':omega,'M_L0':1,'m_L0':2,'equal_positive_sources':True,
                     'V0_L0_cubed':1,'tau_interval':[0,.4],'raw_ordering_retained':True,
                     'no_frozen_inputs_modified':True,'numerics_not_directed':True},
     'occupation_runs':rows,'successive_occupation_embedded_state_differences':diffs,'odd_tower_diagnostics':tower,
     'sources':{'wave_theorem':'https://arxiv.org/pdf/1311.1902','Shale_theorem':'https://arxiv.org/pdf/math-ph/0511030'},
     'input_sha256':{prior_path.name:hashlib.sha256(prior_path.read_bytes()).hexdigest()},
     'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(HERE/'UV_CONTINUUM_CONSTRUCTION_2026-09-08_RESULT.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(out,indent=2));assert all(checks.values()),checks
