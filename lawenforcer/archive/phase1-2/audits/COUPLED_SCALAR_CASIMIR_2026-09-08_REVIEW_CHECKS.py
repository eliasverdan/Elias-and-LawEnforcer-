"""Independent Poisson-theta proper-time sum for the coupled scalar result."""
from pathlib import Path
import json
import mpmath as mp
import sympy as s
HERE=Path(__file__).resolve().parent
data=json.loads((HERE/'COUPLED_SCALAR_CASIMIR_2026-09-08_RESULT.json').read_text())
mp.mp.dps=35
mixed=[mp.mpf(v) for v in data['mixed_eigenvalues']]
neu=[4+(n*mp.pi)**2 for n in range(7)]
P=2*mp.pi
def theta_period_derivative(proper):
    # Use the rapidly convergent side of the exact Poisson duality.
    pref=1;dual=False
    aa=P**2/(4*proper)
    if aa<mp.pi:
        aa=4*mp.pi**2*proper/P**2;pref=mp.sqrt(4*mp.pi*proper)/P;dual=True
    terms=[mp.exp(-aa*j*j) for j in range(1,11)]
    theta=1+2*sum(terms);j2=2*sum(j*j*terms[j-1] for j in range(1,11))
    if not dual:return theta,-2*aa*j2
    return pref*theta,pref*(-theta+2*aa*j2)
def integral(kind):
    def integrand(xx):
        proper=mp.exp(xx);theta,der=theta_period_derivative(proper)
        Tc=sum(mp.exp(-proper*v) for v in mixed)
        Tn=sum(mp.exp(-proper*v) for v in neu)
        T=Tc+Tn if kind.startswith('total') else Tc-Tn
        images=theta**3-1 if kind.endswith('energy') else 3*theta**2*der
        return -mp.exp(-2*xx)*T*images/(32*mp.pi**2)
    return mp.quad(integrand,[-8,-4,-2,0,1,2,4,8,12])
values={kind:integral(kind) for kind in ['total_energy','total_derivative','complement_energy','complement_derivative']}
ref=data['summations']['18']
checks={}
for kind,key in [('total_energy','complete_block_V'),('total_derivative','complete_block_PdP'),
                 ('complement_energy','complementary_radion_V'),('complement_derivative','complementary_radion_PdP')]:
    checks['independent_theta_integral_'+kind]=bool(abs(values[kind]-mp.mpf(str(ref[key])))<mp.mpf('2e-18'))
checks['total_energy_negative']=values['total_energy']<0
checks['total_period_derivative_positive']=values['total_derivative']>0
checks['complement_energy_negative']=values['complement_energy']<0
checks['complement_period_derivative_positive']=values['complement_derivative']>0
n=s.symbols('n',integer=True,positive=True)
checks['spatial_shell_count']=s.expand((2*n+1)**3-(2*n-1)**3)==24*n*n+2
out={'status':'PASS' if all(checks.values()) else 'FAIL','control_count':len(checks),
     'checks':{k:bool(v) for k,v in checks.items()},
     'independent_proper_time_values':{k:mp.nstr(v,25) for k,v in values.items()},
     'method':'Poisson-dual one-dimensional theta sum and proper-time integration; no author Bessel/image-shell summation imported.',
     'scope':'Independent ordinary numerical quadrature on the seven supplied exact-root approximations; excludes arithmetic and graph-tail certification.'}
(HERE/'COUPLED_SCALAR_CASIMIR_2026-09-08_REVIEW_RESULT.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(out,indent=2));assert all(checks.values()),checks
