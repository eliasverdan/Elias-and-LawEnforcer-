"""Independent UV review: no author numerical evolution or outputs imported."""
from pathlib import Path
import json
import sympy as s
HERE=Path(__file__).resolve().parent
checks={}
def check(name,expr):
    checks[name]=bool(s.simplify(expr)==0);assert checks[name],name
r,w,V,c,m,L=s.symbols('r w V c m L',positive=True)
# Independently derive the annihilator transformation in formal q,p symbols.
aa,ad=s.symbols('a adag',commutative=False)
q=(aa+ad)/s.sqrt(2*V*w)
p=-s.I*s.sqrt(V*w/2)*(aa-ad)
anew=s.expand((s.sqrt(r*V*w)*q+s.I*p/s.sqrt(r*V*w))/s.sqrt(2))
alpha=(s.sqrt(r)+1/s.sqrt(r))/2;beta=(s.sqrt(r)-1/s.sqrt(r))/2
check('Independent_Bogoliubov_coefficients',anew-alpha*aa-beta*ad)
check('Symplectic_alpha_beta',alpha**2-beta**2-1)
# Compute quadratic coefficients without imposing the noncommutative CCR.
quad=s.expand(p*p+(r*V*w)**2*q*q)
target=V*w/2*((r*r-1)*(aa*aa+ad*ad)+(r*r+1)*(aa*ad+ad*aa))
check('Independent_quadratic_constraint_identity',quad-target)
check('Independent_gaussian_overlap_squared',2*s.sqrt(r)/(1+r)-1/alpha)
# Direct vacuum action in three independent modes, with an arbitrary
# c-number subtraction. The vacuum entry is removed by Pi2 exactly.
w1,w2,w3,E=s.symbols('w1 w2 w3 E',real=True)
vac=s.Matrix([c*V*(r*r+1)*(w1+w2+w3)/2-E,
              c*V*(r*r-1)*w1/s.sqrt(2),
              c*V*(r*r-1)*w2/s.sqrt(2),
              c*V*(r*r-1)*w3/s.sqrt(2)])
two_norm=s.expand(sum(x*x for x in list(vac)[1:]))
check('Scalar_subtraction_cannot_change_pair_component',s.diff(two_norm,E))
check('Independent_three_mode_pair_norm',two_norm-c*c*V*V*(r*r-1)**2*(w1*w1+w2*w2+w3*w3)/2)
j,N=s.symbols('j N',integer=True,positive=True)
sum2=s.summation(m*m+(s.pi*(2*j-1)/L)**2,(j,1,N))
check('Actual_odd_tower_exact_sum',sum2-(N*m*m+s.pi**2*N*(4*N*N-1)/(3*L*L)))
check('Actual_pair_Ncubed_coefficient',s.expand(c*c*V*V*(r*r-1)**2*sum2/2).coeff(N,3)
      -2*c*c*V*V*(r*r-1)**2*s.pi**2/(3*L*L))
x=s.symbols('x',real=True)
for n in [1,3,5]:
    prof=s.sqrt(2/L)*s.cos(n*s.pi*x)
    check('Independent_actual_odd_norm_'+str(n),L*s.integrate(prof**2,(x,0,1))-1)
    check('Independent_actual_odd_parity_'+str(n),prof.subs(x,1-x)+prof)
# Charge extrapolation is larger than literal D(A^-1/4)=H. For the
# one-oscillator eigenvalues lambda_n~n, u_n=n^-3/8 is not in H but is
# in the negative half-scale completion, since its weighted exponent is5/4.
assert s.Rational(3,4)<1 and s.Rational(3,4)+s.Rational(1,2)>1
checks['Negative_scale_requires_completion_not_literal_domain']=True
out={'status':'PASS','count':len(checks),'checks':checks,
     'scope':'Independent exact CCR, quadratic vacuum action and sourced odd-tower review; analytical energy/charge-space review in companion note; no continuum existence claim based on these finite controls.'}
(HERE/'UV_CONTINUUM_CONSTRUCTION_2026-09-08_REVIEW_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
