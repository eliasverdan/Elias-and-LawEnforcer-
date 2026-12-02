"""Independent algebra controls for the finite scalar--photon matching obstruction."""
from pathlib import Path
import json
import sympy as s

b, a1, a2, a3, beta, field, zstar, ni = s.symbols(
    'b a1 a2 a3 beta field zstar ni', positive=True
)
y = s.tanh(s.log(b))
h = a1*y + a2*y**2 + a3*y**3
dz = s.Rational(17, 3)*b*h
checks = {}
def check(name, expression):
    checks[name] = bool(s.simplify(expression) == 0)

check('reference_coefficient_zero', h.subs(b, 1))
check('first_derivative_free', s.diff(h, b).subs(b, 1)-a1)
check('full_embedding_norm', s.Rational(8, 3)+3-s.Rational(17, 3))
check('absolute_photon_unchanged', dz.subs(b, 1))
check('photon_gradient', s.diff(dz, b).subs(b, 1)-s.Rational(17, 3)*a1)
epsilon = s.symbols('epsilon')
jet = dz.subs(b, 1+epsilon*beta)*(epsilon*field)**2
for order in range(3):
    check(f'full_action_degree_{order}_zero', s.diff(jet, epsilon, order).subs(epsilon, 0))
check('first_cubic_vertex', s.diff(jet, epsilon, 3).subs(epsilon, 0)
      -6*s.Rational(17, 3)*a1*beta*field**2)
check('canonical_mixed_vertex', s.diff(dz, b).subs(b, 1)/(zstar*s.sqrt(ni))
      -s.Rational(17, 3)*a1/(zstar*s.sqrt(ni)))
for n in (2, 3, 4):
    for k in range(n):
        check(f'higher_family_{n}_jet_{k}_zero', s.diff(y**n, b, k).subs(b, 1))
    check(f'higher_family_{n}_leading_jet', s.diff(y**n, b, n).subs(b, 1)-s.factorial(n))

assert all(checks.values()), checks
result = {'date': '2026-09-08', 'scope': 'Exact symbolic transcription controls; quantum claims only to the declared perturbative order.',
          'control_count': len(checks), 'all_passed': all(checks.values()), 'checks': checks}
out = Path(__file__).with_name('MATCHING_COMPLETION_INDEPENDENT_2026-09-08_RESULT.json')
out.write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
print(json.dumps(result, indent=2))
