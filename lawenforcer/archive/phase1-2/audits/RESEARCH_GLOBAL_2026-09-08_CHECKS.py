"""Exact checks for RESEARCH_GLOBAL_2026-09-08.md; no PDE certification."""
import json
from pathlib import Path
import sympy as s
checks = {}
def zero(name, expr):
    value = s.factor(expr)
    checks[name] = bool(value == 0)
    if value != 0:
        raise AssertionError((name, value))
t, e = s.symbols('t epsilon', positive=True)
p = [s.Rational(-1,3), s.Rational(2,3), s.Rational(2,3)]
z = 1-e*t
H = [-e*pi/z for pi in p]
zero('kasner_sum_p', sum(p)-1)
zero('kasner_sum_p_squared', sum(pi*pi for pi in p)-1)
zero('kasner_hamiltonian', sum(H[i]*H[j] for i in range(3) for j in range(i+1,3)))
for i in range(3):
    zero('kasner_spatial_ricci_'+str(i), s.diff(H[i],t)+sum(H)*H[i])
zero('kasner_temporal_ricci', sum(s.diff(hi,t)+hi**2 for hi in H))
K = 4*(sum((s.diff(hi,t)+hi**2)**2 for hi in H)+sum((H[i]*H[j])**2 for i in range(3) for j in range(i+1,3)))
zero('kasner_kretschmann', K-s.Rational(64,27)*e**4/z**4)
x,C,D,A = s.symbols('x C D A', positive=True)
a = (x*x+C)/D
a1 = A*x/a
dtdx = 2*(x*x+C)/D**2
def dt(expr):
    return s.diff(expr,x)/dtdx
h = s.factor(dt(a)/a)
k = s.factor(dt(a1)/a1)
r = C/a**4
theta = k+2*h
zero('lrs_hamiltonian', 2*k*h+h*h-r)
zero('lrs_parallel_einstein', dt(k)+theta*k+r)
zero('lrs_transverse_einstein', dt(h)+theta*h-r)
zero('lrs_energy_conservation', dt(r)+4*h*r)
zero('lrs_first_integral', h*h-(D*a-C)/a**4)
zero('lrs_proper_time_integral', s.diff(2*(x**3/3+C*x)/D**2,x)-dtdx)
Klrs = s.factor(4*((dt(k)+k*k)**2+2*(dt(h)+h*h)**2+2*(k*h)**2+h**4))
zero('lrs_pancake_finite_curvature', s.limit(Klrs,x,0)-20*D**8/C**6)
zero('lrs_ricci_trace', 2*dt(theta)+theta**2+k*k+2*h*h)
zero('lrs_future_kretschmann_scaled', s.limit(Klrs*(2*(x**3/3+C*x)/D**2)**4,x,s.oo)-s.Rational(64,27))
# Independent homogeneous constraint propagation, without imposing the constraint.
k0,h0,r0 = s.symbols('k h r')
vector = [-k0*k0-2*k0*h0-r0, r0-k0*h0-2*h0*h0, -4*h0*r0]
constraint = 2*k0*h0+h0*h0-r0
zero('lrs_constraint_propagation', sum(s.diff(constraint,v)*dv for v,dv in zip([k0,h0,r0],vector))+2*(k0+2*h0)*constraint)
negative = {
    'kasner_is_not_flat': bool(s.factor(K) != 0),
    'lrs_initial_equal_rates_do_not_stay_equal': bool(s.factor((vector[0]-vector[1]).subs({k0:h0,r0:3*h0*h0})) != 0),
    'pancake_is_not_curvature_blowup': bool(s.limit(Klrs,x,0).is_finite),
}
assert all(negative.values())
result = {
    'status':'PASS', 'evidence':'exact finite symbolic identities, not a numerical PDE or completeness proof',
    'checks':checks, 'positive_check_count':len(checks), 'negative_controls':negative,
    'kasner_kretschmann':str(s.factor(K)),
    'lrs_h':str(h),'lrs_k':str(k),'lrs_kretschmann':str(Klrs),
    'lrs_pancake_kretschmann':str(s.limit(Klrs,x,0)),
    'lrs_future_x12_kretschmann':str(s.limit(Klrs*x**12,x,s.oo)),
    'inputs':'same S2; all action parameters retained; C,D,A are family integration/flux constants',
}
Path(__file__).with_name('RESEARCH_GLOBAL_2026-09-08_RESULT.json').write_text(json.dumps(result,indent=2)+'\n', encoding='utf-8')
print(json.dumps(result,indent=2))

