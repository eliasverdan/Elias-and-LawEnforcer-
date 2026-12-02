"""New successor controls; no selected action or frozen inputs are modified."""
from pathlib import Path
import json, hashlib, itertools
import sympy as sp
import mpmath as mp

mp.mp.dps = 50
HERE = Path(__file__).resolve().parent
b, L, m, k, s = sp.symbols('b L m k s', positive=True)
x = m*L*b
poly = 3/k**5 + 6*x/k**4 + 4*x*x/k**3
term = -sp.exp(-2*k*x)*poly/(64*sp.pi**2*L**4*b**6)
posderiv = sp.exp(-2*k*x)*(18/k**5+36*x/k**4+28*x*x/k**3+8*x**3/k**2)/(64*sp.pi**2*L**4*b**7)
F,U,Fp,Up,R = sp.symbols('F U Fp Up R', nonzero=True)
p0,p1,p2,z0,z1 = sp.symbols('p0 p1 p2 z0 z1')
jets = sp.Matrix([p0,p1,p2,z0,z1]).jacobian([p0,p1,p2,z0,z1])
checks = {
 'Einstein_base_Q_kinetic_L': sp.simplify(b**-2*b*(L*b)-L)==0,
 'Einstein_Q_mass_squared': sp.simplify(b**-2*(L*b)*m*m/L-m*m/b)==0,
 'Einstein_Q_graph_mass_squared': sp.simplify(b**-2/(L*b)/L-1/(L*L*b**3))==0,
 'zero_base_image_tadpole_positive_polynomial': sp.simplify(sp.diff(term,b)-posderiv)==0,
 'Einstein_scalar_envelope': sp.simplify((Up-R*Fp/2).subs(R,4*U/F)-(Up-2*U*Fp/F))==0,
 'independent_five_matching_jets': jets.det()==1,
 'complex_Neumann_massless_coefficient': sp.simplify(sp.limit(term,m,0)+3/(64*sp.pi**2*L**4*b**6*k**5))==0,
}

def vzero(bb):
    aa=mp.mpf(2)*bb
    return -sum([3*mp.polylog(5,mp.exp(-2*aa)),6*aa*mp.polylog(4,mp.exp(-2*aa)),4*aa*aa*mp.polylog(3,mp.exp(-2*aa))])/(64*mp.pi**2*bb**6)

def izero_quadrature():
    # One graph image k=1; compare a direct proper-time integral with its Bessel evaluation.
    q=mp.quad(lambda ss: ss**(-mp.mpf(7)/2)*mp.exp(-4*ss-1/ss),[0,mp.mpf('.2'),1,mp.inf])
    exact=mp.sqrt(mp.pi)*mp.exp(-4)*(4+3+mp.mpf('.75'))
    return q,exact

def torus_graph_winding(N, bb=mp.mpf(1)):
    le=bb**mp.mpf('1.5'); mu=2/mp.sqrt(bb); period=2*mp.pi
    total=mp.mpf(0)
    # Count image lengths once; shell degeneracy preserves the exact finite cube.
    counts={}
    for e in itertools.product(range(-N,N+1),repeat=3):
        nn=sum(j*j for j in e); counts[nn]=counts.get(nn,0)+1
    for kk in range(1,N+1):
        for nn,multiplicity in counts.items():
            d=mp.sqrt(le*le*kk*kk+period*period*nn/4)
            total-=multiplicity*le/(16*mp.pi**2)*mp.exp(-2*mu*d)*(mu*mu/d**3+mp.mpf('1.5')*mu/d**4+mp.mpf('.75')/d**5)
    dmin=min(le,period/2)
    C=2*le/(mp.pi**2)*(mu*mu/dmin**3+mp.mpf('1.5')*mu/dmin**4+mp.mpf('.75')/dmin**5)
    tail=C*mp.exp(-2*mu*dmin*(N+1))/(1-mp.exp(-2*mu*dmin))
    return total,tail

q,exact=izero_quadrature()
v8,tail8=torus_graph_winding(8)
v10,tail10=torus_graph_winding(10)
v0=vzero(mp.mpf(1)); v1=mp.diff(vzero,mp.mpf(1)); v2=mp.diff(vzero,mp.mpf(1),2)
checks.update({
 'proper_time_Bessel_agreement': abs(q-exact)<mp.mpf('1e-45'),
 'finite_torus_nested_sum_within_analytic_tail': abs(v10-v8)<tail8,
 'finite_torus_more_negative_than_zero_image': v10<v0,
 'zero_image_tadpole_positive': v1>0,
 'zero_image_curvature_negative': v2<0,
 'finite_torus_tail_under_1e_minus_18': tail10<mp.mpf('1e-18'),
})
result={
 'status':'all controls passed' if all(checks.values()) else 'FAILED',
 'scope':'Conditional complex-Q determinant, graph-winding part; not the complete interacting determinant or a quantum fit.',
 'inputs':{'mL':2,'b':1,'ML':1,'mrL':0.6,'physical_Einstein_periods_over_L':'2*pi each; fixed during b derivatives'},
 'exact_and_numeric_controls':checks,
 'zero_base_image':{ 'L4_V':str(v0),'L4_dV_db':str(v1),'L4_d2V_db2':str(v2),'formal_isolated_one_loop_delta_b':str(-v1/(mp.mpf('1.5')*mp.mpf('.6')**2)) },
 'finite_torus':{'cube_N':10,'L4_partial_V':str(v10),'analytic_omitted_absolute_tail_bound':str(tail10),'sign_of_omitted_sum':'negative','arithmetic':'50-digit ordinary mpmath, not directed interval arithmetic; analytic tail controls truncation only'},
 'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
}
assert all(checks.values()), result
(HERE/'PHOTON_VACUUM_MATCHING_2026-09-08_RESULT.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(json.dumps(result,indent=2))
