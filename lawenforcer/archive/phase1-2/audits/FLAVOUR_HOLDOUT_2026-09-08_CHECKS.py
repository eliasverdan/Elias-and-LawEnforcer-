"""Independent algebra and registered-data checks; no third-mass fit.

Run from any directory with Python 3 and SymPy. All physical graph pole
calibration is separately performed by the parent task; this file tests the
structural holdout and the explicitly conditional localization limit.
"""
from pathlib import Path
from itertools import permutations
import json
import math
import sympy as s

HERE = Path(__file__).resolve().parent
checks = []
def check(name, passed, detail=None):
    checks.append(dict(name=name, passed=bool(passed), detail=detail))

a = s.symbols('a', positive=True)
F = s.diag(-a, 0, a)
check('selected_spurion_Cayley_Hamilton', F**3 == a*a*F)
u0,u1,u2,d0,d1,d2 = s.symbols('u0 u1 u2 d0 d1 d2', real=True)
Hu = u0*s.eye(3)+u1*F+u2*F**2
Hd = d0*s.eye(3)+d1*F+d2*F**2
check('arbitrary_covariant_mass_functions_commute', Hu*Hd == Hd*Hu)
ks = s.symbols('k1:4', positive=True)
isqrtK = s.diag(*[1/s.sqrt(k) for k in ks])
check('positive_canonical_normalization_preserves_basis',
      isqrtK*Hu*isqrtK == s.diag(*[(isqrtK*Hu*isqrtK)[i,i] for i in range(3)]))

# Physical characteristic matrices have eight source coordinates per family.
# The universal-family construction places an arbitrary 8x8 matrix on each
# eigenspace of F. Check the exact permutation and determinant identity.
blocks = [s.diag(*range(j+1,j+9)) + s.ones(8,8) for j in range(3)]
matrix = s.zeros(24)
for j in range(3):
    E = s.zeros(3); E[j,j] = 1
    matrix += s.kronecker_product(blocks[j], E)
order = [3*k+j for j in range(3) for k in range(8)]
grouped = matrix.extract(order,order)
check('eight_by_eight_family_factorization', grouped == s.diag(*blocks))
check('characteristic_determinant_factorization',
      grouped.det() == math.prod([x.det() for x in blocks]))

# Arbitrary current strengths include graph overlap and positive normalization.
c = s.symbols('c1:4', complex=True)
current = s.diag(*c)
max_support = 0
products = []
for pu in permutations(range(3)):
    for pd in permutations(range(3)):
        V = current.extract(pu,pd)
        products.append(V[0,0]*V[0,1])
        max_support = max(max_support, max(sum(V[i,j] != 0 for j in range(3)) for i in range(3)))
check('all_36_orderings_have_one_current_entry_per_row', max_support == 1)
check('all_36_orderings_Vud_times_Vus_zero', all(x == 0 for x in products))

y,b0,b1,b2 = s.symbols('y b0 b1 b2', positive=True)
Y = s.diag(0,0,y)
M = Y*(b0*s.eye(3)+b1*(Y.T*Y)+b2*(Y.T*Y)**2)
check('single_rank_one_chiral_spurion_cannot_supply_two_masses', M.rank() == 1)

x,ell,KJ,KF,r = s.symbols('x ell KJ KF r', positive=True)
N = KJ+KF*s.exp(2*x)+ell*(s.exp(2*x)-1)/(2*x)
check('actual_zero_profile_bulk_norm',
      s.simplify(s.integrate(s.exp(2*x*r/ell),(r,0,ell)) - ell*(s.exp(2*x)-1)/(2*x)) == 0)
delta = ell*(1-s.exp(-2*x))/(2*x*KF)+(KJ/KF)*s.exp(-2*x)
check('exact_localization_norm_remainder', s.simplify(N/(KF*s.exp(2*x))-1-delta) == 0)

zeta,A,m0 = s.symbols('zeta A m0', real=True)
m = [m0*s.exp(-A-zeta),m0,m0*s.exp(A-zeta)]
check('allowed_even_spurion_kinetic_term_changes_geometric_holdout',
      s.simplify(m[0]*m[2]/m[1]**2) == s.exp(-2*zeta))

me = 0.51099895069
mu_over_e = 206.7682827
mu = me*mu_over_e
tau, tau_error = 1776.93, .09
tau_pred = mu*mu/me
H = me*tau/(mu*mu)
epsilon_min = (1-math.sqrt(H))/(1+math.sqrt(H))
Vud,Vud_error,Vus,Vus_error = .97367,.00032,.22431,.00085
product = Vud*Vus
# This is an uncertainty-box robustness diagnostic, not a joint confidence level.
product_five_error_box_lower = (Vud-5*Vud_error)*(Vus-5*Vus_error)
check('unused_CKM_product_positive_even_in_five_reported_error_box', product_five_error_box_lower > .2)
check('secondary_geometric_prediction_far_from_tau', tau_pred > 12*tau)
check('geometric_texture_requires_large_individual_fractional_errors', epsilon_min > .55)
xmin = 3.33
D = .25/(2*xmin)+math.exp(-2*xmin)
check('registered_localization_region_norm_error_below_four_percent', D < .04)
check('finite_normalization_correction_alone_cannot_reach_tau_invariant', 1/(1+D)**2 > H)

result = dict(
    status='all_pass' if all(c['passed'] for c in checks) else 'failed',
    scope='Structural aligned-family theorem plus conditional graph-localization limit; no interacting vacuum or loop-error bound.',
    checks=checks,
    empirical_register=dict(
        me_MeV=me, mu_over_e=mu_over_e, tau_MeV=tau, tau_error_MeV=tau_error,
        Vud=Vud,Vud_error=Vud_error,Vus=Vus,Vus_error=Vus_error,
        sources=[
            'https://physics.nist.gov/cuu/Constants/Table/allascii.txt',
            'https://pdglive.lbl.gov/Particle.action?node=S035',
            'https://pdg.lbl.gov/2026/reviews/rpp2026-rev-ckm-matrix.pdf']),
    primary_holdout=dict(candidate_product_exact=0, empirical_product=product,
                         five_reported_error_box_lower=product_five_error_box_lower,
                         confidence_level_claim=False, fitted_CKM_inputs=0),
    secondary_localization_limit=dict(calibrated_inputs=['electron mass','muon/electron mass ratio'],
        m0_MeV=mu,A=math.log(mu_over_e),unfitted_tau_prediction_MeV=tau_pred,
        observed_geometric_invariant=H,minimum_uniform_relative_texture_error=epsilon_min,
        parent_diagnostic_xmin=xmin,norm_remainder_upper=D,
        norm_only_invariant_lower=1/(1+D)**2,
        higher_bridge_and_quantum_error_bound='not supplied; no claim of full-model exclusion'))
out = HERE/'FLAVOUR_HOLDOUT_2026-09-08_RESULT.json'
out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(status=result['status'],checks=len(checks),result=str(out),
                     primary=result['primary_holdout'],secondary=result['secondary_localization_limit']),indent=2))
assert result['status'] == 'all_pass'
