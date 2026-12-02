"""Registered synthetic inverse matching for the unchanged S2 quadratic domain.

Uses the frozen directed-arithmetic primitives and analytic infinite-tower tails.
All variables are dimensionless in L0 units. No measured data or quantum fit.
"""
from pathlib import Path
import hashlib
import json
import argparse
import radion_messenger as rm

HERE = Path(__file__).resolve().parent
I = rm.interval


def read_interval(row):
    return rm.Interval(row['lower'], row['upper'])


def kernels(s, mass, A, nmax, pi, parity):
    """H,K per squared J+ or J-; full tail, also valid for s<=0."""
    a = mass.square()
    assert s.hi < a.lo
    H = I(0)
    K = I(0)
    pi2 = pi.square()
    for n in range(parity, nmax + 1, 2):
        t = pi2 * n*n
        nu = a+t
        h2 = (8 if n == 0 else 16) * (t-a).square()/nu.square().square()
        ratio = nu/(nu-s)
        H += h2*ratio/A
        K += h2*ratio.square()/A
    # A general bound over ALL omitted n is valid for either parity.
    tail = 16/(3*pi2.square()*nmax**3)
    next_nu = a+pi2*(nmax+1)**2
    if s.hi <= 0:
        ratio_bound = I(1)
    else:
        ratio_bound = next_nu/(next_nu-I(s.hi))
    H += rm.Interval(0, (tail*ratio_bound/A).hi)
    K += rm.Interval(0, (tail*ratio_bound.square()/A).hi)
    return H, K


def overlaps(x, y):
    return max(x.lo, y.lo) <= min(x.hi, y.hi)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nmax', type=int, default=1024)
    parser.add_argument('--output', type=Path, default=HERE/'matching_result_2026-09-08.json')
    args = parser.parse_args()
    assert args.nmax >= 16
    registration = HERE/'matching_registration_2026-09-08.json'
    frozen = HERE/'radion_messenger_result.json'
    old = json.loads(frozen.read_text())
    reg = json.loads(registration.read_text())
    rm.PREC = reg['precision']
    s = read_interval(old['main']['full_lambda_L0_squared'])
    Z = read_interval(old['main']['canonical_radion_spectral_weight'])
    pi = rm.pi_interval()
    A = I('1.5')*I(reg['fixed_inputs']['M_L0']).square()
    mass = I(reg['fixed_inputs']['m_L0'])
    H, K = kernels(s, mass, A, args.nmax, pi, 0)
    Hodd, Kodd = kernels(s, mass, A, args.nmax, pi, 1)
    budget = 1/Z-1
    J2 = budget/K
    mr2 = s*(1+J2*H)
    floor = 1/(1+(mass.square()/s-1)*K/H)
    checks = {
        'inverse_contains_original_J_squared': J2.lo <= 1 <= J2.hi,
        'inverse_contains_original_mr_squared': mr2.lo <= rm.D('0.36') <= mr2.hi,
        'positive_sources_and_curvature': J2.lo > 0 and mr2.lo > 0,
        'light_branch_feasibility': mr2.hi < mass.square().lo and Z.lo > floor.hi,
    }
    holdouts = []
    for u2 in [1, 4]:
        He, _ = kernels(I(-u2), mass, A, args.nmax, pi, 0)
        fitted = 1/(mr2+u2+u2*J2*He)
        original = 1/(I('0.36')+u2+u2*He)
        checks[f'holdout_{u2}_overlap'] = overlaps(fitted, original)
        holdouts.append({'euclidean_momentum_squared_L0_squared': u2,
                         'inverse_calibrated_G_over_L0_squared': fitted.out(),
                         'original_forward_G_over_L0_squared': original.out()})

    # Exact continuous isocalibration family: set J-^2=r J+^2, 0<=r<1.
    # Positivity of J0,J1 follows from sqrt(r)<1. Source exchange is discrete.
    family = []
    for rtext in ['0', '0.25', '0.81']:
        r = I(rtext)
        plus2 = budget/(K+r*Kodd)
        minus2 = r*plus2
        curvature = s*(1+plus2*H+minus2*Hodd)
        jp = plus2.sqrt()
        jm = minus2.sqrt()
        j0, j1 = jp+jm, jp-jm
        even_euc, _ = kernels(I(-1), mass, A, args.nmax, pi, 0)
        odd_euc, _ = kernels(I(-1), mass, A, args.nmax, pi, 1)
        response = 1/(curvature+1+plus2*even_euc+minus2*odd_euc)
        checks[f'family_{rtext}_positive_and_light'] = j1.lo > 0 and curvature.hi < mass.square().lo
        family.append({'r_Jminus_squared_over_Jplus_squared': rtext,
                       'J0_L0_power_5_over_2': j0.out(),
                       'J1_L0_power_5_over_2': j1.out(),
                       'mr_squared_L0_squared': curvature.out(),
                       'same_calibration_by_exact_identity': True,
                       'G_minus_one_over_L0_squared': response.out()})
    first = read_interval(family[0]['G_minus_one_over_L0_squared'])
    last = read_interval(family[-1]['G_minus_one_over_L0_squared'])
    checks['holdout_resolves_displayed_unequal_family'] = not overlaps(first, last)

    # ΔU=δ Lambda_B^4 beta^4+O(beta^5), beta=light/sqrt(N), N=A/Z.
    quartic = 24*(Z/A).square()
    checks['barrier_quartic_sensitivity_nonzero'] = quartic.lo > 0
    assert all(checks.values()), checks
    result = {
        'status': 'PASS_CONDITIONAL_SYNTHETIC_INVERSE_AND_UNDERDETERMINATION',
        'model_and_error_scope': reg['uncertainty'],
        'maximum_mode_index': args.nmax,
        'calibration': {'s_L0_squared': s.out(), 'Z': Z.out()},
        'kernels_per_unit_source_squared': {'H_even': H.out(), 'K_even': K.out(),
                                            'H_odd': Hodd.out(), 'K_odd': Kodd.out()},
        'inverse': {'J_squared_L0_power_5': J2.out(), 'mr_squared_L0_squared': mr2.out(),
                    'J_L0_power_5_over_2': J2.sqrt().out(), 'mr_L0': mr2.sqrt().out(),
                    'minimum_allowed_Z_in_mr_less_than_m_class': floor.out()},
        'holdouts': holdouts,
        'continuous_same_calibration_family': family,
        'd_light_quartic_d_LambdaB4L0power4': quartic.out(),
        'checks': checks,
        'checks_count': len(checks),
        'input_sha256': {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                         for p in [registration, frozen, HERE/'radion_messenger.py', Path(__file__)]},
        'nonclaims': ['No experimental calibration', 'No observed vacuum',
                      'No complete-model identifiability', 'No loop uncertainty bound',
                      'Interval overlap is a synthetic consistency test, not independent experimental validation']
    }
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'status': result['status'], 'checks': len(checks),
                      'inverse': result['inverse'], 'quartic': quartic.out()}, indent=2))


if __name__ == '__main__':
    main()
