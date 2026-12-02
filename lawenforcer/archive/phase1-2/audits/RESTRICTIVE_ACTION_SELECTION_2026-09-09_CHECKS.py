"""Registered first restriction test; writes only this new result.

Run with --deps PATH when scientific packages live outside the interpreter.
This computes a retained angular diagnostic, not a full quantum vacuum.
"""
from pathlib import Path
import argparse
import hashlib
import importlib.util
import json
import math
import sys
from datetime import datetime, timezone

sys.dont_write_bytecode = True
parser = argparse.ArgumentParser()
parser.add_argument('--deps')
args = parser.parse_args()
if args.deps:
    sys.path.insert(0, args.deps)
import numpy as np
import sympy as sp
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
PREFIX = 'RESTRICTIVE_ACTION_SELECTION_2026-09-09'


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, HERE / file)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


protected = [
    'GATE761A_SYNTHETIC_VALIDATION_CARD.json',
    'GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json',
    'CHARGED_VACUUM_COMPLETION_2026-09-08_CHECKS.py',
    'CHARGED_VACUUM_COMPLETION_2026-09-08_RESULT.json',
    'FLAVOUR_ORIENTATION_SELECTION_2026-09-09_CHECKS.py',
    'FLAVOUR_ORIENTATION_SELECTION_2026-09-09_RESULT.json',
    PREFIX + '_REGISTRATION.md',
]
before = {n: sha(HERE / n) for n in protected}
checks = {}


def check(name, condition):
    checks[name] = bool(condition)
    if not condition:
        raise AssertionError(name)


# Symbolic identities, distinct from numerical model diagnostics.
r, s, fx, fz, wt = sp.symbols('r s Fx Fz Wt', real=True)
vr = fx*sp.sin(2*r)+wt*sp.sin(2*(r+s))
vs = fz*sp.sin(2*s)+wt*sp.sin(2*(r+s))
check('symbolic_arbitrary_W_torque_elimination',
      sp.simplify(vr-vs-(fx*sp.sin(2*r)-fz*sp.sin(2*s))) == 0)
e, a, b, A, B = sp.symbols('epsilon a b A B', real=True)
deformation = e*(a*b-A*B)**2
at = {a: A, b: B}
check('symbolic_deformation_value_and_gradient_zero',
      deformation.subs(at) == 0 and all(sp.diff(deformation, z).subs(at) == 0 for z in [a, b]))
v = sp.Matrix([B, A])
check('symbolic_deformation_rank_one_hessian',
      sp.simplify(sp.hessian(deformation, [a, b]).subs(at)-2*e*v*v.T) == sp.zeros(2))

orientation = load('restriction_orientation', 'FLAVOUR_ORIENTATION_SELECTION_2026-09-09_CHECKS.py')
saved = json.loads((HERE/'FLAVOUR_ORIENTATION_SELECTION_2026-09-09_RESULT.json').read_text())
pot = orientation.Potential(48)
torque = []
for point in saved['allowed_linear_tilt_diagnostics']:
    x, z = point['x'], point['z']
    rr, ss = math.asin(math.sqrt(x)), math.asin(math.sqrt(z))
    grad = pot.evaluate(x, z)[1]
    left, right = grad[0]*math.sin(2*rr), grad[1]*math.sin(2*ss)
    torque.append({'tilt_in_gamma_units': point['tilt_in_gamma_units'],
                   'relative_residual': abs(left-right)/max(abs(left), abs(right)),
                   'x': x, 'z': z})
check('actual_graph_torque_across_five_allowed_tilts', max(x['relative_residual'] for x in torque) < 1e-6)

# A synthetic canonical SPD block checks the general resolvent identity;
# it is not the uncomputed full 312-scalar Hessian.
rng = np.random.default_rng(20260909)
T = rng.normal(size=(18, 18))
H = T.T@T+np.eye(18)
vv = rng.normal(size=18)
q, eps = .7, .3
D = np.linalg.inv(q*np.eye(18)+H)
De = np.linalg.inv(q*np.eye(18)+H+2*eps*np.outer(vv, vv))
chi, chie = float(vv@D@vv), float(vv@De@vv)
check('rank_one_response_identity_numeric_transcription', abs(chie-chi/(1+2*eps*chi)) < 1e-12)
check('positive_deformation_strictly_changes_source_response', 0 < chie < chi)

cv = load('restriction_charged_vacuum', 'CHARGED_VACUUM_COMPLETION_2026-09-08_CHECKS.py')


def total(values):
    return float(values[0]+3*values[1]+3*values[2]+values[5])


def energy(theta, order=24, cutoff=18.):
    values = cv.integrated(theta=float(theta), order=order, cutoff=cutoff)
    return {'theta': float(theta), 'order': order, 'cutoff': cutoff,
            'sectors': cv.record(values), 'total': total(values)}


print('Algebra and torque controls complete. Starting registered 17-angle scan.', flush=True)
grid = []
for theta in np.linspace(0, math.pi, 17):
    row = energy(theta)
    grid.append(row)
    print(f'theta={theta:.8f} V_relative={row["total"]:.12g}', flush=True)

local = []
for i in range(1, len(grid)-1):
    if grid[i]['total'] < grid[i-1]['total'] and grid[i]['total'] < grid[i+1]['total']:
        opt = minimize_scalar(lambda t: energy(t)['total'],
                              bounds=(grid[i-1]['theta'], grid[i+1]['theta']),
                              method='bounded', options={'xatol': 1e-8})
        local.append({'theta': float(opt.x), 'total': float(opt.fun),
                      'optimizer_success': bool(opt.success)})
candidates = [dict(theta=grid[0]['theta'], total=grid[0]['total']),
              dict(theta=grid[-1]['theta'], total=grid[-1]['total'])]+local
best = min(candidates, key=lambda x: x['total'])

print('Checking quadrature, cutoff and prior fixture.', flush=True)
comparison = []
angles = sorted(set([0., math.pi/4, math.pi/2, 3*math.pi/4, math.pi, best['theta']]))
for theta in angles:
    low = energy(theta, 24, 18)
    high = energy(theta, 48, 18)
    outer = energy(theta, 48, 22)
    comparison.append({'theta': theta, 'total_order48': high['total'],
                       'order24_to48': high['total']-low['total'],
                       'cutoff18_to22': outer['total']-high['total']})
check('registered_energy_order_diagnostics', max(abs(x['order24_to48']) for x in comparison) < 2e-7)
check('registered_energy_cutoff_diagnostics', max(abs(x['cutoff18_to22']) for x in comparison) < 2e-7)
prior = json.loads((HERE/'CHARGED_VACUUM_COMPLETION_2026-09-08_RESULT.json').read_text())
old_expected = prior['quadrature']['48']
one = energy(1., 48, 18)
check('unchanged_theta_one_sector_anchor', max(abs(one['sectors'][k]-old_expected[k]) for k in old_expected) < 2e-9)
symmetry = []
for theta in [.37, 1.17, 2.41]:
    base = cv.ratio(.3, theta=theta)
    reflected = cv.ratio(.3, theta=-theta)
    periodic = cv.ratio(.3, theta=theta+2*math.pi)
    symmetry.append({'theta': theta, 'reflection_max': float(np.max(abs(base-reflected))),
                     'period_max': float(np.max(abs(base-periodic)))})
check('reflection_and_period_transcription', max(max(p['reflection_max'], p['period_max']) for p in symmetry) < 1e-9)

# Curvature is a finite-difference diagnostic, not a pole or interval result.
curvatures = []
for step in [.01, .005, .0025]:
    center = best['theta']
    minus, mid, plus = [energy(t, 48, 18)['total'] for t in [center-step, center, center+step]]
    curvatures.append({'step': step, 'curvature': (plus-2*mid+minus)/step**2})
vzero = comparison[0]['total_order48']
requirements = [{'theta': row['theta'], 'retained_energy_above_theta_zero': row['total']-grid[0]['total']} for row in grid]
for name in protected:
    check('preserved_'+name, sha(HERE/name) == before[name])
out = {
    'status': 'RETAINED_ANGULAR_DIAGNOSTIC_ONLY__FULL_VACUUM_OPEN',
    'generated_utc': datetime.now(timezone.utc).isoformat(),
    'checks': checks, 'check_count': len(checks),
    'primitive_restriction': 'No independently supplied Wilson transport potential; all other frozen inputs retained.',
    'algebra': {'torque_comparison': torque,
                'response_identity_witness': {'chi0': chi, 'chi_epsilon': chie, 'epsilon': eps,
                    'synthetic_SPD_transcription_only': True}},
    'grid': grid, 'interior_grid_bracket_minimizations': local,
    'best_registered_candidate': best, 'curvature_diagnostics': curvatures,
    'convergence_diagnostics': comparison, 'symmetry_transcription': symmetry,
    'theta_one': one,
    'missing_sector_energy_requirements_relative_zero': requirements,
    'analytic_gauge_energy_tail_above18': cv.gauge_energy_tail(18.),
    'scope': {'full_charged_graph_towers': True, 'all_minimal_real_EW_modes': True,
              'neutral_Real_fermions_included': False, 'full_coupled_quantum_vacuum': False,
              'uniform_global_minimum_certificate': False, 'interval_arithmetic': False,
              'new_observed_relation': False, 'empirical_fit': False,
              'mass_or_scattering_prediction': False},
    'inputs_sha256': before, 'source_sha256': sha(Path(__file__)),
    'runtime_versions': {'numpy': np.__version__, 'sympy': sp.__version__},
}
(HERE/(PREFIX+'_RESULT.json')).write_text(json.dumps(out, indent=2)+'\n', encoding='utf-8')
print(json.dumps({'status': out['status'], 'checks': len(checks), 'best': best,
                  'curvatures': curvatures, 'convergence': comparison}, indent=2), flush=True)
