"""Registered symmetry-restricted Wilson test; writes only a new result.

No KK truncation: physical transfer determinants and exact reflection factors.
Floating vacuum diagnostics are not a global or interval certificate.
"""
from pathlib import Path
import argparse
import copy
import hashlib
import importlib.util
import json
import math
import sys
from datetime import datetime, timezone
from functools import lru_cache

sys.dont_write_bytecode = True
parser = argparse.ArgumentParser()
parser.add_argument('--deps')
args = parser.parse_args()
if args.deps:
    sys.path.insert(0, args.deps)
import numpy as np
import mpmath as mp
from scipy.optimize import minimize_scalar, brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
PREFIX = 'SYMMETRY_RESTRICTED_WILSON_2026-09-09'


def load(name, filename):
    spec = importlib.util.spec_from_file_location(name, HERE/filename)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


protected = [PREFIX+'_REGISTRATION.md', 'GATE761A_SYNTHETIC_VALIDATION_CARD.json',
             'GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json',
             'PHOTON_FERMION_MATCHING_2026-09-08_CHECKS.py',
             'PHOTON_GAUGE_MATCHING_2026-09-08_CHECKS.py',
             'CHARGED_VACUUM_COMPLETION_2026-09-08_CHECKS.py',
             'NEUTRAL_DOMAIN_COMPLETION_2026-09-07_CHECKS.py',
             'LOCAL_PARENT_NEUTRAL_VACUUM_2026-09-09_RESULT.json']
before = {n: sha(HERE/n) for n in protected}
checks = {}


def check(name, condition):
    checks[name] = bool(condition)
    if not condition:
        raise AssertionError(name)


cv = load('sr_charged', 'CHARGED_VACUUM_COMPLETION_2026-09-08_CHECKS.py')
nd = load('sr_neutral', 'NEUTRAL_DOMAIN_COMPLETION_2026-09-07_CHECKS.py')
ferm, gauge, model = cv.ferm, cv.gau, nd.model


def logabs(a):
    return float(np.linalg.slogdet(a)[1])


def config(kappa, lam):
    c = copy.deepcopy(nd.cfg)
    for key, value in c.items():
        if key.startswith('Z_') and isinstance(value, np.ndarray):
            c[key] = kappa*np.eye(value.shape[0], dtype=complex)
    for key in ['M_Psi_L', 'M_Psi_R', 'M_Lm']:
        c[key] = np.zeros((3, 3), complex)
    c['lambda_ell'] = c['lambda_e'] = lam*np.eye(3, dtype=complex)
    z = np.zeros((3, 3), complex)
    c['M_neutral6'] = np.block([[z, c['lambda_e']], [c['lambda_e'].T, z]])
    return c


def reflect(p, kappa, lam):
    k = p*kappa
    ts = np.tanh(p/4)
    alpha = k+(k+ts)/(1+k*ts)
    beta = k+lam*lam/alpha
    return ((k-1)/(k+1))*np.exp(-2*p)*(1-beta)/(1+beta)


def log_factor(p, theta, kappa, lam):
    v = reflect(p, kappa, lam)
    x = math.sin(theta/2)**2
    f = (1-x)*(1-v)**2+x*(1+v)**2
    return np.log(f)-2*np.log1p(-v)


print('Checking full physical charged and neutral reflection formulas.', flush=True)
physical_checks = []
family_errors = []
for kappa in [.1, 1.]:
    for lam in [0., .75, 3.]:
        c = config(kappa, lam)
        original_cfg = nd.cfg
        nd.cfg = c
        try:
            kn, mn = model.core.local_kinetic_base(c), model.core.local_mass(c)
            for p, theta in [(.07, .4), (.7, 1.1), (2.3, 2.5)]:
                scalar = float(log_factor(p, theta, kappa, lam))
                charged = ferm.logdet(p, theta, c)-ferm.logdet(p, 0., c)
                nl = []
                for t in [theta, 0.]:
                    n, d = nd.engine_caps(p, t)
                    nl.append(logabs(model.chartfree(n, d, p*kn, mn)))
                physical_checks.append(dict(kappa=kappa, lam=lam, p=p, theta=theta,
                                            charged_error=charged-3*scalar,
                                            neutral_error=nl[0]-nl[1]-6*scalar))
            mat = ferm.matching(.7, 1.1, c)
            blocks = [mat[np.ix_(range(f, 24, 3), range(f, 24, 3))] for f in range(3)]
            family_errors.append(max(float(np.linalg.norm(a-blocks[0])) for a in blocks))
        finally:
            nd.cfg = original_cfg
check('reflection_formula_matches_three_family_physical_charged',
      max(abs(r['charged_error']) for r in physical_checks) < 2e-10)
check('neutral_actual_Dirac_pair_has_six_scalar_log_factors',
      max(abs(r['neutral_error']) for r in physical_checks) < 2e-10)
check('full_source_matrix_has_three_identical_family_blocks', max(family_errors) < 1e-13)


def gauge_coeff(p):
    # Exact rank-three Schur update after integrating the far endpoint values.
    # This positive solve avoids subtracting high-p log determinants.
    v = np.zeros((14, 3))
    v[7:10] = np.eye(3)/math.sqrt(2)
    v[10:13] = -np.eye(3)/math.sqrt(2)
    diag = np.r_[gauge.arr['density_s']*p*math.tanh(p/4),
                 np.full(7, p*math.tanh(p))]
    base = gauge.B+np.diag(diag)
    d = 4*p*math.exp(-2*p)/(-math.expm1(-4*p))
    z = d*v.T@np.linalg.solve(base, v)
    return float(z[0, 0]), float(z[2, 2])


gauge_formula = []
for p in [.03, .3, 1., 3., 8.]:
    ac, an = gauge_coeff(p)
    for theta in [.37, 1.17, 2.43]:
        y = math.sin(theta)**2
        predicted = 2*math.log1p(ac*y)+math.log1p(an*y)
        actual = logabs(cv.full_ew_boundary(p, theta))-logabs(cv.full_ew_boundary(p, 0.))
        gauge_formula.append(dict(p=p, theta=theta, error=actual-predicted))
check('gauge_sine_squared_characteristic_reduction', max(abs(r['error']) for r in gauge_formula) < 2e-9)

mp.mp.dps = 65
mp_anchors = []
for kappa, lam, p, theta in [(.1, .75, .03, 1.1), (1., 3., 1.3, .7), (.1, 3., 24., 1.)]:
    c = config(kappa, lam)
    pp, tt, kk, ll = map(lambda v: mp.mpf(str(v)), [p, theta, kappa, lam])
    tshort = mp.tanh(pp/4)
    aa = pp*kk+(pp*kk+tshort)/(1+pp*kk*tshort)
    bb = pp*kk+ll*ll/aa
    vv = (pp*kk-1)/(pp*kk+1)*mp.exp(-2*pp)*(1-bb)/(1+bb)
    xx = mp.sin(tt/2)**2
    exact = mp.log((1-xx)*(1-vv)**2+xx*(1+vv)**2)-2*mp.log1p(-vv)
    full = ferm.mp_logdet(pp, tt, c)-ferm.mp_logdet(pp, mp.mpf(0), c)
    mp_anchors.append(dict(kappa=kappa, lam=lam, p=p, theta=theta,
                           scalar_log=mp.nstr(exact, 45), physical_error=float(abs(full-3*exact))))
check('multiprecision_full_graph_reflection_anchors', max(r['physical_error'] for r in mp_anchors) < 1e-35)


def quadrature(panels, order):
    x, w = np.polynomial.legendre.leggauss(order)
    ps, ws = [], []
    for a, b in zip(panels[:-1], panels[1:]):
        ps.extend(a+(x+1)*(b-a)/2)
        ws.extend(w*(b-a)/2)
    ps = np.array(ps)
    return ps, np.array(ws)*ps**3


MATTER_PANELS = [1e-4, .001, .01, .1, .5, 1., 2., 4., 8., 12., 18., 24.]
GAUGE_PANELS = [0., .01, .1, .5, 1., 2., 4., 8., 12., 18.]
LAMBDAS = [0., .1, .25, .5, .75, 1., 1.5, 2., 3., 4.]


class Potential:
    def __init__(self, matter_order, gauge_order):
        self.mo, self.go = matter_order, gauge_order
        self.p, self.w = quadrature(MATTER_PANELS, matter_order)
        gp, gw = quadrature(GAUGE_PANELS, gauge_order)
        self.gw = 3*gw/(16*math.pi**2)
        self.ac, self.an = np.array([gauge_coeff(p) for p in gp]).T
        self.mw = 24*self.w/(4*math.pi**2)

    def matter_x(self, x, kappa, lam):
        v = reflect(self.p, kappa, lam)
        f = (1-x)*(1-v)**2+x*(1+v)**2
        ratio = 4*v/f
        # Log of positive convex sum is stable also at the two endpoints.
        energy = -np.sum(self.mw*(np.log(f)-2*np.log1p(-v)))
        d1 = -np.sum(self.mw*ratio)
        d2 = np.sum(self.mw*ratio**2)
        d3 = -2*np.sum(self.mw*ratio**3)
        d4 = 6*np.sum(self.mw*ratio**4)
        return np.array([energy, d1, d2, d3, d4])

    def gauge_y(self, y):
        c, n = self.ac/(1+self.ac*y), self.an/(1+self.an*y)
        energy = np.sum(self.gw*(2*np.log1p(self.ac*y)+np.log1p(self.an*y)))
        return np.array([energy, np.sum(self.gw*(2*c+n)),
                         -np.sum(self.gw*(2*c*c+n*n)),
                         2*np.sum(self.gw*(2*c**3+n**3)),
                         -6*np.sum(self.gw*(2*c**4+n**4))])

    def energy(self, theta, kappa, lam):
        return float(self.matter_x(math.sin(theta/2)**2, kappa, lam)[0]
                     +self.gauge_y(math.sin(theta)**2)[0])

    def endpoint_x_slopes(self, kappa, lam):
        gy = self.gauge_y(0.)[1]
        return [float(self.matter_x(0., kappa, lam)[1]+4*gy),
                float(self.matter_x(1., kappa, lam)[1]-4*gy)]

    def theta_jets(self, theta, kappa, lam):
        def chain(f, u):
            _, a, b, c, d = f
            u1, u2, u3, u4 = u
            return np.array([f[0], a*u1, b*u1*u1+a*u2,
                             c*u1**3+3*b*u1*u2+a*u3,
                             d*u1**4+6*c*u1*u1*u2+3*b*u2*u2+4*b*u1*u3+a*u4])
        st, ct = math.sin(theta), math.cos(theta)
        s2, c2 = math.sin(2*theta), math.cos(2*theta)
        m = chain(self.matter_x(math.sin(theta/2)**2, kappa, lam), [st/2, ct/2, -st/2, -ct/2])
        g = chain(self.gauge_y(st*st), [s2, 2*c2, -4*s2, -8*c2])
        return m+g


print('Building exact-angle gauge quadratures.', flush=True)
low, high = Potential(32, 32), Potential(64, 48)
# Compare reduced gauge integration with the independent unreduced old integral.
gauge_integrals = []
old0 = cv.integrated(theta=0., order=48)[5]
for theta in [math.pi/4, 1., math.pi/2, math.pi]:
    reduced = float(high.gauge_y(math.sin(theta)**2)[0])
    direct = float(cv.integrated(theta=theta, order=48)[5]-old0)
    gauge_integrals.append(dict(theta=theta, reduced=reduced, direct=direct, error=reduced-direct))
check('reduced_gauge_energy_matches_unreduced_graph_integral', max(abs(r['error']) for r in gauge_integrals) < 2e-9)

rows = []
comparisons = []
angles = np.linspace(0, math.pi, 17)
print('Scanning the frozen two kinetic slices and ten bridge values.', flush=True)
for kappa in [.1, 1.]:
    for lam in LAMBDAS:
        values = [low.energy(float(t), kappa, lam) for t in angles]
        interior = []
        for i in range(1, len(angles)-1):
            if values[i] < values[i-1] and values[i] < values[i+1]:
                opt = minimize_scalar(lambda t: low.energy(float(t), kappa, lam),
                                      bounds=(angles[i-1], angles[i+1]), method='bounded',
                                      options={'xatol': 1e-11})
                opt_hi = minimize_scalar(lambda t: high.energy(float(t), kappa, lam),
                                         bounds=(angles[i-1], angles[i+1]), method='bounded',
                                         options={'xatol': 1e-11})
                t = float(opt_hi.x)
                jets = high.theta_jets(t, kappa, lam)
                interior.append(dict(theta=t, energy=float(opt_hi.fun), success=bool(opt_hi.success),
                                     low_theta=float(opt.x), theta_order_change=t-float(opt.x),
                                     gradient=float(jets[1]), curvature=float(jets[2]),
                                     ratio_f_g3_over_m2=float(jets[3]/jets[2]),
                                     ratio_f2_g4_over_m2=float(jets[4]/jets[2])))
        candidates = [dict(theta=0., energy=0.), dict(theta=math.pi, energy=values[-1])]+interior
        best = min(candidates, key=lambda c: c['energy'])
        row = dict(kappa=kappa, lam=lam, grid_energies=values,
                   theta_one_energy=low.energy(1., kappa, lam),
                   endpoint_x_slopes=low.endpoint_x_slopes(kappa, lam),
                   interior_candidates=interior, lowest_registered_candidate=best)
        rows.append(row)
        for t in sorted(set([0., float(best['theta']), math.pi]+[c['theta'] for c in interior])):
            comparisons.append(dict(kappa=kappa, lam=lam, theta=t,
                                    energy_order_change=high.energy(t,kappa,lam)-low.energy(t,kappa,lam)))
        print(f'kappa={kappa} lambda={lam} best_theta={best["theta"]:.9g} '
              f'energy={best["energy"]:.10g} interiors={len(interior)}', flush=True)

check('registered_energy_quadrature_comparison', max(abs(r['energy_order_change']) for r in comparisons) < 2e-8)
local_transitions = []
for kappa in [.1, 1.]:
    subset = [r for r in rows if r['kappa'] == kappa]
    for endpoint in [0, 1]:
        for a, b in zip(subset[:-1], subset[1:]):
            if a['endpoint_x_slopes'][endpoint]*b['endpoint_x_slopes'][endpoint] < 0:
                root = brentq(lambda lam: high.endpoint_x_slopes(kappa, float(lam))[endpoint],
                              a['lam'], b['lam'], xtol=1e-11)
                other_gap = high.energy(math.pi,kappa,root)
                local_transitions.append(dict(kappa=kappa, endpoint_theta=endpoint*math.pi,
                                              bracket=[a['lam'],b['lam']], lam=float(root),
                                              x_slope=float(high.endpoint_x_slopes(kappa,root)[endpoint]),
                                              energy_pi_minus_zero=other_gap,
                                              global_phase_boundary_certificate=False))

delta, Q = MATTER_PANELS[0], MATTER_PANELS[-1]
matter_ir = 24/(4*math.pi**2)*delta**4*(math.log(2/delta)/2+1/8)
matter_uv = 24/(math.pi**2*(1-math.exp(-4*Q)))*math.exp(-2*Q)*(Q**3/2+3*Q**2/4+3*Q/4+3/8)
for name in protected:
    check('preserved_'+name, sha(HERE/name) == before[name])
out = dict(status='SYMMETRY_RESTRICTED_REGISTERED_GAUSSIAN_DIAGNOSTIC',
           generated_utc=datetime.now(timezone.utc).isoformat(), checks=checks, check_count=len(checks),
           exact_symmetry=dict(boundary_background_real_dimension=30, coefficient_fields_retained=312,
                               charged_family_pole_degeneracy=3, symmetry_alone_fixes_singlets=False),
           normalized_units='L0^4[V1(theta)-V1(0)], b=1; ordinary loop factors included',
           matter_single_family_Dirac_multiplicity=24,
           physical_checks=physical_checks, family_block_errors=family_errors,
           gauge_angular_reduction_checks=gauge_formula, gauge_integral_checks=gauge_integrals,
           multiprecision_anchors=mp_anchors, grid_angles=[float(t) for t in angles],
           parameter_rows=rows, quadrature_comparisons=comparisons,
           local_endpoint_curvature_transitions=local_transitions,
           universal_matter_bounds=dict(IR_below_delta=delta, IR_energy_bound=matter_ir,
                                        UV_above_Q=Q, UV_energy_bound=matter_uv,
                                        finite_band_floating_error_included=False),
           inherited_absolute_gauge_tail_above18=cv.gauge_energy_tail(18.),
           scope=dict(full_graph_towers=True, complete_real_one_loop_angular_inventory_for_selected_action=True,
                      finite_band_interval_certificate=False, global_minimum_certificate=False,
                      full_coupled_quantum_vacuum=False, realistic_flavour_holdout_passes=False,
                      empirical_fit=False, pole_or_scattering_prediction=False),
           inputs_sha256=before, source_sha256=sha(Path(__file__)),
           runtime_versions=dict(numpy=np.__version__,mpmath=mp.__version__))
(HERE/(PREFIX+'_RESULT.json')).write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(check_count=len(checks), transitions=local_transitions,
                     interiors=[dict(kappa=r['kappa'],lam=r['lam'],points=r['interior_candidates'])
                                for r in rows if r['interior_candidates']],
                     matter_IR=matter_ir,matter_UV=matter_uv),indent=2),flush=True)
