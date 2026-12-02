"""Registered local-parent one-loop angular diagnostic; historical files read-only.

Finite-band quadrature and differences are diagnostics, not interval certificates.
The accompanying action note supplies the Gaussian-inventory argument.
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
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
PREFIX = 'LOCAL_PARENT_NEUTRAL_VACUUM_2026-09-09'


def load(name, filename):
    spec = importlib.util.spec_from_file_location(name, HERE / filename)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


protected = [
    'GATE761A_SYNTHETIC_VALIDATION_CARD.json',
    'GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json',
    'NEUTRAL_DOMAIN_COMPLETION_2026-09-07_CHECKS.py',
    'NEUTRAL_DOMAIN_COMPLETION_2026-09-07_CHECKS.json',
    'LARGE_W_ACTUAL_LIMIT_2026-09-07.py',
    'CONTINUOUS_DETERMINANT_PROOF_2026-09-07.md',
    'CHARGED_VACUUM_COMPLETION_2026-09-08_CHECKS.py',
    'CHARGED_VACUUM_COMPLETION_2026-09-08_RESULT.json',
    'RESTRICTIVE_ACTION_SELECTION_2026-09-09_RESULT.json',
    PREFIX + '_REGISTRATION.md',
]
before = {name: sha(HERE / name) for name in protected}
checks = {}


def check(name, condition):
    checks[name] = bool(condition)
    if not condition:
        raise AssertionError(name)


nd = load('local_neutral_domain', 'NEUTRAL_DOMAIN_COMPLETION_2026-09-07_CHECKS.py')
cv = load('local_charged_vacuum', 'CHARGED_VACUUM_COMPLETION_2026-09-08_CHECKS.py')
model, cfg = nd.model, nd.cfg
ferm = cv.ferm


def logabs(mat):
    return float(np.linalg.slogdet(mat)[1])


@lru_cache(maxsize=24000)
def neutral_logdet(p, theta):
    n, d = nd.engine_caps(p, theta)
    return logabs(model.chartfree(n, d, p*model.k0, model.m0))


def rn(p, theta):
    return neutral_logdet(float(p), float(theta))-neutral_logdet(float(p), 0.)


def physical_logdet(p, theta):
    z = 1j*p
    _, d, _ = nd.physical_cap(z, theta)
    # Real momentum: the normalized conjugate cap equals the same cap.
    return 2*logabs(d)+logabs(nd.sheet_f(z, theta))


def mp_physical_logdet(p, theta):
    """60-digit physical-cap witness, independent of X24 assembly.

    Card arrays are transcribed via decimal repr; this is not exact interval data.
    Long rotation uses multiprecision trig, not rounded binary64 trig.
    """
    mm, block = ferm.mp_matrix, ferm.mp_block

    def diag(*parts):
        out = mp.zeros(sum(x.rows for x in parts))
        start = 0
        for x in parts:
            out[start:start+x.rows, start:start+x.cols] = x
            start += x.rows
        return out

    ws, ds = [], []
    for e in nd.edge_data(0):
        t = ferm.mp_transfer(p, mm(e['m']), mp.mpf(str(e['ell'])))
        pj, pf = mm(e['pj']), mm(e['pf'])
        if e['long']:
            a, b, c, d = t[:3, :3], t[:3, 3:], t[3:, :3], t[3:, 3:]
            zero = mp.zeros(3)
            t = block([[a, zero, b, zero], [zero, a, zero, b],
                       [c, zero, d, zero], [zero, c, zero, d]])
            co, si = mp.cos(theta/2), mp.sin(theta/2)
            rot = block([[co*mp.eye(3), si*mp.eye(3)],
                         [-si*mp.eye(3), co*mp.eye(3)]])
            pf = pf*diag(rot, rot)
        pol = pf*t*pj.H
        k = mm(e['k'])
        n = k.rows
        nn = pol[n:, :n]-1j*p*k*pol[:n, :n]
        dd = pol[n:, n:]-1j*p*k*pol[:n, n:]
        x = mm(nd.endpoint_rephase(e['chij']))
        ws.append(-x*(dd**-1)*nn*x.H)
        ds.append(dd)
    w = diag(*ws)
    s2 = mm(model.s2)
    fs = mm(nd.Bs)+s2*diag(w, w.T)*s2-1j*p*mm(nd.K)
    return 2*sum(mp.log(abs(mp.det(d))) for d in ds)+mp.log(abs(mp.det(fs)))


print('Checking neutral full characteristic and Dirac normalization.', flush=True)
transcription = []
for p, theta in [(.1, .7), (1., 1.), (3., 2.)]:
    actual = model.relative('neutral', 1., p, theta)
    direct = rn(p, theta)
    phys = physical_logdet(p, theta)-physical_logdet(p, 0.)
    transcription.append(dict(p=p, theta=theta, RN=direct,
                              actual_error=direct-actual, physical_error=direct-phys))
check('neutral_matches_v2_ActualLimit_s1', max(abs(x['actual_error']) for x in transcription) < 1e-10)
check('neutral_matches_physical_full_cap_magnitude', max(abs(x['physical_error']) for x in transcription) < 1e-10)

complex_characteristics = []
for p, theta in [(.6+.2j, .7), (1.1-.23j, 1.17)]:
    z = 1j*p
    n, d = nd.engine_caps(p, theta)
    xc = model.chartfree(n, d, p*model.k0, model.m0)
    dp = nd.physical_cap(z, theta)[1]
    dc = nd.physical_cap(z.conjugate(), theta)[1].conj()
    ratio = np.linalg.det(xc)/(np.linalg.det(dp)*np.linalg.det(dc)*np.linalg.det(nd.sheet_f(z, theta)))
    complex_characteristics.append(dict(p=[p.real, p.imag], theta=theta,
                                        ratio=[float(ratio.real), float(ratio.imag)]))
check('complex_spectral_characteristic_with_both_caps',
      max(abs(complex(*x['ratio'])-1) for x in complex_characteristics) < 1e-9)

dcfg = copy.deepcopy(cfg)
dcfg['Z_neutral6'] = nd.bd(cfg['Z_junction_high_e'].T, cfg['Z_junction_long_e'])
zero = np.zeros((3, 3), complex)
dcfg['M_neutral6'] = np.block([[zero, cfg['lambda_e']], [cfg['lambda_e'].T, zero]])
dk, dm = model.core.local_kinetic_base(dcfg), model.core.local_mass(dcfg)
dirac = []
for p, theta in [(.1, .7), (1., 1.), (3., 2.)]:
    logs = []
    for t in [theta, 0.]:
        n, d = nd.engine_caps(p, t)
        logs.append(logabs(model.chartfree(n, d, p*dk, dm)))
    doubled_charged = 2*(ferm.logdet(p, theta, cfg)-ferm.logdet(p, 0., cfg))
    dirac.append(dict(p=p, theta=theta, RN_Dirac=logs[0]-logs[1],
                      twice_Re=doubled_charged, error=logs[0]-logs[1]-doubled_charged))
check('two_Majorana_modes_equal_one_Dirac_vacuum', max(abs(x['error']) for x in dirac) < 1e-10)

mp.mp.dps = 60
mp_anchors = []
for p in [.001, .1, 1., 8., 18., 24.]:
    pp, tt = mp.mpf(str(p)), mp.mpf('1')
    val = mp_physical_logdet(pp, tt)-mp_physical_logdet(pp, mp.mpf('0'))
    mp_anchors.append(dict(p=p, theta=1., RN_60_digits=mp.nstr(val, 50),
                           RN_binary64=rn(p, 1.), absolute_error=abs(rn(p, 1.)-float(val))))
check('physical_multiprecision_momentum_anchors', max(x['absolute_error'] for x in mp_anchors) < 2e-11)

PANELS = [1e-4, 1e-3, .01, .1, .5, 1., 2., 4., 8., 12., 18., 24.]


@lru_cache(maxsize=200)
def neutral_energy(theta, order=32):
    if theta == 0.:
        return 0.
    x, w = np.polynomial.legendre.leggauss(order)
    terms = []
    for a, b in zip(PANELS[:-1], PANELS[1:]):
        for pp, ww in zip(a+(x+1)*(b-a)/2, w*(b-a)/2):
            terms.append(float(ww*pp**3*rn(pp, theta)))
    return -math.fsum(terms)/(8*math.pi**2)


def charged_total(values):
    return float(values[0]+3*values[1]+3*values[2]+values[5])


@lru_cache(maxsize=100)
def charged_energy(theta, order=48):
    return charged_total(cv.integrated(theta=theta, order=order, cutoff=18.))


def fresh_total(theta, order=48):
    return charged_energy(theta, order)-charged_energy(0., order)+neutral_energy(theta, order)


previous = json.loads((HERE/'RESTRICTIVE_ACTION_SELECTION_2026-09-09_RESULT.json').read_text())
grid = []
print('Computing registered full 17-angle energy table.', flush=True)
for old in previous['grid']:
    theta = old['theta']
    n = neutral_energy(theta, 32)
    c = old['total']-previous['grid'][0]['total']
    row = dict(theta=theta, charged_plus_gauge=c, neutral_Real=n, total=c+n)
    grid.append(row)
    print(f'theta={theta:.8f} neutral={n:.12g} total_above_zero={c+n:.12g}', flush=True)

interior = []
for i in range(1, len(grid)-1):
    if grid[i]['total'] < grid[i-1]['total'] and grid[i]['total'] < grid[i+1]['total']:
        opt = minimize_scalar(fresh_total, bounds=(grid[i-1]['theta'], grid[i+1]['theta']),
                              method='bounded', options={'xatol': 1e-8})
        interior.append(dict(theta=float(opt.x), total=float(opt.fun), success=bool(opt.success)))
best = min([grid[0], grid[-1]]+interior, key=lambda row: row['total'])

print('Checking fresh quadrature anchors and curvature diagnostics.', flush=True)
comparison = []
for theta in sorted(set([0., math.pi/4, 1., math.pi/2, 3*math.pi/4, math.pi]+[r['theta'] for r in interior])):
    n32, n64 = neutral_energy(theta, 32), neutral_energy(theta, 64)
    c48 = charged_energy(theta, 48)-charged_energy(0., 48)
    c24 = charged_energy(theta, 24)-charged_energy(0., 24)
    comparison.append(dict(theta=theta, neutral_order32=n32, neutral_order64=n64,
                            neutral_order_change=n64-n32, charged_gauge_order48=c48,
                            charged_gauge_order_change=c48-c24, full_fresh=c48+n64))
check('neutral_segmented_quadrature_diagnostic', max(abs(x['neutral_order_change']) for x in comparison) < 2e-8)
check('charged_gauge_fresh_order_diagnostic', max(abs(x['charged_gauge_order_change']) for x in comparison) < 2e-8)
theta_one = next(row for row in comparison if row['theta'] == 1.)
check('unchanged_retained_theta_one_fixture',
      abs(charged_energy(1.)-previous['theta_one']['total']) < 2e-9)

curvatures = []
for h in [.01, .005, .0025]:
    nm, np_ = neutral_energy(-h, 64), neutral_energy(h, 64)
    c = (charged_energy(-h)-2*charged_energy(0.)+charged_energy(h))/h**2
    n = (nm+np_)/h**2
    curvatures.append(dict(step=h, charged_gauge=c, neutral=n, full=c+n,
                            neutral_energy_reflection_error=abs(nm-np_)))

delta, Q = PANELS[0], PANELS[-1]
ir_bound = delta**4/(8*math.pi**2)*(303/4+27*math.log(1/delta))
uv_bound = 2240/(8*math.pi**2)*math.exp(-2*Q)*(Q**3/2+3*Q**2/4+3*Q/4+3/8)
for name in protected:
    check('preserved_'+name, sha(HERE/name) == before[name])

out = dict(
    status='LOCAL_MATCHED_ACTION_COMPLETE_REAL_ONE_LOOP_ANGULAR_DIAGNOSTIC__ENDPOINT_LOWEST_SAMPLE',
    generated_utc=datetime.now(timezone.utc).isoformat(), checks=checks, check_count=len(checks),
    normalization='L0^4 Delta V1(theta), reference theta=0; b=1; coefficient of formal hbar, evaluated at hbar=1; numerical loop denominators included',
    neutral_weight='-1/(8*pi^2) integral p^3 RN dp; no extra Majorana/spin factor',
    matrix_transcription=transcription, complex_characteristics=complex_characteristics,
    dirac_pairing_anchor=dirac, multiprecision_anchors=mp_anchors,
    integration=dict(neutral_panels=PANELS, grid_neutral_order=32, grid_charged_gauge_order=24,
                     charged_gauge_cutoff=18., neutral_IR_bound=ir_bound, neutral_UV_bound=uv_bound,
                     inherited_gauge_tail_above18=cv.gauge_energy_tail(18.),
                     finite_band_interval_certificate=False),
    grid=grid, interior_grid_bracket_minimizations=interior, lowest_registered_candidate=best,
    sampled_total_strictly_increasing=all(b['total']>a['total'] for a,b in zip(grid[:-1],grid[1:])),
    convergence_diagnostics=comparison, theta_one=theta_one, curvature_diagnostics=curvatures,
    scope=dict(explicit_support_local_matter_parent=True, matched_reduced_radion_inputs=True,
               unrestricted_five_dimensional_gravity_parent=False,
               complete_real_one_loop_angular_inventory=True, full_graph_towers=True,
               neutral_Real_fermions_included=True, full_coupled_quantum_vacuum=False,
               certified_global_minimum=False, empirical_fit=False,
               new_observed_relation=False, pole_or_scattering_prediction=False),
    inputs_sha256=before, source_sha256=sha(Path(__file__)),
    runtime_versions=dict(numpy=np.__version__, mpmath=mp.__version__))
outpath = HERE/(PREFIX+'_RESULT.json')
outpath.write_text(json.dumps(out, indent=2)+'\n', encoding='utf-8')
print(json.dumps(dict(checks=len(checks), lowest=best, theta_one=theta_one,
                       curvatures=curvatures, neutral_IR=ir_bound, neutral_UV=uv_bound), indent=2), flush=True)
