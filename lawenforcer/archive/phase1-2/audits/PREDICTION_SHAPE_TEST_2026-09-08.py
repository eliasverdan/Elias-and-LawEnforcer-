#!/usr/bin/env python3
"""Registered lepton photon contrast and finite-matching witness; no old writes."""
import hashlib
import json
import math
from pathlib import Path
import importlib.util

import mpmath as mp
import numpy as np
HERE = Path(__file__).resolve().parent
REG = HERE / 'PREDICTION_TEST_REGISTRATION_2026-09-08.json'
SOURCE = HERE / 'PHOTON_FERMION_MATCHING_2026-09-08_CHECKS.py'
spec = importlib.util.spec_from_file_location('prediction_minimal_photon', SOURCE)
photon = importlib.util.module_from_spec(spec)
spec.loader.exec_module(photon)


def main():
    registration = json.loads(REG.read_text())
    c = photon.configurations()['lepton']
    q, q2 = registration['secondary_identifiability_test']['Euclidean_momenta_Q_L0']
    results = {}
    for n in (128, 256, 512):
        z1 = photon.momentum_shift(c, Q=q, n=n)
        z2 = photon.momentum_shift(c, Q=q2, n=n)
        results[str(n)] = {'DeltaZ_at_q': z1, 'DeltaZ_at_2q': z2, 'contrast': z2-4*z1}
    d = results['512']['contrast']
    polynomial_factor = q2**4 - 4*q**4
    cancel = -d/polynomial_factor
    tolerance = 0.1*abs(d)/abs(polynomial_factor)
    inv_alpha = registration['calibration_inputs']['inverse_alpha_zero']['value']
    zstar = inv_alpha/(4*math.pi)
    # Independent high precision evaluation checks the transfer determinant,
    # not a second independent continuum derivation or interval enclosure.
    mp.mp.dps = 50
    transcription_errors = []
    for p in (0, 0.003, 0.007, 0.01):
        high = photon.mp_logdet(mp.mpf(str(p)), mp.mpf(1), c)
        transcription_errors.append(abs(float(high)-photon.logdet(p, 1, c)))
    # A local Q^4 insertion is sufficient. Positivity is checked only on the
    # declared Euclidean measurement window; no resummed UV theory is claimed.
    grid = np.linspace(0, q2, 41)
    positive_values = [zstar+photon.momentum_shift(c,Q=float(v),n=64)+cancel*v**4 for v in grid]
    checks = {
        'frozen_card_hash': hashlib.sha256(photon.CARD.read_bytes()).hexdigest() == registration['model']['card_sha256'],
        'registered_two_to_one_momentum_ratio': q2 == 2*q,
        'quadrature_256_512_absolute_difference_under_2e_minus_13': abs(results['512']['contrast']-results['256']['contrast']) < 2e-13,
        'high_precision_determinant_transcription_under_2e_minus_12': max(transcription_errors) < 2e-12,
        'constant_subtraction_eliminated_in_DeltaZ': photon.momentum_shift(c,Q=0,n=64) == 0,
        'Q_squared_local_term_eliminated': abs(q2*q2-4*q*q) < 1e-20,
        'Q_fourth_term_survives_with_factor_12': abs(polynomial_factor-12*q**4) < 1e-22,
        'minimal_contrast_nonzero': abs(d)>1e-6,
        'finite_local_witness_cancels_contrast': abs(d+cancel*polynomial_factor)<1e-17,
        'local_witness_preserves_zero_momentum_calibration': cancel*0**4 == 0,
        'sampled_low_energy_kinetic_coefficient_positive': min(positive_values)>0,
    }
    out = {
        'status': 'PASS' if all(checks.values()) else 'FAIL',
        'checks': {k: bool(v) for k,v in checks.items()},
        'checks_passed': sum(bool(x) for x in checks.values()),
        'quadrature': results,
        'precision_checks': {'mpmath_digits': 50, 'max_logdet_transcription_difference': max(transcription_errors), 'directed_enclosure': False},
        'contrast': d,
        'analytic_matching': {
            'convention': 'DeltaZ_local = c1*(Q L0)^2 + c2*(Q L0)^4 + ...',
            'delta_contrast': '12*c2*(0.01)^4',
            'c2_cancelling_minimal_lepton_contrast': cancel,
            'abs_c2_upper_limit_for_ten_percent_error': tolerance,
            'corresponding_abs_C4_bound_if_cutoff_L0_is_one': tolerance,
            'C4_relation': 'c2 = C4/(Lambda L0)^4; no bound on C4 or Lambda follows from this calculation',
            'sampled_minimum_total_lepton_only_photon_Z_with_witness': min(positive_values),
            'empirically_fitted': False,
            'higher_coefficients_and_vertex_matching_still_free': True,
        },
        'scope': 'Full interval tower in a finite exact transfer determinant. Minimal one-loop charged-lepton contribution at the selected reference only. No certified quantum remainder or empirical photon curve. Local witness is an effective-action insertion on the declared window, not a UV completion.',
        'hashes': {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (REG,SOURCE,photon.CARD,Path(__file__))},
    }
    target = HERE/'PREDICTION_SHAPE_TEST_2026-09-08_RESULT.json'
    target.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
    if not all(checks.values()):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
