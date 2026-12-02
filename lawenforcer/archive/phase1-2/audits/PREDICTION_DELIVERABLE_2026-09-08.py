#!/usr/bin/env python3
"""Reproduce the registered threshold test and its paper figure/numbers.

python audits/PREDICTION_DELIVERABLE_2026-09-08.py --recompute
Optional --build-pdf invokes the repository's cached Tectonic compiler.
Historical input and result files are read only.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
REG = HERE/'PREDICTION_TEST_REGISTRATION_2026-09-08.json'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--recompute', action='store_true')
    ap.add_argument('--build-pdf', action='store_true')
    args = ap.parse_args()
    script_names = ['PREDICTION_PHOTON_OBSERVABLE_2026-09-08_CHECKS.py',
                    'PREDICTION_CALIBRATION_WINDOW_2026-09-08_CHECKS.py',
                    'PREDICTION_SHAPE_TEST_2026-09-08.py']
    certificate_scripts = ['PREDICTION_INVERSE_MOMENT_CERTIFICATE_2026-09-08.py',
                           'PREDICTION_ROOT_CERTIFICATE_2026-09-08.py',
                           'PREDICTION_FINAL_REVIEW_2026-09-08_CHECKS.py']
    if args.recompute:
        for name in script_names + certificate_scripts:
            result = subprocess.run([sys.executable, str(HERE/name)], cwd=ROOT,
                                    capture_output=True, text=True)
            if result.returncode:
                raise RuntimeError(name+'\n'+result.stdout+'\n'+result.stderr)
            print('Completed '+name)
    reg = json.loads(REG.read_text())
    filenames = ['PREDICTION_PHOTON_OBSERVABLE_2026-09-08_RESULT.json',
                 'PREDICTION_CALIBRATION_WINDOW_2026-09-08_RESULT.json',
                 'PREDICTION_SHAPE_TEST_2026-09-08_RESULT.json']
    spectral, cal, shape = [json.loads((HERE/n).read_text()) for n in filenames]
    certificate_files = ['PREDICTION_INVERSE_MOMENT_CERTIFICATE_2026-09-08_RESULT.json',
                         'PREDICTION_ROOT_CERTIFICATE_2026-09-08_RESULT.json']
    moment, roots = [json.loads((HERE/n).read_text()) for n in certificate_files]
    review_file = 'PREDICTION_FINAL_REVIEW_2026-09-08_RESULT.json'
    review = json.loads((HERE/review_file).read_text())
    assert all(review['checks'].values())
    assert all(v for result in (spectral,cal,shape) for v in result['checks'].values())
    assert all(v for result in (moment,roots) for v in result['checks'].values())
    assert roots['independent_moment_result_sha256'] == hashlib.sha256((HERE/certificate_files[0]).read_bytes()).hexdigest()
    masses = list(map(float, cal['multiprecision_first_three_poles']))
    ratio = masses[1]/masses[0]
    observed = reg['primary_unfitted_test']['comparison_muon_electron_ratio']
    me = reg['calibration_inputs']['electron_mass_MeV']
    scale = me['value']/masses[0]
    eps = (observed['value']-ratio)/(observed['value']+ratio)
    ratio_intervals = {str(e): [ratio*(1-e)/(1+e), ratio*(1+e)/(1-e)] for e in (0.01,0.1,0.5,0.9)}
    assert ratio_intervals['0.9'][1] < observed['value']-5*observed['standard_uncertainty']
    assert max(abs(a['root']-b) for a,b in zip(spectral['low_mass_roots'],masses)) < 1e-12
    out = {
        'status': 'PASS_SCOPED_PREDICTION_TEST',
        'selected_mass_roots_L0_units': masses,
        'selected_second_first_ratio': ratio,
        'empirical_muon_electron_holdout': observed,
        'candidate_inverse_L0_MeV': scale,
        'candidate_second_mass_MeV': masses[1]*scale,
        'candidate_second_mass_input_standard_uncertainty_MeV': ratio*me['standard_uncertainty'],
        'minimum_uniform_fractional_pole_correction': eps,
        'certified_second_first_interval': roots['certified_second_over_first'],
        'certified_minimum_correction_interval_at_empirical_central_ratio': roots['uniform_mass_correction_minimum_for_registered_empirical_central_ratio'],
        'spectrum_order_certified': True,
        'interval_certificate_control_count': len(moment['checks'])+len(roots['checks']),
        'independent_review_control_count': len(review['checks']),
        'correction_envelopes_are_assumptions_not_calculated_errors': ratio_intervals,
        'photon_shape_contrast': shape['contrast'],
        'photon_shape_local_matching': shape['analytic_matching'],
        'numerical_check_count': sum(len(x['checks']) for x in (spectral,cal,shape)),
        'quantum_error_bound_constructed': False,
        'physical_vacuum_calibrated': False,
        'full_programme_excluded': False,
        'sources': [reg['calibration_inputs']['source']],
        'input_sha256': {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in [REG]+[HERE/n for n in filenames+certificate_files+[review_file]+script_names+certificate_scripts]},
    }
    (HERE/'PREDICTION_DELIVERABLE_2026-09-08_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
    # Standard scientific plotting: explicitly a theoretical curve, not data.
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
    x = np.linspace(1.8,4.4,1200)
    rr = np.array(masses)/masses[0]
    def one(r):
        above=x>2*r
        y=np.zeros_like(x)
        y[above]=np.sqrt(1-(2*r/x[above])**2)*(1+2*(r/x[above])**2)
        return y
    fig,ax=plt.subplots(figsize=(6.8,2.65),layout='constrained')
    ax.plot(x,sum(one(r) for r in rr),color='#17657b',lw=2.1,label='Selected Card: three computed light channels')
    ax.plot(x,one(1),color='#be763e',ls='--',lw=1.7,label='One unit-charge Dirac channel alone')
    for i,r in enumerate(rr):
        ax.axvline(2*r,color='#a9b1b8',lw=.8,ls=':')
        ax.text(2*r+.025,2.84,'$2m_'+str(i+1)+'$',fontsize=9,color='#49545b')
    ax.set(xlabel=r'Pair energy $\sqrt{s}/m_1$',ylabel=r'$R_\ell=12\pi^2\rho_\ell$',xlim=(1.8,4.4),ylim=(0,3))
    ax.legend(loc='upper left',fontsize=8,frameon=False,bbox_to_anchor=(0,0.88))
    figpath=ROOT/'paper/figures/metric_bundle_threshold_test.png'
    figpath.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(figpath,dpi=220)
    plt.close(fig)
    macros = {
        'FirstPole': f'{masses[0]:.12f}', 'SecondPole': f'{masses[1]:.12f}',
        'ThirdPole': f'{masses[2]:.12f}', 'PoleRatio': f'{ratio:.9f}',
        'SecondMass': f'{masses[1]*scale:.9f}', 'InverseLength': f'{scale:.7f}',
        'RepairPercent': f'{100*eps:.5f}', 'ShapeContrast': f'{shape["contrast"]:.14f}',
        'CancelCoefficient': f'{shape["analytic_matching"]["c2_cancelling_minimal_lepton_contrast"]:.5f}',
        'TenPercentCoefficient': f'{shape["analytic_matching"]["abs_c2_upper_limit_for_ten_percent_error"]:.5f}',
        'DiagnosticCount': str(out['numerical_check_count']),
    }
    (ROOT/'paper/metric_bundle_threshold_test_numbers.tex').write_text('\n'.join('\\newcommand{\\'+k+'}{'+v+'}' for k,v in macros.items())+'\n')
    if args.build_pdf:
        subprocess.run([str(ROOT/'paper/tectonic.exe'),'--only-cached','--keep-logs','metric_bundle_threshold_test.tex'],cwd=ROOT/'paper',check=True)
        target=ROOT/'output/pdf/metric_bundle_threshold_test.pdf'
        target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(ROOT/'paper/metric_bundle_threshold_test.pdf',target)
    print(json.dumps({k:out[k] for k in ('status','selected_second_first_ratio','candidate_second_mass_MeV','minimum_uniform_fractional_pole_correction','numerical_check_count')},indent=2))


if __name__=='__main__':
    main()
