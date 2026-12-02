"""Paper 5 run queue, in Python so it runs the same way on Windows (Anaconda/Miniconda Prompt), macOS or Linux.
Same steps as queue_paper5.sh. Run from code/cmb_full_covariance inside the conda environment that has cobaya
and camb:   python queue_paper5.py
Stops at the first failure. Already-finished fits (made by the current run_fit.py) are skipped, so the
queue can be restarted after an interruption."""
import subprocess, sys, os, json

PY = sys.executable
HERE = os.path.dirname(os.path.abspath(__file__))

def done(tag):
    # a fit counts as done if it was made by the current run_fit.py (it records the Gaussian-prior chi2);
    # older fits in the repo lack that field and are redone. Predictions count as done once written.
    if tag.startswith('cov_'):
        # done if a covariance (or a withdrawal note) exists that is newer than the fit it belongs to
        fit = os.path.join(HERE, 'fits', tag[4:] + '.json')
        outs = [os.path.join(HERE, 'fits', tag + e) for e in ('.covmat', '.skipped')]
        return any(os.path.exists(o) and os.path.getmtime(o) >= os.path.getmtime(fit) for o in outs)
    if tag.endswith('#2'):                      # stage 11: a second start has been made for this framework fit
        f = os.path.join(HERE, 'fits', tag[:-2] + '.json')
        return os.path.exists(f) and 'second_start' in json.load(open(f))
    f = os.path.join(HERE, 'fits', tag + '.json')
    if not os.path.exists(f):
        return False
    try:
        d = json.load(open(f))
        if tag.startswith('predict_'):
            # version 2 keeps the w0wa refits inside the prior box; redo if the calibration fit has changed since
            cf = os.path.join(HERE, d.get('calibration', ''))
            same = 'calib_chi2' not in d or not os.path.exists(cf) or \
                   abs(json.load(open(cf)).get('chi2_tot', 0) - d['calib_chi2']) < 1e-6
            # version 3 uses the calibration's own covariance (calib_cov.py)
            return d.get('version', 1) >= 3 and same
        if 'chi2_gauss' not in d:
            return False
        if d.get('model') == 'W0WA':
            # convergence check: n_s free must do at least as well as the model's fixed n_s with the same w0wa freedom
            # (any N*: 51.2, paper 3's point, or 50.0, the conformal-Higgs benchmark)
            for g in os.listdir(os.path.join(HERE, 'fits')):
                if g.startswith(f"{d['dataset']}_IHCW_") and g.endswith('.json'):
                    e = json.load(open(os.path.join(HERE, 'fits', g)))
                    if 'chi2_gauss' in e and d['chi2_tot'] > e['chi2_tot'] + 0.1:
                        print(f'redo {tag}: chi2 above the n_s-fixed w0wa fit {g}; restarting from it')
                        return False
        if d.get('model') == 'IHCW':
            # w0wa contains the framework fit (w0 = -1, wa = 0): it must reach at least as low
            g = os.path.join(HERE, 'fits', f"{d['dataset']}_IHC_{d['value']}.json")
            if os.path.exists(g) and 'chi2_gauss' in json.load(open(g)) and \
               d['chi2_tot'] > json.load(open(g))['chi2_tot'] + 0.1:
                print(f'redo {tag}: chi2 above the w = -1 framework fit; restarting from it')
                return False
        if d.get('model') in ('THAW', 'IHCTHAW') and 'u' not in d.get('params', {}):
            print(f'redo {tag}: made with the earlier w0 parametrisation'); return False
        if d.get('model') in ('THAW', 'IHCTHAW'):
            # convergence check: thawing contains w = -1 (w0 = -1), so it must do at least as well as that fit
            ref = f"{d['dataset']}_LCDM.json" if d['model'] == 'THAW' else f"{d['dataset']}_IHC_{d['value']}.json"
            g = os.path.join(HERE, 'fits', ref)
            if os.path.exists(g) and 'chi2_gauss' in json.load(open(g)) and \
               d['chi2_tot'] > json.load(open(g))['chi2_tot'] + 0.1:
                print(f'redo {tag}: chi2 above the w = -1 fit {ref}; restarting next to w0 = -1')
                return False
        if d.get('model') == 'LCDM':
            # convergence check: n_s free must do at least as well as every fixed-n_s profile point of the same data
            ds = d['dataset']; best = None
            for g in os.listdir(os.path.join(HERE, 'fits')):
                if g.startswith(ds + '_NS_') and g.endswith('.json'):
                    e = json.load(open(os.path.join(HERE, 'fits', g)))
                    if 'chi2_gauss' in e:
                        best = e['chi2_tot'] if best is None else min(best, e['chi2_tot'])
            if best is not None and d['chi2_tot'] > best + 0.1:
                print(f'redo {tag}: chi2 {d["chi2_tot"]:.2f} is above a profile point ({best:.2f}); restarting from it')
                return False
        return True
    except Exception:
        return False

def run(args, tag=None):
    if tag and done(tag):
        print('skip (done):', tag); return
    print('\n>>>', ' '.join(args), flush=True)
    r = subprocess.run([PY] + args, cwd=HERE)
    if r.returncode != 0:
        sys.exit(f'FAILED: {" ".join(args)} (exit {r.returncode}); fix and rerun, finished fits are kept')

# 0. Starting covariances, made inside this run (a fresh run carries none over). For Planck PR4 and for P-ACT: an
#    LCDM fit with step sizes from the proposal widths, then the curvature of its chi^2 at the minimum
#    (calib_cov.py). These only set the minimiser's step sizes. The two bootstrap fits are set aside afterwards
#    (fits/bootstrap_*), so stage 1 refits both data sets with the run's own covariance.
import shutil
for ds, cov in [('PR4', 'cov_PR4.covmat'), ('PACT', 'cov_PACT.covmat')]:
    if os.path.exists(os.path.join(HERE, cov)):
        continue
    print(f'\n=== Stage 0: building {cov} from this run ({ds} LCDM fit, then its curvature)', flush=True)
    run(['run_fit.py', ds, 'LCDM'])
    run(['calib_cov.py', f'fits/{ds}_LCDM.json'])
    made = os.path.join(HERE, 'fits', f'cov_{ds}_LCDM.covmat')
    if os.path.exists(made):
        shutil.copy(made, os.path.join(HERE, cov))
    else:
        # the curvature was not usable: write a diagonal covariance from the proposal widths instead
        import fit_setup
        P = fit_setup.build(ds, 'LCDM', None, 'bootstrap')['params']
        names = [k for k, v in P.items() if isinstance(v, dict) and 'prior' in v and v.get('proposal')]
        import numpy as np
        np.savetxt(os.path.join(HERE, cov), np.diag([P[k]['proposal'] ** 2 for k in names]), header=' '.join(names))
        print(f'  curvature unusable; {cov} written from the proposal widths (diagonal)')
    for f in [f'{ds}_LCDM.json', f'cov_{ds}_LCDM.covmat', f'cov_{ds}_LCDM.skipped']:
        p = os.path.join(HERE, 'fits', f)
        if os.path.exists(p):
            os.replace(p, os.path.join(HERE, 'fits', 'bootstrap_' + f))
    shutil.rmtree(os.path.join(HERE, 'chains', f'{ds}_LCDM'), ignore_errors=True)

# 1. CMB alone: the model at the derived N* = 51.2 against LCDM (n_s free), and n_s profiles
for ds in ['PR4', 'PR4L', 'ACT', 'PACT']:
    run(['run_fit.py', ds, 'LCDM'], f'{ds}_LCDM')
    run(['run_fit.py', ds, 'IHC', '51.2'], f'{ds}_IHC_51.2')
for v in ['0.955', '0.960', '0.965', '0.970', '0.975']:
    for ds in ['PR4', 'PR4L']:
        run(['run_fit.py', ds, 'NS', v], f'{ds}_NS_{v}')
for v in ['0.960', '0.965', '0.970', '0.975', '0.980']:
    for ds in ['ACT', 'PACT']:
        run(['run_fit.py', ds, 'NS', v], f'{ds}_NS_{v}')
for ds in ['PR4', 'PR4L', 'ACT', 'PACT']:
    run(['run_fit.py', ds, 'LCDM'], f'{ds}_LCDM')            # rerun only if a profile point beat it (convergence)
run(['analyse.py'])

# 2. Zero-free-parameter predictions from each CMB calibration (the model's and LCDM's)
SETS = 'DESI,DESI_own,SDSS,PP,U3,DY5,DOV'
for c in ['PR4', 'PR4L', 'PACT']:           # each calibration's own covariance first (a few minutes each)
    for m in ['IHC_51.2', 'LCDM']:
        run(['calib_cov.py', f'fits/{c}_{m}.json'], f'cov_{c}_{m}')
for c in ['PR4', 'PR4L', 'PACT']:
    cov = 'cov_PACT.covmat' if c == 'PACT' else 'cov_PR4.covmat'
    for m in ['IHC_51.2', 'LCDM']:
        run(['predict_late.py', f'fits/{c}_{m}.json', cov, SETS, '300'], f'predict_{c}_{m}')

# 3. Joint fits: the CMB with DESI (and with DESI plus one supernova sample) at N* = 51.2 against LCDM.
#    Each combination is fitted directly; n_s profiles for CMB + DESI pin the LCDM minimum.
#    Supernova samples are never combined with each other, SDSS BAO never with DESI.
for ds, grid in [('PR4_DESI', ['0.960', '0.963', '0.966', '0.969', '0.972']),
                 ('PR4L_DESI', ['0.960', '0.963', '0.966', '0.969', '0.972']),
                 ('PACT_LB', ['0.965', '0.968', '0.971', '0.974', '0.977'])]:
    run(['run_fit.py', ds, 'LCDM'], f'{ds}_LCDM')
    run(['run_fit.py', ds, 'IHC', '51.2'], f'{ds}_IHC_51.2')
    for v in grid:
        run(['run_fit.py', ds, 'NS', v], f'{ds}_NS_{v}')
    run(['run_fit.py', ds, 'LCDM'], f'{ds}_LCDM')            # rerun only if a profile point beat it (convergence)
for sn in ['PP', 'U3', 'DY5', 'DOV']:
    for m in [['LCDM'], ['IHC', '51.2']]:
        run(['run_fit.py', f'PR4_DESI_{sn}', *m], f'PR4_DESI_{sn}_' + '_'.join(m))
# w0waCDM on the two headline combinations: how much evolving dark energy the data ask for (the model has w = -1)
for ds in ['PR4_DESI', 'PR4_DESI_DY5']:
    run(['run_fit.py', ds, 'W0WA'], f'{ds}_W0WA')
run(['analyse.py'])

# 4. Is the n_s tension the dark-energy tension? The model's n_s with w0, wa free (IHCW) against LCDM's w0waCDM
#    (W0WA, n_s free too) on the same data. P-ACT + DESI + DES-Y5 is the full combination (one SN sample only).
for ds in ['PACT_LB_DY5']:
    run(['run_fit.py', ds, 'LCDM'], f'{ds}_LCDM')
    run(['run_fit.py', ds, 'IHC', '51.2'], f'{ds}_IHC_51.2')
for ds in ['PR4_DESI', 'PR4_DESI_DY5', 'PACT_LB', 'PACT_LB_DY5']:
    run(['run_fit.py', ds, 'W0WA'], f'{ds}_W0WA')
    run(['run_fit.py', ds, 'IHCW', '51.2'], f'{ds}_IHCW_51.2')
    run(['run_fit.py', ds, 'W0WA'], f'{ds}_W0WA')        # rerun only if the n_s-fixed fit beat it (convergence)
run(['analyse.py'])

# 5. Where does the P-ACT n_s pull come from? (a) the Planck part from PR4 CamSpec instead of 2018 plik, same cuts
#    (the SPA choice); (b) diagnostic: without Planck low-l TT. Each with LCDM, the model and an n_s profile.
for ds in ['P4ACT', 'PACT_NOLOWTT']:
    run(['run_fit.py', ds, 'LCDM'], f'{ds}_LCDM')
    run(['run_fit.py', ds, 'IHC', '51.2'], f'{ds}_IHC_51.2')
    for v in ['0.960', '0.965', '0.970', '0.975', '0.980']:
        run(['run_fit.py', ds, 'NS', v], f'{ds}_NS_{v}')
    run(['run_fit.py', ds, 'LCDM'], f'{ds}_LCDM')            # rerun only if a profile point beat it (convergence)
run(['analyse.py'])

# 6. Physically realisable dark energy: thawing quintessence (thaw_camb.py; w >= -1, one parameter w0), against
#    LCDM (THAW, n_s free) and with the model's spectrum (IHCTHAW). Each starts from its w = -1 fit's best point.
for ds in ['PR4_DESI', 'PR4_DESI_PP', 'PR4_DESI_U3', 'PR4_DESI_DY5', 'PR4_DESI_DOV', 'PACT_LB', 'PACT_LB_DY5']:
    run(['run_fit.py', ds, 'THAW'], f'{ds}_THAW')
    run(['run_fit.py', ds, 'IHCTHAW', '51.2'], f'{ds}_IHCTHAW_51.2')
run(['analyse.py'])

# 7. Optional: ACT DR6 + Planck PR4 lensing in place of Planck 2018 lensing. PR4A_DESI is DESI DR2's own CMB + BAO
#    choice; PACTA_LB is ACT's P-ACT-LB. Skipped if the ACT lensing likelihood is not installed.
import importlib.util
if importlib.util.find_spec('act_dr6_lenslike'):
    for ds, grid in [('PR4A_DESI', ['0.960', '0.963', '0.966', '0.969', '0.972']),
                     ('PACTA_LB', ['0.965', '0.968', '0.971', '0.974', '0.977'])]:
        run(['run_fit.py', ds, 'LCDM'], f'{ds}_LCDM')
        run(['run_fit.py', ds, 'IHC', '51.2'], f'{ds}_IHC_51.2')
        for v in grid:
            run(['run_fit.py', ds, 'NS', v], f'{ds}_NS_{v}')
        run(['run_fit.py', ds, 'LCDM'], f'{ds}_LCDM')        # rerun only if a profile point beat it
        run(['run_fit.py', ds, 'W0WA'], f'{ds}_W0WA')
        run(['run_fit.py', ds, 'IHCW', '51.2'], f'{ds}_IHCW_51.2')
        run(['run_fit.py', ds, 'W0WA'], f'{ds}_W0WA')        # rerun only if the n_s-fixed fit beat it
        run(['run_fit.py', ds, 'THAW'], f'{ds}_THAW')
        run(['run_fit.py', ds, 'IHCTHAW', '51.2'], f'{ds}_IHCTHAW_51.2')
    run(['analyse.py'])
else:
    print('\nStage 7 skipped: the ACT DR6 lensing likelihood (act_dr6_lenslike) is not installed.')
# 8. The conformal-Higgs benchmark (xi_H = -1/6, reheating through N1: notes/conformal_higgs_note_2026-10-09.md):
#    N* = 50.0 (n_s = 0.9615, r = 4.3e-3). Every fit made at paper 3's point N* = 51.2 is repeated at 50.0, with
#    the late-universe predictions from the new CMB calibrations. Nothing else changes (LCDM, w0wa, thawing and
#    the n_s profiles do not fix n_s).
C = '50.0'
for ds in ['PR4', 'PR4L', 'ACT', 'PACT', 'PR4_DESI', 'PR4L_DESI', 'PACT_LB', 'PR4_DESI_PP', 'PR4_DESI_U3',
           'PR4_DESI_DY5', 'PR4_DESI_DOV', 'PACT_LB_DY5', 'P4ACT', 'PACT_NOLOWTT']:
    run(['run_fit.py', ds, 'IHC', C], f'{ds}_IHC_{C}')
for c in ['PR4', 'PR4L', 'PACT']:
    run(['calib_cov.py', f'fits/{c}_IHC_{C}.json'], f'cov_{c}_IHC_{C}')
for c in ['PR4', 'PR4L', 'PACT']:
    cov = 'cov_PACT.covmat' if c == 'PACT' else 'cov_PR4.covmat'
    run(['predict_late.py', f'fits/{c}_IHC_{C}.json', cov, SETS, '300'], f'predict_{c}_IHC_{C}')
for ds in ['PR4_DESI', 'PR4_DESI_DY5', 'PACT_LB', 'PACT_LB_DY5']:
    run(['run_fit.py', ds, 'IHCW', C], f'{ds}_IHCW_{C}')
    run(['run_fit.py', ds, 'W0WA'], f'{ds}_W0WA')            # rerun only if the new n_s-fixed fit beat it
for ds in ['PR4_DESI', 'PR4_DESI_PP', 'PR4_DESI_U3', 'PR4_DESI_DY5', 'PR4_DESI_DOV', 'PACT_LB', 'PACT_LB_DY5']:
    run(['run_fit.py', ds, 'IHCTHAW', C], f'{ds}_IHCTHAW_{C}')
if importlib.util.find_spec('act_dr6_lenslike'):
    for ds in ['PR4A_DESI', 'PACTA_LB']:
        run(['run_fit.py', ds, 'IHC', C], f'{ds}_IHC_{C}')
        run(['run_fit.py', ds, 'IHCW', C], f'{ds}_IHCW_{C}')
        run(['run_fit.py', ds, 'W0WA'], f'{ds}_W0WA')        # rerun only if the new n_s-fixed fit beat it
        run(['run_fit.py', ds, 'IHCTHAW', C], f'{ds}_IHCTHAW_{C}')
run(['analyse.py'])

# 9. Second start for w0waCDM on DESI's own combination, near DESI DR2's best fit (w0, wa) = (-0.42, -1.75): checks
#    that the minimum found from the first start (-0.72, -0.91) is not a local one.
if importlib.util.find_spec('act_dr6_lenslike'):
    os.environ['SEEDB'] = '1'
    run(['run_fit.py', 'PR4A_DESI', 'W0WA'], 'PR4A_DESI_W0WA_seedB')
    os.environ.pop('SEEDB')
run(['analyse.py'])

# 10. The reheating extremes and N* free, quoted in paper 5's levers table: instantaneous reheating (N* = 55.6) and
#     the BBN limit (N* = 41.9) bracket every reheating history; IHCfree lets the data choose N*.
DS10 = ['PR4', 'PACT', 'PR4_DESI', 'PACT_LB'] + (['PR4A_DESI', 'PACTA_LB'] if importlib.util.find_spec('act_dr6_lenslike') else [])
for ds in DS10:
    for n in ['55.6', '41.9']:
        run(['run_fit.py', ds, 'IHC', n], f'{ds}_IHC_{n}')
    run(['run_fit.py', ds, 'IHCfree'], f'{ds}_IHCfree')
run(['analyse.py'])
# 11. Second start for every framework fit (n_s fixed by N*): each is refitted from the converged fit of the same
#     data with the nearest n_s, and the lower minimum is kept. The framework fits have no free parameter that
#     could be checked against a nested fit, so this is their convergence check. Fits built on them (w0wa and
#     thawing with the framework's n_s, the calibration covariances and predictions) are then redone if needed.
import glob
fw = sorted(os.path.basename(f)[:-5] for f in glob.glob(os.path.join(HERE, 'fits', '*_IHC_*.json'))
            if not os.path.basename(f).startswith(('bootstrap_', 'predict_', 'cov_')))
os.environ['SECONDSTART'] = '1'
for t in fw:
    ds, n = t.rsplit('_IHC_', 1)
    run(['run_fit.py', ds, 'IHC', n], t + '#2')
os.environ.pop('SECONDSTART')
for f in sorted(glob.glob(os.path.join(HERE, 'fits', '*_IHC[WT]*_*.json'))):
    t = os.path.basename(f)[:-5]
    ds, m, n = t.rsplit('_', 2)
    run(['run_fit.py', ds, m, n], t)                       # redone only if now above its framework fit
for f in sorted(glob.glob(os.path.join(HERE, 'fits', '*_W0WA.json'))):
    t = os.path.basename(f)[:-5]
    run(['run_fit.py', t[:-5], 'W0WA'], t)                 # redone only if an n_s-fixed w0wa fit beats it
for c in ['PR4', 'PR4L', 'PACT']:
    for m in ['IHC_51.2', 'IHC_50.0', 'LCDM']:
        run(['calib_cov.py', f'fits/{c}_{m}.json'], f'cov_{c}_{m}')
        cov = 'cov_PACT.covmat' if c == 'PACT' else 'cov_PR4.covmat'
        run(['predict_late.py', f'fits/{c}_{m}.json', cov, SETS, '300'], f'predict_{c}_{m}')
run(['analyse.py'])

# 12. Does the evolving-dark-energy preference depend on the supernova calibration? w0waCDM (n_s free) and the
#     framework's conformal point with w0, wa free, for the other three samples (DES-Y5 is in stage 4). Thawing for
#     all four is in stage 6.
for ds in ['PR4_DESI_DOV', 'PR4_DESI_U3', 'PR4_DESI_PP']:
    run(['run_fit.py', ds, 'W0WA'], f'{ds}_W0WA')
    run(['run_fit.py', ds, 'IHCW', '50.0'], f'{ds}_IHCW_50.0')
    run(['run_fit.py', ds, 'W0WA'], f'{ds}_W0WA')        # rerun only if the n_s-fixed fit beat it
run(['analyse.py'])
print('\nAll done. Send the fits/ folder.')
