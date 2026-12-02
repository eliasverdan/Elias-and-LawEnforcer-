"""Cobaya set-up shared by run_fit.py (minimisation) and calib_cov.py (calibration covariance).
build(ds, model, val, tag) returns the Cobaya info dictionary for a data set and model; see run_fit.py for the names."""
import os, json, numpy as np
import ihc_likes as L

SP = L.SP

SEEDED_FROM = None

def THAW_PARAMS():
    # w0 = -1 + u^2 with u free on both sides of 0: the same model as w0 in [-1, 0], but chi^2 is smooth and symmetric
    # at u = 0 (LCDM) instead of having a hard prior wall exactly where the best fit tends to sit
    return {'u': {'prior': {'min': -1.0, 'max': 1.0}, 'ref': 0.0, 'proposal': 0.05, 'drop': True, 'latex': 'u'},
            'w': {'value': 'lambda u: -1 + u**2', 'derived': True, 'latex': 'w_0'}}

def build(ds, model, val, tag, SEEDB=False, SECOND=False):
    ACT = ds.startswith(('PACT', 'P4ACT')) or ds.split('_')[0] == 'ACT'
    ACTALONE = ds.split('_')[0] == 'ACT'

    if ACTALONE:
        likes = {'ihc_likes.ACTDR6CMBonly': None}
    elif ds.split('_')[0] == 'PR4L':
        likes = {'planck_2018_lowl.TT': None, 'planckpr4lensing.PlanckPR4Lensing': None}
    elif ds.split('_')[0] in ('PR4A', 'PACTA'):
        # ACT DR6 + Planck PR4 lensing, combined (Madhavacheril et al. 2024; Qu et al. 2024): the lensing used in
        # DESI DR2's CMB combination (PR4A) and in ACT's P-ACT-LB (PACTA)
        likes = {'planck_2018_lowl.TT': None,
                 'act_dr6_lenslike.ACTDR6LensLike': {'variant': 'actplanck_baseline', 'lens_only': False}}
    else:
        likes = {'planck_2018_lowl.TT': None, 'planck_2018_lensing.native': None}
    if ACTALONE:
        pass
    elif ACT:
        likes['planck_2018_lowl.EE_sroll2'] = None
        if ds.startswith('P4ACT'):
            # the Planck part from PR4 CamSpec with ACT's cuts (TT < 1000, TE/EE < 600), as in the SPA combination
            likes['planck_NPIPE_highl_CamSpec.TTTEEE'] = {'dataset_params': {
                'use_cl': '143x143 217x217 143x217 TE EE', 'use_range': {
                '143x143': '30-1000', '217x217': '500-1000', '143x217': '500-1000', 'TE': '30-600', 'EE': '30-600'}}}
        else:
            likes['act_dr6_cmbonly.PlanckActCut'] = {
                'dataset_params': {'use_cl': 'tt te ee', 'lmin_cuts': '0 0 0', 'lmax_cuts': '1000 600 600'}}
        likes['ihc_likes.ACTDR6CMBonly'] = None
        if 'NOLOWTT' in ds:
            # diagnostic only: without Planck's low-l TT (l < 30), the range of the known low-l power deficit
            likes.pop('planck_2018_lowl.TT')
    else:
        likes['planck_2018_lowl.EE'] = None
        likes['planck_NPIPE_highl_CamSpec.TTTEEE'] = None
    SNMAP = {'PP': 'sn.pantheonplus', 'U3': 'sn.union3', 'DY5': 'sn.desy5', 'DOV': 'sn.desdovekie'}
    if ds.endswith('DESI') or ds.endswith('LB') or '_DESI_' in ds or '_LB_' in ds:
        likes['ihc_likes.DESIDR2BAO'] = None
    sn = ds.split('_')[-1]
    if sn in SNMAP:
        likes[SNMAP[sn]] = None

    # start near the Planck/ACT best fit
    params = {
        'logA': {'prior': {'min': 2.8, 'max': 3.3}, 'ref': {'dist': 'norm', 'loc': 3.05, 'scale': 0.005}, 'proposal': 0.005, 'drop': True},
        'As': {'value': 'lambda logA: 1e-10*np.exp(logA)'},
        'theta_MC_100': {'prior': {'min': 1.03, 'max': 1.05}, 'ref': {'dist': 'norm', 'loc': 1.04092, 'scale': 0.0002}, 'proposal': 0.0002, 'drop': True},
        'cosmomc_theta': {'value': 'lambda theta_MC_100: 1.e-2*theta_MC_100', 'derived': False},
        'ombh2': {'prior': {'min': 0.019, 'max': 0.025}, 'ref': {'dist': 'norm', 'loc': 0.02240, 'scale': 0.0001}, 'proposal': 0.0001},
        'omch2': {'prior': {'min': 0.10, 'max': 0.14}, 'ref': {'dist': 'norm', 'loc': 0.1190, 'scale': 0.001}, 'proposal': 0.001},
        'tau': {'prior': {'min': 0.01, 'max': 0.12}, 'ref': {'dist': 'norm', 'loc': 0.057, 'scale': 0.005}, 'proposal': 0.005},
        'H0': {'latex': 'H_0'}, 'omegam': {'latex': r'\Omega_m'},
    }
    if ACTALONE:
        params['tau'] = {'prior': {'dist': 'norm', 'loc': 0.0566, 'scale': 0.0058}, 'ref': {'dist': 'norm', 'loc': 0.057, 'scale': 0.005}, 'proposal': 0.005}
    if model == 'LCDM':
        params['ns'] = {'prior': {'min': 0.9, 'max': 1.05}, 'ref': {'dist': 'norm', 'loc': 0.967, 'scale': 0.003}, 'proposal': 0.003}
    elif model == 'W0WA':
        params['ns'] = {'prior': {'min': 0.9, 'max': 1.05}, 'ref': {'dist': 'norm', 'loc': 0.967, 'scale': 0.003}, 'proposal': 0.003}
        params['w'] = {'prior': {'min': -3.0, 'max': 1.0}, 'ref': {'dist': 'norm', 'loc': -0.9, 'scale': 0.05}, 'proposal': 0.05}
        params['wa'] = {'prior': {'min': -3.0, 'max': 2.0}, 'ref': {'dist': 'norm', 'loc': -0.3, 'scale': 0.1}, 'proposal': 0.1}
    elif model == 'THAW':
        # thawing quintessence (thaw_camb.py): one parameter w0 >= -1, cannot cross w = -1; w0 = -1 is LCDM
        params['ns'] = {'prior': {'min': 0.9, 'max': 1.05}, 'ref': {'dist': 'norm', 'loc': 0.967, 'scale': 0.003}, 'proposal': 0.003}
        params.update(THAW_PARAMS())
    elif model == 'NS':
        params['ns'] = val
    elif model == 'IHC':
        params['ns'] = float(L.ns_of(val)); params['r'] = float(L.r_of(val)); params['nrun'] = float(L.nrun_of(val))
    elif model == 'IHCW':
        # the model's primordial spectrum (n_s, r, alpha_s at N* = VALUE) with w0, wa free: how much of the n_s
        # tension remains once dark energy may evolve (compare with W0WA, which also frees n_s)
        params['ns'] = float(L.ns_of(val)); params['r'] = float(L.r_of(val)); params['nrun'] = float(L.nrun_of(val))
        params['w'] = {'prior': {'min': -3.0, 'max': 1.0}, 'ref': {'dist': 'norm', 'loc': -0.9, 'scale': 0.05}, 'proposal': 0.05}
        params['wa'] = {'prior': {'min': -3.0, 'max': 2.0}, 'ref': {'dist': 'norm', 'loc': -0.3, 'scale': 0.1}, 'proposal': 0.1}
    elif model == 'IHCTHAW':
        # the model's spectrum at N* = VALUE with thawing dark energy (compare with IHC, w = -1)
        params['ns'] = float(L.ns_of(val)); params['r'] = float(L.r_of(val)); params['nrun'] = float(L.nrun_of(val))
        params.update(THAW_PARAMS())
    elif model == 'IHCfree':
        params['Nstar'] = {'prior': {'min': 20, 'max': 150}, 'ref': {'dist': 'norm', 'loc': 56, 'scale': 2}, 'proposal': 2, 'drop': True}
        params['ns'] = {'value': 'lambda Nstar: 1 - 2/(Nstar + 1.95)'}
        params['r'] = {'value': 'lambda Nstar: 12/(Nstar + 3.15)**2'}
        params['nrun'] = {'value': 'lambda Nstar: -2/(Nstar + 1.95)**2'}
        params['Nstar_out'] = {'derived': 'lambda ns: 2/(1 - ns) - 1.95'}

    extra = dict(num_massive_neutrinos=1, nnu=3.044, theta_H0_range=[20, 100], halofit_version='mead2020')
    if ACT or ds.split('_')[0] in ('PR4A', 'PACTA'):
        # ACT settings, unchanged; the ACT DR6 lensing data sets use the same accuracy
        extra.update(lens_potential_accuracy=4, AccuracyBoost=1.0, lSampleBoost=1.0, lAccuracyBoost=1.0)
    else:
        extra.update(lens_potential_accuracy=1)
    if model in ('IHC', 'IHCfree', 'IHCW', 'IHCTHAW'):
        extra.update(WantTensors=True, pivot_tensor=0.05)
    if model in ('W0WA', 'IHCW', 'THAW', 'IHCTHAW'):
        extra.update(dark_energy_model='ppf')

    start = {}
    seed_file = f'fits/{ds}_LCDM.json'
    if not os.path.exists(seed_file): seed_file = 'fits/PR4_DESI_LCDM.json'
    if model != 'LCDM' and os.path.exists(seed_file):
        start = json.load(open(seed_file))['params']
    # the two w0wa fits seed each other: IHCW starts from W0WA's minimum; W0WA (n_s free) must reach at least as
    # low as IHCW, and if a rerun is needed it starts from IHCW's minimum
    global SEEDED_FROM
    other = {'IHCW': f'fits/{ds}_W0WA.json', 'W0WA': f'fits/{ds}_IHCW_51.2.json'}.get(model)
    if model == 'W0WA':                  # the lowest of the n_s-fixed w0wa fits (N* = 51.2 or 50.0), if several exist
        import glob
        cands = [f for f in glob.glob(f'fits/{ds}_IHCW_*.json') if 'chi2_gauss' in json.load(open(f))]
        if cands:
            other = min(cands, key=lambda f: json.load(open(f))['chi2_tot'])
    if other and os.path.exists(other) and 'chi2_gauss' in json.load(open(other)):
        start = dict(json.load(open(other))['params'])
        if model == 'W0WA':
            SEEDED_FROM = 'IHCW'
    if model == 'LCDM':
        # LCDM (n_s free) must reach at least as low as every fixed-n_s profile point of the same data. If profile
        # points exist (a rerun), start from the lowest one, which lies next to the true minimum.
        import glob
        prof = []
        for f in glob.glob(f'fits/{ds}_NS_*.json'):
            d = json.load(open(f))
            if 'chi2_gauss' in d:
                prof.append((d['chi2_tot'], float(os.path.basename(f)[len(ds) + 4:-5]), d['params']))
        if prof:
            c, nsv, start = min(prof, key=lambda t: t[0])
            start = dict(start, ns=nsv)
            SEEDED_FROM = nsv

    if SECOND and model == 'IHC':
        # second start for a framework fit (queue stage 11): begin at the converged fit of the same data whose n_s is
        # closest to this one's (a fixed-n_s profile point, another N*, or LCDM), instead of at the LCDM point
        import glob
        target = float(L.ns_of(val)); best = None
        for f in glob.glob(f'fits/{ds}_*.json'):
            b = os.path.basename(f)[len(ds) + 1:-5]
            if b.startswith('NS_'): nsf = float(b[3:])
            elif b.startswith('IHC_') and b != f'IHC_{val}': nsf = float(L.ns_of(float(b[4:])))
            elif b == 'LCDM': nsf = None
            else: continue
            d = json.load(open(f))
            if 'chi2_gauss' not in d: continue
            nsf = d['params'].get('ns', target) if nsf is None else nsf
            if best is None or abs(nsf - target) < best[0]:
                best = (abs(nsf - target), f, d['params'])
        if best:
            start = dict(best[2]); SEEDED_FROM = 'second:' + os.path.basename(best[1])
    if model == 'IHCW':
        # IHCW contains the framework fit (w0 = -1, wa = 0). If an earlier IHCW ended above it, start from it.
        fi, fw = f'fits/{ds}_IHC_{val}.json', f'fits/{ds}_IHCW_{val}.json'
        if os.path.exists(fi) and os.path.exists(fw) and 'chi2_gauss' in json.load(open(fi)) and \
           json.load(open(fw)).get('chi2_tot', 0) > json.load(open(fi))['chi2_tot'] + 0.1:
            start = dict(json.load(open(fi))['params'], w=-1.0, wa=0.0); SEEDED_FROM = 'IHC'
    info = {'packages_path': SP + '/packages',
            'theory': {'camb': ({'class': 'thaw_camb.CAMBThaw', 'python_path': os.path.dirname(os.path.abspath(__file__)),
                                 'extra_args': extra} if model in ('THAW', 'IHCTHAW') else {'extra_args': extra})},
            'likelihood': likes, 'params': params,
            'sampler': {'minimize': {'method': 'bobyqa', 'best_of': 2 if model == 'LCDM' else 1, 'max_evals': '1500d',
                                     'covmat': (lambda c: c if os.path.exists(c) else None)(
                                         os.path.abspath('cov_PACT.covmat' if ACT else 'cov_PR4.covmat')),
                                     'override_bobyqa': {'rhoend': 0.005}}},
            'output': f'chains/{tag}/min', 'force': True}
    for k, v in start.items():
        if k in params and isinstance(params[k], dict) and 'prior' in params[k]:
            params[k]['ref'] = v
    if model in ('THAW', 'IHCTHAW'):
        # start from the full best point of the w = -1 fit (cosmology and every nuisance parameter) at u = 0, so the
        # minimiser can only improve on it; thawing contains that fit at w0 = -1
        other = f'fits/{ds}_LCDM.json' if model == 'THAW' else f'fits/{ds}_IHC_{val}.json'
        if os.path.exists(other):
            import copy
            from cobaya.input import update_info
            ref = json.load(open(other))['params']
            full = dict(update_info(copy.deepcopy(info))['params'])
            for k, v in full.items():
                if isinstance(v, dict) and 'prior' in v and k in ref:
                    v['ref'] = ref[k]
            full['u']['ref'] = 0.0
            info['params'] = full
            SEEDED_FROM = 'w=-1'
    if SEEDB and model == 'W0WA':
        params['w']['ref'] = -0.42; params['wa']['ref'] = -1.75
        if 'omch2' in params and isinstance(params['omch2'], dict): params['omch2']['ref'] = 0.1210

    return info
