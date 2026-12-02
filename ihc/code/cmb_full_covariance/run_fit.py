"""
Profile-likelihood fits for the full-covariance CMB test.
Usage: python run_fit.py DATASET MODEL [VALUE]
  DATASET: PR4      = Planck low-l TT + low-l EE (SimAll) + PR4 NPIPE CamSpec TTTEEE + Planck 2018 lensing
           PR4L     = as PR4 but with the PR4 lensing likelihood (Carron et al. 2022; pip install from
                      github.com/carronj/planck_PR4_lensing): the consistent all-PR4 combination
           ACT      = ACT DR6 CMB-only alone, with the Gaussian tau prior 0.0566 +- 0.0058 used by ACT
           PR4_DESI = PR4 + DESI DR2 BAO
           PACT     = Planck low-l TT + Sroll2 low-l EE + plik-lite cut (TT<1000, TE/EE<600; ACT's PlanckActCut) + ACT DR6 + Planck lensing
           PACT_LB  = PACT + DESI DR2 BAO
           P4ACT    = as PACT, but the Planck part is PR4 CamSpec with the same cuts (TT < 1000, TE/EE < 600), as in SPA
           PACT_NOLOWTT = PACT without Planck low-l TT (diagnostic: the weight of the l < 30 low-power region)
           PR4L_DESI = PR4L + DESI DR2 BAO
           PR4_DESI_PP / _U3 / _DY5 / _DOV = PR4_DESI + Pantheon+ / Union3 / DES-Y5 / DES-Dovekie supernovae
           PACT_LB_PP / ... = PACT_LB + one supernova sample (never two samples together: they share supernovae)
  MODEL:   LCDM            n_s free (r = 0, no running); w = -1
           W0WA            n_s free, dark energy w(a) = w0 + wa (1 - a) (CAMB PPF)
           NS   VALUE      LCDM with n_s fixed at VALUE (profile point)
           IHC  VALUE      the model at N* = VALUE: n_s, r, alpha_s from the exact MS calibration
           IHCW VALUE      the model's n_s, r, alpha_s at N* = VALUE with w0, wa free (compare with W0WA)
           THAW            n_s free, thawing quintessence (thaw_camb.py; one parameter w0 >= -1; cannot cross -1)
           IHCTHAW VALUE   the model's spectrum at N* = VALUE with thawing quintessence (compare with IHC)
           IHCfree         the model with N* free (prior 20-150)
Writes fits/DATASET_MODEL[_VALUE].json
"""
import sys, json, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cobaya.run import run
import ihc_likes as L

SP = L.SP
ds, model = sys.argv[1], sys.argv[2]
val = float(sys.argv[3]) if len(sys.argv) > 3 else None
tag = f'{ds}_{model}' + (f'_{sys.argv[3]}' if val is not None else '')
SEEDB = os.environ.get('SEEDB') == '1'      # w0wa: second start near the DESI DR2 best fit (w0, wa) = (-0.42, -1.75)
if SEEDB: tag += '_seedB'
os.makedirs('fits', exist_ok=True)
SECOND = os.environ.get('SECONDSTART') == '1'   # framework fits: a second start (queue stage 11); keeps the lower
import fit_setup
info = fit_setup.build(ds, model, val, tag, SEEDB, SECOND)
params = info['params']

def _minimise(info, q):
    try:
        upd, sampler = run(info)
        r = sampler.products()['minimum']
        q.put(({c: float(v) for c, v in zip(r.data.columns, r.data.iloc[0])}, {'params': dict(upd['params'])}))
    except Exception as e:                      # pass the failure to the parent instead of leaving it waiting
        q.put(('ERROR', repr(e)))

def minimise(info):
    # Linux/macOS: each minimisation in a fresh forked process, so likelihood data are freed afterwards.
    # Windows has no fork: run in this process (each fit is already its own process under the queue).
    import multiprocessing as mp
    if 'fork' not in mp.get_all_start_methods():
        upd, sampler = run(info)
        r = sampler.products()['minimum']
        return {c: float(v) for c, v in zip(r.data.columns, r.data.iloc[0])}, {'params': dict(upd['params'])}
    ctx = mp.get_context('fork'); q = ctx.Queue()
    pr = ctx.Process(target=_minimise, args=(info, q)); pr.start()
    out = q.get(); pr.join()
    if out[0] == 'ERROR':
        raise RuntimeError(out[1])
    return out

res, upd = minimise(info)
# polishing passes: restart from the minimum (all sampled parameters, incl. nuisances)
# with a smaller trust region, until it stops improving
import copy
for p in range(3 if model in ('W0WA', 'IHCW', 'THAW', 'IHCTHAW') else 1):
    info2 = copy.deepcopy(info)
    info2['params'] = copy.deepcopy(dict(upd['params']))
    for k, v in info2['params'].items():
        if isinstance(v, dict) and 'prior' in v and k in res:
            v['ref'] = res[k]
    info2['sampler']['minimize']['best_of'] = 1
    info2['sampler']['minimize']['override_bobyqa'] = {'rhobeg': 0.3, 'rhoend': 0.002}
    info2['output'] = f'chains/{tag}/pol{p}'
    try:
        r2, _ = minimise(info2)
    except Exception as e:                      # a failed polishing pass keeps the result it started from
        print(f'POLISH {p}: failed ({e}); keeping the previous minimum')
        break
    improved = res['minuslogpost'] - r2['minuslogpost']
    print(f'POLISH {p}: {2*res["minuslogpost"]:.3f} -> {2*r2["minuslogpost"]:.3f}')
    if improved > 0:
        res = r2
    if improved < 0.05:
        break
# Gaussian priors (calibrations, nuisances, ACT's tau prior) belong in the chi^2 that is compared between
# fits; flat priors do not (they only add a constant that differs when a parameter is fixed).
chi2_gauss = 0.0
for k, v in dict(upd['params']).items():
    pr = v.get('prior') if isinstance(v, dict) else None
    if isinstance(pr, dict) and pr.get('dist') == 'norm' and k in res:
        chi2_gauss += ((res[k] - pr['loc'])/pr['scale'])**2
out = {'dataset': ds, 'model': model, 'value': val, 'seeded_from_ns': fit_setup.SEEDED_FROM,
       'chi2_post': float(2*res['minuslogpost']),
       'chi2_parts': {k: float(v) for k, v in res.items() if k.startswith('chi2__')},
       'chi2_like': float(sum(v for k, v in res.items() if k.startswith('chi2__') and ('.' in k or 'ihc_likes' in k))),
       'chi2_gauss': float(chi2_gauss),
       'params': {k: float(v) for k, v in res.items() if not k.startswith(('chi2', 'minus', 'weight'))}}
out['chi2_tot'] = out['chi2_like'] + out['chi2_gauss']
if model in ('THAW', 'IHCTHAW'):
    # thawing contains its w = -1 fit exactly (u = 0). If the minimiser ended above it, that point is the better
    # (upper-bound) minimum: report it, flagged, rather than a value above it
    reff = f'fits/{ds}_LCDM.json' if model == 'THAW' else f'fits/{ds}_IHC_{sys.argv[3]}.json'
    if os.path.exists(reff):
        R = json.load(open(reff))
        if 'chi2_tot' in R and out['chi2_tot'] > R['chi2_tot']:
            print(f'THAW: minimum {out["chi2_tot"]:.2f} is above the w = -1 fit {R["chi2_tot"]:.2f}; reporting that point (u = 0)')
            out = dict(R, model=model, value=val, seeded_from_ns=fit_setup.SEEDED_FROM, fallback_w_minus_1=True,
                       params=dict(R['params'], u=0.0, w=-1.0))
if model == 'W0WA':
    # w0waCDM (n_s free) contains every n_s-fixed w0wa fit (IHCW at any N*): its minimum is at most theirs. If the
    # minimiser ended above one, that point is the better (upper-bound) minimum: report it, flagged.
    import glob
    for g in glob.glob(f'fits/{ds}_IHCW_*.json'):
        G = json.load(open(g))
        if 'chi2_gauss' in G and G['chi2_tot'] < out['chi2_tot']:
            print(f'W0WA: minimum {out["chi2_tot"]:.2f} is above the n_s-fixed fit {os.path.basename(g)} '
                  f'({G["chi2_tot"]:.2f}); reporting that point')
            ns_fixed = float(L.ns_of(G['value']))
            out = dict(G, model='W0WA', value=None, seeded_from_ns=fit_setup.SEEDED_FROM,
                       fallback_from=os.path.basename(g), params=dict(G['params'], ns=ns_fixed))
if model == 'LCDM':
    # LCDM (n_s free) contains every fixed-n_s profile point of the same data: report the lowest if it beats the fit
    import glob
    for g in glob.glob(f'fits/{ds}_NS_*.json'):
        G = json.load(open(g))
        if 'chi2_gauss' in G and G['chi2_tot'] < out['chi2_tot']:
            print(f'LCDM: minimum {out["chi2_tot"]:.2f} is above the profile point {os.path.basename(g)} '
                  f'({G["chi2_tot"]:.2f}); reporting that point')
            out = dict(G, model='LCDM', value=None, seeded_from_ns=fit_setup.SEEDED_FROM,
                       fallback_from=os.path.basename(g), params=dict(G['params'], ns=float(G['value'])))
if not SECOND and not SEEDB and os.path.exists(f'fits/{tag}.json'):
    # a redo (convergence check): never replace a lower minimum with a higher one
    old = json.load(open(f'fits/{tag}.json'))
    if 'chi2_gauss' in old and old.get('chi2_tot', np.inf) < out['chi2_tot'] - 1e-6:
        print(f'REDO: {out["chi2_tot"]:.2f} is not below the existing fit {old["chi2_tot"]:.2f}; keeping the existing one')
        out = dict(old, seeded_from_ns=out.get('seeded_from_ns'), redo_not_lower=True)
if SECOND and os.path.exists(f'fits/{tag}.json'):
    old = json.load(open(f'fits/{tag}.json'))
    if 'chi2_tot' in old and old['chi2_tot'] <= out['chi2_tot']:
        print(f'SECOND START: {out["chi2_tot"]:.2f} is not below the first fit {old["chi2_tot"]:.2f}; keeping the first')
        old['second_start'] = {'chi2_tot': out['chi2_tot'], 'seed': fit_setup.SEEDED_FROM, 'kept': 'first'}
        out = old
    else:
        print(f'SECOND START: {old.get("chi2_tot", float("nan")):.2f} -> {out["chi2_tot"]:.2f}')
        out['second_start'] = {'first_chi2_tot': old.get('chi2_tot'), 'seed': fit_setup.SEEDED_FROM, 'kept': 'second'}
json.dump(out, open(f'fits/{tag}.json', 'w'), indent=1)
print('RESULT', tag, round(out['chi2_like'], 2), 'with Gaussian priors', round(out['chi2_tot'], 2), {k: round(out['params'].get(k, np.nan), 4) for k in ['ns', 'H0', 'omegam', 'tau', 'Nstar_out', 'w', 'wa']})
