"""
Covariance of a CMB calibration fit, from the curvature of its own chi^2 at the best fit (paper 5).

predict_late.py averages its predictions over the CMB calibration uncertainty in (theta, omega_b, omega_c). That
uncertainty must belong to the calibration's own data set and model: P-ACT is tighter than Planck, and with n_s
fixed (the model) it is tighter again. This script builds exactly the Cobaya set-up of the fit (fit_setup.py, the
same one run_fit.py used), evaluates chi^2 = -2 ln(posterior) around the saved best fit, and takes the Hessian over
every sampled parameter (cosmology and nuisances). Inverting the full Hessian marginalises over all of them.

    cov = 2 H^-1,   H_ij = d^2 chi^2 / dx_i dx_j   (central differences, steps of about one sigma)

Usage: python calib_cov.py fits/PACT_IHC_51.2.json [STARTING_COVMAT]
Writes fits/cov_<tag>.covmat (header = parameter names), which predict_late.py picks up automatically.
Checks printed: chi^2 at the best fit against the saved value; for LCDM the n_s width against the n_s profile.
Cost: 1 + 2n + 2n(n-1) likelihood calls (n = number of sampled parameters, 8-15): a few minutes.
"""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cobaya.model import get_model
import fit_setup

fitf = sys.argv[1]
fit = json.load(open(fitf))
ds, model, val = fit['dataset'], fit['model'], fit['value']
tag = os.path.basename(fitf)[:-5]
ACT = ds.startswith('PACT') or ds.split('_')[0] == 'ACT'
startcov = sys.argv[2] if len(sys.argv) > 2 else ('cov_PACT.covmat' if ACT else 'cov_PR4.covmat')

out = os.path.join('fits', f'cov_{tag}.covmat')
skip = os.path.join('fits', f'cov_{tag}.skipped')
for f in (out, skip):                     # an earlier covariance of this fit is replaced (or withdrawn) here
    if os.path.exists(f): os.remove(f)
def withdraw(msg):
    print(msg); open(skip, 'w').write(msg + '\n'); sys.exit(0)

info = fit_setup.build(ds, model, val, tag)
for k in ('sampler', 'output', 'force'):
    info.pop(k, None)
m = get_model(info)
names = list(m.parameterization.sampled_params())
x0 = np.array([fit['params'][k] for k in names])

# step sizes: one sigma from the starting covariance where it has the parameter, else the proposal width
if os.path.exists(startcov):
    with open(startcov) as fh:
        cnames = fh.readline().lstrip('#').split()
    C0 = np.loadtxt(startcov)
else:                                     # a fresh run before any covariance exists: proposal widths only
    print(f'  no starting covariance ({startcov}); step sizes from the proposal widths')
    cnames, C0 = [], None
h = np.empty(len(names))
for i, k in enumerate(names):
    s = np.sqrt(C0[cnames.index(k), cnames.index(k)]) if k in cnames else 0.0
    if not s > 0:
        p = info['params'].get(k, {})
        s = (p.get('proposal') if isinstance(p, dict) else None) or 1e-3*max(abs(fit['params'][k]), 1.0)
    h[i] = s

def chi2(x):
    lp = m.logpost(dict(zip(names, x)))
    return -2*float(lp) if np.isfinite(lp) else np.inf

f0 = chi2(x0)
for i in range(len(names)):              # keep every step inside the prior range (halve it if needed)
    e = np.zeros(len(names)); e[i] = 1.0
    while not (np.isfinite(chi2(x0 + h[i]*e)) and np.isfinite(chi2(x0 - h[i]*e))) and h[i] > 1e-6*abs(x0[i] or 1):
        h[i] /= 2
print(f'{tag}: {len(names)} sampled parameters: {names}')
print(f'  chi2 at the saved best fit: {f0:.3f} (saved chi2_post {fit["chi2_post"]:.3f}; should agree to ~0.01)')
n = len(names); H = np.zeros((n, n)); fp = np.zeros(n); fm = np.zeros(n)
for i in range(n):
    e = np.zeros(n); e[i] = h[i]
    fp[i], fm[i] = chi2(x0 + e), chi2(x0 - e)
    H[i, i] = (fp[i] - 2*f0 + fm[i])/h[i]**2
for i in range(n):
    for j in range(i + 1, n):
        ei = np.zeros(n); ei[i] = h[i]; ej = np.zeros(n); ej[j] = h[j]
        H[i, j] = H[j, i] = (chi2(x0 + ei + ej) - chi2(x0 + ei - ej) - chi2(x0 - ei + ej) + chi2(x0 - ei - ej))/(4*h[i]*h[j])
    print(f'  row {i + 1}/{n} done', flush=True)
if not np.all(np.isfinite(H)):
    sys.exit('FAILED: a step left the prior range (infinite chi2); send this output.')
# the best fit is a minimum to minimiser accuracy; a small gradient does not affect the curvature
g = (fp - fm)/(2*h)
print('  gradient x sigma at the best fit (should be << 1):', np.round(g*h, 2))
w, V = np.linalg.eigh(H)
if w.min() <= 0:
    # not a minimum (an unconverged fit): its curvature cannot give a covariance. Write none, so predict_late.py
    # falls back to the generic covariance, and say so; the queue reruns the fit when a profile point beats it.
    withdraw(f'  NOT WRITTEN: the Hessian has a negative direction (eigenvalue {w.min():.3g}), so {tag} is not at a '
             'minimum; predict_late.py will use the generic covariance. Rerun the fit.')
C = 2*np.linalg.inv(H)
sig = np.sqrt(np.diag(C))
if 'ns' in names and os.path.exists('summary.json'):
    S = json.load(open('summary.json')).get(ds, {})
    sig_ns = np.sqrt(C[names.index('ns'), names.index('ns')])
    if 'profile_sigma' in S and not 0.67 < sig_ns/S['profile_sigma'] < 1.5:
        withdraw(f'  NOT WRITTEN: sigma(n_s) = {sig_ns:.4f} from the curvature against {S["profile_sigma"]:.4f} from the '
                 'n_s profile; the curvature is not trustworthy here. predict_late.py will use the generic covariance.')
print('  sigma (this fit) vs starting covmat:')
for k, s in zip(names, sig):
    s0 = np.sqrt(C0[cnames.index(k), cnames.index(k)]) if C0 is not None and k in cnames else np.nan
    if k in ('theta_MC_100', 'ombh2', 'omch2', 'ns', 'tau', 'logA'):
        print(f'    {k:13s} {s:.3g}   (starting covmat {s0:.3g})')
if 'ns' in names and os.path.exists('summary.json'):
    S = json.load(open('summary.json')).get(ds, {})
    if 'profile_sigma' in S:
        print(f'  check: sigma(n_s) = {sig[names.index("ns")]:.4f} here, {S["profile_sigma"]:.4f} from the n_s profile')
np.savetxt(out, C, header=' '.join(names))
print('Wrote', out)
