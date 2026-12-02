"""
Zero-free-parameter predictions for the late universe, calibrated once on the CMB (paper 5).

The framework fixes n_s, r, alpha_s (N* = 51.2), w = -1, flat space, N_eff = 3.044 and cold dark matter.
It does not predict omega_b, omega_c, A_s, tau and theta (or H0). The three that set distances (omega_b, omega_c,
theta) are taken from a CMB-only fit (run_fit.py, e.g. fits/PR4_IHC_51.2.json) and frozen; A_s and tau do not
enter BAO or supernova distances and are held at placeholder values. Every late-universe data set is then a prediction
with nothing left to adjust:
  DESI     DESI DR2 BAO alone (13 points, full covariance)
  SDSS     pre-DESI BAO alone: 6dFGS, SDSS MGS, BOSS DR12 LRG (z = 0.38, 0.51), eBOSS DR16 LRG, ELG, QSO,
           Lya auto and Lya x QSO (BAO only, no f sigma8; the non-overlapping eBOSS DR16 set).
           Never combined with DESI: eBOSS and DESI overlap in sky and redshift.
  PP, U3, DY5, DOV   each supernova sample alone (Pantheon+, Union3, DES-Y5, DES-Dovekie); the absolute
           magnitude is marginalised analytically inside the likelihood (a supernova property, not cosmology).
For each set the script reports
  chi2_frozen   at the CMB best fit (zero freedom),
  chi2_cal      averaged over the CMB calibration uncertainty: -2 ln < L > over samples of
                (theta, omega_b, omega_c) from the CMB covariance (conditional on n_s when n_s is fixed),
  chi2 refits   of LCDM (Omega_m and H0 r_d free; Omega_m only for supernovae) and of w0waCDM to that
                set alone, so the cost of having no freedom is visible,
and the significance of each refit against the prediction (Wilks, k = number of refitted parameters).
Run it on the IHC calibration and on the LCDM calibration (fits/PR4_LCDM.json): LCDM calibrated on the CMB
also makes a zero-parameter prediction, and the two are compared on the same footing.

Usage: python predict_late.py CALIBRATION_JSON COVMAT [SETS] [NSAMP]
  COVMAT is used only if fits/cov_<calibration>.covmat (made by calib_cov.py, the fit's own covariance) is absent.
  e.g. python predict_late.py fits/PR4_IHC_51.2.json cov_PR4.covmat DESI,SDSS,PP,U3,DY5,DOV 300
Writes fits/predict_<calibration>.json
"""
import sys, os, json, warnings, numpy as np
warnings.filterwarnings('ignore', message='Input line 1 contained no data')
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy.stats import chi2 as chi2dist, norm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cobaya.model import get_model
import ihc_likes as L

SP = L.SP
calib, covf = sys.argv[1], sys.argv[2]
SETS = (sys.argv[3] if len(sys.argv) > 3 else 'DESI,SDSS,PP,U3,DY5,DOV').split(',')
NSAMP = int(sys.argv[4]) if len(sys.argv) > 4 else 300
rng = np.random.default_rng(1)

LIKES = {
    'DESI': {'bao.desi_dr2.desi_bao_all': None},
    'DESI_own': {'ihc_likes.DESIDR2BAO': None},          # our implementation, as a cross-check
    'SDSS': {'bao.sixdf_2011_bao': None, 'bao.sdss_dr7_mgs': None, 'bao.sdss_dr12_lrg_bao_dmdh': None,
             'bao.sdss_dr16_lrg_bao_dmdh': None, 'bao.sdss_dr16_bao_elg': None, 'bao.sdss_dr16_qso_bao_dmdh': None,
             'bao.sdss_dr16_baoplus_lyauto': None, 'bao.sdss_dr16_baoplus_lyxqso': None},
    'PP': {'sn.pantheonplus': None}, 'U3': {'sn.union3': None},
    'DY5': {'sn.desy5': None}, 'DOV': {'sn.desdovekie': None},
}
if os.environ.get('IHC_MOCK'):                        # mechanics test only (see code/cmb_full_covariance/README)
    LIKES['MOCK'] = {'mock_bao.MockBAO': None}
SN = {'PP', 'U3', 'DY5', 'DOV'}

tag = os.path.basename(calib)[:-5]
own = os.path.join(os.path.dirname(calib) or '.', f'cov_{tag}.covmat')
if os.path.exists(own):                   # the calibration's own covariance (calib_cov.py) replaces the generic one
    covf = own
cal = json.load(open(calib))
p0 = cal['params']
base = {'ombh2': p0['ombh2'], 'omch2': p0['omch2'], 'theta_MC_100': p0['theta_MC_100']}
nsfixed = cal['model'] in ('IHC', 'NS')
print(f"Calibration: {calib} ({cal['dataset']}, {cal['model']} {cal.get('value')}); covariance from {covf}")
print(f"  frozen: omega_b = {base['ombh2']:.5f}, omega_c = {base['omch2']:.5f}, 100 theta = {base['theta_MC_100']:.5f},"
      f" H0 = {p0['H0']:.2f}, Omega_m = {p0['omegam']:.4f}")

# ---- calibration covariance of (theta, omega_b, omega_c), conditional on n_s if n_s is fixed
def read_covmat(f):
    with open(f) as fh:
        names = fh.readline().lstrip('#').split()
    return names, np.loadtxt(f)
names, C = read_covmat(covf)
keep = ['theta_MC_100', 'ombh2', 'omch2']
ia = [names.index(k) for k in keep]
if nsfixed and 'ns' in names:
    ib = [names.index('ns')]
    Caa, Cab, Cbb = C[np.ix_(ia, ia)], C[np.ix_(ia, ib)], C[np.ix_(ib, ib)]
    Ccal = Caa - Cab @ np.linalg.solve(Cbb, Cab.T)
else:
    Ccal = C[np.ix_(ia, ia)]
print('  calibration sigma (theta, omega_b, omega_c):', np.sqrt(np.diag(Ccal)).round(6),
      '(conditional on n_s)' if nsfixed else '')
samples = rng.multivariate_normal([base[k] for k in keep], Ccal, size=NSAMP)

def make_model(likes):
    info = {'packages_path': SP + '/packages',
            'theory': {'camb': {'extra_args': dict(num_massive_neutrinos=1, nnu=3.044, theta_H0_range=[20, 100],
                                                   dark_energy_model='ppf')}},
            'likelihood': likes,
            'params': {'ombh2': {'prior': {'min': 0.005, 'max': 0.1}},
                       'omch2': {'prior': {'min': 0.01, 'max': 0.99}},
                       'theta_MC_100': {'prior': {'min': 0.5, 'max': 10}, 'drop': True},
                       'cosmomc_theta': {'value': 'lambda theta_MC_100: 1.e-2*theta_MC_100', 'derived': False},
                       'w': {'prior': {'min': -3, 'max': 1}}, 'wa': {'prior': {'min': -3, 'max': 2}},
                       'As': 2.1e-9, 'ns': 0.965, 'tau': 0.055, 'mnu': 0.06}}
    return get_model(info)

def chi2_at(model, ombh2, omch2, th, w=-1.0, wa=0.0):
    pt = {'ombh2': ombh2, 'omch2': omch2, 'theta_MC_100': th, 'w': w, 'wa': wa}
    if w + wa >= 0 or not (-3 <= w <= 1 and -3 <= wa <= 2):     # run_fit.py's W0WA prior box, plus w0 + wa < 0 (early matter era)
        return 1e10
    try:
        ll = model.loglike(pt, return_derived=False, make_finite=False)
    except Exception:
        return 1e10
    ll = np.sum(ll) if np.ndim(ll) else ll
    return -2 * float(ll) if np.isfinite(ll) else 1e10

def npoints(model):
    """Number of data points, and the redshifts of each BAO likelihood (printed, to check for overlaps)."""
    n = 0
    for name, like in model.likelihood.items():
        k = 0
        for attr in ('val', 'zcmb', 'zhel', 'mag', 'data'):
            v = getattr(like, attr, None)
            if v is None:
                continue
            try:
                k = len(v); break
            except TypeError:
                pass
        z = None
        d = getattr(like, 'data', None)
        try:
            z = sorted(set(np.round(np.asarray(d['z'] if hasattr(d, 'columns') else d[:, 0], float), 3)))
        except Exception:
            z = getattr(like, 'zs', None)
        if name.startswith(('bao.', 'ihc_likes.DESI')):
            print(f"    {name}: {k} points" + (f", z = {list(z)}" if z is not None else ''))
        n += k
    return n

NM = dict(method='Nelder-Mead', options={'xatol': 1e-6, 'fatol': 1e-4, 'maxiter': 4000})
results = {}
for S in SETS:
    model = make_model(LIKES[S])
    ob, oc, th = base['ombh2'], base['omch2'], base['theta_MC_100']
    c_frozen = chi2_at(model, ob, oc, th)
    cs = np.array([chi2_at(model, s[1], s[2], s[0]) for s in samples])     # samples are (theta, omega_b, omega_c)
    c_cal = float(-2 * (logsumexp(-cs / 2) - np.log(len(cs))))
    # refits to this set alone (omega_b held at the CMB value; for BAO, omega_c and theta move Omega_m and H0 r_d)
    if S in SN:
        fl = minimize(lambda x: chi2_at(model, ob, x[0], th), [oc], **NM)
        fw = minimize(lambda x: chi2_at(model, ob, x[0], th, x[1], x[2]), [fl.x[0], -0.9, -0.3], **NM)
        kL, kW = 1, 3
    else:
        fl = minimize(lambda x: chi2_at(model, ob, x[0], x[1]), [oc, th], **NM)
        fw = minimize(lambda x: chi2_at(model, ob, x[0], x[1], x[2], x[3]), [fl.x[0], fl.x[1], -0.9, -0.3], **NM)
        kL, kW = 2, 4
    def sig(d, k):
        return float(norm.isf((1 - chi2dist.cdf(max(d, 0), k)) / 2))
    r = {'n': npoints(model), 'chi2_frozen': c_frozen, 'chi2_cal': c_cal,
         'chi2_LCDM_refit': float(fl.fun), 'k_LCDM': kL, 'chi2_w0wa_refit': float(fw.fun), 'k_w0wa': kW,
         'w0wa': [float(fw.x[-2]), float(fw.x[-1])],
         'pull_vs_LCDM_refit_sigma': sig(c_cal - fl.fun, kL), 'pull_vs_w0wa_refit_sigma': sig(c_cal - fw.fun, kW)}
    results[S] = r
    print(f"\n{S}: N = {r['n']}")
    print(f"  prediction (zero freedom): chi2 = {c_frozen:.2f} frozen, {c_cal:.2f} with the CMB calibration error")
    print(f"  LCDM refit to {S} alone ({kL} par): chi2 = {fl.fun:.2f} -> prediction off by {r['pull_vs_LCDM_refit_sigma']:.2f} sigma")
    print(f"  w0wa refit to {S} alone ({kW} par): chi2 = {fw.fun:.2f} (w0 = {fw.x[-2]:.3f}, wa = {fw.x[-1]:.3f})"
          f" -> prediction off by {r['pull_vs_w0wa_refit_sigma']:.2f} sigma")

json.dump({'version': 3, 'calibration': calib, 'calib_chi2': cal.get('chi2_tot'), 'covmat': covf, 'frozen': base, 'H0': p0['H0'], 'omegam': p0['omegam'], 'sets': results},
          open(f'fits/predict_{tag}.json', 'w'), indent=1)
print(f"\nWrote fits/predict_{tag}.json")
