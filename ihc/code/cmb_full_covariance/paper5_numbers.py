"""Every number in paper 5's data tables, from summary.json and fits/ (fresh run, 9-11 Oct 2026).

Conformal benchmark N* = 50.0 (n_s = 0.9615) first, window N* = 51.2 (n_s = 0.9624) second.
Pulls: sqrt(dchi2) for one parameter; Wilks chi2 probability with k parameters -> two-sided Gaussian equivalent;
a parameter on a boundary (thawing) uses Chernoff's mixture and is one-sided.
"""
import json, os, numpy as np
from scipy.stats import chi2, norm

HERE = os.path.dirname(os.path.abspath(__file__))
S = json.load(open(os.path.join(HERE, 'summary.json')))
F = lambda t: json.load(open(os.path.join(HERE, 'fits', t + '.json')))
C, W = '50.0', '51.2'

def wilks(d, k):
    if d <= 0: return 0.0
    return norm.isf(chi2.sf(d, k) / 2)
def p1(d): return np.sqrt(max(d, 0.0))
def ns(k):
    s = S[k]
    return (f"{s['profile_ns']:.4f} +- {s['profile_sigma']:.4f}" if 'profile_ns' in s else f"{s['lcdm_ns']:.4f}")

print('== Table cmb: framework vs LCDM, CMB alone')
for k, lab in [('PR4', 'PR4'), ('PR4L', 'PR4L'), ('ACT', 'ACT DR6 alone'), ('PACT', 'P-ACT'), ('P4ACT', 'P4ACT')]:
    c, w = S[k]['IHC_' + C]['dchi2'], S[k]['IHC_' + W]['dchi2']
    print(f"  {lab:<16} n_s {ns(k):<20} conformal {c:+6.2f} ({p1(c):.1f}s)   window {w:+6.2f} ({p1(w):.1f}s)")

print('\n== Table late: zero-parameter predictions (pull vs LCDM refit to the set alone)')
sets = [('DESI', 'DESI DR2 BAO'), ('SDSS', 'SDSS/eBOSS BAO'), ('PP', 'Pantheon+'), ('U3', 'Union3'), ('DY5', 'DES-Y5'), ('DOV', 'DES-Dovekie')]
P = {}
for cal in ('PR4', 'PR4L', 'PACT'):
    for m in ('IHC_' + C, 'IHC_' + W, 'LCDM'):
        P[cal, m] = F(f'predict_{cal}_{m}')['sets']
for s, lab in sets:
    ref = P['PR4', 'LCDM'][s]
    row = f"  {lab:<16} N={ref['n']:<5} refit {ref['chi2_LCDM_refit']:8.2f} |"
    for cal in ('PR4', 'PR4L', 'PACT'):
        row += f" {cal}: F {P[cal, 'IHC_' + C][s]['pull_vs_LCDM_refit_sigma']:.1f} (win {P[cal, 'IHC_' + W][s]['pull_vs_LCDM_refit_sigma']:.1f}) / L {P[cal, 'LCDM'][s]['pull_vs_LCDM_refit_sigma']:.1f} |"
    print(row)
for cal in ('PR4', 'PR4L', 'PACT'):
    print(f"  calibration {cal}: Omega_m F(conf) {F(f'predict_{cal}_IHC_{C}')['omegam']:.4f}, F(win) {F(f'predict_{cal}_IHC_{W}')['omegam']:.4f}, LCDM {F(f'predict_{cal}_LCDM')['omegam']:.4f}")

print('\n== Table joint: framework (n_s fixed, w = -1) vs LCDM and vs w0waCDM (3 parameters)')
joint = [('PR4_DESI', 'PR4 + DESI'), ('PR4L_DESI', 'PR4L + DESI'), ('PR4A_DESI', 'PR4 + ACT lensing + DESI'),
         ('PR4_DESI_PP', 'PR4 + DESI + Pantheon+'), ('PR4_DESI_U3', 'PR4 + DESI + Union3'),
         ('PR4_DESI_DY5', 'PR4 + DESI + DES-Y5'), ('PR4_DESI_DOV', 'PR4 + DESI + DES-Dovekie'),
         ('PACT_LB', 'P-ACT + DESI'), ('PACTA_LB', 'P-ACT-LB'), ('PACT_LB_DY5', 'P-ACT + DESI + DES-Y5')]
for k, lab in joint:
    s = S[k]; c, w = s['IHC_' + C]['dchi2'], s['IHC_' + W]['dchi2']
    vw = ''
    if 'W0WA' in s:
        dw = s['W0WA']['dchi2']
        vw = f"| vs w0wa: conf {wilks(c - dw, 3):.1f}s, win {wilks(w - dw, 3):.1f}s; LCDM vs w0wa {wilks(-dw, 2):.1f}s (dchi2 {dw:+.2f})"
    print(f"  {lab:<26} n_s {ns(k):<20} conf {c:+6.2f} ({p1(c):.1f}s)  win {w:+6.2f} ({p1(w):.1f}s) {vw}")

print('\n== Table thaw')
for k, lab in joint:
    s = S[k]
    if 'THAW' not in s: continue
    t = s['THAW']
    fc = s['THAW'].get('framework_vs_THAW_' + C, {}); fw = s['THAW'].get('framework_vs_THAW', {})
    ihct = s.get('IHCTHAW_' + C, {}); ihctw = s.get('IHCTHAW_' + W, {})
    print(f"  {lab:<26} thaw vs LCDM {t['sigma']:.1f}s (dchi2 {t['dchi2_vs_LCDM']:+.2f}, w0 {t['w0']:.3f}) | w0wa vs LCDM {wilks(-s['W0WA']['dchi2'], 2):.1f}s"
          f" | framework vs thaw: conf {fc.get('sigma', float('nan')):.1f}s, win {fw.get('sigma', float('nan')):.1f}s"
          f" | n_s cost with thawing: conf {ihct.get('dchi2_vs_THAW', float('nan')):+.2f}, win {ihctw.get('dchi2_vs_THAW', float('nan')):+.2f}")

print('\n== Table ihcw: the n_s cost with w = -1 and with w0, wa free')
for k, lab in joint:
    s = S[k]
    if 'IHCW_' + C not in s: continue
    c = s['IHC_' + C]['dchi2']; cw = s['IHCW_' + C]['dchi2_vs_W0WA']
    w = s['IHC_' + W]['dchi2']; ww = s.get('IHCW_' + W, {}).get('dchi2_vs_W0WA', float('nan'))
    print(f"  {lab:<26} w=-1: conf {c:+6.2f} ({p1(c):.1f}s) win {w:+6.2f} ({p1(w):.1f}s) | w0wa free: conf {cw:+6.2f} ({p1(cw):.1f}s)"
          f" win {ww:+6.2f} ({p1(ww):.1f}s) | n_s LCDM {s['lcdm_ns']:.4f} / w0wa {s['W0WA']['ns']:.4f}")

print('\n== Table split: framework (conformal) minus LCDM by likelihood (direct LCDM fits)')
for k in ('PACT', 'P4ACT', 'PR4'):
    a, b = F(f'{k}_IHC_{C}'), F(f'{k}_LCDM')
    pa, pb = a['chi2_parts'], b['chi2_parts']
    parts = {n: pa[n] - pb[n] for n in pa if n in pb and n != 'chi2__CMB' and n != 'chi2__SN'}
    tot = a['chi2_tot'] - b['chi2_tot']
    print(f"  {k}: total {tot:+.2f} (gauss priors {a['chi2_gauss'] - b['chi2_gauss']:+.2f}); summary dchi2 {S[k]['IHC_' + C]['dchi2']:+.2f}")
    for n, v in parts.items(): print(f"     {n:<50} {v:+.2f}")

print('\n== N* free')
for k in ('PR4', 'PR4_DESI', 'PR4A_DESI', 'PACT', 'PACT_LB', 'PACTA_LB'):
    print(f"  {k:<10} N* = {S[k]['IHCfree']['Nstar']:.1f}, n_s = {S[k]['IHCfree']['ns']:.4f}")
print('\n== Instantaneous reheating (N* = 55.6)')
for k in ('PR4', 'PR4_DESI', 'PACT', 'PACT_LB', 'PACTA_LB'):
    d = S[k]['IHC_55.6']['dchi2']; print(f"  {k:<10} dchi2 {d:+.2f} ({p1(d):.1f}s)")
