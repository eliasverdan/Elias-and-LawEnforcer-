"""Summarise the full-covariance fits: n_s profiles and the model's Delta chi^2."""
import json, glob, os, numpy as np
def ns_of(N): return 1 - 2/(N + 1.95)      # as in ihc_likes.py (kept local: no cobaya needed to summarise)
DS = {'PR4': 'Planck PR4 (lowT + lowE + CamSpec + lensing)',
      'PR4L': 'Planck PR4 with PR4 lensing',
      'ACT': 'ACT DR6 alone (tau prior)',
      'PR4_DESI': 'Planck PR4 + DESI DR2 BAO',
      'PR4L_DESI': 'Planck PR4 (PR4 lensing) + DESI DR2 BAO',
      'PR4_DESI_PP': 'Planck PR4 + DESI DR2 + Pantheon+',
      'PR4_DESI_U3': 'Planck PR4 + DESI DR2 + Union3',
      'PR4_DESI_DY5': 'Planck PR4 + DESI DR2 + DES-Y5',
      'PR4_DESI_DOV': 'Planck PR4 + DESI DR2 + DES-Dovekie',
      'PACT': 'P-ACT (Planck cut + ACT DR6 + lowT + Sroll2 + lensing)',
      'PACT_LB': 'P-ACT + DESI DR2 BAO',
      'PACT_LB_DY5': 'P-ACT + DESI DR2 + DES-Y5',
      'P4ACT': 'P-ACT with PR4 CamSpec as the Planck part (SPA-like)',
      'PACT_NOLOWTT': 'P-ACT without Planck low-l TT (diagnostic)',
      'PR4A_DESI': 'Planck PR4 + ACT DR6/PR4 lensing + DESI DR2 BAO (DESI DR2 choice)',
      'PACTA_LB': 'P-ACT + ACT DR6/PR4 lensing + DESI DR2 BAO (ACT P-ACT-LB)'}
def load(f):
    d = json.load(open(f))
    c = sum(v for k, v in d['chi2_parts'].items() if '.' in k or 'ihc_likes' in k)
    c += d.get('chi2_gauss', 0.0)          # Gaussian nuisance priors (fits from 7 Oct on); 0 for older fits
    return c, d['params']
out = {}
for ds, name in DS.items():
    fs = {os.path.basename(f)[len(ds)+1:-5]: f for f in glob.glob(f'fits/{ds}_*.json')
          if not os.path.basename(f)[len(ds)+1:].startswith(('DESI', 'LB', 'PP', 'U3', 'DY5', 'DOV', 'NOLOWTT')) and 'WRONG' not in f}
    # only fits made by the current run_fit.py (they record the Gaussian-prior chi2); older fits use a different
    # chi2 definition and are left out rather than mixed in
    old = sorted(k for k, f in fs.items() if 'chi2_gauss' not in json.load(open(f)))
    if old:
        print(f"note {ds}: older-format fits left out: {old}")
    fs = {k: f for k, f in fs.items() if k not in old}
    if 'LCDM' not in fs: continue
    c0, p0 = load(fs['LCDM'])
    prof = [(p0['ns'], c0)] + [(float(k[3:]), load(f)[0]) for k, f in fs.items() if k.startswith('NS_')]
    prof.sort()
    ns, c = np.array(prof).T
    res = {'name': name, 'lcdm_chi2': c0, 'lcdm_ns': p0['ns'], 'H0': p0['H0'], 'omegam': p0['omegam'], 'tau': p0['tau']}
    if len(ns) >= 3:
        a, b, cc = np.polyfit(ns, c, 2)
        nsb = -b/(2*a); sig = 1/np.sqrt(a); cmin = cc - b*b/(4*a)
        res.update(profile_ns=nsb, profile_sigma=sig, profile_chi2min=cmin,
                   profile_scatter=float(np.std(c - np.polyval([a, b, cc], ns))))
    else:
        cmin = c0
    cref = min(cmin, c0)
    res['profile_points'] = [(float(x), float(y - cref)) for x, y in zip(ns, c)]
    NSTARS = sorted({k.split('_')[1] for k in fs if k.startswith(('IHC_', 'IHCW_', 'IHCTHAW_'))}, key=float, reverse=True)
    for k in [f'IHC_{n}' for n in NSTARS] + ['IHCfree']:
        if k in fs:
            ck, pk = load(fs[k])
            res[k] = {'dchi2': ck - cref, 'ns': pk.get('ns', ns_of(float(k.split('_')[1])) if '_' in k else np.nan), 'Nstar': pk.get('Nstar_out'), 'H0': pk['H0']}
    if 'W0WA_seedB' in fs and (('W0WA' not in fs) or load(fs['W0WA_seedB'])[0] < load(fs['W0WA'])[0]):
        res['W0WA_seedB_lower'] = True       # the second start (near DESI's own best fit) found the lower minimum
        fs['W0WA'] = fs['W0WA_seedB']
    if 'W0WA_seedB' in fs:
        res['W0WA_seedB_dchi2'] = load(fs['W0WA_seedB'])[0] - c0
    if 'W0WA' in fs:                      # LCDM minus w0waCDM: how much the data want evolving dark energy
        cw, pw = load(fs['W0WA'])
        res['W0WA'] = {'dchi2': cw - cref, 'w0': pw.get('w'), 'wa': pw.get('wa'), 'ns': pw.get('ns'), 'H0': pw['H0']}
        for n in NSTARS:                  # the model's n_s with w0wa free, against w0waCDM with n_s free
            if f'IHCW_{n}' not in fs: continue
            ci, pi = load(fs[f'IHCW_{n}'])
            res[f'IHCW_{n}'] = {'dchi2_vs_W0WA': ci - cw, 'dchi2_vs_LCDM': ci - cref,
                                'w0': pi.get('w'), 'wa': pi.get('wa'), 'H0': pi['H0'], 'omegam': pi['omegam']}
    if 'THAW' in fs:                      # thawing quintessence (w >= -1, one parameter w0) against LCDM
        # w0 = -1 is on the prior boundary, so Delta chi2 is distributed as 1/2 chi2_0 + 1/2 chi2_1 (Chernoff):
        # one-sided, sigma = sqrt(Delta chi2). The framework (w = -1, n_s fixed) against THAW has 2 extra
        # parameters, one on a boundary: 1/2 chi2_1 + 1/2 chi2_2.
        from scipy.stats import chi2 as C2, norm
        ct, pt = load(fs['THAW'])
        d = cref - ct
        res['THAW'] = {'dchi2_vs_LCDM': ct - cref, 'sigma': float(np.sqrt(max(d, 0))), 'w0': pt.get('w'),
                       'ns': pt.get('ns'), 'H0': pt['H0'], 'omegam': pt['omegam']}
        for n in NSTARS:
            key = 'framework_vs_THAW' if n == '51.2' else f'framework_vs_THAW_{n}'
            if f'IHC_{n}' in fs:
                dd = load(fs[f'IHC_{n}'])[0] - ct
                p = 0.5*C2.sf(max(dd, 0), 1) + 0.5*C2.sf(max(dd, 0), 2)
                res['THAW'][key] = {'dchi2': dd, 'sigma': float(norm.isf(p/2))}
            if f'IHCTHAW_{n}' in fs:          # the model's n_s with thawing dark energy, against the model with w = -1
                ci, pi = load(fs[f'IHCTHAW_{n}'])
                res[f'IHCTHAW_{n}'] = {'dchi2_vs_IHC': ci - load(fs[f'IHC_{n}'])[0] if f'IHC_{n}' in fs else np.nan,
                                       'dchi2_vs_THAW': ci - ct, 'w0': pi.get('w'), 'H0': pi['H0'], 'omegam': pi['omegam']}
    out[ds] = res
json.dump(out, open('summary.json', 'w'), indent=1)
for ds, r in out.items():
    print(f"\n== {r['name']}")
    print(f"  LCDM best fit: n_s = {r['lcdm_ns']:.4f}, H0 = {r['H0']:.2f}, Om = {r['omegam']:.4f}, tau = {r['tau']:.4f}, chi2 = {r['lcdm_chi2']:.2f}")
    if 'profile_ns' in r:
        print(f"  n_s profile: {r['profile_ns']:.4f} +- {r['profile_sigma']:.4f} (fit scatter {r['profile_scatter']:.2f})")
    print('  profile Delta chi2:', [(round(x, 4), round(y, 2)) for x, y in r['profile_points']])
    for k in sorted([k for k in r if k.startswith('IHC_')], key=lambda k: -float(k[4:])) + ['IHCfree']:
        if k in r:
            m = r[k]; print(f"  {k}: Delta chi2 = {m['dchi2']:+.2f}  (n_s = {m['ns']:.4f}, N* = {m['Nstar']}, H0 = {m['H0']:.2f})")
    if 'W0WA' in r:
        m = r['W0WA']; print(f"  W0WA: Delta chi2 = {m['dchi2']:+.2f} vs LCDM  (w0 = {m['w0']:.3f}, wa = {m['wa']:.3f}, n_s = {m['ns']:.4f})")
    if 'THAW' in r:
        m = r['THAW']
        print(f"  THAW (thawing quintessence, w >= -1): Delta chi2 = {m['dchi2_vs_LCDM']:+.2f} vs LCDM, {m['sigma']:.1f} sigma "
              f"(one-sided)  (w0 = {m['w0']:.3f}, n_s = {m['ns']:.4f}, Om = {m['omegam']:.4f})")
        for key in [k for k in m if k.startswith('framework_vs_THAW')]:
            print(f"  framework{key[17:] or '_51.2'} (n_s fixed, w = -1) vs THAW: Delta chi2 = {m[key]['dchi2']:+.2f}, "
                  f"{m[key]['sigma']:.1f} sigma (2 parameters, one on a boundary)")
    for k in sorted(k for k in r if k.startswith('IHCTHAW_')):
        m = r[k]
        print(f"  {k} (model n_s, thawing): {m['dchi2_vs_IHC']:+.2f} vs IHC (w = -1), "
              f"{m['dchi2_vs_THAW']:+.2f} vs THAW (the n_s cost with thawing allowed)  (w0 = {m['w0']:.3f})")
    for k in sorted(k for k in r if k.startswith('IHCW_')):
        m = r[k]
        print(f"  {k} (model n_s, w0wa free): Delta chi2 = {m['dchi2_vs_W0WA']:+.2f} vs W0WA (the n_s cost with "
              f"dark energy free), {m['dchi2_vs_LCDM']:+.2f} vs LCDM  "
              f"(w0 = {m['w0']:.3f}, wa = {m['wa']:.3f}, Om = {m['omegam']:.4f})")
    if 'W0WA_seedB_dchi2' in r:
        print(f"  W0WA second start (seed B): Delta chi2 = {r['W0WA_seedB_dchi2']:+.2f} vs LCDM fit"
              f"{' (lower: used above)' if r.get('W0WA_seedB_lower') else ' (not lower: first start kept)'}")
