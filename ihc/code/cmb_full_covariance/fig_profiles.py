import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S = json.load(open('summary.json'))
lab = {'PR4': 'Planck PR4', 'PR4_DESI': 'PR4 + DESI DR2', 'PACT': 'P-ACT', 'PACT_LB': 'P-ACT + DESI DR2'}
col = {'PR4': 'C0', 'PR4_DESI': 'C2', 'PACT': 'C1', 'PACT_LB': 'C3'}
fig, ax = plt.subplots(figsize=(6.4, 4.2))
ax.axvspan(0.9546, 0.9653, color='0.85', label='model band (N* = 42–55.7)')
ax.axvline(0.9653, color='0.5', lw=0.8, ls=':')
x = np.linspace(0.952, 0.983, 300)
for ds, r in S.items():
    p = np.array(r['profile_points'])
    ax.plot(p[:, 0], p[:, 1], 'o', color=col[ds], ms=4)
    if 'profile_ns' in r:
        ax.plot(x, ((x - r['profile_ns'])/r['profile_sigma'])**2 + r['profile_chi2min'] - min(r['profile_chi2min'], r['lcdm_chi2']),
                color=col[ds], lw=1.2, label=f"{lab[ds]}: {r['profile_ns']:.4f} ± {r['profile_sigma']:.4f}")
    if 'IHC_55.7' in r:
        ax.plot(0.9653, r['IHC_55.7']['dchi2'], 's', mfc='none', color=col[ds], ms=8)
ax.set_xlim(0.952, 0.983); ax.set_ylim(-0.5, 12)
ax.set_xlabel(r'$n_s$'); ax.set_ylabel(r'$\Delta\chi^2$ (profile, $\Lambda$CDM)')
ax.legend(fontsize=7.5, loc='upper center'); ax.text(0.9528, 0.6, 'squares: the model at\nN* = 55.7 (instantaneous\nreheating)', fontsize=7)
plt.tight_layout(); plt.savefig('fig_ns_profiles.png', dpi=150); plt.savefig('fig_ns_profiles.pdf'); print('saved')
