import os
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
rows = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'weyl_spectra.npy'))
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for eta, ls in ((1e-4, '-'), (1e-3, '--'), (3e-3, ':')):
    xv = np.sqrt(6)*np.arcsinh(1/np.sqrt(6*eta)); x = np.linspace(0, xv, 4000)
    ax[0].plot(x - xv, (1 - 6*eta*np.sinh(x/np.sqrt(6))**2)**2, ls, label=fr'$\eta={eta:g}$')
xs = np.linspace(-14, 0, 500); ax[0].plot(xs, (1 - np.exp(np.sqrt(2/3)*xs))**2, 'k', lw=0.8, alpha=0.6, label='Starobinsky (mirrored)')
ax[0].set_xlim(-14, 0.2); ax[0].set_ylim(0, 1.08); ax[0].set_xlabel(r'$\varphi-\varphi_{\rm vac}$  $[M_P]$'); ax[0].set_ylabel(r'$U/U_0$')
ax[0].legend(fontsize=7, loc='lower left'); ax[0].set_title('Einstein-gauge potential of the twisted field', fontsize=9)
ax[1].axvspan(0.9649-0.0084, 0.9649+0.0084, color='C0', alpha=0.08)
ax[1].axvspan(0.9649-0.0042, 0.9649+0.0042, color='C0', alpha=0.15, label=r'Planck 2018 $1\sigma$, $2\sigma$')
N = np.linspace(42, 62, 41); ax[1].plot(1 - 2/(N + 2), 11.53/(N + 2)**2, 'k-', lw=0.8, alpha=0.6, label=r'Starobinsky, $N_*=42$–62')
for eta, mk, col in ((1e-4, 'o', 'C3'), (1e-3, 's', 'C1'), (3e-3, '^', 'C2')):
    sel = rows[rows[:, 0] == eta]
    ax[1].plot(sel[:, 2], sel[:, 3], mk, color=col, label=fr'MS, $\eta={eta:g}$, $N_*=50,55,60$')
ax[1].axhline(0.036, color='gray', ls='--', lw=0.8); ax[1].text(0.9662, 0.040, 'BK18: $r<0.036$ (95%)', fontsize=7)
ax[1].axhline(1e-3, color='gray', ls=':', lw=0.8); ax[1].text(0.9532, 1.1e-3, r'LiteBIRD/CMB-S4 $\sigma(r)\sim10^{-3}$', fontsize=7)
ax[1].set_yscale('log'); ax[1].set_xlim(0.952, 0.975); ax[1].set_ylim(5e-4, 0.06)
ax[1].set_xlabel(r'$n_s$'); ax[1].set_ylabel(r'$r$'); ax[1].legend(fontsize=6.5, loc='upper left')
plt.tight_layout(); plt.savefig('fig_weyl.pdf'); print('saved')
