"""Static figures for the report (matplotlib). Palette: reference instance of the dataviz skill (light mode).
F1 P0.2: max tr M^4 / tr M^4(D5) and the S-invertible competitor vs t = gR^2/g4^2.
F2 W1: V_4(D5) at m_R vs lambda_N, one line per Lambda_b (ordinal blue ramp).
F3 W1: Gildener-Weinberg M_WR vs lambda_N, one line per Lambda_b, with the m_R band.
F4 W1 (ii): doublet splitting portal(up) - portal(down) at D5 vs f_max, by Majorana pattern."""
import sys, json, glob, pathlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = pathlib.Path(__file__).resolve().parent
SURF, INK, INK2, MUTED, GRID, AXIS = '#fcfcfb', '#0b0b0b', '#52514e', '#898781', '#e1e0d9', '#c3c2b7'
CAT = ['#2a78d6', '#eb6834', '#1baf7a']
ORD = ['#86b6ef', '#5598e7', '#2a78d6', '#256abf', '#184f95', '#0d366b']   # ordinal blue, steps 250..700
plt.rcParams.update({'figure.facecolor': SURF, 'axes.facecolor': SURF, 'axes.edgecolor': AXIS, 'axes.labelcolor': INK2,
                     'xtick.color': MUTED, 'ytick.color': MUTED, 'text.color': INK, 'axes.grid': True, 'grid.color': GRID,
                     'grid.linewidth': 0.6, 'axes.spines.top': False, 'axes.spines.right': False, 'font.size': 9,
                     'legend.frameon': False, 'lines.linewidth': 2.0})
out = HERE.parent / 'figures'; out.mkdir(exist_ok=True)

# F1
d = json.load(open(HERE.parent / 'phase0' / 'p02_scan_output.json'))
fig, ax = plt.subplots(figsize=(6.2, 3.6))
tt = np.linspace(0.01, 10.5, 400)
ax.plot(tt, (15 + 8 * tt**2) / (15 + 12 * tt + 6 * tt**2), color=CAT[1], label='S-invertible decuplet (exact)')
ax.axhline(1.0, color=CAT[0], label='D5 (exact)')
for space, mk in (('decuplet', 'o'), ('Sym2(C8)', 's')):
    pts = [r for r in d if r['space'] == space]
    ax.plot([r['t'] for r in pts], [r['max'] / r['D5'] for r in pts], mk, ms=4.5, mfc=SURF, mec=INK2, mew=1.2, ls='none',
            label=f'multi-start maximum, {space}')
ax.axvspan(0.90, 1.28, color=GRID, alpha=0.9, lw=0)
ax.text(1.09, 1.31, 'physical\nrange', ha='center', va='top', color=INK2, fontsize=8)
ax.axvline(6.0, color=MUTED, lw=0.8, ls=':')
ax.text(6.1, 0.72, 'g_R² = 6 g₄²', color=INK2, fontsize=8)
ax.set_xlabel('t = g_R² / g₄²'); ax.set_ylabel('tr M⁴ / tr M⁴(D5) at fixed norm')
ax.set_title('P0.2: D5 maximises the gauge quartic only for g_R² < 6 g₄²', loc='left', fontsize=10)
ax.set_ylim(0.65, 1.32); ax.legend(loc='lower left', fontsize=8)
fig.tight_layout(); fig.savefig(out / 'F1_trM4_max_vs_ratio.png', dpi=180); plt.close(fig)

# W1 data
R = []
for f in sorted(glob.glob(str(HERE / 'w1_scan_out' / '*.jsonl'))):
    R += [json.loads(l) for l in open(f, encoding='utf-8')]
if R:
    LBS = sorted(set(r['Lb'] for r in R)); LNS = sorted(set(r['lambdaN'] for r in R) - {0.0})
    sel = lambda r: r['fmax'] == 0.1 and r['pattern'] == 'H'
    # F2: V_4(D5) at m_R is negative at every grid point, so its depth -V_4 is plotted on a log axis
    fig, ax = plt.subplots(figsize=(6.2, 3.8))
    for i, Lb in enumerate(LBS):
        pts = sorted([(r['lambdaN'], -r['VD5_mR']) for r in R if r['Lb'] == Lb and sel(r) and r['lambdaN'] > 0])
        if pts:
            ax.plot([p[0] for p in pts], [p[1] for p in pts], color=ORD[i], marker='o', ms=4, label=f'Λ_b = {Lb:.1e} GeV')
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('λ_N at Λ_b')
    ax.set_ylabel('−V₄(D5) at m_R, unit |φ|')
    ax.set_title('W1: the D5 quartic at m_R is negative everywhere (f_max = 0.1, H)', loc='left', fontsize=10)
    ax.legend(fontsize=7.5, loc='upper right'); fig.tight_layout(); fig.savefig(out / 'F2_VD5_at_mR.png', dpi=180); plt.close(fig)
    # F3: the most favourable Majorana pattern (D, f_max = 0.5681) at the grid points; the K3 scan continues the
    # Lambda_b = 1e16 curve beyond the natural range (dashed). Class A (lambda_N = 0) is off the log axis.
    selD = lambda r: r['fmax'] == 0.5681 and r['pattern'] == 'D'
    fig, ax = plt.subplots(figsize=(6.2, 3.8))
    ax.axhspan(0.6 * 4.518e13, 1.7 * 4.518e13, color=GRID, lw=0)
    ax.text(0.0012, 4.4e13, 'm_R band, 0.6–1.7 m_R', color=INK2, fontsize=8, va='center')
    ax.axvline(1.0, color=MUTED, lw=0.8, ls=':')
    ax.text(1.15, 2.0e18, 'natural range\nends at λ_N = 1', color=INK2, fontsize=7.5, va='top')
    for i, Lb in enumerate(LBS):
        pts = sorted([(r['lambdaN'], r['GW']['MWR']) for r in R if r['Lb'] == Lb and selD(r) and r['lambdaN'] > 0
                      and r['GW'] and 'MWR' in r['GW'] and r['GW']['flatD5first']])
        if pts:
            ax.plot([p[0] for p in pts], [p[1] for p in pts], color=ORD[i], marker='o', ms=4, label=f'Λ_b = {Lb:.1e} GeV')
    k3 = json.load(open(HERE / 'k3_scan_output.json'))
    for r in k3:
        if r['Lb'] == 1.0e16 and r['fmax'] == 0.5681 and r['pattern'] == 'D':
            cv = [(c[0], c[1]) for c in r['curve'] if c[1] is not None and c[0] >= 1.0]
            ax.plot([c[0] for c in cv], [c[1] for c in cv], color=ORD[0], ls='--', lw=1.5,
                    label='Λ_b = 1.0e16, beyond the natural range')
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('λ_N at Λ_b'); ax.set_ylabel('M_WR from the GW vacuum (GeV)')
    ax.set_title('W1: Gildener–Weinberg scale, degenerate f = 0.5681', loc='left', fontsize=10)
    ax.legend(fontsize=7, loc='upper right', bbox_to_anchor=(1.0, 0.86)); fig.tight_layout()
    fig.savefig(out / 'F3_GW_scale.png', dpi=180); plt.close(fig)
    # F4: the split depends only on the third family (the only one with a Dirac coupling), so the three Majorana
    # patterns give the same curve; one series is drawn, at two boundary scales.
    up = [0, 2, 4, 6]; dn = [1, 3, 5, 7]
    fig, ax = plt.subplots(figsize=(6.2, 3.6))
    for i, Lb in enumerate((1.0e16, 2.435e18)):
        pts = []
        for r in R:
            if r['pattern'] == 'H' and r['Lb'] == Lb and r['lambdaN'] == 0.1 and 'Phi_block' in r['P2']:
                Bm = np.array(r['P2']['Phi_block'])
                pts.append((r['fmax'], np.mean(np.diag(Bm)[up]) - np.mean(np.diag(Bm)[dn])))
        pts.sort()
        if pts:
            ax.plot([p[0] for p in pts], [p[1] for p in pts], color=CAT[i], marker='o', ms=4, label=f'Λ_b = {Lb:.1e} GeV')
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('third-family Majorana coupling f₃ = f_max at m_R')
    ax.set_ylabel('portal(up) − portal(down) at D5')
    ax.set_title('W1 (ii): the up-type doublet is the heavier one (λ_N = 0.1)', loc='left', fontsize=10)
    ax.legend(fontsize=7.5, loc='upper left'); fig.tight_layout(); fig.savefig(out / 'F4_doublet_splitting.png', dpi=180); plt.close(fig)
print('figures written to', out)
