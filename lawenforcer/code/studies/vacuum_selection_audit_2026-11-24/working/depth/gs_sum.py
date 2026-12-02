# Summary of the global multistart searches (gs_*.pkl).
import glob, pickle, re, numpy as np
def cl(t): return re.sub(r'np\.float64\(([^)]*)\)', r'', t)
seen = {}
for fn in ['gs_G_0_part1.pkl']+sorted(glob.glob('gs_G1_*.pkl'))+sorted(glob.glob('gs_G2_*.pkl')):
    try: outs = pickle.load(open(fn, 'rb'))
    except Exception: continue
    for o in outs:
        if fn.startswith('gs_G1_') and o['job'][1] >= 0.3 and o['job'][4] == '1': continue      # nodes misplaced in the strong-coupling region; redone in G2
        seen[o['job']] = o
print("%-38s %5s %6s | %-12s | %-34s | %-11s | %s" % ('job (Lb, lamN, pattern, fmax, c)', 'nodes', 'starts', 'D5 depth', 'envelope minimum over nodes: E/|D5 depth|, phi/Lb, direction', 'phi range', 'sphere minimum at the D5-min node / new directions'))
for job, o in seen.items():
    nd = o['nodes']; VD = o['V_D5_R3'] if o['lnD'] is not None else np.nan
    lnD = o['lnD']
    Es = [(n['E'], n) for n in nd]; Emin, nmin = min(Es, key=lambda t: t[0])
    ref = abs(VD) if np.isfinite(VD) else np.nan
    # D5-min node
    dn = [n for n in nd if n['label'].startswith('phi_D5min*e^0.0')]
    s_d = '-'
    if dn:
        n = dn[0]; s_d = "%s (%.0f%% of %d starts -> D5 orbit)" % ('D5' if n['minima'][0][5] and abs(n['minima'][0][0]-n['W_D5']) < 1e-6*abs(n['W_D5']) else 'non-D5: '+cl(n['minima'][0][2])[:90], 100*n['fracD5'], n['nstarts'])
    new = [(np.exp(n['lnphi']), n['minima'][0][0]/n['W_lib']-1) for n in nd if n['new']]
    print("%-38s %5d %6d | %-12.4e | E/|V_D5|=%8.3f at phi/Lb=%.4f [%s] | %.3g-%.3g | %s | new below library at (phi/Lb, rel. gain): %s" % (
        job, len(nd), sum(n['nstarts'] for n in nd), VD, Emin/ref if np.isfinite(ref) else np.nan, np.exp(nmin['lnphi']), 'D5' if nmin['minima'][0][5] else cl(nmin['minima'][0][2])[:90],
        np.exp(min(n['lnphi'] for n in nd)), np.exp(max(n['lnphi'] for n in nd)), s_d, ["(%.3f, %.1e)" % t for t in new]))
