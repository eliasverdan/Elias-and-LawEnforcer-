# Tabulate res_*.pkl files.  usage: py -3.11 tab.py res_A.pkl res_B.pkl ...
import sys, pickle, numpy as np
MR = 4.518e13
print("%-6s %-9s %-5s %-9s %-10s %-4s %-9s %-3s %-9s %-9s %-9s %-5s %-24s %-10s %-6s" % (
    'mode', 'Lb', 'lamN', 'pattern', 'mu*', 'D5', 'Hmin', '#0', 'sextHmin', 'smallH+', 'B', 'toD5', 'best non-D5 (V, start)', 'M_WR', '/m_R'))
for fn in sys.argv[1:]:
    mode = fn.split('_')[1]
    for (Lb, lam, pat, fm), o in pickle.load(open(fn, 'rb')):
        if 'mu_star' not in o:
            print("%-6s %-9.3e %-5g %s %g  FAIL %s" % (mode, Lb, lam, pat, fm, o.get('fail'))); continue
        gw = o['gw']; sx = gw.get('sext_block_eigs')
        bn = o.get('best_nonD5_at_star')
        print("%-6s %-9.3e %-5g %-9s %-10.4e %-4s %-9.1e %-3d %-9s %-9.3e %-9.3e %-5.0f %-24s %-10.4e %-6.3f%s" % (
            mode, Lb, lam, '%s %g' % (pat, fm), o['mu_star'], 'Y' if o['first_is_D5'] else 'NO', o['hess_min'], o['n_zero'],
            ('%.3e' % sx[0]) if sx is not None else '-', o['hess_smallest_pos'], gw['B'], 100*o['frac_starts_to_D5'],
            ('%.2e %s' % (bn[0], bn[1][:13])) if bn else '-', o.get('M_WR', np.nan), o.get('M_WR', np.nan)/MR,
            '' if o['first_is_D5'] else '  FIRST=' + o['first']))
