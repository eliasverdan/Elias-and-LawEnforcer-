"""POST-RUN DIAGNOSTIC (NOT FROZEN, NOT SCORED): exact Bunch-Davies spread sigma_BD/H_end for the T-model backgrounds of
run 1 (pix_run1_bg_T_*.npz), at RI_k1's xi_end, with pix.py's own spread() (the T-model h_crit readings were truncated,
DEVIATIONS_PIX V2). Usage: py -3.11 -B pix_diag_tspread.py > pix_diag_tspread_output.txt"""
import math, sys
sys.dont_write_bytecode = True
import pix as P
MR = P.sm_setup()
M = P.matchings(); m = M['RI_k1']
pr = P.SL.Profile(m['x'], P.xi_of(m), 'i', lam_x=m['lam'])
for hs in P.HSTAR:
    for kind in ('E', 'T'):
        bg = P.load_bg(kind, hs)
        He = float(P.np.exp(P.np.interp(0.0, bg['N_inf'], P.np.log(bg['H_inf']))))
        xi_end = float(pr.at(min(0.5 * math.log(12 * He * He), pr.t1))['xi'])
        sp = P.spread(bg, xi_end)
        print(f'{kind} H_* {hs}: H_end {He:.4e} GeV, xi_end {xi_end:+.5f}, sigma_BD/H_end {math.sqrt(P.var_below(sp, 1.0)) / He:.4f}, '
              f'sigma(x<0.1)/H_end {math.sqrt(P.var_below(sp, 0.1)) / He:.4f}, h\'/h {sp["g"]:+.4f}', flush=True)
