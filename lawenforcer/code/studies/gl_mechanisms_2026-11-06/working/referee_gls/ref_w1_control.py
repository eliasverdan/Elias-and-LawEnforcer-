"""Referee (GL-S), item 6 control: W1 without Sigma (21-element PQ-neutral basis), own code, at W1's in-band points
(0.5681, S) and (0.5681, D), lambda_N = 1, Lambda_b = 1e16, y_3 = 0.458480; W1 R5: M_WR = 7.521e13 and 6.621e13 GeV.
Also the D-pattern band entry lambda_N = 0.6219327719 (W1 K3 scan), where M_WR should equal 1.7 m_R = 7.681e13 GeV.
Usage: python ref_w1_control.py"""
import sys, math, pathlib
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_lib as rl

M = rl.Model(with_sigma=False, beta_cache=HERE / 'ref_beta_rlp.pkl', verbose=False)
for pat, lN in (('S', 1.0), ('D', 1.0), ('D', 0.6219327719), ('S', 0.9211110535)):
    fam0 = [{'f': 0.5681 * rl.PATS[pat][i], 'y': (rl.YT if i == 2 else 0.0)} for i in range(3)]
    su = M.run_up(fam0, 1e16)
    sd = M.run_down(su, lN * M.cN, 1e16)
    G = M.gw(sd, su, 1e16)
    print(f"no Sigma, (0.5681, {pat}), lambda_N {lN}: mu* {G['mustar']:.6e} B {G['B']:.6e} M_WR {G['MWR']:.6e} GeV "
          f"(band upper edge 1.7 m_R = {1.7 * rl.MR:.6e})")
