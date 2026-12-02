"""Main-session cross-check of the GL-S referee's MUST-FIX M1 with GL-S's own code (read-only import).
Delta_iv at mu* for the fits F(0.7), F(0.75), F(0.8) at two E1 points (Lambda_b = 1e16).
Referee: F(0.7) about -0.003 to -0.004; F(0.75) +0.0009 to +0.0028; F(0.8) +0.010 to +0.013."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, math, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
GLS = str(_REPO / "code/studies/gl_mechanisms_2026-11-06/gls")
sys.path.insert(0, GLS)
import numpy as np
import gls_rg as gr

t0 = time.time()
S = gr.GLS('sigma')
LB = 1.0e16
PTS = [(0.5681, 'D', 0.6219327719), (0.5681, 'S', 1.0)]
for sin2 in (0.7, 0.75, 0.8):
    F = gr.fit_F(sin2)
    for fm, pat, lN in PTS:
        t1 = time.time()
        fam0 = [{'f': fm * gr.PATS[pat][i], 'y': (F['y'] if i == 2 else 0.0), 's': (F['s'] if i == 2 else 0.0)}
                for i in range(3)]
        su = S.run_up(gr.G0, fam0, LB)
        adm = bool(su.admissible and S.maxres < 1e-8)
        sd = S.run_down(su, lN * S.cN, LB)
        Gw = S.gw(sd, su)
        if Gw is None:
            print(f'F({sin2}) {fm} {pat} lN {lN}: no GW vacuum', flush=True)
            continue
        A = S.analyze(sd.sol(math.log(Gw['mustar'])))
        print(f"F({sin2}) y {F['y']:.4f} s {F['s']:+.4f} | {fm} {pat} lN {lN:.4f}: admissible {adm} "
              f"(max coupling {su.maxcoupling:.3f}); M_WR {Gw.get('MWR', float('nan')):.4e} B {Gw['B']:+.5f} | "
              f"Delta_ii {A['Delta_ii']:+.3e} Delta_iv {A['Delta_iv']:+.5f} ({A['lam_col_sector']}) "
              f"lam_up {A['lam_up']:+.4f} lam_dn {A['lam_dn']:+.4f} lam_col {A['lam_col']:+.4f}; {time.time() - t1:.0f} s",
              flush=True)
print(f'done in {time.time() - t0:.0f} s')
