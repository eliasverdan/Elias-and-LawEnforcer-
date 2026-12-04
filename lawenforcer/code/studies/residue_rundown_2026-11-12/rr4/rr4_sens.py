"""rr4_sens.py - sensitivity of the D5-first region to the heavy partner's mass (post-freeze stress test).

rr4_diag.py shows that the order D5 / LK is reversed, relative to the record's leading log, by stage 1: the interval
M_H < mu < M_s in which the heavy partner's loops act. Its length is t_H = ln(M_s^2/M_H^2), M_H^2 = |dm^2|/sqrt x,
and |dm^2| = c n_f f^2 M_s^2/(8 pi^2) with c an O(1) number the record does not compute (HG/NOTE.md l.355: "x O(1)";
the grids use c = 1, rc6d's convention). This script varies c. It runs rr4_scan.run_point unchanged except for
that one factor: the module source is loaded with the line defining dm2 multiplied by p['dmfac'] (asserted to be
found exactly once), so rr4_scan.py itself is not edited.
Usage: python -B rr4_sens.py > rr4_sens_runK_output.txt
"""
import types, pathlib
import numpy as np

src = pathlib.Path(__file__).with_name('rr4_scan.py').read_text()
old = "    dm2 = nf * f ** 2 / (8 * np.pi ** 2)"
assert src.count(old) == 1
R = types.ModuleType('rr4_scan_dmfac')
exec(compile(src.replace(old, "    dm2 = p.get('dmfac', 1.0) * nf * f ** 2 / (8 * np.pi ** 2)"), 'rr4_scan_dmfac', 'exec'), R.__dict__)

S = R.Setup(verbose=False, with_noY=True)
CS = (0.5, 1.0, 2.0, 4.0, 8.0, 32.0)
print('rr4_sens: first direction and t_c against c, |dm^2| = c n_f f^2 M_s^2/(8 pi^2); g^2 = 0.5, w20 = 0.')
print('entry: first direction (D5 / LK / KBr / other) t_c [t_H]; "D5" only if the global minimiser at t_c is on D5\'s orbit')
ABB = {'KB-real': 'KBr', 'rank-2': 'r2', 'rank-2-real': 'r2r'}
for fg, nf in ((1.0, 3), (1.633, 3)):
    for Y in ('a', 'c'):
        print(f"\nf/g {fg}, n_f {nf}, singlet variant Y{Y}")
        print('    x   |y|/g |' + ''.join(f"   c = {c:<12}" for c in CS))
        for x in (0.1, 0.05, 0.02):
            for yg in (1.07, 2.0):
                cells = []
                for c in CS:
                    r = R.run_point(S, dict(g2=0.5, yg=yg, fg=fg, nf=nf, x=x, w20=0.0, Y=Y, dmfac=c))
                    fr = r['first']
                    if (not r['crossing']) and r['t_end'] < r['L'] - 1e-9:
                        lab = 'brk'
                    elif fr['isD5']:
                        lab = 'D5'
                    elif fr['nearest_dist'] < 1e-3:
                        lab = ABB.get(fr['nearest_named'], fr['nearest_named'])
                    else:
                        lab = 'oth'
                    cells.append(f" {lab:>3s} {r['t_c']:5.2f} [{r['tH']:4.2f}]")
                print(f"  {x:5.2f} {yg:5.2f}  |" + ''.join(cells), flush=True)
print('\nrr4_sens DONE')
