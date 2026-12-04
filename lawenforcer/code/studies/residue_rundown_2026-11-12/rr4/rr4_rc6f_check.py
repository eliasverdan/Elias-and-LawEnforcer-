"""rr4_rc6f_check.py - the record's own code (copies of referee_checks/rc6_common.py and rc6f_singlet.py, unchanged)
asked a question its driver did not ask: is "D5 is the vacuum" monotone in the singlet weight w?

rc6f's need() tests w = 3000 first and reports "never (w <= 3000)" if D5 is not the vacuum THERE; only otherwise does
it bisect. That is right only if D5-first is monotone in w. Here vacuum() - rc6f's function, the leading log with the
singlet's F-term in the light mode's scalar loops (sF = 1), no singlet loop (sY = 0), s = 1, baseline couplings - is
called on a ladder of w at fixed x. The definitions (class Q, starts, name_of, vacuum) are taken from the copy's
source up to its driver loop, which is not run. Usage: python -B rr4_rc6f_check.py > rr4_rc6f_check_runK_output.txt
"""
import pathlib
import numpy as np

src = pathlib.Path(__file__).with_name('rc6f_singlet_copy.py').read_text()
cut = src.index('print("\\nrc6f  singlet weight w')
ns = {}
exec(compile(src[:cut], 'rc6f_singlet_copy(definitions only)', 'exec'), ns)
vacuum = ns['vacuum']

print('rr4_rc6f_check: rc6f.vacuum(x, s = 1, w, sF, sY = 0) on a ladder of w (|y|/g = sqrt(w/30)); baseline couplings')
print('(g^2 0.5, f = g, n_f 3). Output of vacuum(): regime, t_c, name of the first direction.')
for x in (0.1, 0.05):
    for sF in (1, 0):
        print(f"\nx = {x}, sF = {sF} ({'F-term in the scalar loops' if sF else 'tree-level F-term only (rc6e)'}):")
        for w in (17.0, 34.3, 60.0, 120.0, 300.0, 1000.0, 3000.0):
            reg, t, name = vacuum(x, 1, w, sF, 0)
            print(f"   w {w:7.1f} (|y|/g {np.sqrt(w / 30):5.2f}): {reg}, t_c {t:7.3f}, first: {name}", flush=True)
print('\nrr4_rc6f_check DONE')
