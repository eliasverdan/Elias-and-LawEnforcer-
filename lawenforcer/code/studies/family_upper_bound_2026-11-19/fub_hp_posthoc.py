"""Scoping FUB, case E, POST HOC (after fub_hp run 1): the M_t that the coincidence would need at N = 2, 3.
fub_hp's bracket [172, 180] for N = 2 was on the wrong side (my error; the needed M_t is lower). Functions are taken
from fub_hp.py by executing its definitions (everything before its first table line).
Usage: py -3.11 fub_hp_posthoc.py > out/fub_hp_posthoc_run1_output.txt
"""
import sys, math, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
src = (HERE / 'fub_hp.py').read_text(encoding='utf-8')
ns = {'__file__': str(HERE / 'fub_hp.py')}
exec(compile(src[:src.index("print('case E")], 'fub_hp_defs', 'exec'), ns)
mu_lam, mu_c, brentq, FS = ns['mu_lam'], ns['mu_c'], ns['brentq'], ns['FS']
for N in (2, 3):
    f = lambda Mt: math.log((mu_lam(N, [], Mt) or 1e16) / mu_c(N, 2, Mt))
    Mt = brentq(f, 165.0, 175.0, xtol=1e-3)
    print('N = %d: lambda vanishes at the two-loop three-coupling scale for M_t = %.2f GeV (data 172.57); '
          'd ln(mu_lam/mu_c)/dM_t = %.2f per GeV' % (N, Mt, (f(Mt + 0.25) - f(Mt - 0.25)) / 0.5))
    f1 = lambda Mt: math.log((mu_lam(N, [], Mt) or 1e16) / mu_c(N, 1, Mt))
    print('        with the one-loop three-coupling scale: M_t = %.2f GeV' % brentq(f1, 165.0, 175.0, xtol=1e-3))
print('done')
