"""Referee: spot check of the single-direction no-go on the constraint surface tV = f^2/16 (where the a = 0 spin-1 of
the mixed block drops out). Uses mixed_KA / all_roots from r3_spectrum.py (imported without running its main part)."""
import sys, types
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
src = open('r3_spectrum.py', encoding='utf-8').read()
head = src[:src.index("configs = [(0.0, 0.0)")]           # definitions only (author-method copies, mixed_KA, all_roots)
head = head[:head.index("print('A. Author")] + head[head.index("# ------------------------------------------------------------------ B."):]
ns = {}
exec(compile(head, 'r3_spectrum_defs', 'exec'), ns)
for f2 in (0.0, 0.5, 1.0, 4.0, 16.0):
    tV = f2 / 16
    for kap in (1.0, -1.0):
        K, A = ns['mixed_KA'](+1, kap, tV, f2)
        print(f'V+ kappa {kap:+.0f} tV = f^2/16 = {tV:.4f}, f^2 = {f2:5.1f}: {[(x[0][0], x[0][1], x[1]) for x in ns["all_roots"](K, A)]}')
