"""refB_ladder.py - referee B's own run of the record's rc6f function vacuum() on ladders of singlet weights.

Copies of referee_checks/rc6_common.py and rc6f_singlet.py (sha256 identical to the record's; checked with sha256sum
before the run) sit beside this file. The definitions of rc6f_singlet_copy.py up to its driver loop are executed
unchanged; need() is NOT used. For each (x, w, sF, sY, f/g): vacuum()'s regime, t_c and first direction, plus the
leading-log crossing times t* = lambda0/b evaluated directly at the named orbits D5 and LK (same class Q).

Usage: python -E -B refB_ladder.py BLOCK > refB_ladder_BLOCK_run1_output.txt     BLOCK in A, B, C, D
"""
import pathlib
import sys
import time
import numpy as np

src = pathlib.Path(__file__).with_name('rc6f_singlet_copy.py').read_text()
cut = src.index('print("\\nrc6f  singlet weight w')
ns = {}
exec(compile(src[:cut], 'rc6f_singlet_copy(definitions only)', 'exec'), ns)
vacuum, Q, C, LK = ns['vacuum'], ns['Q'], ns['C'], ns['LK']
D5 = C.ORB["D5"]


def tstar(psi, x, w, sF, sY, **kw):
    q0, q1 = Q(x, 0.0, 1, w, sF, sY, **kw), Q(x, 1.0, 1, w, sF, sY, **kw)
    l0, l1 = q0.value_grad(psi)[0], q1.value_grad(psi)[0]
    return l0 / (l0 - l1)


def run(x, w, sF, sY, **kw):
    t0 = time.time()
    reg, t, name = vacuum(x, 1, w, sF, sY, **kw)
    a, b = tstar(D5, x, w, sF, sY, **kw), tstar(LK, x, w, sF, sY, **kw)
    print(f"   x {x:4.2f} w {w:7.1f} (|y|/g {np.sqrt(w / 30):5.2f}) sF {sF} sY {sY} f/g {kw.get('fg', 1.0):5.3f}: "
          f"{reg}, t_c {t:7.3f}, first: {name:16s} | t*(D5) {a:7.3f} t*(LK) {b:7.3f}  [{time.time() - t0:4.1f} s]",
          flush=True)


block = sys.argv[1]
print(f"refB_ladder block {block}: rc6f.vacuum(x, s = 1, w, sF, sY, fg) - the record's function, unchanged copy")
if block == "A":
    print("A: f = g, sF = 1, sY = 0 (the agent's case) - reproduce its D5 points and resolve the band edges")
    for x, ws in ((0.10, (34.3, 45.0, 60.0, 80.0, 100.0, 120.0)), (0.05, (17.0, 24.0, 34.3, 120.0, 150.0, 200.0))):
        for w in ws:
            run(x, w, 1, 0)
elif block == "B":
    print("B: f = g, sF = 1, sY = 1 (the record's third column: '+F loops +Y loop')")
    for x, ws in ((0.10, (34.3, 45.0, 60.0, 80.0, 120.0)), (0.05, (17.0, 24.0, 34.3, 60.0, 120.0, 200.0))):
        for w in ws:
            run(x, w, 1, 1)
elif block == "C":
    print("C: f/g = 1.633, n_f = 3, sF = 1, sY = 1 (the record's second table, 'all loop terms on')")
    for x, ws in ((0.30, (60.0, 120.0, 300.0)), (0.10, (17.0, 34.3, 60.0, 120.0, 300.0)),
                  (0.05, (17.0, 34.3, 60.0, 120.0, 300.0))):
        for w in ws:
            run(x, w, 1, 1, fg=1.633)
elif block == "D":
    print("D: f = g, the other x of the record's table (0.6, 0.3, 0.2), sF = 1, sY = 0 and 1")
    for x, ws in ((0.20, (45.0, 68.2, 100.0, 150.0)), (0.30, (60.0, 102.4, 150.0, 300.0)), (0.60, (100.0, 203.7, 400.0))):
        for w in ws:
            for sY in (0, 1):
                run(x, w, 1, sY)
print(f"refB_ladder block {block} DONE")
