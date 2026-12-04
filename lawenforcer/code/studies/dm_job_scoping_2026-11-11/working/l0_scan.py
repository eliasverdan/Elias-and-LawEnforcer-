"""DMJ: robustness of the P6 radial-window result to the norm portal l0 (inert decuplet, spectral reading).
Loads the definitions of structure_checks.py (P1-P4 output suppressed), then the P5/P6 helpers, and scans l0."""
import sys, io, contextlib
import numpy as np

sys.stdout.reconfigure(encoding="utf-8")
src = open("structure_checks.py", encoding="utf-8").read()
cut = src.index('print("P5  Size')
body = src[:cut].replace('sys.stdout.reconfigure(encoding="utf-8")', "")
ns = {}
with contextlib.redirect_stdout(io.StringIO()):
    exec(body, ns)
start = src.index("b_spec = 0.4365")
end = src.index("for Lam in (10.0, 12.0):\n    scan(")
exec(src[start:end], ns)
start6 = src.index("def radial(pars, gam):")
end6 = src.index("for Lam in (10.0, 12.0):\n    for pattern in")
exec(src[start6:end6], ns)
M_portal, CONFIGS, margins, radial, b_spec = ns["M_portal"], ns["CONFIGS"], ns["margins"], ns["radial"], ns["b_spec"]


def window_scan_l0(Lam, pattern, gam, l0, floor=0.05):
    ok = []
    for s in np.linspace(0.1, 8.0, 159):
        lA, lB, lAB = (-s * pattern[0], -s * pattern[1], -s * pattern[2])
        base = np.linalg.eigvalsh(M_portal(CONFIGS["D5"], l0, lA, lB, lAB)).min()
        mS2 = max(0.0, floor - base)
        pars = (l0, lA, lB, lAB, mS2, Lam)
        mg = np.array(list(margins(pars, gam).values()))
        if not (np.all(np.isfinite(mg)) and np.all(mg > 0)):
            continue
        c2, curv = radial(pars, gam)
        if c2 > 0 and curv > 0:
            ok.append(s)
    return "empty" if not ok else f"[{min(ok):.2f}, {max(ok):.2f}] ({len(ok)} pts)"


for pattern in [(1.0, 0.5, 2.0), (1.0, 1.0, 1.0)]:
    for gfac in (0.0, 1.0):
        row = []
        for l0 in (-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0):
            row.append(f"l0={l0:+.1f}: {window_scan_l0(10.0, pattern, gfac * b_spec, l0)}")
        print(f"Lambda/w=10, pattern {pattern}, gamma={gfac}b:\n   " + "\n   ".join(row))
