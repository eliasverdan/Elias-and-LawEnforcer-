"""refB_named_scan.py - referee B. Cheap fine scan in the singlet weight w with the record's class Q (unchanged copy of
rc6f_singlet.py, definitions only): the leading-log crossing time t* = lambda0/b at the NAMED orbits only (C.ORB and LK).
"D5 smallest among the named orbits" is necessary, not sufficient, for "D5 first" (vacuum() minimises over the sphere);
refB_ladder.py runs vacuum() itself at selected points. Purpose: the band of w in which D5 can be first, for every
case the record's sentence covers (sY = 0 and 1 at f = g; sY = 1 at f/g = 1.633), and for sY = 0 at f/g = 1.633.

Usage: python -E -B refB_named_scan.py > refB_named_scan_run1_output.txt
"""
import pathlib
import numpy as np

src = pathlib.Path(__file__).with_name('rc6f_singlet_copy.py').read_text()
cut = src.index('print("\\nrc6f  singlet weight w')
ns = {}
exec(compile(src[:cut], 'rc6f_singlet_copy(definitions only)', 'exec'), ns)
Q, C, LK = ns['Q'], ns['C'], ns['LK']
ORB = dict(C.ORB)
ORB["LK"] = LK
L = ns['L_FULL']


def tstar(psi, x, w, sF, sY, **kw):
    q0, q1 = Q(x, 0.0, 1, w, sF, sY, **kw), Q(x, 1.0, 1, w, sF, sY, **kw)
    l0, l1 = q0.value_grad(psi)[0], q1.value_grad(psi)[0]
    b = l0 - l1
    return l0 / b if b > 0 else np.inf


WS = np.concatenate([np.arange(10, 60, 2.0), np.arange(60, 130, 5.0), np.arange(130, 420, 20.0)])
print("refB_named_scan: named orbits", list(ORB.keys()), f"; L = {L:.3f}; w grid {WS[0]:.0f}..{WS[-1]:.0f} ({len(WS)} values)")
for fg, sY in ((1.0, 0), (1.0, 1), (1.633, 1), (1.633, 0)):
    print(f"\n== f/g = {fg}, n_f = 3, s = 1, sF = 1, sY = {sY}")
    for x in (0.6, 0.3, 0.2, 0.1, 0.05):
        band, best_gap = [], (-np.inf, None, None)
        for w in WS:
            ts = {n: tstar(p, x, w, 1, sY, fg=fg) for n, p in ORB.items()}
            other = min((v, n) for n, v in ts.items() if n != "D5")
            gap = (other[0] - ts["D5"]) / ts["D5"]           # > 0: D5 crosses before every other named orbit
            if gap > best_gap[0]:
                best_gap = (gap, w, other[1])
            if gap > 0:
                band.append((w, ts["D5"], gap, other[1]))
        if band:
            ws = [b[0] for b in band]
            tcs = [b[1] for b in band]
            gmax = max(band, key=lambda b: b[2])
            print(f"   x {x:4.2f}: D5 earliest among named for w in [{min(ws):.0f}, {max(ws):.0f}] ({len(ws)} grid values; "
                  f"|y|/g {np.sqrt(min(ws) / 30):.2f}-{np.sqrt(max(ws) / 30):.2f}); t*(D5) {min(tcs):.2f}-{max(tcs):.2f}; "
                  f"largest margin {100 * gmax[2]:.1f} % at w {gmax[0]:.0f} (against {gmax[3]})")
        else:
            print(f"   x {x:4.2f}: D5 earliest among named at NO w of the grid; closest approach {100 * best_gap[0]:.1f} % "
                  f"at w {best_gap[1]:.0f} (behind {best_gap[2]})")
print("\nrefB_named_scan DONE")
