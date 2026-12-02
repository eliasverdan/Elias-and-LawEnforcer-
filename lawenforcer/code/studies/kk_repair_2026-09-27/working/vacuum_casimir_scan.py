# vacuum_casimir_scan.py -- scheme dependence of the Casimir-fixed ratio at realistic coupling (exploratory)
# imports vacuum_casimir.py machinery (re-runs its zeta grid, ~1 min), then for ln(mu/M12) on a grid finds N such that
# the implied KK coupling g4^2 = 6 rho^3/(pi^5 (M12 a)^10) equals 0.2228 (g4 = 0.472 at 1/a, Test M trajectory).
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math, io, contextlib
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
src = open('vacuum_casimir.py', encoding='utf-8').read()
src = src[:src.rfind(chr(10) + 'say(', 0, src.index('Minkowski Casimir vacua (M12'))]
g = {}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, 'vacuum_casimir.py', 'exec'), g)
analyse = g['analyse']
G4SQ = 0.2228


def best(N, lmu):
    s = [x for x in analyse(N, lmu) if x['ev'].min() > 0]
    return min(s, key=lambda x: abs(x['rho'] - 1.3)) if s else None


print("sign  ln(mu/M12) | N for g4^2 = 0.2228 | rho = a/b | M12 a | stable")
for sign in (+1, -1):
    for lmu in np.arange(-1.0, 1.01, 0.25):
        # coarse scan in log N
        pts = []
        for lN in np.arange(0, 8.01, 0.5):
            s = best(sign * 10 ** lN, lmu)
            if s:
                pts.append((lN, s))
        if not pts:
            print("%+d   %5.2f      | no stable Minkowski vacuum for N in [1, 1e8]" % (sign, lmu)); continue
        # find crossing of g4sq through G4SQ
        cr = None
        for (l1, s1), (l2, s2) in zip(pts, pts[1:]):
            if (s1['g4sq'] - G4SQ) * (s2['g4sq'] - G4SQ) <= 0 and l2 - l1 < 0.6:
                lo, hi = l1, l2
                for _ in range(40):
                    mid = 0.5 * (lo + hi); sm = best(sign * 10 ** mid, lmu)
                    if sm is None:
                        break
                    if (sm['g4sq'] - G4SQ) * (s1['g4sq'] - G4SQ) > 0:
                        lo = mid
                    else:
                        hi = mid
                cr = (mid, sm)
                break
        if cr and cr[1]:
            print("%+d   %5.2f      | N = %.3e | %.4f | %.4f | yes" % (sign, lmu, 10 ** cr[0], cr[1]['rho'], cr[1]['a']))
        else:
            print("%+d   %5.2f      | stable vacua for log10 N in [%.1f, %.1f] but g4^2 range [%.2e, %.2e] misses 0.2228"
                  % (sign, lmu, pts[0][0], pts[-1][0], min(p[1]['g4sq'] for p in pts), max(p[1]['g4sq'] for p in pts)))
