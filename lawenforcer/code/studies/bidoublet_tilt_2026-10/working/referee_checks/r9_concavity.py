"""Referee check r9: could the frozen decision rule (a)-(c) have failed?

If g'' < 0 on the whole mass range [a, a + sigma], then D = 2g(a + sigma/2) - g(a + sigma) - g(a) > 0 (second difference
of a concave function), so eta_phi > 0 for that regulator.  Here: m_c = the largest m with g''(x) < 0 for all x <= m^2.
  class P: g'' < 0 for all x (theorem, NOTE sec. 3).   S1 (MS-bar): g'' = ln(x/mu0^2)/(32 pi^2) -> m_c = mu0.
  N1: g'' = -(1/32pi^2)[E_1(x) - 2e E_1(x+1)].         N2: g'' = -(1/32pi^2) int_0^inf u (1-u) e^{-u} (u+x)^{-2} du.
Compare m_c with the rule's windows: (b) m_max <= Lambda/4 for class S, (c) m_max <= Lambda/10 for class N.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import mpmath as mp

mp.mp.dps = 30


def gpp_N1(x):
    x = mp.mpf(x)
    return -(mp.expint(1, x) - 2 * mp.e * mp.expint(1, x + 1)) / (32 * mp.pi ** 2)


def gpp_N2(x):
    x = mp.mpf(x)
    f = lambda u: u * (1 - u) * mp.e ** (-u) / (u + x) ** 2
    return -mp.quad(f, [0, x / 10, x, 1, 10, 60]) / (32 * mp.pi ** 2)


print("r9: concavity thresholds m_c (g'' < 0 for all m <= m_c)")
for name, fn, guess in (("N1", gpp_N1, 0.2), ("N2", gpp_N2, 0.3)):
    xs = [mp.mpf(k) / 1000 for k in range(1, 3000)]
    first = next((x for x in xs if fn(x) >= 0), None)
    root = mp.findroot(fn, first) if first is not None else None
    print(f"  {name}: g''(m^2) changes sign at m^2 = {mp.nstr(root, 8)}, m_c = {mp.nstr(mp.sqrt(root), 6)} Lambda"
          f"  (rule (c) window: m_max <= 0.1 Lambda -> {'guaranteed' if mp.sqrt(root) >= 0.1 else 'NOT guaranteed'})")
for mu0 in (0.5, 1.0, 2.0):
    print(f"  S1 with mu0 = {mu0} Lambda: m_c = mu0  (rule (b) window m_max <= 0.25 Lambda -> "
          f"{'guaranteed' if mu0 >= 0.25 else 'NOT guaranteed'})")
print("  S2 = S1b + linear (identical tilt).  Class P: m_c = infinity.")
print("  => every criterion (a)-(c) of the frozen rule holds by the sec. 3 concavity argument; the 96-point grid can only")
print("     detect implementation errors.  The first grid flips (S1a 0.71, S1b 1.07, S1c 2.72, N 0.86 Lambda) lie beyond m_c.")
