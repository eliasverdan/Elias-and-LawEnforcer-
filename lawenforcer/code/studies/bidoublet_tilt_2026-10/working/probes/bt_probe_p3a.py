# Off-grid probe: P3a at (a, sigma, x2) = (1700, 0.021, 0.5); which value is right?
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/studies/bidoublet_tilt_2026-10/working"))
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import mpmath as mp
import bt_tilt as bt
a, s, x2 = 1700.0, 0.021, 0.5
mp.mp.dps = 30
v, e = bt.D_quad("P3a", a, s, x2)
with mp.workdps(60):
    A, S, X = mp.mpf(a), mp.mpf(s), mp.mpf(x2)
    f = lambda u: u**-3 * mp.e**(-u*A) * (-mp.expm1(-u*S*X)) * (-mp.expm1(-u*S*(1-X)))
    direct = mp.quad(f, [1, 1 + 1/A, 1 + 3/A, 1 + 10/A, 1 + 30/A, 1 + 100/A, 1 + 300/A, 2]) / (32*mp.pi**2)
    closed50 = bt.D_closed(bt.g_P3a, a, s, x2)
    with mp.workdps(80):
        g = lambda x: -mp.expint(3, mp.mpf(x)) / (32*mp.pi**2)
        closed80 = g(A + S*X) + g(A + S*(1-X)) - g(A + S) - g(A)
print("quad (script, t-space) ", mp.nstr(v, 20), " err est", mp.nstr(e, 3))
print("direct s-space dps60   ", mp.nstr(direct, 20))
print("closed E3 dps50        ", mp.nstr(closed50, 20))
print("closed E3 dps80        ", mp.nstr(closed80, 20))
