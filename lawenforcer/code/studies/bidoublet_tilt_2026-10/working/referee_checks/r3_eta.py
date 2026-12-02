"""Referee check r3 (independent of bt_tilt.py): eta_phi = 4[V(E) - V(D5)]/w^4 for all 15 regulators.

V(delta) = 4[g(a + sigma x^2) + g(a + sigma y^2)] per the note (4 real d.o.f. per doublet), Lambda = 1,
sigma = s(w) = (1 - e^{-w^2})/2 (heat kernel, r_d = 1).  eta = 16 D / w^4 with D = 2 g(a + sigma/2) - g(a + sigma) - g(a).
Own closed forms (derived by hand, see referee.txt):
  P1  g = [((1-x^2)/2) ln(1+x) + (x^2/2) ln x - 1/4 + x/2]/(32 pi^2)            (hard cutoff int_0^1 u ln(u+x) du)
  P2a g = [ln x + 1 + (1-x) e^x E_1(x)]/(32 pi^2)                                  (weight e^{-u})
  P3a g = -E_3(x)/(32 pi^2)                                                         (proper time, s > 1)
  P3b, P3c, P4 = sums c_j gMS(x + M_j^2): proper time with rho = (1-e^{-s})^n, n = 1, 3, 2 (P4 = Pauli-Villars)
  S1  gMS(x; mu0) = x^2 (ln(x/mu0^2) - 3/2)/(64 pi^2);  S2 = gMS(x; 1) + linear (dropped)
  N1  g = -[E_3(x) - 2e E_3(x+1)]/(32 pi^2)
Quadrature (mpmath, FINITE intervals in u, plain variable, own breakpoints): P2b, P2c, P5, N2, and cross-checks of P1, P2a
and of 'P4 = proper time with rho = (1 - e^{-s})^2'.  Compared with bt_tilt_run3.json (read as data only).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import json
import mpmath as mp

mp.mp.dps = 30
PI2 = mp.pi ** 2


def gMS(x, mu0sq=1):
    x = mp.mpf(x)
    return mp.mpf(0) if x == 0 else x ** 2 * (mp.log(x / mu0sq) - mp.mpf(3) / 2) / (64 * PI2)


def gP1(x):
    x = mp.mpf(x)
    xl = x ** 2 / 2 * mp.log(x) if x > 0 else 0
    return (((1 - x ** 2) / 2) * mp.log(1 + x) + xl - mp.mpf(1) / 4 + x / 2) / (32 * PI2)


def gP2a(x):
    x = mp.mpf(x)
    if x == 0:
        return (1 - mp.euler) / (32 * PI2)
    return (mp.log(x) + 1 + (1 - x) * mp.exp(x) * mp.expint(1, x)) / (32 * PI2)


def gP3a(x):
    return -mp.expint(3, mp.mpf(x)) / (32 * PI2)


def g_pt_poly(cs):
    return lambda x: mp.fsum(c * gMS(mp.mpf(x) + M2) for c, M2 in cs)


gP3b = g_pt_poly([(1, 0), (-1, 1)])
gP3c = g_pt_poly([(1, 0), (-3, 1), (3, 2), (-1, 3)])
gP4 = g_pt_poly([(1, 0), (-2, 1), (1, 2)])


def gN1(x):
    x = mp.mpf(x)
    return -(mp.expint(3, x) - 2 * mp.e * mp.expint(3, x + 1)) / (32 * PI2)


CLOSED = {"P1": gP1, "P2a": gP2a, "P3a": gP3a, "P3b": gP3b, "P3c": gP3c, "P4": gP4,
          "S1a": lambda x: gMS(x, mp.mpf(1) / 4), "S1b": lambda x: gMS(x, 1), "S1c": lambda x: gMS(x, 4),
          "S2": lambda x: gMS(x, 1), "N1": gN1}


def D_closed(g, a, sig):
    a = mp.mpf(a); sig = mp.mpf(sig)
    return 2 * g(a + sig / 2) - g(a + sig) - g(a)


# momentum-weight quadratures of the difference integrand (1/32pi^2) int u R(u) ln[1 + (sig/2)^2/((P+a+sig)(P+a))] du
RW = {"P1": (lambda u: 1, mp.mpf(1), False), "P2a": (lambda u: mp.e ** (-u), mp.mpf(200), False),
      "P2b": (lambda u: (1 + u) ** -3, None, False), "P2c": (lambda u: mp.e ** (-u * u), mp.mpf(16), False),
      "P5": (lambda u: 1, None, True), "N2": (lambda u: (1 - u) * mp.e ** (-u), mp.mpf(200), False)}


def D_quad(name, a, sig):
    R, umax, hd = RW[name]
    a = mp.mpf(a); sig = mp.mpf(sig)
    c = (sig / 2) ** 2

    def f(u):
        P = u + u ** 3 if hd else u
        return u * R(u) * mp.log1p(c / ((P + a + sig) * (P + a))) if (P + a) > 0 else mp.mpf(0)
    pts = sorted(set([mp.mpf(0)] + [v for v in (sig / 100, sig, 10 * sig, a / 10 if a > 0 else None, a if a > 0 else None,
                                              10 * a if a > 0 else None) if v is not None]))
    top = umax if umax is not None else mp.mpf(1)
    pts = [p for p in pts if p < top] + [mp.mpf(1)] if top >= 1 else [p for p in pts if p < top]
    pts = sorted(set(pts + [top]))
    val = mp.quad(f, pts)
    if umax is None:       # algebraic tail: int_1^inf in the variable u = 1/t (finite interval t in (0, 1])
        g = lambda t: f(1 / t) / t ** 2 if t > 0 else mp.mpf(0)
        val += mp.quad(g, [0, mp.mpf(1) / 1000, mp.mpf(1) / 30, 1])
    return val / (32 * PI2)


def D_pt_rho2(a, sig):   # proper time with rho = (1 - e^{-s})^2, direct quadrature in s (finite pieces + tail)
    a = mp.mpf(a); sig = mp.mpf(sig)
    f = lambda s: s ** -3 * (-mp.expm1(-s)) ** 2 * mp.e ** (-s * a) * (-mp.expm1(-s * sig / 2)) ** 2 if s > 0 else 0
    S = 400 / sig
    pts = [0, 1, 1 / sig, 10 / sig, 100 / sig, S]
    val = mp.quad(f, pts)
    # tail s > S: (1-e^{-s})^2 (1-e^{-s sig/2})^2 = 1 to 1e-80; int_S^inf s^-3 e^{-sa} = E_3(S a)/S^2
    val += mp.expint(3, S * a) / S ** 2
    return val / (32 * PI2)


run3 = json.load(open(str(_REPO / "code/studies/bidoublet_tilt_2026-10/working/bt_tilt_run3.json")))
pts = run3["points"]


def idx(w, rd, ao):
    return next(i for i, p in enumerate(pts) if abs(p["w"] - w) < 1e-12 and p["rd"] == rd and p["a_over"] == ao)


wM = mp.mpf("1.479") / mp.mpf("9.766")
w2 = mp.mpf(1) / 57
cases = [("Test M", wM, 0), ("Test M", wM, 1), ("P2", w2, 0), ("P2", w2, 1),
         ("w=0.4", mp.mpf("0.4"), 10), ("Test M", wM, 100), ("w=1e-3", mp.mpf("0.001"), 1000)]
ORDER = ["P1", "P2a", "P2b", "P2c", "P3a", "P3b", "P3c", "P4", "P5", "S1a", "S1b", "S1c", "S2", "N1", "N2"]
print("r3: eta_phi, own code vs bt_tilt run 3 (relative difference)")
worst = mp.mpf(0)
signs_ok = True
for lab, w, ao in cases:
    sig = (1 - mp.e ** (-w ** 2)) / 2
    a = ao * sig
    ip = idx(float(w), 1.0, float(ao))
    line = []
    for n in ORDER:
        if n == "S2" and a + sig >= 1:
            continue
        D = D_closed(CLOSED[n], a, sig) if n in CLOSED else D_quad(n, a, sig)
        eta = 16 * D / w ** 4
        theirs = run3["eta"][n][ip]
        th = mp.mpf(theirs)
        rel = abs(eta - th) / abs(th)
        worst = max(worst, rel)
        signs_ok = signs_ok and (mp.sign(eta) == mp.sign(th))
        line.append(f"{n} {mp.nstr(eta, 6)} ({mp.nstr(rel, 2)})")
    print(f"  {lab}, a/sigma = {ao}, m_max = {mp.nstr(mp.sqrt(a + sig), 4)}:")
    for k in range(0, len(line), 5):
        print("     " + ";  ".join(line[k:k + 5]))
print(f"  worst relative difference: {mp.nstr(worst, 3)}; all signs agree: {signs_ok}")

# cross-checks of my closed forms by my own quadrature
print("  closed form vs own quadrature:")
for (a, sig) in ((0, mp.mpf("0.0113371")), (mp.mpf("0.0113371"), mp.mpf("0.0113371")), (0, mp.mpf("1.5387e-4"))):
    for n in ("P1", "P2a"):
        dc = D_closed(CLOSED[n], a, sig)
        dq = D_quad(n, a, sig)
        print(f"    {n} at (a, sigma) = ({mp.nstr(a, 4)}, {mp.nstr(sig, 5)}): closed {mp.nstr(dc, 15)}, quad {mp.nstr(dq, 15)},"
              f" rel {mp.nstr(abs(dc - dq) / abs(dc), 2)}")
    dpv = D_closed(gP4, a, sig)
    dpt = D_pt_rho2(a, sig)
    print(f"    P4 (Pauli-Villars closed form) vs proper time rho = (1 - e^-s)^2 by quadrature: {mp.nstr(dpv, 15)} vs "
          f"{mp.nstr(dpt, 15)} (rel {mp.nstr(abs(dpv - dpt) / abs(dpv), 2)})")
