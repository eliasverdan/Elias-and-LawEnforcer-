# vacuum_casimir.py -- exploratory (not pre-registered), 27 Sep 2026
# Candelas-Weinberg type stabilisation of S^5(a) x S^3(b) by the one-loop Casimir energy + a tuned 12D Lambda.
# Proxy content: N real massless minimally-coupled 12D scalars (N < 0 mimics fermion-dominated content).
# Spectrum (units 1/a^2): lam = l(l+4) + rho^2 k(k+2), rho = a/b, multiplicities d5(l) d3(k),
#   d5 = (l+1)(l+2)^2(l+3)/12, d3 = (k+1)^2; the (0,0) zero mode is dropped (massless 4D field, no potential).
# Exact small-t heat trace (Poisson; corrections O(exp(-pi^2/t))):
#   K5(t) = e^{4t} (sqrt(pi)/24) [ (3/4) t^{-5/2} - (1/2) t^{-3/2} ],   K3(tau) = e^{tau} (sqrt(pi)/4) tau^{-3/2}.
# zeta(s) Gamma(s) = sum_p c_p tc^{s+p}/(s+p) + int_tc^inf t^{s-1}(K-1) dt;
#   zeta(-n) = (-1)^n n! c_n ; zeta'(-n) = (-1)^n n! [ G(-n) + c_n ln tc - psi(n+1) c_n ].
# One-loop 4D potential (MSbar), per real field: V = (1/64 pi^2)[ -zeta'(-2) - zeta(-2)(3/2 + ln mu^2) ].
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
import mpmath as mp
from scipy.optimize import fsolve
from scipy.interpolate import CubicSpline

mp.mp.dps = 30
TC = mp.mpf('0.1')


def say(*a):
    print(*a, flush=True)


def zeta_at(n, coeffs, modes, tc=TC):
    """coeffs: dict power -> coefficient of t^power in K(t)-(removed zero modes) at small t (all powers, incl. -1
    for the removed zero mode at power 0). modes: list of (lam, mult) with lam > 0. Returns zeta(-n), zeta'(-n)."""
    s0 = -n
    cn = coeffs.get(n, mp.mpf(0))
    G = mp.mpf(0)
    for p, c in coeffs.items():
        if p == n:
            continue
        G += c * tc ** (s0 + p) / (s0 + p)
    # int_tc^inf t^{s0-1} e^{-lam t} dt = lam^{-s0} Gamma(s0, lam tc)
    I = mp.mpf(0)
    for lam, d in modes:
        I += d * mp.power(lam, -s0) * mp.gammainc(s0, lam * tc)
    G += I
    fac = (-1) ** n * mp.factorial(n)
    return fac * cn, fac * (G + cn * mp.log(tc) - mp.digamma(n + 1) * cn)


# ---- control: S^3 Laplacian (nu^2 - 1, nu >= 2, mult nu^2): zeta(0) = -1, zeta'(0) = -zeta(3)/(2 pi^2) - ln pi
co = {}
for j in range(0, 40):
    p = mp.mpf(j) - mp.mpf(3) / 2
    co[p] = co.get(p, 0) + mp.sqrt(mp.pi) / 4 / mp.factorial(j)
co[0] = co.get(0, 0) - 1
modes = [(nu * nu - 1, nu * nu) for nu in range(2, 200)]
z0, z1 = zeta_at(0, co, modes)
say("control S3: zeta(0) = %s (exact -1); zeta'(0) = %s (exact %s)"
    % (mp.nstr(z0, 12), mp.nstr(z1, 15), mp.nstr(-mp.zeta(3) / (2 * mp.pi ** 2) - mp.log(mp.pi), 15)))


def z_product(rho, JMAX=60, LMAX=60, KMAX=60):
    rho = mp.mpf(rho)
    c = 4 + rho ** 2
    pref = mp.pi / 96 / rho ** 3
    co = {}
    for j in range(JMAX):
        w = pref * c ** j / mp.factorial(j)
        co[j - 4] = co.get(j - 4, 0) + w * mp.mpf(3) / 4
        co[j - 3] = co.get(j - 3, 0) - w / 2
    co[0] = co.get(0, 0) - 1
    modes = []
    for l in range(LMAX):
        d5 = mp.mpf((l + 1) * (l + 2) ** 2 * (l + 3)) / 12
        for k in range(KMAX):
            if l == 0 and k == 0:
                continue
            lam = l * (l + 4) + rho ** 2 * k * (k + 2)
            if lam * TC > 80:
                continue
            modes.append((lam, d5 * (k + 1) ** 2))
    return zeta_at(2, co, modes)


# convergence check
for (J, Lm) in ((60, 60), (80, 90)):
    z = z_product(1.3, JMAX=J, LMAX=Lm, KMAX=Lm)
    say("rho = 1.3, JMAX %d LMAX %d: zeta(-2) = %s  zeta'(-2) = %s" % (J, Lm, mp.nstr(z[0], 14), mp.nstr(z[1], 14)))
# tc independence check
TC_SAVE = TC
TC = mp.mpf('0.05')
z = z_product(1.3)
say("rho = 1.3, tc = 0.05: zeta(-2) = %s  zeta'(-2) = %s" % (mp.nstr(z[0], 14), mp.nstr(z[1], 14)))
TC = TC_SAVE

rhos = np.arange(0.6, 2.41, 0.05)
Z0 = []; Z1 = []
for r in rhos:
    z = z_product(r)
    Z0.append(float(z[0])); Z1.append(float(z[1]))
Z0 = np.array(Z0); Z1 = np.array(Z1)
say("\n rho   zeta(-2)      zeta'(-2)")
for r, a0, a1 in zip(rhos, Z0, Z1):
    if abs(round(r * 20) - r * 20) < 1e-9 and round(r * 20) % 2 == 0:
        say(" %.2f  %12.5f  %12.5f" % (r, a0, a1))
sZ0 = CubicSpline(rhos, Z0); sZ1 = CubicSpline(rhos, Z1)

# ---- Minkowski vacua: E(a,b) = (pi^5/2) a^5 b^3 (-20/a^2 - 6/b^2 + 2 Lam) + N/(64 pi^2) a^-4 W(rho, ln mu a)
# units M12 (reduced) = 1; mu in the same units; W = -Z1 - Z0 (3/2 + 2 ln(mu a)).


def Cfun(la, lb, N, lmu):
    a, b = math.exp(la), math.exp(lb); rho = a / b
    W = -sZ1(rho) - sZ0(rho) * (1.5 + 2 * (lmu + la))
    return N / (64 * math.pi ** 2) * a ** -4 * W


def eqs(x, N, lmu):
    la, lb = x
    if max(abs(la), abs(lb)) > 6 or not (0.6 < math.exp(la - lb) < 2.4):
        return [1e3, 1e3]
    a, b = math.exp(la), math.exp(lb)
    h = 1e-6
    C = Cfun(la, lb, N, lmu)
    Ca = (Cfun(la + h, lb, N, lmu) - Cfun(la - h, lb, N, lmu)) / (2 * h)
    Cb = (Cfun(la, lb + h, N, lmu) - Cfun(la, lb - h, N, lmu)) / (2 * h)
    e1 = 20 * math.pi ** 5 * a ** 3 * b ** 3 - 5 * C + Ca
    e2 = 6 * math.pi ** 5 * a ** 5 * b - 3 * C + Cb
    sc = 20 * math.pi ** 5 * a ** 3 * b ** 3
    return [e1 / sc, e2 / sc]


def Efun(la, lb, lam, N, lmu):
    a, b = math.exp(la), math.exp(lb)
    return math.pi ** 5 / 2 * a ** 5 * b ** 3 * (-20 / a ** 2 - 6 / b ** 2 + 2 * lam) + Cfun(la, lb, N, lmu)


def analyse(N, lmu):
    sols = []
    for la0 in np.linspace(-2.5, 0.5, 7):
        for dr in np.linspace(-0.4, 0.8, 7):
            x, info, ier, msg = fsolve(eqs, [la0, la0 - dr], args=(N, lmu), full_output=True)
            if ier != 1 or max(abs(v) for v in eqs(x, N, lmu)) > 1e-10:
                continue
            rho = math.exp(x[0] - x[1])
            if not (rhos[0] + 0.01 < rho < rhos[-1] - 0.01):
                continue
            if any(abs(rho - s['rho']) < 1e-6 and abs(x[0] - s['la']) < 1e-6 for s in sols):
                continue
            a, b = math.exp(x[0]), math.exp(x[1])
            lam = -(Cfun(*x, N, lmu)) / (math.pi ** 5 * a ** 5 * b ** 3) + 10 / a ** 2 + 3 / b ** 2
            # Hessian of E in (ln a, ln b) at E = 0
            h = 1e-4
            H = np.zeros((2, 2))
            for i in range(2):
                for j in range(2):
                    di = np.eye(2)[i] * h; dj = np.eye(2)[j] * h
                    H[i, j] = (Efun(*(x + di + dj), lam, N, lmu) - Efun(*(x + di - dj), lam, N, lmu)
                               - Efun(*(x - di + dj), lam, N, lmu) + Efun(*(x - di - dj), lam, N, lmu)) / (4 * h * h)
            ev = np.linalg.eigvalsh(H)
            g4sq = 6 * rho ** 3 / (math.pi ** 5 * a ** 10)
            sols.append(dict(rho=rho, la=x[0], a=a, b=b, lam=lam, ev=ev, g4sq=g4sq,
                             E=Efun(*x, lam, N, lmu)))
    return sols


say("\nMinkowski Casimir vacua (M12 = 1 units; g4^2 = 6 rho^3/(pi^5 a^10) is the implied KK coupling)")
say(" N       ln(mu/M12) | rho = a/b   M12 a    Lam     Hess eig        stable?   g4^2 implied")
for N in (1.0, 100.0, 1e4, -1.0, -100.0, -1e4):
    for lmu in (-2.0, 0.0, 2.0):
        sols = analyse(N, lmu)
        if not sols:
            say(" %-8g %5.1f      | no Minkowski critical point in rho in [0.6, 2.4]" % (N, lmu))
        for s in sols:
            say(" %-8g %5.1f      | %.4f   %.4f   %9.3e  %s  %s  %.3e"
                % (N, lmu, s['rho'], s['a'], s['lam'], np.array2string(s['ev'], precision=2),
                   'STABLE' if s['ev'].min() > 0 else 'unstable', s['g4sq']))
say("done")
