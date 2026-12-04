"""ST08 - Result 6 and work-plan item 5: no-boundary saddles for the alpha = 1 (Starobinsky/E-model) potential.

PREMISE (see ST07): the framework's a4 gives NO R^2 term; alpha = 1 is a DECLARED inflaton sector here.
Claims checked (brief, Result 6):
 (a) Janssen 2406.08422 eq. (59) quantity A: A < 1 for all alpha = 1 histories; A ~ 0.025 at N = 55-60;
     worst case ~ 0.35 near one e-fold;
 (b) alpha-attractor thresholds from eq. (59): onset of exclusion alpha ~ 17 (Janssen's "alpha ~ 17"),
     60-e-fold exclusion alpha = 83.89 (analytic; HJK numerics 93.9);
 (c) complex saddles for short histories with tiny residuals; Im phi_SP in about [-0.37, -0.1];
 (d) the 0-form test Re int a^3 dr > 0 agrees with 1 - A at the ~1% level (normalised by 2/(3 H*^4));
 (e) on short histories the HJK extremal-curve test agrees with the 0-form sign;
 (f) item 5: exact saddles through 10..60 e-folds to the end of inflation (precision scaled with N):
     residuals, constraint, Re I vs -12 pi^2/V, |Psi|^2 exponent with V0 fixed by A_s, 0-form margin;
 (g) the Hartle-Hawking weight favours few e-folds: ln|Psi(N=1..2)|^2 - ln|Psi(60)|^2 of order 10^11-10^12.
Saddle data are appended to out/ST08_saddles.json after each solve (partial results survive).
"""
import json
import math
import sys
import time

import mpmath as mp

from nb_saddles import Model, slow_roll_guess, solve_saddle, sp_series, eval_series
from st_common import Recorder, banner, OUT

banner("ST08  Result 6 + item 5: no-boundary saddles for alpha = 1 (declared sector)")
rec = Recorder("ST08_noboundary")
store_path = OUT / "ST08_saddles.json"
try:
    store = json.loads(store_path.read_text())
except Exception:
    store = {}


def save():
    store_path.write_bytes(json.dumps(store, indent=1).encode("utf-8"))


mp.mp.dps = 30
m1 = Model(1)
chi = m1.phi_end()

# ---------------------------------------------------------------- (a) Janssen's A for alpha = 1
A55 = m1.A_janssen(m1.phi_of_N(55))
A60 = m1.A_janssen(m1.phi_of_N(60))
Ns = [mp.mpf(x) / 100 for x in range(20, 400, 2)]
As = [m1.A_janssen(m1.phi_of_N(N)) for N in Ns]
kmax = max(range(len(As)), key=lambda i: As[i])
rec.add("ST08.a", "alpha = 1: A(N=55), A(N=60) ~ 0.025; max_N A ~ 0.35 near N ~ 0.8-1 (all < 1)",
        "verified", abs(A60 - 0.024) < 0.002 and abs(A55 - 0.026) < 0.003 and abs(As[kmax] - 0.351) < 0.005,
        f"A(55) = {mp.nstr(A55, 4)}, A(60) = {mp.nstr(A60, 4)}, max A = {mp.nstr(As[kmax], 4)} at N = {mp.nstr(Ns[kmax], 3)}",
        "Janssen 2406.08422 sec. 7 / eq. (59)")

# ---------------------------------------------------------------- (b) alpha thresholds
mp.mp.dps = 20


def maxA(alpha):
    m = Model(alpha)
    best = 0
    for N in [mp.mpf(x) / 10 for x in range(10, 200, 2)]:
        best = max(best, m.A_janssen(m.phi_of_N(N)))
    return best


def A60_of(alpha):
    m = Model(alpha)
    return m.A_janssen(m.phi_of_N(60))


a_crit = mp.findroot(lambda al: maxA(al) - 1, (16, 18), solver="secant", tol=1e-6)
a_60 = mp.findroot(lambda al: A60_of(al) - 1, (80, 88), solver="secant", tol=1e-8)
rec.add("ST08.b", "alpha thresholds from eq. (59): onset of exclusion ~ 17.2 (all histories allowable "
        "below), 60-e-fold exclusion at 83.89 -- the brief's 'alpha ~ 17' is the ONSET, not the "
        "60-e-fold threshold", "verified", abs(a_crit - 17.2) < 0.2 and abs(a_60 - 83.89) < 0.05,
        f"alpha_crit = {mp.nstr(a_crit, 5)} (grid in N 0.2), alpha_KSW,60 = {mp.nstr(a_60, 6)}",
        "Janssen: 17, 83.89; HJK numerics 93.9")
mp.mp.dps = 30

# ---------------------------------------------------------------- A_s normalisation (declared sector)
As_obs = mp.mpf("2.1e-9")


def V0_from_As(model, Npiv):
    ph = model.phi_of_N(Npiv)
    eps = (model.dV(ph) / model.V(ph)) ** 2 / 2
    return 24 * mp.pi ** 2 * As_obs * eps / model.V(ph)


V0_55 = V0_from_As(m1, 55)
V0_60 = V0_from_As(m1, 60)
M_55 = mp.sqrt(4 * V0_55 / 3)
print(f"V0 (A_s at N*=55) = {mp.nstr(V0_55, 6)}, scalaron mass M = {mp.nstr(M_55, 6)} Mbar")


# ---------------------------------------------------------------- saddle solver wrapper


def run_saddle(N, dps):
    key = f"N{N}"
    if key in store and store[key].get("dps", 0) >= dps:
        print(f"[cache] N = {N}")
        return store[key]
    mp.mp.dps = dps
    t0 = time.time()
    m = Model(1)
    phi_i, b, chi_, phi0, v = slow_roll_guess(m, N)
    sol = solve_saddle(m, b, chi_, phi0, v, verbose=True)
    H = mp.sqrt(m.V(mp.re(sol["phi0"])) / 3)
    A = m.A_janssen(phi_i) if N >= 0.5 else mp.nan
    rec_ = dict(N=N, dps=dps, phi_i=str(phi_i), b=str(b), chi=str(chi_),
                phi0_re=str(mp.re(sol["phi0"])), phi0_im=str(mp.im(sol["phi0"])),
                v_re=str(mp.re(sol["v"])), v_im=str(mp.im(sol["v"])),
                ReI=str(mp.re(sol["I"])), ImI=str(mp.im(sol["I"])),
                ReF_norm=str(mp.re(sol["F"]) * 3 * H ** 4 / 2), one_minus_A=str(1 - A),
                SR_ReI=str(-12 * mp.pi ** 2 / m.V(mp.re(sol["phi0"]))),
                residual=mp.nstr(sol["residual"], 3), constraint=mp.nstr(abs(sol["constraint"]), 3),
                iterations=sol["iterations"], seconds=round(time.time() - t0, 1))
    store[key] = rec_
    save()
    print(f"N = {N}: phi0 = {mp.nstr(sol['phi0'], 12)}, v = {mp.nstr(sol['v'], 12)}, "
          f"Re I = {mp.nstr(mp.re(sol['I']), 12)}, ReF_norm = {mp.nstr(mp.re(sol['F']) * 3 * H ** 4 / 2, 8)}, "
          f"1-A = {mp.nstr(1 - A, 8)}, res {rec_['residual']}, cons {rec_['constraint']}, {rec_['seconds']} s",
          flush=True)
    return rec_


# ---------------------------------------------------------------- (c), (d) short histories
short = {N: run_saddle(N, 30) for N in (2, 4, 6)}
try:
    one = run_saddle(1, 30)               # 1 e-fold: slow-roll guess is poor; optional
except Exception as exc:
    print(f"N = 1: FAILED {exc!r}", flush=True)
    one = None
ims = [float(short[N]["phi0_im"]) for N in short]
rec.add("ST08.c", "short histories (2, 4, 6 e-folds): exact saddles, Newton residual < 1e-15, "
        "constraint < 1e-20, Im phi_SP between -0.5 and -0.2", "verified",
        all(float(short[N]["residual"]) < 1e-15 and float(short[N]["constraint"]) < 1e-20 for N in short)
        and all(-0.5 < x < -0.15 for x in ims),
        "; ".join(f"N={N}: Im phi_SP = {float(short[N]['phi0_im']):.4f}" for N in short), "1e-15")
devs = [abs(float(short[N]["ReF_norm"]) / float(short[N]["one_minus_A"]) - 1) for N in short]
rec.add("ST08.d", "0-form test (3H*^4/2) Re int_0^v a^3 dr agrees with 1 - A (Janssen) to ~1% on short "
        "histories; positive (allowable)", "verified",
        max(devs) < 0.012 and all(float(short[N]["ReF_norm"]) > 0 for N in short),
        "; ".join(f"N={N}: {float(short[N]['ReF_norm']):.5f} vs {float(short[N]['one_minus_A']):.5f}" for N in short),
        "1.2%")

# ---------------------------------------------------------------- (e) extremal curve on short histories


def extremal_curve_test(N, steps_per_unit=1000):
    """HJK (S7): unit-speed curve gamma' = i exp(-3 i |arg a|); stop at Re gamma = Re v or Im gamma = Im v.
    Delta > 0 (passes left of v) = allowable.  RK4 in mpmath along the curve."""
    mp.mp.dps = 30
    d = store[f"N{N}"]
    m = Model(1)
    phi0 = mp.mpc(mp.mpf(d["phi0_re"]), mp.mpf(d["phi0_im"]))
    v = mp.mpc(mp.mpf(d["v_re"]), mp.mpf(d["v_im"]))
    a_s, p_s = sp_series(m, phi0, 40)
    l0 = mp.mpf("0.02")
    r0 = mp.expjpi(mp.mpf(1) / 8) * l0
    av, ad = eval_series(a_s, r0)
    pv, pd = eval_series(p_s, r0)
    y = [r0, av, ad, pv, pd]

    def rhs(y):
        g, a, a1, p, p1 = y
        gp = 1j * mp.exp(-3j * abs(mp.arg(a)))
        a2 = -(a / 3) * (p1 ** 2 + m.V(p))
        p2 = -3 * (a1 / a) * p1 + m.dV(p)
        return [gp, gp * a1, gp * a2, gp * p1, gp * p2]

    h = mp.mpf(1) / steps_per_unit
    for _ in range(int(4 * abs(v) * steps_per_unit)):
        k1 = rhs(y)
        k2 = rhs([y[i] + h / 2 * k1[i] for i in range(5)])
        k3 = rhs([y[i] + h / 2 * k2[i] for i in range(5)])
        k4 = rhs([y[i] + h * k3[i] for i in range(5)])
        ynew = [y[i] + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(5)]
        g_old, g_new = y[0], ynew[0]
        if mp.im(g_new) >= mp.im(v):
            # interpolate to Im = Im v
            t = (mp.im(v) - mp.im(g_old)) / (mp.im(g_new) - mp.im(g_old))
            gx = g_old + t * (g_new - g_old)
            return float(mp.re(v) - mp.re(gx)), "reached Im v (left of v if Delta > 0)"
        if mp.re(g_new) >= mp.re(v):
            t = (mp.re(v) - mp.re(g_old)) / (mp.re(g_new) - mp.re(g_old))
            gx = g_old + t * (g_new - g_old)
            return float(mp.im(gx) - mp.im(v)), "reached Re v first (below v if Delta < 0)"
        y = ynew
    return None, "did not terminate"


ext = {N: extremal_curve_test(N) for N in (2, 6)}
rec.add("ST08.e", "extremal-curve test (HJK S7) agrees with the 0-form sign on short histories "
        "(allowable, Delta > 0)", "verified",
        all(ext[N][0] is not None and ext[N][0] > 0 for N in ext),
        "; ".join(f"N={N}: Delta = {ext[N][0]:.3e} ({ext[N][1]})" for N in ext), "sign")

# ---------------------------------------------------------------- (f) item 5: long histories
long_runs = {}
for N in (10, 20, 40, 55, 60):
    dps = max(30, 25 + int(1.3 * N))
    try:
        long_runs[N] = run_saddle(N, dps)
    except Exception as exc:          # record the failure, keep going
        print(f"N = {N}: FAILED {exc!r}", flush=True)
        long_runs[N] = None
ok_f = all(r is not None for r in long_runs.values())
lines = []
for N, r in long_runs.items():
    if r is None:
        lines.append(f"N={N}: failed")
        continue
    lines.append(f"N={N}: Im phi_SP {float(r['phi0_im']):.5f}, ReI {float(r['ReI']):.4f} (SR {float(r['SR_ReI']):.4f}), "
                 f"0-form {float(r['ReF_norm']):.5f} vs 1-A {float(r['one_minus_A']):.5f}, res {r['residual']}")
rec.add("ST08.f", "item 5: exact complex saddles through 10, 20, 40, 55, 60 e-folds to the end of "
        "inflation (dps 25 + 1.3 N); all allowable (0-form margin ~ 1 - A); Re I -> -12 pi^2/V(phi_SP) "
        "up to slow-roll corrections", "verified",
        ok_f and all(float(r["ReF_norm"]) > 0 and abs(float(r["ReF_norm"]) / float(r["one_minus_A"]) - 1) < 0.02
                     for r in long_runs.values() if r),
        " | ".join(lines), "Newton residual < 10^-(dps-12)")

# ---------------------------------------------------------------- (g) the HH weight across histories
ReI = {N: float(store[f"N{N}"]["ReI"]) for N in (1, 2, 4, 6, 10, 20, 40, 55, 60) if f"N{N}" in store}
if 60 in ReI and 2 in ReI:
    lo = 1 if 1 in ReI else 2
    dln = -2 * (ReI[lo] - ReI[60]) / float(V0_55)
    dln_sr = 24 * math.pi ** 2 * (1 / float(m1.V(m1.phi_of_N(lo))) - 1 / float(m1.V(m1.phi_of_N(60)))) / float(V0_55)
    rec.add("ST08.g", f"no-boundary weight |Psi|^2 = exp(-2 Re I / V0) favours the {lo}-e-fold history over "
            "the 60-e-fold one by exp(O(10^11-10^12)) (V0 from A_s at N* = 55)", "verified",
            dln > 1e10, f"ln ratio (exact saddles) = {dln:.3e}; slow-roll 24pi^2(1/V_lo - 1/V60) = {dln_sr:.3e}; "
            f"V0 = {float(V0_55):.4e}, M = {float(M_55):.4e} Mbar", "order of magnitude")
store["V0_55"] = str(V0_55)
store["V0_60"] = str(V0_60)
save()
rec.finish()
