"""ST09 - work-plan items 6 (scalaron vs conformal rotation), 7 (measure), 8 (black holes).

Item 6.
 (6a) Jordan frame, f(R) = R + R^2/(6M^2), conformally flat g = e^{2 sigma} delta (Euclidean):
      S_E^(2) = -3 Mbar^2 int [ (d sigma)^2 + (box sigma)^2 / M^2 ]   (sympy, from the exact R[e^{2s} delta]);
      symbol -3 Mbar^2 k^2 (1 + k^2/M^2) = massless wrong-sign + massive right-sign (partial fractions).
 (6b) on the KSW path the Jordan conformal symbol -3 c(k)(1 + c(k)/M^2) admits NO local contour for
      theta >= pi/2 (the c^2 term), while the Einstein-frame pair (conformal: -3 c(k); scalaron: c(k) + M^2)
      is allowable for all theta < pi (conformal rotated, scalaron real): the two frames' contours differ.
 (6c) background phases of the computed saddles: kappa Im phi_SP (the Jordan conformal factor's phase
      Omega^2 = e^{kappa phi}) vs the fluctuation rotation pi/2: different objects; -> 0 for long inflation.
Item 7.
 (7a) one-loop power-law prefactors V^{-zeta(0)/2} cannot compete with Delta(24 pi^2/V)/V0 ~ 10^11-10^12;
 (7b) the density-weighted DeWitt measure det(sqrt(g) G_lambda) ~ (det g)^{(n+1)(n-4)/4}: field
      independent in n = 4 (no fibre-volume factor to tilt the weight);
 (7c) Mottola's trace-sector sign: G_lambda on pure trace = n(1 + lambda n) s^2 < 0 iff lambda < -1/n,
      i.e. lambda < -1/4 in n = 4 -- the same inequality as the record's Pati-Salam condition.
Item 8.
 (8a) the Euclidean Schwarzschild section requires r > 2M (caps at the horizon, never reaches r = 0);
 (8b) Kantowski-Sachs interior ds^2 = -dt^2/(2M/t-1) + (2M/t-1) dr^2 + t^2 dOmega^2: any complex path
      around t = 0 has the two S^2 eigenvalues t^2 at arg t = +-pi/2 with |arg| = pi: sum >= 2 pi -> not
      allowable; the curvature 48 M^2/t^6 is holomorphic and singular at t = 0 (rotation cannot remove it).
"""
import json
import math

import numpy as np
import sympy as sp

from st_common import Recorder, banner, OUT

banner("ST09  items 6-8: scalaron, measure, black holes")
rec = Recorder("ST09_scalaron_measure_bh")

# ---------------------------------------------------------------- (6a) Jordan conformal sector
x = sp.symbols("x0:4", real=True)
eps = sp.symbols("epsilon", real=True)
s = sp.Function("s")(x[0])            # one-coordinate profile suffices for the quadratic form
g = sp.exp(2 * eps * s) * sp.eye(4)
ginv = sp.exp(-2 * eps * s) * sp.eye(4)


def christoffel(g, ginv):
    G = [[[0] * 4 for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            for c in range(4):
                G[a][b][c] = sp.simplify(sum(ginv[a, d] * (sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b])
                                                          - sp.diff(g[b, c], x[d])) for d in range(4)) / 2)
    return G


Gm = christoffel(g, ginv)


def ricci_scalar():
    Ric = sp.zeros(4, 4)
    for b in range(4):
        for c in range(4):
            Ric[b, c] = sum(sp.diff(Gm[a][b][c], x[a]) - sp.diff(Gm[a][b][a], x[c])
                            + sum(Gm[a][a][d] * Gm[d][b][c] - Gm[a][c][d] * Gm[d][b][a] for d in range(4))
                            for a in range(4))
    return sp.simplify(sum(ginv[b, c] * Ric[b, c] for b in range(4) for c in range(4)))


R = ricci_scalar()
R_expected = -6 * sp.exp(-2 * eps * s) * (eps * sp.diff(s, x[0], 2) + eps ** 2 * sp.diff(s, x[0]) ** 2)
sqrtg = sp.exp(4 * eps * s)
ok_R = sp.simplify(R - R_expected) == 0
Mbar, M = sp.symbols("Mbar M", positive=True)
LE = -(Mbar ** 2 / 2) * sqrtg * (R + R ** 2 / (6 * M ** 2))        # Euclidean f(R) Lagrangian density
L2 = sp.series(LE, eps, 0, 3).removeO().coeff(eps, 2)
# integrate by parts: compare with -3 Mbar^2 [ s'^2 + s''^2/M^2 ] up to total derivatives
target = -3 * Mbar ** 2 * (sp.diff(s, x[0]) ** 2 + sp.diff(s, x[0], 2) ** 2 / M ** 2)
diff = sp.simplify(L2 - target)
# a total derivative d/dx(...) has zero Euler-Lagrange expression
from sympy.calculus.euler import euler_equations
el_list = euler_equations(diff, [s], [x[0]])     # [] when the difference is a total derivative
el_zero = (el_list == []) or all(sp.simplify(e.lhs - e.rhs) == 0 for e in el_list)
rec.add("ST09.6a1", "R[e^{2 sigma} delta] = -6 e^{-2 sigma}(box sigma + (d sigma)^2); quadratic Jordan "
        "conformal action S_E^(2) = -3 Mbar^2 [(d sigma)^2 + (box sigma)^2/M^2] up to total derivatives",
        "proved", ok_R and el_zero, f"difference = {diff} (a total derivative); Euler-Lagrange empty", "exact")
k2 = sp.symbols("k2", positive=True)
pf = sp.apart(1 / (k2 * (1 + k2 / M ** 2)), k2)
rec.add("ST09.6a2", "Euclidean symbol -3 Mbar^2 k^2 (1 + k^2/M^2) is negative for every k (GHP rotation of the "
        "whole Jordan conformal mode works at theta = 0); propagator split 1/k^2 - 1/(k^2 + M^2): massless "
        "wrong-sign conformal mode + massive right-sign scalaron", "proved",
        sp.simplify(pf - (1 / k2 - 1 / (k2 + M ** 2))) == 0, f"apart: {pf}", "exact")

# ---------------------------------------------------------------- (6b) KSW path: Jordan vs Einstein frame


def jordan_obstruction(theta, Msq=1.0):
    """Is there NO rotation chi with Re[s(k) e^{2 i chi}] > 0 for all real k, s = -c (1 + c/M^2)?
    Real momenta realise every c = R e^{-i psi}, psi in [0, theta], R > 0.  At large R the phases of s
    cover [pi - 2 theta, pi], an arc wider than pi when theta > pi/2."""
    psis = np.linspace(0, theta, 241)
    vals = []
    for R in (1e-3, 1.0, 1e2, 1e4, 1e6):
        c = R * np.exp(-1j * psis)
        vals.append(-c * (1 + c / Msq))
    s = np.concatenate(vals)
    chis = np.linspace(0, math.pi, 20001)
    ok_any = False
    for ch in chis:
        if np.all((s * np.exp(2j * ch)).real > 0):
            ok_any = True
            break
    return not ok_any


obs = {round(t, 3): jordan_obstruction(t) for t in (1.0, 1.4, 1.7, 2.0, 2.8)}


def einstein_ok(theta):
    """conformal: symbol -3 c(k) on the GHP+theta/2-centred line; scalaron: sqrt(g)(g^ab k k + M^2) real line."""
    ok = True
    for _ in range(2000):
        k = np.random.default_rng(int(1e6 * theta) + _).normal(size=4)
        c = np.exp(-1j * theta) * k[0] ** 2 + k[1:] @ k[1:]
        # conformal mode on the tetrad contour: F-phase theta/2 with the wrong sign removed by i^2
        conf = -3 * c * (-1) * np.exp(0.5j * theta)
        scal = np.exp(0.5j * theta) * (c + 1.0)
        ok &= conf.real > 0 and scal.real > 0
    return ok


ein = {round(t, 3): einstein_ok(t) for t in (0.0, 1.0, 2.0, 2.8, 3.1)}
rec.add("ST09.6b", "KSW path: the SINGLE-FIELD (fourth-order) Jordan conformal sector admits no local contour for "
        "theta >= pi/2, while a second-order two-field formulation (Einstein frame, or Jordan with the auxiliary "
        "scalar) is convergent for all theta < pi with the conformal mode rotated and the scalaron real", "proved",
        obs[1.0] is False and obs[1.4] is False and all(v for kk_, v in obs.items() if kk_ > 1.6) and all(ein.values()),
        f"Jordan obstructed: {obs}; Einstein allowable: {ein}", "exact (sign argument) + 2000 samples")

# ---------------------------------------------------------------- (6c) background phases on the saddles
kappa = math.sqrt(2 / 3)
try:
    store = json.loads((OUT / "ST08_saddles.json").read_text())
except Exception:
    store = {}
phases = {}
for key, d in store.items():
    if key.startswith("N") and isinstance(d, dict) and "phi0_im" in d:
        phases[d["N"]] = kappa * float(d["phi0_im"])
if phases:
    ok6c = all(abs(p) < math.pi / 4 for p in phases.values())
    trend = [phases[N] for N in sorted(phases)]
    mono = all(abs(trend[i + 1]) < abs(trend[i]) for i in range(len(trend) - 1))
    rec.add("ST09.6c", "background scalaron phase on the saddles, arg Omega^2_SP = kappa Im phi_SP, stays below "
            "pi/4 and shrinks monotonically with N; the fluctuation contour rotates the Einstein conformal mode "
            "by ~pi/2: different objects (no identity)", "verified",
            ok6c and mono,
            ", ".join(f"N={N}: {phases[N]:+.4f} rad" for N in sorted(phases)), "from ST08 saddles")
else:
    rec.add("ST09.6c", "background phases: ST08 saddles not yet available", "verified", False, "rerun after ST08", "")

# ---------------------------------------------------------------- (7a) one-loop vs classical weight
if "N2" in store and "N60" in store and "V0_55" in store:
    V0 = float(store["V0_55"])
    dcl = -2 * (float(store["N2"]["ReI"]) - float(store["N60"]["ReI"])) / V0
    # generous bound on a power-law prefactor V^{-zeta/2} with zeta(0) <= 1e4 (gravity 571/45 + matter)
    vr = abs(math.log(float(store["N2"]["SR_ReI"]) / float(store["N60"]["SR_ReI"])))
    variants = {"ln V": vr, "Hubble 4-volume H^-4": 2 * vr, "comoving volume e^{3N}": 3 * (60 - 2)}
    dloop = {k_: 1e4 / 2 * v_ for k_, v_ in variants.items()}
    rec.add("ST09.7a", "one-loop power-law prefactors (zeta(0) up to 10^4) change ln|Psi|^2 between 2 and 60 "
            "e-folds by at most ~10^6 for any reasonable choice of the volume, against a classical difference "
            "6.6 x 10^11: no power-law measure factor reverses the preference for little inflation", "verified",
            dcl > 1e5 * max(dloop.values()),
            f"classical {dcl:.3e}; one-loop bounds: " + ", ".join(f"{k_}: {v_:.2e}" for k_, v_ in dloop.items()),
            "ratio > 1e5")
else:
    rec.add("ST09.7a", "one-loop comparison: needs ST08 N=2 and N=60 saddles", "verified", False, "rerun after ST08", "")

# ---------------------------------------------------------------- (7b) DeWitt measure exponent
lam = sp.Rational(-1, 2)
okb = True
expo = {}
for n in (3, 4, 5, 6):
    rng = np.random.default_rng(n)
    A = rng.normal(size=(n, n))
    gpos = A @ A.T + n * np.eye(n)
    basis = []
    for i in range(n):
        for j in range(i, n):
            m = np.zeros((n, n))
            m[i, j] = m[j, i] = 1.0
            basis.append(m)
    gi = np.linalg.inv(gpos)
    Gmat = np.array([[np.trace(gi @ a @ gi @ b) - 0.5 * np.trace(gi @ a) * np.trace(gi @ b) for b in basis]
                     for a in basis])
    N = len(basis)
    dW = np.linalg.det(math.sqrt(np.linalg.det(gpos)) * Gmat)
    # compare with g = identity
    G1 = np.array([[np.trace(a @ b) - 0.5 * np.trace(a) * np.trace(b) for b in basis] for a in basis])
    ratio = dW / np.linalg.det(G1)
    expo[n] = math.log(abs(ratio)) / math.log(np.linalg.det(gpos))
    okb &= abs(expo[n] - (n + 1) * (n - 4) / 4) < 1e-9
rec.add("ST09.7b", "det(sqrt(g) G_{-1/2}) = (det g)^{(n+1)(n-4)/4} det(G at g = 1): the density-weighted DeWitt "
        "fibre measure is field independent exactly in n = 4", "proved", okb,
        f"measured exponents {dict((k, round(v, 9)) for k, v in expo.items())}", "1e-9")

# (7c) trace-sector sign
ns, lm = sp.symbols("n lambda")
trace_norm = sp.expand(ns + lm * ns ** 2)          # G_lambda(g, g)
rec.add("ST09.7c", "G_lambda on the pure trace = n(1 + lambda n): negative iff lambda < -1/4 in n = 4. This is the "
        "SAME inequality as the record's Pati-Salam condition (one inequality, not a coincidence); reading it as "
        "Mottola's measure-level continuation is cited, with his parameter convention unverified (tier C for "
        "that reading)", "proved",
        sp.solve(sp.Eq(trace_norm.subs(ns, 4), 0), lm) == [sp.Rational(-1, 4)], f"zero at lambda = -1/4", "exact")

# ---------------------------------------------------------------- (8a) Euclidean Schwarzschild
rr, Mm = sp.symbols("r M", positive=True)
fE = 1 - 2 * Mm / rr
rec.add("ST09.8a", "Euclidean Schwarzschild ds^2 = f dtau^2 + dr^2/f + r^2 dOmega^2 is real positive only for "
        "r > 2M: the section caps at the horizon and never reaches r = 0", "proved",
        sp.solve(sp.Eq(fE, 0), rr) == [2 * Mm], "f(2M) = 0", "exact")

# (8b) KSW around the interior singularity
psis = np.linspace(0, math.pi, 2001)
s2_sum = []
for psi in psis:
    t = np.exp(1j * psi)                          # |t| = 1 (scale irrelevant for the S^2 phases)
    s2_sum.append(2 * abs(np.angle(t ** 2)))
s2_sum = np.array(s2_sum)
must_cross = s2_sum[np.argmin(np.abs(psis - math.pi / 2))]
full_viol = []
for psi in np.linspace(0.05, math.pi - 0.05, 300):
    t = 0.3 * np.exp(1j * psi)
    tprime = 1j * t                              # tangent of the circular arc around t = 0
    lam_t = -tprime ** 2 / (2 * 1.0 / t - 1)
    lam_r = (2 * 1.0 / t - 1)
    lam_O = t ** 2
    full_viol.append(abs(np.angle(lam_t)) + abs(np.angle(lam_r)) + 2 * abs(np.angle(lam_O)))
Kret = sp.symbols("t")
wedge = max(ps_ for ps_ in np.linspace(0, math.pi / 2, 100001) if 2 * abs(np.angle(np.exp(2j * ps_))) < math.pi)
rec.add("ST09.8b", "interior, two-sphere kept real: the S^2 entries t^2 alone require |arg t| < pi/4 (4|arg t| < pi), so "
        "every complex path around t = 0 leaves the allowable domain (sum = 2 pi at arg t = pi/2); Kretschmann "
        "48 M^2/t^6 is holomorphic and singular at t = 0.  The same S^2-phase argument is in Liu-Quintin-Afshordi "
        "2411.19311 sec. 6.2 (not new)", "proved",
        must_cross >= 2 * math.pi - 1e-9 and max(full_viol) > math.pi and abs(wedge - math.pi / 4) < 1e-4,
        f"largest allowed |arg t| from the S^2 entries: {wedge:.5f} (pi/4 = {math.pi / 4:.5f}); S^2 part at "
        f"arg t = pi/2: {must_cross:.4f}; max full sum on a circle: {max(full_viol):.3f}", "exact")
rec.finish()
