"""Referee check r4: the universal log 32 pi^2 eta_phi = L + C_R at a = 0, L = ln(Lambda^2/sigma), sigma = s(w).

Analytic intercepts (derived for this report): if g(x) = (1/32pi^2)(x^2/2)(ln x + kappa) + (terms linear in x) + O(x^3),
then at a = 0 and sigma = w^2/2, 32 pi^2 eta = L - ln 2 - kappa.  kappa: P1 -1/2; P2a gamma - 1/2; P3a gamma - 3/2;
P3b -3/2; P3c -3/2 + 3 ln2 - ln3; P4 -3/2 + ln 2; S1b -3/2.  Uses r3's closed forms and quadratures (own code).
Also: the MS-bar flip at a = 0, sigma* = (e^{3/2}/2) mu0^2, and its m_max.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/studies/bidoublet_tilt_2026-10/working/referee_checks"))
import numpy as np
import mpmath as mp
import r3_eta as R   # own referee module (r3); importing re-runs nothing heavy beyond its prints

mp.mp.dps = 60   # run 2: raised from 30 (P2a closed form cancels ln x against E_1 at w = 1e-6)
L2 = mp.log(2)
KAPPA = {"P1": -mp.mpf(1) / 2, "P2a": mp.euler - mp.mpf(1) / 2, "P3a": mp.euler - mp.mpf(3) / 2, "P3b": -mp.mpf(3) / 2,
         "P3c": -mp.mpf(3) / 2 + 3 * L2 - mp.log(3), "P4": -mp.mpf(3) / 2 + L2, "S1b": -mp.mpf(3) / 2}
RUN3 = {"P1": (1.000040, -0.1941), "P2a": (1.000017, -0.7708), "P2b": (0.999976, -1.6926), "P2c": (1.000037, -0.4826),
        "P3a": (1.000043, 0.2286), "P3b": (1.000046, 0.8058), "P3c": (1.000041, -0.1749), "P5": (1.000034, -0.6940),
        "P4": (1.000042, 0.1127)}
WS = [mp.mpf(10) ** -k for k in (6, 5, 4, 3, 2)]
print("\nr4: universal log, a = 0, w/Lambda = 1e-6 ... 1e-2")
for n in ["P1", "P2a", "P2b", "P2c", "P3a", "P3b", "P3c", "P4", "P5", "S1b"]:
    Ls, ys = [], []
    for w in WS:
        sig = -mp.expm1(-w ** 2) / 2
        D = R.D_closed(R.CLOSED[n], 0, sig) if n in R.CLOSED else R.D_quad(n, 0, sig)
        Ls.append(float(mp.log(1 / sig)))
        ys.append(float(32 * mp.pi ** 2 * 16 * D / w ** 4))
    sl, ic = np.polyfit(Ls, ys, 1)
    # exact-limit intercept: y - L at the smallest w (power corrections ~ w^2 there are 1e-12)
    c_lim = ys[0] - Ls[0]
    an = (-L2 - KAPPA[n]) if n in KAPPA else None
    r3v = RUN3.get(n)
    print(f"  {n:4s}: fit slope {sl:.6f}, intercept {ic:+.4f}; C at w = 1e-6: {c_lim:+.5f}"
          + (f"; analytic C = {float(an):+.5f}" if an is not None else "")
          + (f"; run 3: slope {r3v[0]:.6f}, C {r3v[1]:+.4f}" if r3v else ""))
# why the fitted slopes differ from 1 by ~4e-5: sigma = (1 - e^{-w^2})/2 != w^2/2 and eta is normalised by w^4
print("  note: (2 sigma/w^2)^2 = 1 - w^2 + ... ; at w = 1e-2 this shifts 32pi^2 eta by ~1e-4 x L, i.e. the ~4e-5 slope offset")

# MS-bar flip at a = 0
with mp.workdps(40):
    f = lambda s: R.D_closed(lambda x: R.gMS(x, 1), 0, s)
    root = mp.findroot(f, 2.2)
    pred = mp.e ** mp.mpf(1.5) / 2
    print(f"  MS-bar flip at a = 0: sigma* = {mp.nstr(root, 15)} mu0^2 vs e^(3/2)/2 = {mp.nstr(pred, 15)}; "
          f"m_max = sqrt(sigma*) = {mp.nstr(mp.sqrt(root), 6)} mu0")
# sufficient condition: g'' < 0 on [a, a + sigma] when a + sigma <= mu0^2 -> eta > 0 (scan)
bad = 0
for ao in (0, 0.01, 0.1, 1, 10, 100, 1000):
    for sig in (mp.mpf("0.001"), mp.mpf("0.01"), mp.mpf("0.1"), mp.mpf("0.5")):
        a = ao * sig
        if a + sig <= 1:
            if not R.D_closed(lambda x: R.gMS(x, 1), a, sig) > 0:
                bad += 1
print(f"  MS-bar (mu0 = Lambda): eta > 0 at every scanned point with m_max <= mu0: {'yes' if bad == 0 else 'NO'}")
