# vacuum_couplings.py -- exploratory (not pre-registered), 27 Sep 2026
# Predictivity of KK on N once the ratio a/b is fixed, and the ratio the data need if Pati-Salam breaks AT M_KK
# (geometric W_B: the Hopf lens quotient S^5/Z3, isometry U(3) x SO(4) = SU(3) x U(1)_{B-L} x SU(2)_L x SU(2)_R).
# One-loop running (GUT-normalised U(1)), flux-doubled KK relations (kk_thresholds T1):
#   g4^2(1/a) = 6/(Mbar a)^2,  gL^2(1/b) = gR^2(1/b) = 4/(Mbar b)^2,  Mbar = 2.435e18 GeV.
# On the round lens space the U(3) Killing vectors keep the SO(6) normalisation, so g3 = g_{B-L}^{PS} = g4 at 1/a,
# with T15 = sqrt(3/8)(B-L); hypercharge matching alpha1^-1 = (3/5) alphaR^-1 + (2/5) alphaBL^-1 at m_R.
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.optimize import brentq

MZ = 91.1876
AEM, S2W, AS = 127.951, 0.23122, 0.1180
MBAR = 2.435e18
A1 = (3 / 5) * AEM * (1 - S2W)
A2 = AEM * S2W
A3 = 1 / AS
PI = math.pi


def say(*a):
    print(*a, flush=True)


def run(ainv, b, mu, mu0):
    return ainv - b / (2 * PI) * math.log(mu / mu0)


say("inputs at MZ: alpha1^-1 = %.3f, alpha2^-1 = %.3f, alpha3^-1 = %.3f" % (A1, A2, A3))

# ------------------------------------------------------------------------------------------------------------
say("=" * 100)
say("1. Natural fixed ratios against the Pati-Salam-running fit (kk_thresholds: free a/b = 1.32716, r = 1.5 (b/a)^2)")
r_obs = 1.5 / 1.32716 ** 2
for name, R in (("equal radii (DeWitt null section; Riem^2 vacuum)", 1.0),
                ("GB Minkowski saddle sqrt(7/3)", math.sqrt(7 / 3)),
                ("spectral-a4 Minkowski saddle", 1.238278),
                ("doublet-triplet threshold sqrt(5/3)", math.sqrt(5 / 3)),
                ("Einstein product sqrt2 (F8+Lam, FR, Ric^2)", math.sqrt(2)),
                ("Weyl^2 vacuum 1/sqrt3", 1 / math.sqrt(3))):
    r = 1.5 / R ** 2
    say("  %-50s a/b = %.4f  r = %.4f  deviation from r_obs = %.4f: %+.1f %%" % (name, R, r, r_obs, 100 * (r / r_obs - 1)))
say("  UV budget (kk_thresholds T2/T3): higher-curvature U(Lambda_s) = 11.1 %, non-universal power law 9.0 %,")
say("  matching-scale 1.2 %.  -> only deviations >~ 20 % are decisive; sqrt2 (-11.9 %) is NOT excluded by the tree test.")

# how much a fixed ratio would buy: alpha_s(MZ) prediction from r at the ~10 % level (PS running, one loop)
# PS one-loop b (LRT content, kk_thresholds T3): b4 = -10, bL = bR = -2 between m_R and M; SM below m_R.
mR = 4.5e13
bSM = (41 / 10, -19 / 6, -7)
a2mR = run(A2, bSM[1], mR, MZ); a3mR = run(A3, bSM[2], mR, MZ)
say("  sensitivity: at fixed alpha2, a shift d(alpha4^-1)(M) maps 1:1 onto alpha3^-1(MZ) (same content below M).")
for dr in (0.01, 0.05, 0.10):
    a4M = 56.4                           # alpha4^-1 at k_tr from g4 = 0.472 (null_direction_kk C0)
    d = a4M * dr                         # d ln r = d ln alpha4 at fixed alphaL
    say("   d ln r = %4.0f %% -> d alpha3^-1 = %.2f -> alpha_s(MZ) in [%.4f, %.4f]"
        % (100 * dr, d, 1 / (A3 + d), 1 / (A3 - d)))
say("  (alpha_s is measured to 0.8 %: d alpha3^-1 = 0.07, i.e. d ln r = 0.12 %; the UV budget is ~80x larger)")

# ------------------------------------------------------------------------------------------------------------
say("=" * 100)
say("2. PS broken at M_KK by the Hopf lens quotient S^5/Z3 (geometric W_B): G3221 between m_R and M_KK")
VARIANTS = {
    'minimal LR (bidoublet + Delta_R)': dict(b3=-7, bL=-3, bR=-7 / 3, bBL=11 / 2),
    'parity LR (bidoublet + Delta_R + Delta_L)': dict(b3=-7, bL=-7 / 3, bR=-7 / 3, bBL=7),
    'minimal LR, one light doublet only (no bidoublet partner)': dict(b3=-7, bL=-19 / 6, bR=-7 / 3 - 1 / 6, bBL=11 / 2),
}
say("  b-coefficients (T15 = sqrt(3/8)(B-L) normalisation): computed by hand in the report; SM below m_R.")
for vname, v in VARIANTS.items():
    # 1/a from alpha3 (b3 identical above and below m_R)
    f_a = lambda lmu: run(A3, -7, math.exp(lmu), MZ) - 4 * PI * MBAR ** 2 / (6 * math.exp(lmu) ** 2)
    mu_a = math.exp(brentq(f_a, math.log(1e15), math.log(1e19)))
    a3M = run(A3, -7, mu_a, MZ)

    def solve_mR(mu_b):
        def g(lmR):
            m = math.exp(lmR)
            a1m, a2m = run(A1, bSM[0], m, MZ), run(A2, bSM[1], m, MZ)
            aL_b = run(a2m, v['bL'], mu_b, m)
            aR_m = aL_b + v['bR'] / (2 * PI) * math.log(mu_b / m)        # alphaR = alphaL at 1/b, run down
            aBL_m = a3M + v['bBL'] / (2 * PI) * math.log(mu_a / m)       # alphaBL = alpha3 at 1/a, run down
            return (3 / 5) * aR_m + (2 / 5) * aBL_m - a1m
        grid = np.linspace(math.log(1e3), math.log(min(mu_a, mu_b) * 0.999), 400)
        vals = [g(x) for x in grid]
        roots = [brentq(g, grid[i], grid[i + 1]) for i in range(len(grid) - 1) if vals[i] * vals[i + 1] < 0]
        return [math.exp(r) for r in roots]

    mu_b = mu_a
    mRs = []
    for it in range(50):
        mRs = solve_mR(mu_b)
        if not mRs:
            break
        m = mRs[0]
        def f_b(lmu):
            mu = math.exp(lmu)
            aL = run(run(A2, bSM[1], m, MZ), v['bL'], mu, m)
            return aL - 4 * PI * MBAR ** 2 / (4 * mu ** 2)
        mu_b_new = math.exp(brentq(f_b, math.log(1e15), math.log(1e19)))
        if abs(mu_b_new / mu_b - 1) < 1e-12:
            mu_b = mu_b_new; break
        mu_b = mu_b_new
    if not mRs:
        say("  %s: NO m_R below M_KK satisfies the matching" % vname)
        # report the mismatch at m_R = 1e3 .. M
        continue
    m = mRs[0]
    aL_b = run(run(A2, bSM[1], m, MZ), v['bL'], mu_b, m)
    ratio = mu_b / mu_a                                    # a/b = (1/b)/(1/a)
    r = 1.5 / ratio ** 2
    a2M = run(run(A2, bSM[1], m, MZ), v['bL'], mu_a, m)
    say("  %s:" % vname)
    say("     1/a = %.3e GeV (10^%.3f), alpha3^-1(1/a) = %.3f;  1/b = %.3e GeV (10^%.3f), alphaL^-1(1/b) = %.3f"
        % (mu_a, math.log10(mu_a), a3M, mu_b, math.log10(mu_b), aL_b))
    say("     predicted m_R = %.3e GeV (10^%.2f)  [all roots: %s]" % (m, math.log10(m), ['%.2e' % x for x in mRs]))
    say("     a/b needed = %.4f  (r = g3^2/gL^2 KK = %.4f; alpha3/alphaL at a common scale 1/a: %.4f)"
        % (ratio, r, a2M / a3M))
    say("     vs sqrt(5/3) = 1.2910: doublet %s than the colour-triplet (6,1,1) channel; vs spectral-a4 saddle 1.2383: %+.2f %%"
        % ('LIGHTER' if ratio < math.sqrt(5 / 3) else 'heavier', 100 * (ratio / 1.238278 - 1)))

# SM-only reference: alpha3/alpha2 at 5e17 GeV
say("  reference, pure SM running: alpha3^-1, alpha2^-1 at 4.8e17 GeV = %.3f, %.3f"
    % (run(A3, -7, 4.8e17, MZ), run(A2, -19 / 6, 4.8e17, MZ)))

# ------------------------------------------------------------------------------------------------------------
say("=" * 100)
say("3. Can a larger freely acting quotient improve control?  M12^10 = |G| Mbar^2/(pi^5 a^5 b^3) (Vol/|G|);")
say("   g4, gL fix (Mbar a), (Mbar b) independently of the volume, so M12 a scales as |G|^(1/10).")
Ma, Mb = 0.850, 0.640          # kk_thresholds T2 (|G| = 2 already included)
say("   Keeping SU(3) x SU(2)_L x SU(2)_R forces G inside the centraliser: Hopf Z_k on S^5 (x the antipodal Z2).")
say("   |G| = 2k for odd k; the Hopf-only element z -> e^{2 pi i/k} z gives a closed loop of length 2 pi a / k.")
for k in (1, 3, 5, 7, 9, 15, 33, 101, 1001):
    G = 2 * k
    fac = (G / 2) ** 0.1
    loop = 2 * PI * Ma * fac / k if k > 1 else float('inf')
    say("   Hopf Z_%-5d |G| = %5d: M12 a = %.3f, M12 b = %.3f, shortest Hopf loop M12 L = %s"
        % (k, G, Ma * fac, Mb * fac, ('%.3f' % loop) + ('  (< 1: sub-Planckian loop)' if loop < 1 else '')
           if k > 1 else 'n/a'))
say("done")
