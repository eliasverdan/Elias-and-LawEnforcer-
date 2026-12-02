"""Refining the post-inflation Higgs window (follow-up to higgs_postinflation_test.py / _scan.py).

Two refinements:
 (1) The Higgs variance from inflation is computed, not assumed. Modes k from e^-9 to 1 times a_end H_end are
     started in the Bunch-Davies vacuum at k = 30 aH during inflation and evolved with the full m_eff^2(t)
     (paper 3's Lagrangian, higgs_postinflation_test.py) through the end of inflation and 300 inflaton
     oscillations, with the thermal mass 0.11 T^2. The classical (long-wavelength) variance is
     sigma^2(t) = int_{k < a_end H_end} dln k  k^3 |h_k|^2 / 2 pi^2. For a heavy Higgs (xi_H < -0.19,
     m > 3H/2 during inflation) this replaces the light-field formula used before.
 (2) The SM quartic runs: lambda(mu) from two-loop RGEs (one-loop gauge and Yukawa terms in full; at two
     loops the gauge couplings, the top Yukawa and the leading lambda terms), with the NNLO matching values
     of Buttazzo et al. (JHEP 12 (2013) 089) at mu = m_t. Checked against their central result before use.
     The safety test then uses lambda(h) at the field value h (mu = h), instead of a constant -0.01.
Safety: n_safe = largest n for which an n-sigma fluctuation is never driven over by the quartic,
3|lambda(h)| h^2 < max(m_stab^2(h), 0) + (3H/2)^2 when lambda(h) < 0, with the thermal mass only for h < T.
Our universe needs n_safe >~ 17.
"""
import io, contextlib, numpy as np
from scipy.integrate import solve_ivp

# ---------------------------------------------------------------- (2) SM running
k16 = 1 / (16 * np.pi ** 2)
def beta(t, y):
    g1, g2, g3, yt, lam = y
    b1 = 41 / 6 * g1 ** 3
    b2 = -19 / 6 * g2 ** 3
    b3 = -7 * g3 ** 3
    byt = yt * (4.5 * yt ** 2 - 8 * g3 ** 2 - 2.25 * g2 ** 2 - 17 / 12 * g1 ** 2)
    bl = (24 * lam ** 2 - 6 * yt ** 4 + 3 / 8 * (2 * g2 ** 4 + (g2 ** 2 + g1 ** 2) ** 2)
          + lam * (12 * yt ** 2 - 9 * g2 ** 2 - 3 * g1 ** 2))
    # two loops
    b1_2 = g1 ** 3 * (199 / 18 * g1 ** 2 + 4.5 * g2 ** 2 + 44 / 3 * g3 ** 2 - 17 / 6 * yt ** 2)
    b2_2 = g2 ** 3 * (1.5 * g1 ** 2 + 35 / 6 * g2 ** 2 + 12 * g3 ** 2 - 1.5 * yt ** 2)
    b3_2 = g3 ** 3 * (11 / 6 * g1 ** 2 + 4.5 * g2 ** 2 - 26 * g3 ** 2 - 2 * yt ** 2)
    byt_2 = yt * (-12 * yt ** 4 + yt ** 2 * (36 * g3 ** 2 + 225 / 16 * g2 ** 2 + 131 / 16 * g1 ** 2 - 12 * lam)
                  + 6 * lam ** 2 - 108 * g3 ** 4 - 23 / 4 * g2 ** 4 + 1187 / 216 * g1 ** 4
                  + 9 * g2 ** 2 * g3 ** 2 + 19 / 9 * g1 ** 2 * g3 ** 2 - 0.75 * g1 ** 2 * g2 ** 2)
    bl_2 = (-312 * lam ** 3 - 144 * lam ** 2 * yt ** 2 - 3 * lam * yt ** 4 + 30 * yt ** 6
            + 80 * g3 ** 2 * lam * yt ** 2 - 32 * g3 ** 2 * yt ** 4)
    return [k16 * b1 + k16 ** 2 * b1_2, k16 * b2 + k16 ** 2 * b2_2, k16 * b3 + k16 ** 2 * b3_2,
            k16 * byt + k16 ** 2 * byt_2, k16 * bl + k16 ** 2 * bl_2]

CAL = 0.31   # GeV: the truncated two-loop running is calibrated to Buttazzo et al.'s lambda(M_Pl) = -0.0143 at
             # m_t = 173.10 by evaluating it at m_t - CAL (stands in for the omitted electroweak 2-loop and 3-loop terms)
def run_lambda(mt, mh=125.2, a3=0.1180, cal=True):
    mt = mt - CAL if cal else mt
    y0 = [0.35830 + 0.00011 * (mt - 173.10), 0.64779 + 0.00004 * (mt - 173.10),
          1.1666 + 0.00314 * (a3 - 0.1184) / 0.0007 - 0.00046 * (mt - 173.10),
          0.93690 + 0.00556 * (mt - 173.10) - 0.00042 * (a3 - 0.1184) / 0.0007,
          0.12604 + 0.00206 * (mh - 125.15) - 0.00004 * (mt - 173.10)]
    s = solve_ivp(beta, (np.log(mt), np.log(2.4e18)), y0, dense_output=True, rtol=1e-9, atol=1e-12)
    return lambda mu: s.sol(np.log(np.clip(mu, mt, 2.4e18)))[4]

print("=== Check of the running against Buttazzo et al. 2013 (m_t = 173.1, m_h = 125.15, alpha_s = 0.1184) ===")
lam_raw = run_lambda(173.10, 125.15, 0.1184, cal=False)
print("  uncalibrated: lambda(M_Pl) = %.4f" % lam_raw(2.4e18))
lam0 = run_lambda(173.10, 125.15, 0.1184)
mus = np.logspace(3, np.log10(2.4e18), 400)
ls = lam0(mus)
print("  calibrated:   lambda(M_Pl) = %.4f (theirs -0.0143); zero crossing at %.1e GeV (theirs ~1e10)"
      % (ls[-1], mus[np.argmax(ls < 0)]))
cases = [("m_t = 172.57 (current average)", 172.57), ("m_t = 172.0 (-2 sigma)", 172.0), ("m_t = 171.4 (-4 sigma)", 171.4)]
lamfs = {}
for lab, mt in cases:
    f = run_lambda(mt)
    lamfs[lab] = f
    l = f(mus)
    neg = l < 0
    print("  %-32s lambda(1e11) = %+.4f, lambda(1e12) = %+.4f, lambda(1e13) = %+.4f, zero at %s"
          % (lab, f(1e11), f(1e12), f(1e13), "%.1e GeV" % mus[np.argmax(neg)] if neg.any() else "none"))
print()

# ---------------------------------------------------------------- (1) background and modes
src = open('higgs_postinflation_test.py').read().split('def background_and_modes')[0]
with contextlib.redirect_stdout(io.StringIO()):
    exec(src)

def history(xi, n_osc=300, psi0=3.6):
    Gam = 37.0 * (1 + 6 * xi) ** 2 / MPg
    def bg(t, y):
        p, pd, la, rr = y
        H = np.sqrt((0.5 * pd ** 2 + U(p) + rr) / 3)
        return [pd, -(3 * H + Gam) * pd - dU(p), H, -4 * H * rr + Gam * pd ** 2]
    p0 = phi_v - psi0
    H0 = np.sqrt(U(p0) / 3)
    def end_ev(t, y):
        p, pd, la, rr = y
        return pd ** 2 / 2 - (0.5 * pd ** 2 + U(p) + rr) / 3
    end_ev.terminal = True; end_ev.direction = 1
    s1 = solve_ivp(bg, (0, 1e9), [p0, -dU(p0) / (3 * H0), 0.0, 0.0], events=end_ev,
                   rtol=1e-11, atol=1e-18, max_step=2e4)
    t_end = s1.t_events[0][0]
    y_end = s1.y_events[0][0]
    t_max = t_end + 2 * np.pi / mphi * n_osc
    s = solve_ivp(bg, (0, t_max), [p0, -dU(p0) / (3 * H0), 0.0, 0.0], dense_output=True,
                  rtol=1e-11, atol=1e-18, max_step=2e3)
    H_end = np.sqrt((0.5 * y_end[1] ** 2 + U(y_end[0]) + y_end[3]) / 3)
    return s, t_end, t_max, np.exp(y_end[2]), H_end

def mode_variance(xi, n_osc=300):
    s, t_end, t_max, a_end, H_end = history(xi, n_osc)
    def bgv(t):
        p, pd, la, rr = s.sol(t)
        H = np.sqrt((0.5 * pd ** 2 + U(p) + rr) / 3)
        return p, pd, np.exp(la), H, T_of(rr)
    # time at which a mode k satisfies k = 30 a H (during inflation): bisection on the background
    tgrid = np.linspace(0, t_end, 4000)
    aH = np.array([bgv(t)[2] * bgv(t)[3] for t in tgrid])
    xs = np.linspace(0, 9, 19)
    ks = a_end * H_end * np.exp(-xs)
    t_out = np.linspace(t_end, t_max, 600)
    P = np.zeros((len(ks), len(t_out)))
    P_end = np.zeros(len(ks))
    for i, k in enumerate(ks):
        j = np.argmax(aH * 30 > k) if np.any(aH * 30 > k) else 0
        ts = tgrid[max(j - 1, 0)] if aH[0] * 30 < k else 0.0
        p, pd, a, H, T = bgv(ts)
        h0 = 1 / (a * np.sqrt(2 * k))
        y0 = [h0, 0.0, (-H) * h0, -(k / a) * h0]      # Re h, Im h, Re hdot, Im hdot
        def rhs(t, y):
            p, pd, a, H, T = bgv(t)
            w2 = k ** 2 / a ** 2 + meff2(p, pd, xi) + cT * T ** 2
            return [y[2], y[3], -3 * H * y[2] - w2 * y[0], -3 * H * y[3] - w2 * y[1]]
        sol = solve_ivp(rhs, (ts, t_max), y0, t_eval=np.concatenate(([t_end], t_out[1:])),
                        rtol=1e-8, atol=1e-30, method='DOP853', max_step=2e3)
        amp2 = sol.y[0] ** 2 + sol.y[1] ** 2
        P[i] = k ** 3 * amp2 / (2 * np.pi ** 2)
        P_end[i] = P[i][0]
    # integrate over ln k (xs ascending = k descending)
    sig2 = np.trapezoid(P[::-1], -xs[::-1], axis=0) if hasattr(np, 'trapezoid') else np.trapz(P[::-1], -xs[::-1], axis=0)
    sig2 = np.abs(sig2)
    back = [bgv(t) for t in t_out]
    H = np.array([b[3] for b in back]); T = np.array([b[4] for b in back])
    M2 = np.array([meff2(b[0], b[1], xi) for b in back])
    return t_out, sig2, H, T, M2, H_end, P_end, xs

def n_safe_run(sig, H, T, avg, lamf):
    best = 0.0
    for n in np.linspace(0.2, 40, 400):
        h = n * sig * MPg                                   # GeV
        l = lamf(np.maximum(h, 200.0))
        mst = avg + np.where(h < T * MPg, cT * T ** 2, 0.0)
        bad = (l < 0) & (3 * np.abs(l) * (n * sig) ** 2 - np.maximum(mst, 0) > (1.5 * H) ** 2)
        if np.any(bad):
            break
        best = n
    return best

print("=== Higgs variance from the mode evolution, and safety with the running quartic ===")
print("  (light-field formula for comparison: sigma/H = sqrt(3/(8 pi^2 * 12|xi_H|)) )")
for xi in [-0.06, -0.3, -0.4, -0.5, -0.6]:
    t, sig2, H, T, M2, H_end, P_end, xs = mode_variance(xi)
    sig = np.sqrt(sig2)
    nper = 2 * np.pi / mphi / (t[1] - t[0])
    w = max(int(nper), 1)
    avg = np.array([M2[max(0, i - w // 2): i + w // 2 + 1].mean() for i in range(len(M2))])
    light = np.sqrt(3 / (8 * np.pi ** 2 * 12 * abs(xi)))
    j10 = np.argmin(abs((t - t[0]) * mphi / (2 * np.pi) - 10))
    print("xi_H = %+.2f: sigma_end/H_end = %.3f (light-field formula %.3f); sigma at 10 osc = %.2e GeV; max sigma = %.2e GeV"
          % (xi, sig[0] / H_end, light, sig[j10] * MPg, sig.max() * MPg))
    out = []
    for lab, mt in cases:
        out.append(n_safe_run(sig, H, T, avg, lamfs[lab]))
    out.append(n_safe_run(sig, H, T, avg, lambda mu: -0.01 + 0 * mu))
    print("   n_safe: m_t = 172.57: %.1f,  172.0: %.1f,  171.4: %.1f,  constant lambda = -0.01: %.1f" % tuple(out))
