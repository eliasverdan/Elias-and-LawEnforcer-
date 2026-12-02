"""Does anything resonate, or form structure, after inflation?  (follow-up to higgs_postinflation_test.py)

Paper 3's background (M = 1 = reduced Planck mass): canonical inflaton phi, U = U0 (1 - 6 eta sinh^2(phi/sqrt6))^2,
perturbative decay to Higgs pairs through the Weyl vector, Gamma = 37 GeV (1 + 6 xi_H)^2.

A. Inflaton self-resonance. Linear fluctuations on the oscillating background, metric perturbations neglected
   (valid for k >> aH):  dphi_k'' + 3H dphi_k' + (k^2/a^2 + U''(phi(t))) dphi_k = 0, from their vacuum at the end of
   inflation, for k = 0.05-3 a m and 60 oscillations; occupation number from the adiabatic invariant. Resonance
   means occupation >> 1 growing exponentially; the energy fraction it carries is compared with the inflaton's.
B. Other channels, from earlier runs: Higgs (higgs_postinflation_scan.log), Weyl vector (weyl_tests/dm_scan.log,
   computed mode by mode on the same background), fermions (Pauli blocking: occupation <= 1).
C. Gravitational growth. Until H falls to Gamma the oscillating inflaton is pressureless matter. Sub-horizon modes
   above the Jeans length (k/a < (H m)^(1/2)) grow as delta = (2/5) zeta (a/a_k) after horizon entry at a_k (linear
   theory, matter domination). They become non-linear (delta ~ 1) when a/a_k ~ 5/(2 zeta). The matter era lasts
   a_rh/a_end = (H_end/Gamma)^(2/3) (H ~ a^(-3/2)), so modes that enter early enough collapse into bound inflaton
   clumps before reheating. Mass of a clump: the horizon mass at entry, M = 4 pi M_P^2 / H_k.
"""
import numpy as np
from scipy.integrate import solve_ivp

MPg = 2.435e18
U0 = 1.30e-10
s6 = np.sqrt(6.0)
print("=" * 100)
print("A. Inflaton self-resonance (linear Floquet on the oscillating background)")
print("=" * 100)

def setup(eta):
    def U(p): return U0 * (1 - 6 * eta * np.sinh(p / s6) ** 2) ** 2
    def dU(p):
        u = p / s6
        return U0 * 2 * (1 - 6 * eta * np.sinh(u) ** 2) * (-12 * eta * np.sinh(u) * np.cosh(u) / s6)
    def d2U(p, h=1e-5): return (dU(p + h) - dU(p - h)) / (2 * h)
    pv = s6 * np.arcsinh(1 / np.sqrt(6 * eta))
    return U, dU, d2U, pv

H_END = {}
for eta in [1e-3, 1e-4]:
    U, dU, d2U, pv = setup(eta)
    m = np.sqrt(d2U(pv))
    p0 = pv - 2.2
    H0 = np.sqrt(U(p0) / 3); pd0 = -dU(p0) / (3 * H0)
    def bg(t, y):
        p, pd, la = y
        H = np.sqrt((0.5 * pd ** 2 + U(p)) / 3)
        return [pd, -3 * H * pd - dU(p), H]
    def end_ev(t, y):
        p, pd, la = y
        return pd ** 2 / 2 - (0.5 * pd ** 2 + U(p)) / 3
    end_ev.terminal = True; end_ev.direction = 1
    s = solve_ivp(bg, (0, 1e9), [p0, pd0, 0.0], events=end_ev, rtol=1e-10, atol=1e-16, max_step=1e4)
    ye = s.y_events[0][0]; a_e = np.exp(ye[2]); He = np.sqrt((0.5 * ye[1] ** 2 + U(ye[0])) / 3)
    H_END[eta] = He * MPg; M_INF = m * MPg
    ks = np.array([0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0]) * a_e * m
    y0 = list(ye)
    for k in ks:
        w = np.sqrt(k ** 2 / a_e ** 2 + max(d2U(ye[0]), 0) + 1e-40)
        amp = 1 / np.sqrt(2 * w * a_e ** 3)
        y0 += [amp, 0.0, 0.0, -w * amp]
    def full(t, y):
        p, pd, la = y[:3]
        H = np.sqrt((0.5 * pd ** 2 + U(p)) / 3); a = np.exp(la); M2 = d2U(p)
        out = [pd, -3 * H * pd - dU(p), H]
        for i, k in enumerate(ks):
            xr, xrd, xi, xid = y[3 + 4 * i: 7 + 4 * i]
            w2 = k ** 2 / a ** 2 + M2
            out += [xrd, -3 * H * xrd - w2 * xr, xid, -3 * H * xid - w2 * xi]
        return out
    n_osc = 60
    t0 = s.t_events[0][0]; t1 = t0 + n_osc * 2 * np.pi / m
    sol = solve_ivp(full, (t0, t1), y0, t_eval=np.linspace(t0, t1, 40 * n_osc), rtol=1e-9, atol=1e-30, method='DOP853')
    p, pd, la = sol.y[:3]; a = np.exp(la)
    amp_end = (pv - p[:200].min())
    print(f"eta = {eta:g}: m = {m * MPg:.2e} GeV, H_end = {He * MPg:.2e} GeV (m/H_end = {m / He:.2f}), first swing "
          f"{amp_end:.2f} M_P below the vacuum")
    print("   k/(a_end m)   max occupation over 60 oscillations   occupation at the end")
    worst = 0
    for i, k in enumerate(ks):
        xr, xrd, xi, xid = sol.y[3 + 4 * i: 7 + 4 * i]
        w2 = k ** 2 / a ** 2 + np.array([d2U(q) for q in p])
        # occupation where the mode is oscillating (w2 > 0), averaged over one period to remove the background beat
        ok = w2 > 0
        w = np.sqrt(np.where(ok, w2, 1))
        n = a ** 3 * ((xrd ** 2 + xid ** 2) + w2 * (xr ** 2 + xi ** 2)) / (2 * w) - 0.5
        nn = np.convolve(np.where(ok, n, np.nan), np.ones(40) / 40, mode='valid')
        nmax = np.nanmax(nn); nend = np.nanmean(nn[-40:])
        worst = max(worst, nmax)
        print(f"   {ks[i] / (a_e * m):<12.2f}  {nmax:<38.3g}  {nend:.3g}")
    # energy fraction in the most-occupied band, against the inflaton's energy density at the end
    rho_phi_end = 0.5 * pd[-1] ** 2 + U(p[-1])
    kphys = m
    frac = worst * kphys ** 4 / (2 * np.pi ** 2) / rho_phi_end
    print(f"   -> largest occupation {worst:.3g}; energy fraction it could carry ~ {frac:.1e} of the inflaton's")
    print()

print("=" * 100)
print("B. The other channels (earlier runs on the same background)")
print("=" * 100)
print("   Higgs, xi_H in the window -0.3 to -0.6: max occupation 14-76 (higgs_postinflation_scan.log);")
print("     energy fraction ~ n m^4 / (2 pi^2 m^2 M_P^2) ~ 50 (m/M_P)^2 / 20 ~ 4e-10. Beyond -0.7: tachyonic resonance")
print("     (occupation 250+), which destabilises the Higgs: excluded, not structure.")
print("   Weyl vector (dark matter), all q: max |beta_k|^2 <= 5e-4 (weyl_tests/dm_scan.log): no resonance.")
print("   N1 and other fermions: Pauli blocking, occupation <= 1: no resonance by construction.")
print()

print("=" * 100)
print("C. Gravitational growth of the inflaton during the matter-like reheating phase")
print("=" * 100)
H_end_GeV = H_END[1e-3]; m_GeV = M_INF
print(f"H_end = {H_end_GeV:.2e} GeV (from the background in A)")
As, ns = 2.1e-9, 0.9624
for xi, Gam in [(0.0, 37.0), (-0.4, 37.0 * (1 - 2.4) ** 2), (-0.6, 37.0 * (1 - 3.6) ** 2)]:
    growth = (H_end_GeV / Gam) ** (2 / 3)                      # a_rh / a_end
    print(f"xi_H = {xi:+.1f}: Gamma = {Gam:.0f} GeV, matter era a_rh/a_end = {growth:.1e}")
    # zeta at the scales entering after inflation: tilt from the CMB pivot over ~51 e-folds (slow roll near the end
    # raises it by an O(1) factor; both are shown)
    zeta_tilt = np.sqrt(As * np.exp(-51 * (1 - ns)))
    for zeta, lab in [(zeta_tilt, 'tilt-extrapolated'), (np.sqrt(As), 'CMB amplitude')]:
        need = 5 / (2 * zeta)                                   # a_nl / a_k
        if growth < need:
            print(f"   zeta = {zeta:.1e} ({lab}): needs growth {need:.1e} > available: no collapse")
            continue
        ak_max = growth / need                                  # latest entry (in units of a_end) that still collapses
        # entry: k = a H with H = H_end (a/a_end)^(-3/2): k/k_end = (a_k/a_end)^(-1/2)
        k_ratio = ak_max ** -0.5
        H_k = H_end_GeV * ak_max ** -1.5
        M_lo = 4 * np.pi * MPg ** 2 / H_end_GeV * 1.783e-24     # grams (1 GeV = 1.783e-24 g)
        M_hi = 4 * np.pi * MPg ** 2 / H_k * 1.783e-24
        # Jeans: at entry k/a = H; Jeans k_J/a = sqrt(H m): modes entering with H < m are above the Jeans length
        print(f"   zeta = {zeta:.1e} ({lab}): non-linear after a/a_k = {need:.1e}; all scales entering before "
              f"a = {ak_max:.0f} a_end collapse,")
        print(f"      i.e. k from k_end down to {k_ratio:.3f} k_end (the last {np.log(1 / k_ratio):.1f} e-folds of inflation); "
              f"clump masses ~{M_lo:.0f} g to ~{M_hi:.1e} g")
    print()
print("""Reading.
 * No channel resonates with any weight. Inflaton self-resonance stays at occupation <~ O(1) over 60 oscillations
   (the alpha = 1 plateau is too shallow near its minimum), the Higgs in its safe window and the Weyl vector are
   weak, and fermions cannot resonate. Where resonance is strong (xi_H <~ -0.7) it destroys the Higgs vacuum.
 * Gravity does form structure. Paper 3's slow gravitational reheating gives a matter-like era of ~1e8 in scale
   factor, and modes that left the horizon in the last few e-folds of inflation go non-linear long before it ends:
   the inflaton condensate fragments into bound clumps (inflaton halos) of grams to tonnes, before the decay
   heats the universe. This is the known collapse of small-scale perturbations during long reheating (Jedamzik,
   Lemoine and Martin, arXiv:1002.3039; Easther, Flauger and Gilmore, arXiv:1003.3011; Musoke, Hotchkiss and
   Easther, arXiv:1909.11678; inflaton clusters and stars, arXiv:1911.01661), here forced by the framework's
   derived reheating rate rather than assumed.
 * Consequences to check: the decay rate per inflaton quantum is local, so T_rh and N* are unchanged to first
   order; primordial black holes from matter-era collapse have fraction ~0.05 zeta^5 ~ 1e-25 and gram masses
   (evaporated at once); the Weyl-vector dark matter, already non-relativistic, falls into the halos, so its
   small-scale perturbations are enhanced (an early-matter-era signature); gravitational waves from the collapse
   lie at very high frequency.
""")
