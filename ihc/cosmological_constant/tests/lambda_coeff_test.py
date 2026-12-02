"""
Tightening the coefficient: the predicted rho_Lambda with star formation CALIBRATED to the measured cosmic history.

Method:
  - In our universe (x = 1) take the measured star-formation history (Madau and Dickinson 2014), extended to the
    future with the same fit, and express cumulative stellar mass as a function of the linear growth factor:
    M*(D). Structure growth drives star formation.
  - In a universe with rho_Lambda = x rho_obs, the growth factor D_x(t) differs; star formation is
    SFR_x(t) = M*'(D_x) dD_x/dt. Beyond the largest D our universe ever reaches (only for x < 1):
      'saturate': no further star formation;   'continue': M* keeps growing with the final slope in ln D;
      'today-rate': M* keeps growing at TODAY's rate per unit ln D, without limit (a generous upper bound).
  - Observers: SFR delayed by 0 (entropy production), 2, 5, 8 Gyr, or a broad delay (log-normal, median 5 Gyr,
    width 0.5 dex).
  - Flat prior in rho_Lambda > 0, causal-patch counting.
Output: median and 68% range of x, quantile of the observed value, and the predicted rho_Lambda/M_P^4.
"""
import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid

H0 = 67.7/977.8; Om, OL = 0.31, 0.69
def history(x, tmax=None):
    t0 = 1e-3
    a0 = (1.5*H0*np.sqrt(Om)*t0)**(2/3); ad0 = (2/3)*a0/t0
    def rhs(tt, y):
        aa, ad, D, Dd = y
        return [ad, aa*H0**2*(-0.5*Om/aa**3 + OL*x), Dd, -2*ad/aa*Dd + 1.5*H0**2*Om/aa**3*D]
    tL = 1/(H0*np.sqrt(OL*x))
    if tmax is None: tmax = max(100.0, 25*tL) + min(60.0, 5*tL)
    s = solve_ivp(rhs, (t0, tmax), [a0, ad0, a0, ad0], rtol=1e-9, atol=1e-14, dense_output=True, max_step=0.5)
    tt = np.unique(np.concatenate([np.geomspace(t0, s.t[-1], 6000), np.linspace(t0, s.t[-1], 6000)]))
    y = s.sol(tt)
    return tt, y[0], y[2], tL

# --- calibration in our universe ---
t1, a1, D1, tL1 = history(1.0, tmax=400.0)
z1 = 1/a1 - 1
psi = (1 + z1)**2.7/(1 + ((1 + z1)/2.9)**5.6)              # Madau & Dickinson 2014 shape (comoving SFR density)
Mstar = cumulative_trapezoid(psi, t1, initial=0)
i0 = np.argmin(abs(a1 - 1)); Dmax = D1[-1]
print(f"  calibration: D_today = {D1[i0]:.3f}, D_max(our universe) = {Dmax:.3f} (D_max/D_today = {Dmax/D1[i0]:.2f});"
      f" stars formed so far / ever = {Mstar[i0]/Mstar[-1]:.2f}")
lnD1 = np.log(D1)
slope_end = (Mstar[-1] - Mstar[np.searchsorted(t1, 200.0)])/(lnD1[-1] - lnD1[np.searchsorted(t1, 200.0)])
j0, j1 = np.searchsorted(t1, 12.0), np.searchsorted(t1, 15.0)
slope_today = (Mstar[j1] - Mstar[j0])/(lnD1[j1] - lnD1[j0])
print(f"  dM*/dlnD: final slope = {slope_end/Mstar[-1]:.2e}, today's slope = {slope_today/Mstar[-1]:.2f} (units of total M*)")
def Mstar_of_D(D, mode):
    lnD = np.log(np.maximum(D, D1[0]))
    base = np.interp(lnD, lnD1, Mstar)
    if mode == "continue":
        base = base + np.where(lnD > lnD1[-1], slope_end*(lnD - lnD1[-1]), 0.0)
    if mode == "today-rate":
        base = base + np.where(lnD > lnD1[-1], slope_today*(lnD - lnD1[-1]), 0.0)
    return base

def delay_kernel(kind):
    if kind == "lognormal":
        d = np.geomspace(0.3, 40, 60); w = np.exp(-0.5*((np.log10(d) - np.log10(5.0))/0.5)**2)
        return d, w/w.sum()
    return np.array([float(kind)]), np.array([1.0])

xs = np.geomspace(1e-4, 300, 90); dx = np.gradient(xs)
cache = {x: history(x) for x in xs}
rho_obs = 7.0e-121
print(f"\n  {'mode':>9} {'delay':>9} | {'median x':>8} {'68% range of x':>17} | {'P(x<=1)':>7} | predicted log10 rho_L/M_P^4 (median, 68%)")
results = []
for mode in ("saturate", "continue", "today-rate"):
    for kind in ("0", "2", "5", "8", "lognormal"):
        dl, dw = delay_kernel(kind)
        N = []
        for x in xs:
            t, a, D, tL = cache[x]
            Ms = Mstar_of_D(D, mode)
            sfr = np.gradient(Ms, t)
            R = sum(wi*np.interp(t - di, t, sfr, left=0.0) for di, wi in zip(dl, dw))
            chi = -cumulative_trapezoid((1/a)[::-1], t[::-1], initial=0)[::-1] + tL/a[-1]
            N.append(np.trapezoid(R*chi**3, t))
        N = np.array(N); w = N*dx
        c = np.cumsum(w); c /= c[-1]
        med, lo, hi = np.interp(0.5, c, xs), np.interp(0.16, c, xs), np.interp(0.84, c, xs)
        q = np.interp(1.0, xs, c)
        L = np.log10(rho_obs)
        results.append((mode, kind, med, lo, hi, q))
        lab = (kind + " Gyr") if kind != "lognormal" else "lognormal"
        print(f"  {mode:>9} {lab:>9} | {med:8.2f} [{lo:6.3f}, {hi:6.2f}] | {q:7.2f} | "
              f"{L + np.log10(med):7.1f}  [{L + np.log10(lo):6.1f}, {L + np.log10(hi):6.1f}]")
meds = np.array([r[2] for r in results]); qs = np.array([r[5] for r in results])
print(f"\n  Across all variants: median x from {meds.min():.2f} to {meds.max():.2f};"
      f" observed value at the {qs.min():.2f}-{qs.max():.2f} quantile.")
print(f"  Observed: log10 rho_Lambda/M_P^4 = {np.log10(rho_obs):.1f}")
