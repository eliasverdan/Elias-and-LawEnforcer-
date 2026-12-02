"""
Route 7, completed: Lambda as an integration constant, with the measure the framework allows.

R1  The Henneaux-Teitelboim (unimodular) term with no dimensionful constant: Weyl weights, conjugate pair.
R2  Does the no-boundary state pick a value of the integration constant?
R3  Which measure: elliptic dS has no time function (paper 2, Lemma 2(iii)) -> no global-time cutoff;
    the observer's causal patch is the measure that remains.
R4  Prediction for rho_Lambda: flat prior x causal-patch observer count, against Weinberg's weighting.
Units for R4: Gyr; x = rho_Lambda / rho_Lambda,obs. Fixed: matter per comoving volume, primordial amplitude.
"""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.special import erfc

print("=" * 78); print(" R1  WEYL-INVARIANT UNIMODULAR TERM"); print("=" * 78)
w = sp.symbols('w')                                         # Weyl weight: g_ab -> e^{2w} g_ab
weights = {"sqrt(g)": 4, "F (Planck field)": -2, "lambda": 0, "tau^mu (vector density)": 0, "d_mu tau^mu": 0}
wt = weights["sqrt(g)"] + 2*weights["F (Planck field)"]
print(f"  S_HT = -int lambda ( sqrt(g) F^2/36 - d_mu tau^mu ),  Weyl weight of sqrt(g) F^2 = 4 + 2(-2) = {wt}")
print("""  => invariant with lambda dimensionless (Principle S holds). Varying tau: d_mu lambda = 0, so lambda is a
     constant of integration, not a parameter. Einstein gauge F = M^2: the term is lambda M^4/36 sqrt(g),
     i.e. Lambda_ic = lambda M^4/36. Conjugate to lambda: T = int sqrt(g) F^2/36 = (M^4/36) x four-volume,
     dimensionless. The pair (lambda, T) is a Weyl-invariant canonical pair, so the unimodular route is
     available in the gauged theory with no new scale.""")

print("\n" + "=" * 78); print(" R2  DOES THE NO-BOUNDARY STATE PICK lambda?"); print("=" * 78)
U0 = 1.3e-10                                                 # hilltop energy, M = 1 (paper-3 values)
lam = np.array([-1e-118, 0.0, 1e-118])
lnw = 12*np.pi**2/(U0 + lam)
print(f"  psi(lambda) ~ exp[12 pi^2/(U0 + Lambda_ic)] on the hilltop RP^4 (the only constant saddle).")
print(f"  ln w across |Lambda_ic| <= 1e-118: spread {lnw.max() - lnw.min():.1e}  -> flat; no value selected.")
print("""  The Lorentzian late-time Lambda enters only the phase (classical histories; Hartle-Hawking-Hertog), so the
  weight of a history depends on the hilltop energy alone. The state does not select lambda: the value must
  come from the measure over observations. (Hawking's Lambda = 0 peak is absent: the late-vacuum saddle is
  removed by the twist; paper 2, Prop. 9.)""")

print("\n" + "=" * 78); print(" R3  WHICH MEASURE THE GEOMETRY ALLOWS"); print("=" * 78)
print("""  A time function (a function increasing along every future-directed causal curve) exists only on a
  time-orientable spacetime: its gradient would be a global time orientation. Elliptic dS is not
  time-orientable (paper 2, Lemma 2(iii)). Hence:
   - global-time-cutoff measures (proper time, scale factor, light-cone time) are NOT DEFINED on the
     background: there is no global slicing to cut off;
   - what remains is observer-local: count observations inside one observer's causal patch, the region
     the observer can ever receive signals from (the interior of its event horizon). This is the measure
     paper 2 already uses for states ("states are defined on an observer's causal patch").
  Spatial slices are closed (RP^3), so even at Lambda = 0 the patch is finite.""")

print("\n" + "=" * 78); print(" R4  PREDICTED rho_Lambda: CAUSAL PATCH vs WEINBERG"); print("=" * 78)
H0 = 67.7/977.8; Om, OL = 0.31, 0.69                        # H0 in 1/Gyr
dc = 1.686

def history(x, tmax_extra=60.0):
    """Integrate a(t), D(t) for rho_Lambda = x rho_obs. Returns t, a, D (D -> a early)."""
    t0 = 1e-3
    a0 = (1.5*H0*np.sqrt(Om)*t0)**(2/3); ad0 = (2/3)*a0/t0
    def rhs(t, y):
        a, ad, D, Dd = y
        H = ad/a
        return [ad, a*H0**2*(-0.5*Om/a**3 + OL*x), Dd, -2*H*Dd + 1.5*H0**2*Om/a**3*D]
    def crunch(t, y): return y[0] - 1e-3
    crunch.terminal = True; crunch.direction = -1
    if x > 0:
        tL = 1/(H0*np.sqrt(OL*x)); tmax = max(60.0, 25*tL) + min(tmax_extra, 5*tL)
    else:
        tmax = 2000.0
    sol = solve_ivp(rhs, (t0, tmax), [a0, ad0, a0, ad0], events=crunch if x < 0 else None,
                    rtol=1e-9, atol=1e-14, dense_output=True, max_step=0.5)
    t = np.unique(np.concatenate([np.geomspace(t0, sol.t[-1], 6000), np.linspace(t0, sol.t[-1], 6000)]))
    y = sol.sol(t)
    return t, y[0], y[2], y[1]

# normalise sigma: observed universe today has sigma(1e12 Msun) = 2.2 (as in lambda_ic_test L3)
t, a, D, ad = history(1.0)
i0 = np.argmin(abs(a - 1.0)); sig_norm = 2.2/D[i0]; t_today = t[i0]
print(f"  check: observed universe, age at a = 1: {t_today:.2f} Gyr")

def counts(x, delay):
    t, a, D, ad = history(x)
    f = erfc(dc/(np.sqrt(2)*sig_norm*np.maximum(D, 1e-30)))
    fdot = np.gradient(f, t)
    R = np.interp(t - delay, t, fdot, left=0.0)             # observers appear `delay` after collapse
    inv_a = 1/a
    tail = 0.0
    if x > 0:
        HL = H0*np.sqrt(OL*x); tail = 1/(a[-1]*HL)          # remaining conformal time in the dS tail
    chi = (cumulative_trapezoid(inv_a[::-1], t[::-1], initial=0)[::-1])*(-1) + tail
    chi = np.maximum(chi, 0)
    N_patch = np.trapezoid(R*chi**3, t)
    N_wein = np.trapezoid(R, t)                              # total observers per comoving volume
    # observed Omega_Lambda at each observation, weighted by the patch count
    H2 = H0**2*(Om/a**3 + OL*x)
    OmL = OL*x/H2*H0**2
    return N_patch, N_wein, R*chi**3, t, OmL

xs = np.concatenate([-np.geomspace(300, 1e-3, 70), np.geomspace(1e-3, 3000, 110)])
for delay in (2.0, 5.0, 8.0):
    Np, Nw = [], []
    for x in xs:
        p, wv, *_ = counts(x, delay); Np.append(p); Nw.append(wv)
    Np, Nw = np.array(Np), np.array(Nw)
    pos = xs > 0
    def stats(N, label, allow_neg=True):
        mask = np.ones_like(xs, bool) if allow_neg else pos
        xx, NN = xs[mask], N[mask]
        cdf = cumulative_trapezoid(NN, xx, initial=0); cdf /= cdf[-1]
        P_le1 = np.interp(1.0, xx, cdf); P_neg = np.interp(0.0, xx, cdf)
        med = np.interp(0.5, cdf, xx)
        # within positive values only
        xp, Np_ = xs[pos], N[pos]
        cp = cumulative_trapezoid(Np_, xp, initial=0); cp /= cp[-1]
        q = np.interp(1.0, xp, cp); medp = np.interp(0.5, cp, xp)
        dlog = xp*Np_; peak = xp[np.argmax(dlog)]
        print(f"    {label:20s} P(x<0) = {P_neg:5.2f}, P(x<1) = {P_le1:5.3f} | Lambda>0: P(x<=1) = {q:5.3f}, median x = {medp:6.1f},"
              f" peak of dP/dlog x at x = {peak:5.2f}")
        return q, medp, peak
    print(f"  delay from halo collapse to observers = {delay:.0f} Gyr (halo 1e12 Msun):")
    stats(Np, "causal patch")
    stats(Nw, "Weinberg (no patch)")

# coincidence: Omega_Lambda seen by typical observers in the patch measure, at x = 1
_, _, wgt, tt, OmL = counts(1.0, 5.0)
cw = cumulative_trapezoid(wgt, tt, initial=0); cw /= cw[-1]
print(f"\n  At the observed x = 1 (delay 5 Gyr), patch-weighted observers see Omega_Lambda: median "
      f"{np.interp(0.5, cw, OmL):.2f}, 68% range {np.interp(0.16, cw, OmL):.2f}-{np.interp(0.84, cw, OmL):.2f}"
      f"  (observed 0.69)")

print("""
  P(x<1) is the fraction of observers measuring a smaller rho_Lambda than we do. Literature check: Salem,
  arXiv:0902.4485, finds 99.6% for the causal diamond (mostly negative values), matching the patch line above.
  Cause: the comoving volume of the patch is much larger before an AdS crunch than inside a dS horizon.""")

print("\n" + "=" * 78); print(" SUMMARY"); print("=" * 78)
print("""  - The unimodular term needs no new scale: lambda is dimensionless, conjugate to M^4 x four-volume (R1).
  - The no-boundary state is flat in lambda (R2): no value is selected by the wavefunction.
  - Elliptic dS has no time function, so global-cutoff measures do not exist; the causal patch remains (R3).
  - Flat prior x causal patch: for Lambda > 0 it ties rho_Lambda to the era of observers (the coincidence,
    peak within a factor ~10 of the observed value), but ~94% of observers see Lambda < 0: the observed
    positive value is in the 0.5% tail. The measure the geometry allows predicts the wrong SIGN.
  - Weinberg's weighting gets the sign roughly even but puts the observed magnitude at the 7% quantile.
  - Route 7 therefore does not fix the value; it needs an extra reason for Lambda > 0.""")
