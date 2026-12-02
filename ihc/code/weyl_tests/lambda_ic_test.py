"""
The integration-constant route to today's Lambda (3 Oct 2026).

Setup: make the vacuum energy an integration constant (unimodular / Henneaux-Teitelboim form): Lambda_ic shifts the
whole Einstein-gauge potential, U -> U(phi) + Lambda_ic, and is summed over in the gravitational path integral.
Today's vacuum energy is Lambda_late = Lambda_ic + U_* (U_* = loop remainder, ~1e-19 or SM ~1e-66, any value).

L1  The no-boundary weight on Lambda_ic in THIS framework (twisted inflaton, Principle O).
L2  Contrast: Hawking 1984 (late de Sitter saddle allowed) -> Lambda = 0 exactly.
L3  Observer selection on the resulting prior (Weinberg 1987; Martel-Shapiro-Weinberg 1998).
L4  The global behaviour of the measure, and the A_s question.
Planck units M_P = 1.
"""
import numpy as np, camb
from scipy.special import erfc
from scipy.integrate import quad

U0 = 1.30e-10
rho_obs = 7.0e-121          # today's vacuum energy density, M_P^4 units (Omega_L 0.69, H0 67.4)

print("=" * 78); print(" L1  THE NO-BOUNDARY WEIGHT ON Lambda_ic IN THIS FRAMEWORK"); print("=" * 78)
print("""  Saddles that can dominate (paper 1 + paper 3):
    - S^4 (orientable): excluded by Principle O.
    - RP^4 with Phi at the vacuum Phi_v: EXCLUDED, a twisted field cannot be homogeneous and nonzero on RP^4.
    - RP^4 with Phi = 0 (the hilltop): the only constant saddle (no odd saddle for eta < 1/3).
  So the weight is that of the hilltop saddle with energy U0 + Lambda_ic:
      I[RP^4] = -12 pi^2 / (U0 + Lambda_ic),   w = exp(+12 pi^2 / (U0 + Lambda_ic)).""")
dlnw = 12*np.pi**2/U0**2
for window in (1e-118, rho_obs):
    print(f"  variation of ln w across |Lambda_ic| <= {window:.0e}:  {dlnw*window:.1e}")
print("""  => Across any range of Lambda that matters for the late universe, the weight is FLAT (to 1 part in 1e95).
     The no-boundary state puts no preference on today's Lambda near zero.""")

print("\n" + "=" * 78); print(" L2  CONTRAST: HAWKING 1984 (THE LATE DE SITTER SADDLE ALLOWED)"); print("=" * 78)
for L in (rho_obs, 10*rho_obs):
    print(f"  w(Lambda) = exp(24 pi^2/Lambda) at Lambda = {L:.0e}:  ln w = {24*np.pi**2/L:.1e}")
print(f"  ratio of weights between Lambda_obs and 10 Lambda_obs: exp({24*np.pi**2/rho_obs*(1-0.1):.1e})")
print("""  => If the late vacuum could be the saddle, the weight would be infinitely peaked at Lambda = 0+ (Baum,
     Hawking): it predicts Lambda = 0 exactly, against observation. In this framework the twist removes that
     saddle, so the peak is absent. (Principle O and the twist, not an extra assumption, change the prior.)""")

print("\n" + "=" * 78); print(" L3  OBSERVER SELECTION ON A FLAT PRIOR (Weinberg 1987; Martel, Shapiro, Weinberg 1998)"); print("=" * 78)
# galaxy-scale fluctuation amplitude in the far future, for the observed cosmology
p = camb.CAMBparams(); p.set_cosmology(H0=67.4, ombh2=0.0224, omch2=0.120, mnu=0.06)
p.InitPower.set_params(As=2.1e-9, ns=0.9624); p.set_matter_power(redshifts=[0.0], kmax=200.0)
res = camb.get_results(p)
Om = res.get_Omega('cdm') + res.get_Omega('baryon') + res.get_Omega('nu')
h = 0.674; rho_m_Msun_Mpc3 = 2.775e11*h**2*Om
# growth from today to a -> infinity (flat LCDM): D(a) ∝ H(a) int da/(a H)^3
E = lambda a: np.sqrt(Om/a**3 + (1 - Om))
D = lambda a: 2.5*Om*E(a)*quad(lambda x: 1/(x*E(x))**3, 0, a, limit=200)[0]
Dinf = 2.5*Om*np.sqrt(1 - Om)*quad(lambda x: 1/(x*E(x))**3, 0, np.inf, limit=400)[0]
grow = Dinf/D(1.0)
print(f"  D(infinity)/D(today) = {grow:.3f}  (Omega_m = {Om:.3f})")
rows = []
for Mgal in (1e11, 1e12):
    R = (3*Mgal/(4*np.pi*rho_m_Msun_Mpc3))**(1/3)               # Mpc
    sig0 = float(np.ravel(res.get_sigmaR(np.array([R]), hubble_units=False))[-1])   # z = 0, R in Mpc
    s_inf = sig0*grow
    for dc in (1.63, 1.686):
        a = dc/(np.sqrt(2)*s_inf)
        F = lambda x: erfc(a*x**(1/3))                        # x = rho_L / rho_obs; collapsed fraction ever
        tot = 1/(a**3*np.sqrt(np.pi))                          # int_0^inf erfc(a x^{1/3}) dx (exact)
        Pbelow = quad(F, 0, 1)[0]/tot
        # median
        from scipy.optimize import brentq
        med = brentq(lambda X: quad(F, 0, X, limit=200)[0]/tot - 0.5, 1e-3, 1e4)
        rows.append((Mgal, R, sig0, s_inf, dc, Pbelow, med))
        print(f"  M_gal = {Mgal:.0e} Msun (R = {R:.2f} Mpc): sigma_0 = {sig0:.2f}, sigma_inf = {s_inf:.2f}, delta_c = {dc}:"
              f"  P(rho_L <= rho_obs) = {Pbelow:.3f}, median rho_L = {med:.0f} rho_obs")
print("""  (Flat prior on rho_L > 0 times the fraction of matter that ever collapses into galaxy-mass halos, at the
   observed primordial amplitude; negative Lambda treated as excluded. Standard caveats: the choice of
   observer proxy and of halo mass move the numbers by factors of a few.)
  => The observed vacuum energy sits at the few-percent level of the conditional distribution: within ~2 sigma,
     the usual anthropic result. It explains the ORDER OF MAGNITUDE given observers, not the value.""")

print("\n" + "=" * 78); print(" L4  THE GLOBAL MEASURE AND THE AMPLITUDE A_s"); print("=" * 78)
print(f"""  Over the full range, w = exp(12 pi^2/(U0 + Lambda_ic)) grows without bound as Lambda_ic -> -U0: the measure
  prefers a lower hilltop, i.e. less energetic inflation, and a very negative late Lambda (a crunch).
  - Conditioning on a late universe that lives long enough for observers forces |Lambda_late| <~ 1e-118,
    so Lambda_ic = -U_* to that accuracy, and the hilltop energy is U0 to 1 part in ~1e{np.log10(U0/1e-118):.0f}.
    The amplitude A_s is therefore set by beta, as in paper 3, and the measure does not drag it down.
  - Unconditioned, the measure is dominated by crunching universes: the familiar 'measure problem' of
    integration-constant / landscape Lambda. The route needs observer conditioning to make any prediction.""")

print("\n" + "=" * 78); print(" SUMMARY"); print("=" * 78)
print("""  - In this framework the twist forbids the late-vacuum saddle, so the no-boundary weight is FLAT in today's
    Lambda near zero (variation ~1e-95 across the anthropic window). Hawking's peak at Lambda = 0 is absent.
  - A flat prior is exactly what Weinberg's anthropic argument needs: with observer selection the observed value
    lies at the 3-7% quantile (median ~15-40x the observed value): right order of magnitude.
  - This is not a derivation. It replaces 'Lambda is an input' by 'Lambda is an integration constant, selected
    anthropically on a flat prior', which needs (i) the unimodular form of the theory, (ii) observer conditioning,
    and (iii) a measure that is otherwise dominated by crunching universes.
  - What the framework contributes: the flat prior follows from Principle O + the twist, not from assumption,
    and it removes the old objection that the no-boundary state predicts Lambda = 0.""")
