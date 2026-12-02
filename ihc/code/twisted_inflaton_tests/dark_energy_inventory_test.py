"""Can anything in the framework make dark energy evolve?  An inventory of every degree of freedom and route.

Paper 5: the late vacuum energy is a Weyl-invariant constant of integration (unimodular), so w = -1 exactly unless
(a) some field is still rolling today, which needs a mass m <~ H0 ~ 1.4e-42 GeV (1.4e-33 eV), or
(b) energy leaks into the integration constant (unimodular 'diffusion': dLambda/dt ~ J = div T != 0), or
(c) the effective gravitational coupling changes at late times (scalar-tensor gravity can mimic w < -1), or
(d) dark matter and dark energy exchange energy (an interacting dark sector can mimic phantom crossing).
Each entry below is checked against these with the framework's own numbers (papers 2-4 and the tests cited).
"""
import numpy as np

GeV_eV = 1e9
H0 = 0.675 * 2.13e-42             # H0 in GeV (h = 0.675): 1.44e-42
MP = 2.435e18
print(f"Threshold for a field still rolling today: m <~ H0 = {H0:.1e} GeV = {H0 * GeV_eV:.1e} eV\n")

rows = []
def add(name, mass, route, verdict):
    rows.append((name, mass, route, verdict))

# (a) fields and their masses today
add("Inflaton phi (twisted)", "3.2e13 GeV", "(a)", f"m/H0 = {3.2e13 / H0:.0e}; sits in its vacuum since reheating")
add("Weyl vector omega (dark matter)", "6.9e13 GeV (conformal), 9.3e13 (window)", "(a),(d)",
    "free massive field after the decoupling lemma; cold (w = 0); its mass depends only on Phi, fixed at Phi_v: no exchange with the vacuum term")
add("Dilaton (R~^2 scalar)", "eaten", "(a)", "Stueckelberg mode of the gauged Weyl symmetry: no physical scalar left")
add("Higgs", "125 GeV", "(a)", "in its vacuum")
# CP-odd scalar: m_S^2 = 2 lambda_S v_CP^2, with a radiative floor lambda_S >~ lambda_PhiS^2 / 16 pi^2 and lambda_PhiS
# large enough that the portal makes S tachyonic during inflation: lambda_PhiS Phi_*^2 >~ H^2
H_inf, Phi_star, vCP = 6.6e-6, 3.3, 5e14 / MP
lam_PhiS = (H_inf / Phi_star) ** 2
lam_S = lam_PhiS ** 2 / (16 * np.pi ** 2)
mS = np.sqrt(2 * lam_S) * vCP * MP
lam_S_needed = (H0 / (5e14)) ** 2 / 2
add("CP-odd scalar S (paper 4)", f">~ {mS:.0e} GeV", "(a)",
    f"real scalar, discrete (Z2) breaking: no Goldstone. Rolling today needs lambda_S <~ {lam_S_needed:.0e}, "
    f"below its own loop floor {lam_S:.0e} (portal needed to break CP in inflation)")
add("Goldstone bosons", "none", "(a)",
    "no spontaneously broken continuous global symmetry: Weyl, hypercharge, SU(2) are gauged (eaten); lepton number "
    "is broken explicitly by the Majorana masses (no majoron); the reflection is discrete")
add("Axion", "none", "(a)", "theta in {0, pi} is fixed by the gauged CP (paper 4): no axion is introduced")
add("Right-handed neutrinos N1-3", ">~ 7e11 GeV (N1, conformal)", "(a)", "heavy; decayed")
add("Light neutrinos", "Sum m_nu 0.059-0.43 eV (not fixed)", "matter",
    "behave as matter (w = 0 today); the framework does not fix Sum m_nu (neutrino_structure_test). Note: DESI's "
    "evolving-DE hint is entangled with its low preferred Sum m_nu; the fits use 0.06 eV, the minimum allowed")
# (b) unimodular leakage
add("Unimodular 'diffusion' of Lambda", "-", "(b)",
    "in the Einstein gauge the theory is diffeomorphism-invariant GR plus fields (the Weyl vector a Proca field), so "
    "div T = 0 holds exactly on shell: J = 0, Lambda constant. A J != 0 needs physics outside the framework "
    "(e.g. spacetime discreteness)")
# (c) gravitational coupling
add("Effective Newton constant", "-", "(c)",
    "M_P^2 is induced by the R~ coefficient F, fixed to M^2 in the Einstein gauge; with Phi at Phi_v no scalar-tensor "
    "running remains: G constant, no apparent phantom")
# global
add("Observer-local measure (paper 5)", "-", "-", "sets the prior on the constant Lambda; it is not a dynamical variable")
add("Twist / identification throat", "-", "-", "lies >= e^1000 beyond the horizon (total_efolds_test)")

w = max(len(r[0]) for r in rows)
for name, mass, route, verdict in rows:
    print(f"{name:<{w}}  mass {mass}\n{'':<{w}}  route {route}: {verdict}\n")
print("""Reading.
 * Every route closes. No field in the framework is light enough to roll today (the lightest candidate, the CP-odd
   scalar, sits >= 44 orders of magnitude above H0 even with its smallest coupling), there are no Goldstones or
   axions, energy is conserved exactly so the unimodular constant cannot drift, G is constant, and the dark matter
   does not exchange energy with the vacuum term.
 * So w = -1 at all times is a derived prediction, not a default. The framework cannot accommodate evolving dark
   energy without new fields; a confirmed w != -1 (model-independent, e.g. at 5 sigma) would falsify it.
 * The one open handle in the late universe is Sum m_nu, which the framework leaves free; DESI's evolving-DE
   preference and its low preferred Sum m_nu are known to be entangled.
""")
