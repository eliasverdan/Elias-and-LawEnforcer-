# SUPERSEDED (8 October 2026). This test's conclusion, the weight cos(pi(n_- + k)/8) with charged fermions
# contributing no phase, was withdrawn. The gauge-invariant result used in paper 4 (Prop. 5) is
# sm_phase_invariant_test.py: weight ~ cos(pi(nu - 2K)/16), nu = 45 + l. Part A (the old per-component rule is
# not gauge invariant) still stands.
"""The RP^4 fermion phase with a gauge-invariant regulator (resolves the flat_sectors_test contradiction).

Problem. The rule "each light Majorana contributes e^{-i pi/16} on s_+" (pin_k_test) regulates every
component with a Pauli-Villars Majorana mass of ONE sign. For a charged (or doublet) Weyl fermion that
mass is not gauge invariant, and the two equivalent gauge frames G = +-1 of flat_sectors_test then give
opposite answers. A gauge-invariant regulator must respect the charges: a charged fermion can only be
regulated together with a partner of opposite charge, by a Dirac-type (vector-like) mass. In a Majorana
basis a Dirac mass matrix [[0, M], [M, 0]] has eigenvalues +M and -M.

A. Phases on (RP^4, s_+), per Majorana = half the Dirac phase of pin_k_test:
   - a vector-like pair regulated by (+M, -M): massless, massive aligned, massive anti-aligned;
   - the same pair regulated by (+M, +M) (the old, gauge-breaking rule): -pi/8 per pair.
B. Deformation. On RP^4 the Dirac spectrum has a gap (|lambda| >= 2/R), and a mass m moves each
   eigenvalue i lambda -> i lambda + m, never through zero. So the phase is continuous as the Higgs vev is
   turned on: it can be computed in the Higgs phase, where every charged fermion is vector-like under the
   unbroken SU(3) x U(1)_em and only neutral fermions can carry a Majorana mass.
C. Result for Standard-Model content: only Majorana-mass (neutral) fermions contribute. With n_- of them
   having mass opposite in sign to the regulator, and a pin+ term k,
        (Z_+ + Z_-)/2 = |Pf| cos(pi (n_- + k)/8).
   Scenarios: no nu_R (3 light Majorana nu via the Weinberg operator), Dirac neutrinos, seesaw (6 states).
"""
import mpmath as mp
mp.mp.dps = 25
dk = lambda k: 4 * (k + 1) * (k + 2) * (k + 3) // 6
lam = lambda k: -(-1) ** k * (k + 2)                  # structure s_+

def phase_dirac(m, M, eps):
    tot = mp.mpf(0)
    for k in range(int(60 / eps)):
        l = lam(k)
        tot += dk(k) * (mp.arg(1j * l + m) - mp.arg(1j * l + M)) * mp.e ** (-eps * (k + 2))
    return tot

def maj(m, M, eps=1e-3):
    return phase_dirac(m, M, eps) / 2                # per Majorana

M, m0, mh = 50.0, 1e-8, 500.0
print("=== A. One vector-like pair on s_+ (phase / pi, per pair) ===")
cases = [
    ("massless, gauge-invariant regulator (+M, -M)", [(m0, M), (-m0, -M)]),
    ("massive aligned: masses (+m, -m), regulator (+M, -M)", [(mh, M), (-mh, -M)]),
    ("massive anti-aligned: masses (-m, +m), regulator (+M, -M)", [(-mh, M), (mh, -M)]),
    ("massless, OLD rule: regulator (+M, +M)", [(m0, M), (m0, M)]),
]
for label, pairs in cases:
    tot = sum(maj(m, R) for m, R in pairs) / mp.pi
    print("  %-60s %+.6f" % (label, float(tot)))
print("""  -> With a gauge-invariant (vector-like) regulator a charged pair carries NO phase, massless or massive,
     whatever the sign of its Dirac mass. The old rule gives -1/8 per pair: e^{-i pi/16} for each component.""")

print("\n=== B. No spectral flow under the Higgs deformation ===")
print("  Lowest |eigenvalue| of the massless operator on RP^4: 2/R. With a mass m the eigenvalues become")
print("  i lambda + m, of modulus sqrt(lambda^2 + m^2) >= 2/R > 0 for every real m: no zero crossing.")
print("  So the phase on RP^4 is the same at zero vev and at large vev, and can be computed in the Higgs phase.")

print("\n=== C. Standard-Model content: only neutral Majorana fermions count ===")
print("  Charged leptons and quarks: vector-like under SU(3) x U(1)_em after EWSB -> phase 1 (part A).")
print("  Weight (Z_+ + Z_-)/2 = |Pf| cos(pi (n_- + k)/8);  vanishes iff n_- + k = 4 mod 8.\n")
scen = [("no nu_R: 3 light Majorana nu (Weinberg operator)", 3),
        ("Dirac neutrinos (nu_R, Dirac masses only)", 0),
        ("seesaw: 3 light + 3 heavy Majorana", 6)]
for label, N in scen:
    print("  %s, N = %d Majorana states" % (label, N))
    for k in [0, 1, 2]:
        row = []
        for nm in range(N + 1):
            c = mp.cos(mp.pi * (nm + k) / 8)
            row.append("%+.3f" % float(c) if abs(c) > 1e-20 else " 0   ")
        print("    k = %d, n_- = 0..%d: %s" % (k, N, "  ".join(row)))
print("""
  - Without nu_R and with k = 0, RP^4 survives whatever the neutrino mass signs (n_- <= 3, never 4).
  - With Dirac neutrinos it survives for every k != 4 mod 8.
  - In the seesaw case with k = 0 it drops out only if exactly four of the six Majorana states have the
    opposite sign. The relative signs are the neutrinos' CP parities, which a CP-invariant action makes
    real (Majorana phases 0 or pi); they enter neutrinoless double-beta decay.
  - Gauge-frame check: in either frame G = +-1 the doublet components pair with their singlet partners
    into vector-like states and contribute nothing, so the two frames now agree. The old contradiction came
    from the gauge-breaking regulator.
  STILL ASSUMED: that the SM with the CP-twisted pin+ structure has no global (Dai-Freed) anomaly, so that
  the phase is well defined at all. Literature found covers the untwisted case only (Omega_5^{Pin+-}(BSU(n)) = 0,
  Garcia-Etxebarria and Montero 2019); the CP-twisted case is not settled.""")
