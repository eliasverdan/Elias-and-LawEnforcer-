"""
Audit of eq:ghost-mass (prop:ghost-free) in v94 monolith.
Claim in paper:  m_ghost^2 ~ (a2_EH/(2 c_C2)) * Lambda^4 ~ 10 Lambda^4,  hence m_ghost >> Lambda.
Reason given:    "a2 weights Lambda^{d-4}=Lambda^10 and a4 weights Lambda^{d-8}=Lambda^6".
Cross-check against cor:spectral-truncation (the paper's OWN authoritative weighting table).
"""
import sympy as sp

Lam = sp.symbols('Lambda', positive=True)

# Gilkey coefficients quoted in the proof of prop:ghost-free (per spinor component, base sector)
a2_EH = sp.Rational(1,6)                       # Einstein-Hilbert (a_2, 2-derivative) coefficient
c_C2  = sp.Rational(2,360) + sp.Rational(1,384) # Weyl^2 (a_4, 4-derivative) coefficient = gamma
print("a2_EH        =", a2_EH, "=", float(a2_EH))
print("c_C2 (gamma) =", c_C2, "=", float(c_C2))
print("a2_EH/(2 c_C2) =", float(a2_EH/(2*c_C2)), " (paper quotes ~10.2)")
print()

# ---- The paper's OWN spectral-action weighting (cor:spectral-truncation, eq:spectral-expansion-14D) ----
# S = sum_n  f_{7-n} Lambda^{14-2n} a_{2n}
#   n=1 -> EH term:    f_6 Lambda^12 a_2
#   n=2 -> R^2/Weyl^2: f_5 Lambda^10 a_4
# So weight(EH)/weight(Weyl^2) = Lambda^12 / Lambda^10 = Lambda^2.
w_EH   = 14 - 2*1   # = 12
w_Weyl = 14 - 2*2   # = 10
print("Authoritative (cor:spectral-truncation) weights:")
print("  EH  (a_2) ~ Lambda^%d ;  Weyl^2 (a_4) ~ Lambda^%d ;  ratio = Lambda^%d" % (w_EH, w_Weyl, w_EH-w_Weyl))
print()

# ---- The proof's weighting inside eq:ghost-mass ----
print("eq:ghost-mass proof uses: a_2 ~ Lambda^{d-4}=Lambda^10, a_4 ~ Lambda^{d-8}=Lambda^6  ->  ratio Lambda^4")
print("  -> this is the a_4 and a_8 weights, i.e. the whole expansion is shifted by ONE step.")
print()

# ---- Dimensional sanity ----
print("DIMENSIONAL CHECK:")
print("  prefactor a2_EH/(2 c_C2) is a pure number; m_ghost^2 has mass-dimension 2.")
print("  m_ghost^2 ~ (number)*Lambda^4 has mass-dimension 4  -> INCONSISTENT.")
print("  m_ghost^2 ~ (number)*Lambda^2 has mass-dimension 2  -> CONSISTENT (matches the table).")
print()

# ---- Corrected ghost mass: m_ghost^2 = (a2_EH/(2 c_C2)) * (f6/f5) * Lambda^2 ----
print("Corrected:  m_ghost/Lambda = sqrt( a2_EH/(2 c_C2) * (f6/f5) )")
for label, r in [("1/10 (eq:moment-hierarchy)", sp.Rational(1,10)),
                 ("0.0855 (inflation, raw)", 0.0855),
                 ("0.048 (inflation, closed-chain)", 0.048),
                 ("0.844 (kappa note, Layer B)", 0.844)]:
    m2 = float(a2_EH/(2*c_C2)) * float(r)
    print("  f6/f5 = %-32s ->  m_ghost/Lambda = %.3f" % (label, m2**0.5))
print()
print("=> m_ghost = O(1) * Lambda for every plausible f6/f5, NOT >> Lambda.")
print("   The Stelle spin-2 ghost sits AT the cutoff, where the truncation is least controlled.")
