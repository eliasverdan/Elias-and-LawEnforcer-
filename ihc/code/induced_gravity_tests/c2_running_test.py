"""
Is gamma = 0 (no C^2 term) stable under one-loop corrections in the Weyl-gauged theory?  (3 Oct 2026)

C1  Heat-kernel b4 for the fields of the theory, on a GENERAL background, in the basis (C^2, E, R^2).
    Checks: massless vector gives c = 1/10 (=12/120), real scalar 1/120.
C2  The C^2 coefficient generated per e-fold of running, for the paper's field content and for the SM.
C3  The spin-2 ghost mass it implies, compared with M_Pl and with H during inflation.
Units M = M_Pl = 1.   b4 convention: operator D = -(nabla^2 + E), zeta(0) = (1/16 pi^2) int b4.
"""
import sympy as sp
Riem2, Ric2, R2, C2s, Es = sp.symbols('Riem2 Ric2 R2 C2 E')
# basis change:  Riem^2 = 2 C^2 - E + R^2/3 ;  Ric^2 = (C^2 - E)/2 + R^2/3
sub = {Riem2: 2*C2s - Es + R2/3, Ric2: (C2s - Es)/2 + R2/3}
def to_CER(b4):
    e = sp.expand(sp.sympify(b4).subs(sub))
    return sp.Poly(e, C2s, Es, R2).as_dict()

def scalar(xi=0):                      # -nabla^2 + xi R
    return (Riem2 - Ric2)/180 + sp.Rational(1, 2)*(sp.Rational(1, 6) - xi)**2*R2
def vector_hodge():                    # Delta_1 = -nabla^2 + Ric, 4 components, E = -Ric
    n = 4
    # tr (R/6 + E)^2 with E = -Ric:  4 R^2/36 - 2 (R/6) R + Ric^2
    tr = n*R2/36 - 2*(R2/6) + Ric2
    return n*(Riem2 - Ric2)/180 + sp.Rational(1, 2)*tr + sp.Rational(1, 12)*(-Riem2)

b_scalar = scalar()
b_vec_massless = vector_hodge() - 2*scalar()                     # Maxwell: det(Delta1)^(-1/2) det(Delta0)^(+1)
b_proca = b_vec_massless + scalar()                              # + Stueckelberg scalar (mass terms do not touch C^2)

print("="*78); print(" C1  HEAT-KERNEL COEFFICIENTS IN THE (C^2, E, R^2) BASIS"); print("="*78)
for name, b in [("real scalar (minimal)", b_scalar), ("massless vector", b_vec_massless), ("Proca (= vector + Stueckelberg scalar)", b_proca)]:
    d = to_CER(b); cC = d.get((1, 0, 0), 0); cE = d.get((0, 1, 0), 0)
    print(f"  {name:42s}  C^2: {cC} = {float(cC):.5f}   E: {cE}")
print("  Checks: scalar 1/120, massless vector 1/10: ", to_CER(b_scalar)[(1,0,0)] == sp.Rational(1,120), to_CER(b_vec_massless)[(1,0,0)] == sp.Rational(1,10))

cC_scalar = sp.Rational(1, 120); cC_proca = to_CER(b_proca)[(1,0,0)]
c_graviton_total_riem = sp.Rational(212, 180)   # Christensen-Duff: Riem^2 coefficient of graviton+ghosts, ON SHELL
print(f"\n  Graviton + ghosts (Christensen-Duff, on shell): Riem^2 coefficient 212/180 = {float(c_graviton_total_riem):.3f}.")
print("  On an Einstein space C^2 = Riem^2 - 8 Lambda^2/3 and E = Riem^2, so its C^2 share is not separable from")
print("  the Euler term: it is scheme dependent. We use 212/180 as an UPPER ESTIMATE of its C^2 weight.")

print("\n" + "="*78); print(" C2  C^2 COEFFICIENT GENERATED PER e-FOLD OF RUNNING"); print("="*78)
loop = 1/(16*sp.pi**2)
sets = {
    "paper 2 matter: Proca Weyl vector + twisted Phi": cC_proca + cC_scalar,
    "  + graviton (upper estimate)":                  cC_proca + cC_scalar + c_graviton_total_riem,
    "SM (4 Higgs real scalars, 12 gauge vectors, 22.5 Dirac) + Weyl vector + Phi":
        4*cC_scalar + 12*sp.Rational(1, 10) + sp.Rational(45, 2)*sp.Rational(1, 20) + cC_proca + cC_scalar,
}
res = {}
for k, c in sets.items():
    g = float(c*loop); res[k] = g
    print(f"  {k:78s} c = {float(c):7.4f}   d gamma / d ln mu = {g:.2e}")

print("\n" + "="*78); print(" C3  THE GHOST IT IMPLIES"); print("="*78)
H_inf = 1.5e13/2.435e18
print(f"  H during inflation = {H_inf:.1e} M_Pl.   gamma accumulated over ln(M/H) = {float(sp.log(1/H_inf)):.1f} e-folds of running")
print("  Spin-2 ghost mass for -M^2 R/2 + gamma C^2:  m_2^2 ~ M^2/(4 gamma)  (order of magnitude).")
L = float(sp.log(1/H_inf))
print(f"  {'content':78s}{'gamma':>10s}{'m_2/M':>9s}{'m_2/H':>10s}")
for k, g in res.items():
    gam = g*L
    m2 = (1/(4*gam))**0.5
    print(f"  {k:78s}{gam:10.3f}{m2:9.2f}{m2/H_inf:10.1e}")
print("""
  READING
  - The generated gamma is LOGARITHMIC and small: ~1e-3 per e-fold from the fields of paper 2, ~1e-2 with the
    graviton or the SM. Over the ~12 e-folds between H and M_Pl it reaches ~1e-2 - 2e-1.
  - So gamma = 0 is NOT stable: a C^2 term of this size is generated. But it puts the spin-2 ghost at
    m_2 ~ M_Pl or above (>> H by ~1e5), i.e. at or beyond the cutoff of the effective theory. It does not
    destabilise the saddle (C^2 = 0 on S^4 and RP^4) or the inflationary dynamics.
  - Correct statement for the paper: the spectrum below ~M_Pl is ghost free; the minimal action sets the C^2
    coefficient to its natural size ~ (c/16 pi^2) ln, not to exactly zero; the ghost lies at the Planck scale.
    'No ghost' is an effective-field-theory statement, not an exact one.""")
