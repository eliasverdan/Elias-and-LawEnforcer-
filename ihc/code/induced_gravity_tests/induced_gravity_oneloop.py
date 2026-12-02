"""
One-loop weighting of the Psi_0 flat direction on S^4 and RP^4
==============================================================
Classically, every Psi_0 gives a de Sitter saddle with the same Euclidean action
(induced_gravity_saddle.py). Psi_0 enters only through the radius:
    a^2 = 12 xi / (lam Psi_0^2),  i.e.  a ∝ 1/Psi_0.
At one loop, a field with operator Delta = (-grad^2 + M^2) contributes
    Gamma_1 = 1/2 log det(Delta/mu^2) = -1/2 zeta'(0) - 1/2 zeta(0) ln(mu^2 a^2),
where zeta is the zeta function of the dimensionless operator a^2 Delta. So the
only Psi_0 dependence at one loop is
    Z_1 ∝ (mu a)^{zeta(0)} ∝ Psi_0^{-zeta(0)}          (fixed mu).
A power law has no extremum: one loop cannot fix Psi_0. This script computes
zeta(0) exactly (Hurwitz-zeta continuation) for the Einstein-frame dilaton
(massless, the constant zero mode = the flat direction, removed) on S^4 and on
RP^4 (even l only), and checks the heat-kernel prediction
    zeta(0) = (Vol/16 pi^2) b_4 - N_zero,
    b_4 = (1/180)(Riem^2 - Ric^2) + (1/2)(1/6 - xi_c)^2 R^2 + ... (unit S^4, xi_c = M^2/R).
"""
import mpmath as mp
mp.mp.dps = 30

def zeta_sphere(s, M2, parity=None, lmin=0, K=80):
    """zeta(s) of -grad^2 + M2 on the unit S^4, summed over l >= lmin with the
    given parity (None = all l, 'even', 'odd'). Eigenvalue l(l+3)+M2 = nu^2 - b2,
    nu = l + 3/2, b2 = 9/4 - M2; degeneracy d = nu (nu^2 - 1/4) / 3."""
    b2 = mp.mpf(9)/4 - M2
    step = 1 if parity is None else 2
    if parity == 'even' and lmin % 2: lmin += 1
    if parity == 'odd' and lmin % 2 == 0: lmin += 1
    nu0 = lmin + mp.mpf(3)/2
    # sum_{j>=0} f(nu0 + step*j) with nu^{-x}: step^{-x} * hurwitz(x, nu0/step)
    def S(x):
        return step**(-x) * mp.zeta(x, nu0/step)
    tot = mp.mpf(0)
    for k in range(K):
        c = mp.binomial(-s, k) * (-b2)**k
        # sum over nu of d * nu^{-2s-2k} = (1/3) sum nu^{3-2s-2k} - (1/12) sum nu^{1-2s-2k}
        tot += c * (S(2*s + 2*k - 3)/3 - S(2*s + 2*k - 1)/12)
    return tot

def zeta0(M2, parity=None, lmin=0):
    e = mp.mpf('1e-12')
    return mp.re((zeta_sphere(e, M2, parity, lmin) + zeta_sphere(-e, M2, parity, lmin))/2)

def heat_kernel_zeta0(M2, vol_frac, n_zero):
    # unit S^4: Riem^2 = 24, Ric^2 = 36, R = 12, Vol = 8 pi^2 / 3
    xi_c = mp.mpf(M2)/12
    b4 = (mp.mpf(24) - 36)/180 + mp.mpf(1)/2*(mp.mpf(1)/6 - xi_c)**2*144
    return vol_frac*(mp.mpf(8)/3*mp.pi**2)/(16*mp.pi**2)*b4 - n_zero

print("=" * 72)
print(" zeta(0) for the dilaton (massless scalar), constant zero mode removed")
print("=" * 72)
rows = [("S^4  (all l >= 1)",        None,   1, 1.0, 1),
        ("RP^4 (even l >= 2)",       'even', 2, 0.5, 1)]
for lbl, par, lmin, vf, nz in rows:
    z = zeta0(0, par, lmin); h = heat_kernel_zeta0(0, vf, nz)
    print(f"  {lbl:<22} zeta(0) = {mp.nstr(z, 12):>16}   heat kernel = {mp.nstr(h, 12):>16}")
print("  (heat kernel: S^4 29/90 - 1 = -61/90;  RP^4 29/180 - 1 = -151/180)")

print("\n" + "=" * 72)
print(" check: massive scalar, no zero mode (M^2 = 2, i.e. conformal value R/6)")
print("=" * 72)
for lbl, par, vf in [("S^4", None, 1.0), ("RP^4 untwisted (even)", 'even', 0.5),
                     ("RP^4 twisted (odd)", 'odd', 0.5)]:
    z = zeta0(2, par, 0); h = heat_kernel_zeta0(2, vf, 0)
    print(f"  {lbl:<24} zeta(0) = {mp.nstr(z, 12):>16}   heat kernel = {mp.nstr(h, 12):>16}")
print("  Both RP^4 sectors give exactly half the S^4 value: the antipodal map has no")
print("  fixed points, so its image term in the heat kernel is exponentially small.")

zS = zeta0(0, None, 1); zR = zeta0(0, 'even', 2)
print("\n" + "=" * 72)
print(" RESULT: one-loop weight on the Psi_0 flat direction (dilaton sector)")
print("=" * 72)
print(f"  S^4 : Z_1 ∝ Psi_0^(-zeta(0)) = Psi_0^({mp.nstr(-zS, 6)})")
print(f"  RP^4: Z_1 ∝ Psi_0^(-zeta(0)) = Psi_0^({mp.nstr(-zR, 6)})")
print("""  A pure power law: no extremum, so no preferred Psi_0 at one loop. The full
  exponent also needs the graviton and ghost zeta(0) (Christensen & Duff 1980
  for Einstein gravity with Lambda on S^4), which again halves on RP^4 apart
  from zero-mode counting. And with a scale-invariant regulator (mu ∝ Psi,
  Englert-Truffin-Gastmans; Shaposhnikov-Zenhausern) the ln(mu a) term cancels
  and the flat direction survives exactly.
  => One loop does not fix Psi_0 or xi, on S^4 or on RP^4. RP^4 changes the
     exponent only through the halved volume term (and zero-mode counting);
     it introduces no new scale.""")
