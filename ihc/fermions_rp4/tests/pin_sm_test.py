"""
4e: Standard-Model fermions on RP^4.
====================================
M1  Normalisation check. A heavy opposite-sign Dirac fermion gives phase pi*eta = -pi/4 on s_+ (pin_k_test).
    If a Majorana carried the full Dirac phase, 8 of them would be trivial (a Z8, not the known Z16). With half
    the Dirac phase, 16 are needed: Z16. So per Majorana: heavy -pi/8, light -pi/16. (Confirms pin_k_test.)
M2  Structure. Every relativistic QFT has CRT; for 4d fermions it squares to (-1)^F, so SM fermions live on
    RP^4 through Pin+, with each Weyl fermion counting as one Majorana (paper 1, sec. 7.3). CRT acts on the
    gauge group: inner on SU(2) (pseudoreal), complex conjugation on SU(3) and U(1)_Y.
M3  Flat gauge bundles on RP^4 (pi_1 = Z2) compatible with CRT: holonomy g with g . CRT(g) = 1, up to twisted
    conjugation. SU(2): g^2 = 1 -> g = +1 or -1 (two sectors). SU(3): g symmetric unitary = h h^T: one sector.
    U(1)_Y with CRT = charge conjugation: holonomy is a reflection in O(2), all conjugate: one sector.
    The -1 sector twists every SU(2) doublet (Q, L, H): by 4c those fermions count with the opposite sign.
M4  Fermion factor per sector (light fermions, above the electroweak scale): cos(pi (nu_+ - nu_-)/16).
M5  Global form of the gauge group. If G_SM = (SU3 x SU2 x U1)/Z_q with q even, -1 in SU(2) equals exp(i pi 6Y)
    on every field, and (-1, r) = (1, R(pi) r) is conjugate to (1, r): the -1 sector is the trivial one.
M6  Bosons in the -1 sector: gauge fields and ghosts are adjoint (centre acts trivially): unchanged. The Higgs
    doublet (4 real scalars) is twisted. Compare twisted vs untwisted conformally coupled scalar determinants
    on RP^4 (zeta regularisation; conformal coupling is an assumption for the Higgs here).
"""
import mpmath as mp
mp.mp.dps = 30

print("=" * 78); print(" M1  NORMALISATION"); print("=" * 78)
eta = mp.mpf(-1)/4
for label, ph in [("Majorana = full Dirac phase", mp.pi*eta), ("Majorana = half Dirac phase", mp.pi*eta/2)]:
    n = next(n for n in range(1, 40) if abs(mp.e**(1j*n*ph) - 1) < 1e-20)
    print(f"  {label:<30}: heavy-fermion phase {mp.nstr(ph/mp.pi,4)} pi, trivial after n = {n}  -> Z{n}")
print("  Only the half-phase normalisation reproduces Omega_4^{Pin+} = Z16. Light Majorana: -pi/16 on s_+.")

print("\n" + "=" * 78); print(" M2-M4  STANDARD-MODEL FERMION FACTOR BY SECTOR"); print("=" * 78)
gen = {"Q": (6, True), "u^c": (3, False), "d^c": (3, False), "L": (2, True), "e^c": (1, False)}
for nuR in (False, True):
    g = dict(gen)
    if nuR: g["nu^c"] = (1, False)
    nW = 3*sum(n for n, _ in g.values()); nD = 3*sum(n for n, d in g.values() if d)
    nu_triv = nW
    nu_twist = nW - 2*nD
    ft = mp.cos(mp.pi*nu_triv/16); fm = mp.cos(mp.pi*nu_twist/16)
    print(f"  {'with' if nuR else 'without'} nu_R: {nW} Weyl, {nD} in doublets")
    print(f"    SU(2) holonomy +1: nu = {nu_triv:3d}  factor cos(pi nu/16) = {mp.nstr(ft, 6)}")
    print(f"    SU(2) holonomy -1: nu_+ - nu_- = {nu_twist:3d}  factor = {mp.nstr(fm, 6)}")
print("  The two sectors differ by 2 x 24 = 48 in the count, i.e. by 3 pi in phase: their fermion factors are")
print("  always equal and opposite, with or without nu_R (24 doublet Weyl components = 8 mod 16).")

print("\n" + "=" * 78); print(" M5  GLOBAL FORM OF THE GAUGE GROUP"); print("=" * 78)
Y6 = {"Q": 1, "u^c": -4, "d^c": 2, "L": -3, "e^c": 6, "nu^c": 0, "H": 3}
doub = {"Q", "L", "H"}
ok = all(((-1)**(Y6[f] % 2 != 0) == (-1 if f in doub else 1)) for f in Y6)
print(f"  exp(i pi 6Y) = -1 exactly on the doublets (Q, L, H) and +1 on the singlets: {ok}")
print("  So with a Z2 (or Z6) quotient, the SU(2) -1 holonomy is a hypercharge rotation by pi, absorbed into the")
print("  CRT reflection of U(1)_Y: one sector only, fermion factor cos(pi nu/16) < 0 for nu = 45 or 48.")
print("  Without the quotient: two sectors with opposite fermion factors (next part decides the net sign).")

print("\n" + "=" * 78); print(" M6  TWISTED vs UNTWISTED CONFORMAL SCALAR ON RP^4 (unit radius)"); print("=" * 78)
# eigenvalues (l+1)(l+2) = n^2 - 1/4 with n = l + 3/2; degeneracy d = n (n^2 - 1/4)/3
# even l: n = 2(j + 3/4); odd l: n = 2(j + 5/4)
def zeta(s, a, M=40):
    tot = mp.mpf(0)
    for m in range(M):
        tot += mp.binomial(1 - s, m)*(-mp.mpf(1)/4)**m * 2**(3 - 2*s - 2*m)*mp.zeta(2*s + 2*m - 3, a)
    return tot/3
for name, a in [("untwisted (even l)", mp.mpf(3)/4), ("twisted (odd l)", mp.mpf(5)/4)]:
    h = mp.mpf(10)**-12
    z0 = (zeta(h, a) + zeta(-h, a))/2; zp = (zeta(h, a) - zeta(-h, a))/(2*h)
    # direct check of zeta at s = 3 against the series
    direct = mp.nsum(lambda j: ((2*(j+a))*((2*(j+a))**2 - mp.mpf(1)/4)/3) * ((2*(j+a))**2 - mp.mpf(1)/4)**(-3), [0, mp.inf])
    print(f"  {name:<20} zeta(0) = {mp.nstr(z0, 10):>14}   zeta'(0) = {mp.nstr(zp, 10):>14}   "
          f"[check zeta(3): {mp.nstr(zeta(3, a), 10)} vs direct {mp.nstr(direct, 10)}]")
    if a == mp.mpf(3)/4: zu0, zup = z0, zp
    else: zt0, ztp = z0, zp
# Z per real scalar = det^{-1/2} = exp(zeta'(0)/2) (mu R)^{zeta(0)}... at mu R = 1:
print(f"  ln Z_twisted - ln Z_untwisted per real scalar (mu R = 1): {mp.nstr((ztp - zup)/2, 10)}")
print(f"  zeta(0) difference (sets the mu R dependence): {mp.nstr(zt0 - zu0, 10)}")
print(f"  For the 4 Higgs scalars: Z_t^4 / Z_u^4 = {mp.nstr(mp.e**(2*(ztp - zup)), 8)} x (mu R)^({mp.nstr(4*(zt0-zu0),6)})")
print("  Net RP^4 weight without the quotient: 2|Pf| cos(pi nu/16) [Z_u^4 - Z_t^4] x (common factors).")
print("  It vanishes only if the Higgs determinants are equal; the ratio above says whether they are.")
print(f"  Check: zeta(0) untwisted + twisted = {mp.nstr(zu0 + zt0, 10)} (full S^4 conformal scalar; known -1/90·... see log)")
