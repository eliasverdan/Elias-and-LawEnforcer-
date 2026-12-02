"""S3-b (vacuum-bit loop, iteration 3), step 1: the spin-1/2 twist coefficient on L(3,1), NGE's functional, one tower.

Post-hoc scoping computation, not pre-registered (it decides only whether S3-b's second step is worth running).
Question (ITER_02 referee M6(b); seed S3-b). ITER_02's I2-07 assumed that twisting LOWERS a spin-1/2 tower's one-loop
energy on L(3,1), the opposite of NGE's bosons (Delta_S, Delta_V > 0). The record never computed it (TOP §4 has only
the S^1 lore, "antiperiodic fermions act like bosons"). If twisting raises the fermion energy too, then no
R1-violating content of either statistics helps W_B in the standard orientation, and S3-b ends at its kill condition.

Functional (NGE §1.3; nge_common.E1). A 4D tower of real bosonic masses^2 M_n^2 (units 1/R^2) contributes
E = -zeta'(-2)/(64 pi^2) per real degree of freedom (units R^-4), zeta(s) = sum d_n M_n^(-2s); zeta(-2) = 0 because the
total dimension is 7 and the Z3 action is free, so there is no mu. Fermions enter with (-1)^F.

Spectra on S^3 (radius 1). Scalars: M^2 = nu^2 - 1 + a, the (j, j) with nu = 2j + 1 (NGE's 'S' tower). Dirac:
mu = +-(n + 3/2), n >= 0, on ((n+1)/2, n/2) and (n/2, (n+1)/2) of SU(2) x SU(2); with a 7D bulk mass the 4D masses are
M^2 = mu^2 + a. Each Dirac eigenmode carries one 4D Dirac fermion (4 real on-shell degrees of freedom); a 7D Dirac
spinor has 8, i.e. two eigenmodes per point against a scalar's one. So per real on-shell degree of freedom,
E_F = +zeta_D'(-2)/(2 * 64 pi^2), zeta_D summing both signs of mu.

The deck group. L(3,1) = S^3/Z3 with the generator g = diag(w, wbar) acting through one SU(2) factor (NGE: a Clifford
translation by 2 pi/3). L(3,1) has one spin structure (H^1(L; Z2) = 0); its lift is the order-3 element acting on one
SU(2) label only (in the left-invariant framing it acts trivially on spinor components). On a (j_1, j_2) block with g
acting on j_2, tr g = (2 j_1 + 1) chi_{j_2}, chi_j = sin((2j+1) 2pi/3)/sin(2pi/3) = (0, 1, -1)[(2j+1) mod 3]
(nge_common.chi_s). Multiplicity of the deck character w^k: (dim + 2 tr)/3 for k = 0, (dim - tr)/3 for k = 1, 2.

Methods.
 H (exact, massless or a = 1 scalars): d is a period-3 quasi-polynomial, mu = 3(m + alpha_r), and
   zeta = 3^(-2s) sum_r [a2 zH(2s-2, al) + a1 zH(2s-1, al) + a0 zH(2s, al)], differentiated in mpmath.
 G (any a): the twisted-minus-untwisted difference has no local terms, so its Dirichlet series is entire and
   Z'(-2; L) = sum_n c_n (-log M_n^2) M_n^4 exp(-M_n^2/L^2) -> zeta_diff'(-2) with corrections in powers of 1/L^2
   (Mellin: the poles of Gamma(t) at t = -k); Richardson over L, 2L, 4L.
Controls: H and G against NGE's own heat-kernel E1 (nge_common), for the scalar tower.
Run log: run 1 failed on the import order (mpmath lives in NGE's _deps); run 2 (L = 50, 100, 200) passed 14/15, F2
missing its 1e-12 tolerance by 2.3e-12 (the L^-6 Richardson residual); run 3 uses L = 100, 200, 400.
"""
import os
import sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
NGE = os.path.normpath(os.path.join(HERE, '..', '..', 'ng_v5_sector_energetics_2026-10-15', 'working'))
sys.path.insert(0, NGE)
import nge_common as N          # noqa: E402  (puts SR/scripts/_deps, with mpmath, on sys.path)
import mpmath as mp             # noqa: E402

mp.mp.dps = 60
checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


def c3(k):
    return (0, 1, -1)[k % 3]


# ---------------------------------------------------------------- multiplicities
def mult_scalar(nu, twisted):
    dim, tr = nu * nu, nu * c3(nu)
    v = (dim - tr) if twisted else (dim + 2 * tr)
    assert v % 3 == 0
    return v // 3


def mult_dirac(n, twisted):
    """both signs of mu at level n: ((n+1)/2, n/2) with g on the n/2 label, (n/2, (n+1)/2) with g on (n+1)/2."""
    dim = 2 * (n + 1) * (n + 2)
    tr = (n + 2) * c3(n + 1) + (n + 1) * c3(n + 2)
    v = (dim - tr) if twisted else (dim + 2 * tr)
    assert v % 3 == 0
    return v // 3


def weight_count(l, c):
    """number of weights 2m in {-l, -l+2, ..., l} with 2m = c mod 3: the w^c-eigenspace of g on spin l/2."""
    return sum(1 for twom in range(-l, l + 1, 2) if twom % 3 == c)


def mult_dirac_weights(n, c):
    """independent count, by weights (NGE's Hopf-weight style): g acts on the second label of each block."""
    return (n + 2) * weight_count(n, c) + (n + 1) * weight_count(n + 1, c)


ok = all(mult_scalar(nu, False) == N.dS(nu, 0) and mult_scalar(nu, True) == N.dS(nu, 1) for nu in range(1, 200))
check("M1 scalar multiplicities equal NGE's dS(nu, k)", ok)
ok = all(mult_dirac(n, False) == mult_dirac_weights(n, 0) and mult_dirac(n, True) == mult_dirac_weights(n, 1)
         == mult_dirac_weights(n, 2) for n in range(0, 300))
check("M2 Dirac multiplicities: the trace formula equals the weight count, and w and wbar agree", ok)
ok = all(mult_dirac(n, False) + 2 * mult_dirac(n, True) == 2 * (n + 1) * (n + 2) for n in range(0, 300))
check("M3 Dirac multiplicities add up to the S^3 degeneracy 2(n+1)(n+2)", ok)
print("Dirac levels n = 0..5, |mu| = n + 3/2: untwisted", [mult_dirac(n, False) for n in range(6)],
      " twisted", [mult_dirac(n, True) for n in range(6)])


# ---------------------------------------------------------------- method H
def quasi_poly(dfun, start, shift):
    out = []
    for r in range(3):
        n0 = start + r
        d0, d1, d2 = Fr(dfun(n0)), Fr(dfun(n0 + 3)), Fr(dfun(n0 + 6))
        A = (d2 - 2 * d1 + d0) / 2
        B = d1 - d0 - A
        C = d0
        for m in range(3, 12):
            assert dfun(n0 + 3 * m) == A * m * m + B * m + C, (r, m)
        alpha = (Fr(n0) + Fr(shift)) / 3
        out.append((alpha, A, B - 2 * A * alpha, A * alpha * alpha - B * alpha + C))
    return out


def _f(fr):
    return mp.mpf(fr.numerator) / fr.denominator


def zeta_H(qp, s, deriv):
    s = mp.mpf(s)
    tot = mp.mpf(0)
    for alpha, a2, a1, a0 in qp:
        al = _f(alpha)
        cs = [(_f(a2), 2), (_f(a1), 1), (_f(a0), 0)]
        F = sum(c * mp.zeta(2 * s - p, al) for c, p in cs)
        if deriv == 0:
            tot += mp.power(3, -2 * s) * F
        else:
            dF = sum(c * 2 * mp.zeta(2 * s - p, al, 1) for c, p in cs)
            tot += mp.power(3, -2 * s) * (-2 * mp.log(3) * F + dF)
    return tot


PRE = 1 / (64 * mp.pi ** 2)

# ---------------------------------------------------------------- method G
def G_diff(dfun, M2fun, n0, L, nmax=None):
    """sum_n c_n (-log M^2) M^4 exp(-M^2/L^2), c_n = d_tw - d_un."""
    tot = mp.mpf(0)
    L2 = mp.mpf(L) ** 2
    n = n0
    while True:
        M2 = M2fun(n)
        if M2 / L2 > 160:
            break
        c = dfun(n, True) - dfun(n, False)
        if c and M2 > 0:
            tot += c * (-mp.log(M2)) * M2 ** 2 * mp.exp(-M2 / L2)
        n += 1
    return tot


def richardson(vals):
    """vals at L, 2L, 4L with errors in powers of 1/L^2."""
    r1 = [(4 * vals[i + 1] - vals[i]) / 3 for i in range(2)]
    return (16 * r1[1] - r1[0]) / 15, r1


LS = (100, 200, 400)          # run 2 used (50, 100, 200): F2 failed by 2.3e-12, the Richardson residual
A_LIST = (0.0, 0.25, 1.0, 4.0, 16.0)

# ---------------------------------------------------------------- controls on the scalar tower
qpS = {tw: quasi_poly(lambda nu, tw=tw: mult_scalar(nu, tw), 1, 0) for tw in (False, True)}
for tw in (False, True):
    z = zeta_H(qpS[tw], -2, 0)
    check(f"C1 scalar tower at a = 1: zeta(-2) = 0 ({'twisted' if tw else 'untwisted'})", abs(z) < mp.mpf('1e-40'),
          mp.nstr(z, 3))
E_H = {tw: -PRE * zeta_H(qpS[tw], -2, 1) for tw in (False, True)}
E_N = {tw: N.E1('S', int(tw), 1.0) for tw in (False, True)}
print(f"scalar a = 1, method H: E_untw = {mp.nstr(E_H[False], 14)}, E_tw = {mp.nstr(E_H[True], 14)}")
print(f"scalar a = 1, NGE E1  : E_untw = {E_N[False]:.14f}, E_tw = {E_N[True]:.14f}")
check("C2 method H reproduces NGE's heat-kernel energies (a = 1, both characters, to 1e-9)",
      all(abs(float(E_H[tw]) - E_N[tw]) < 1e-9 for tw in (False, True)))

dS_G = {}
for a in A_LIST:
    vals = [G_diff(lambda nu, tw: mult_scalar(nu, tw), lambda nu, a=a: mp.mpf(nu * nu - 1) + a, 1, L) for L in LS]
    best, r1 = richardson(vals)
    dS_G[a] = -PRE * best
    dS_N = N.E1('S', 1, a) - N.E1('S', 0, a)
    check(f"C3 method G reproduces NGE's Delta_S({a:g}) (to 1e-9)", abs(float(dS_G[a]) - dS_N) < 1e-9,
          f"G {mp.nstr(dS_G[a], 12)}  NGE {dS_N:.12f}  (Richardson spread {mp.nstr(-PRE * (r1[1] - r1[0]), 2)})")

# ---------------------------------------------------------------- the Dirac tower
qpD = {tw: quasi_poly(lambda n, tw=tw: mult_dirac(n, tw), 0, Fr(3, 2)) for tw in (False, True)}
for tw in (False, True):
    z = zeta_H(qpD[tw], -2, 0)
    check(f"F1 Dirac tower, massless: zeta(-2) = 0 ({'twisted' if tw else 'untwisted'})", abs(z) < mp.mpf('1e-40'),
          mp.nstr(z, 3))
zD1 = {tw: zeta_H(qpD[tw], -2, 1) for tw in (False, True)}
EF = {tw: PRE * zD1[tw] / 2 for tw in (False, True)}           # per real on-shell degree of freedom, with (-1)^F
print(f"\nDirac tower, massless, per real on-shell d.o.f. (method H): E_untw = {mp.nstr(EF[False], 14)}, "
      f"E_tw = {mp.nstr(EF[True], 14)}")
dF_H = EF[True] - EF[False]

dF_G = {}
for a in A_LIST:
    vals = [G_diff(lambda n, tw: mult_dirac(n, tw), lambda n, a=a: (n + mp.mpf(3) / 2) ** 2 + a, 0, L) for L in LS]
    best, r1 = richardson(vals)
    dF_G[a] = PRE * best / 2
check("F2 method G reproduces method H's massless Dirac difference (to 1e-12)", abs(dF_G[0.0] - dF_H) < 1e-12,
      f"H {mp.nstr(dF_H, 14)}  G {mp.nstr(dF_G[0.0], 14)}")

print("\nper real on-shell degree of freedom, units R^-4 (E_twisted - E_untwisted):")
print("   a = m^2 R^2   Delta_S (real scalar)   Delta_F (7D Dirac, per d.o.f.)   ratio F/S")
for a in A_LIST:
    print(f"   {a:6.2f}        {mp.nstr(dS_G[a], 10):>14}          {mp.nstr(dF_G[a], 10):>14}            "
          f"{mp.nstr(dF_G[a] / dS_G[a], 6)}")
sgn = {a: (1 if dF_G[a] > 0 else -1) for a in A_LIST}
check("F3 the spinor twist coefficient has one sign over a in {0, 1/4, 1, 4, 16}", len(set(sgn.values())) == 1)
print("\nsign: twisting " + ("RAISES" if sgn[0.0] > 0 else "LOWERS") + " a spin-1/2 tower's one-loop energy on L(3,1)"
      + (" (the bosonic sign)" if sgn[0.0] > 0 else " (opposite to the bosons)"))
print(f"\n{sum(checks)}/{len(checks)} checks passed")
