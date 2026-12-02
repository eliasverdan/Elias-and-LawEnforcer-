#!/usr/bin/env python3
"""
511_a4_cross_sector_gauge_quartic.py

Attempt at the a_4 cross-sector coefficients that the monolith states
structurally and leaves open (rem:a4-cross-coefficients-open).

WHAT THE OPEN PROBLEM IS
  a_4 = t1 R_Y^2 + t2 |Ric_Y|^2 + t3 |Riem_Y|^2   with (t1,t2,t3) = (5/4,-2,-7/4)
  per bundle component, the -15/8 of tr(Omega^2) = -(1/8)|Riem_Y|^2 already
  folded into t3.  Under O'Neill reduction R_Y, Ric_Y and Riem_Y all acquire
  gauge-field pieces, so the F-dependence redistributes across the base, gauge
  and sigma-model blocks.  Computing that redistribution is the missing
  assembly.

WHAT THIS SCRIPT DELIVERS
  The complete GAUGE-QUARTIC sector (sector (iv)), exactly, by explicit
  computation of R_Y, |Ric_Y|^2 and |Riem_Y|^2 on a Kaluza-Klein total space
  with flat base and flat n-torus fibre, fitted against the complete basis of
  quartic invariants.  Verified dimension-independent for n = 2, 3.

WHAT IT DOES NOT DELIVER  (stated plainly)
  * The G-LINEAR sector (ii), which is the kinetic-term renormalisation.  It
    requires fibre-curvature x gauge cross terms, and for a non-abelian
    homogeneous fibre the gauge index (in k) and the fibre index do not
    coincide -- the reduction goes through Killing vectors.  The torus model
    used here conflates them, so it cannot supply those terms.
  * The non-abelian completion of the quartic sector: structure-constant
    contributions, and the replacement of flavour traces by the k-invariants
    d^{abcd} and tr_S(Sigma^4).  What is fixed here is the LORENTZ-index
    structure and its coefficients.
  * Sector (v), the sigma-model sector.

PRE-REGISTERED KILLS
  K1  the machinery fails its S^2 validation            -> abort
  K2  R_Y does not reproduce the standard KK result     -> model wrong
  K3  fitted coefficients differ between n = 2 and n = 3 -> not universal
"""

import itertools
import random
import sympy as sp

PASS = FAIL = 0
KILLS = {}
D = 4


def check(label, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  [PASS] {label}" + (f"   {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {label}" + (f"   {detail}" if detail else ""))
    return cond


# ----------------------------------------------------------------------
# exact curvature at the origin, no simplify()
# ----------------------------------------------------------------------
def curvature_at_origin(gfun, coords):
    n = len(coords)
    g = gfun(coords)
    zero = {c: 0 for c in coords}
    dg = [[[sp.expand(sp.diff(g[i, j], coords[k])) for k in range(n)]
           for j in range(n)] for i in range(n)]
    ddg = [[[[sp.expand(sp.diff(dg[i][j][k], coords[l])) for l in range(n)]
             for k in range(n)] for j in range(n)] for i in range(n)]
    g0 = sp.Matrix(n, n, lambda i, j: sp.sympify(g[i, j]).subs(zero))
    gi0 = g0.inv()
    dg0 = [[[dg[i][j][k].subs(zero) for k in range(n)] for j in range(n)] for i in range(n)]
    ddg0 = [[[[ddg[i][j][k][l].subs(zero) for l in range(n)] for k in range(n)]
             for j in range(n)] for i in range(n)]
    dgi0 = [[[-sum(gi0[a, i] * dg0[i][j][k] * gi0[j, b] for i in range(n) for j in range(n))
              for k in range(n)] for b in range(n)] for a in range(n)]

    def Gam0(l, i, j):
        return sum(gi0[l, s] * (dg0[s][i][j] + dg0[s][j][i] - dg0[i][j][s])
                   for s in range(n)) / 2

    def dGam0(l, i, j, k):
        t = sum(dgi0[l][s][k] * (dg0[s][i][j] + dg0[s][j][i] - dg0[i][j][s])
                for s in range(n)) / 2
        t += sum(gi0[l, s] * (ddg0[s][i][j][k] + ddg0[s][j][i][k] - ddg0[i][j][s][k])
                 for s in range(n)) / 2
        return t

    G0 = [[[sp.expand(Gam0(l, i, j)) for j in range(n)] for i in range(n)] for l in range(n)]
    Rud = [[[[sp.expand(dGam0(l, j, k, i) - dGam0(l, i, k, j)
                        + sum(G0[l][i][m] * G0[m][j][k] - G0[l][j][m] * G0[m][i][k]
                              for m in range(n)))
              for k in range(n)] for j in range(n)] for i in range(n)] for l in range(n)]
    Rdddd = [[[[sp.expand(sum(g0[l, s] * Rud[s][i][j][k] for s in range(n)))
                for k in range(n)] for j in range(n)] for i in range(n)] for l in range(n)]
    Ric = sp.Matrix(n, n, lambda i, j: sp.expand(sum(Rud[l][l][i][j] for l in range(n))))
    Rs = sp.expand(sum(gi0[i, j] * Ric[i, j] for i in range(n) for j in range(n)))
    return Rdddd, Ric, Rs, gi0


def norms(Rdddd, Ric, gi0, n):
    if gi0 == sp.eye(n):
        return (sp.expand(sum(Rdddd[a][b][c][d] ** 2
                              for a in range(n) for b in range(n)
                              for c in range(n) for d in range(n))),
                sp.expand(sum(Ric[a, b] ** 2 for a in range(n) for b in range(n))))
    raise NotImplementedError


print("=" * 74)
print("511  a_4 CROSS-SECTOR ASSEMBLY: THE GAUGE-QUARTIC SECTOR")
print("=" * 74)

# ----------------------------------------------------------------------
print("\n[0] Validate the curvature machinery   (K1)")
# ----------------------------------------------------------------------
u, v, a = sp.symbols("u v a", positive=True)


def g_s2(c):
    uu, vv = c
    return sp.Matrix([[1 - vv**2 / (3 * a**2), uu * vv / (3 * a**2)],
                      [uu * vv / (3 * a**2), 1 - uu**2 / (3 * a**2)]])


Rd, Ric, Rs, gi = curvature_at_origin(g_s2, [u, v])
r2, ri2 = norms(Rd, Ric, gi, 2)
ok = (sp.simplify(Rs - 2 / a**2) == 0 and sp.simplify(ri2 - 2 / a**4) == 0
      and sp.simplify(r2 - 4 / a**4) == 0)
KILLS["K1"] = not ok
check("K1: round S^2 gives R=2/a^2, |Ric|^2=2/a^4, |Riem|^2=4/a^4", ok)


# ----------------------------------------------------------------------
def build(Fmat, nf):
    xs = list(sp.symbols(f"x0:{D}"))
    ys = list(sp.symbols(f"y0:{nf}"))
    coords, N = xs + ys, D + nf

    def gfun(c):
        X = c[:D]
        A = [[sp.Rational(1, 2) * sum(Fmat[q][m][n] * X[n] for n in range(D))
              for m in range(D)] for q in range(nf)]
        g = sp.zeros(N, N)
        for m in range(D):
            for n in range(D):
                g[m, n] = (1 if m == n else 0) + sum(A[q][m] * A[q][n] for q in range(nf))
        for q in range(nf):
            for m in range(D):
                g[m, D + q] = g[D + q, m] = A[q][m]
            g[D + q, D + q] = 1
        return g

    Rd_, Ric_, Rs_, gi_ = curvature_at_origin(gfun, coords)
    riem2, ric2 = norms(Rd_, Ric_, gi_, N)
    return sp.expand(Rs_), sp.expand(ric2), sp.expand(riem2)


def invs(F):
    nf = len(F)
    I2 = sum(F[q][m][n] ** 2 for q in range(nf) for m in range(D) for n in range(D))
    I4 = K4 = 0
    for p, q in itertools.product(range(nf), repeat=2):
        for m, n, r, s in itertools.product(range(D), repeat=4):
            I4 += F[p][m][n] * F[q][n][r] * F[p][r][s] * F[q][s][m]
            K4 += F[p][m][n] * F[p][n][r] * F[q][r][s] * F[q][s][m]
    J4 = sum((sum(F[p][m][n] * F[q][m][n] for m in range(D) for n in range(D))) ** 2
             for p, q in itertools.product(range(nf), repeat=2))
    return [sp.Integer(x) for x in (I2, I4, K4, J4)]


def rand_F(nf, rng):
    out = []
    for _ in range(nf):
        M = [[sp.Integer(0)] * D for _ in range(D)]
        for m in range(D):
            for n in range(m + 1, D):
                val = sp.Integer(rng.randint(-3, 3))
                M[m][n], M[n][m] = val, -val
        out.append(M)
    return out


def fit(rows, rhs, labels):
    sol = sp.linsolve((sp.Matrix(rows), sp.Matrix(rhs)))
    return dict(zip(labels, list(sol)[0])) if sol else None


print("\n[1] Kaluza-Klein extraction: flat base, flat n-torus fibre   (K2, K3)")
results = {}
rng = random.Random(11)
for nf in (2, 3):
    rowsR, rhsR, rows4, rhsRic, rhsRiem = [], [], [], [], []
    for _ in range(12):
        F = rand_F(nf, rng)
        I2, I4, K4, J4 = invs(F)
        if I2 == 0:
            continue
        Rs_, ric2, riem2 = build(F, nf)
        rowsR.append([I2]); rhsR.append(Rs_)
        rows4.append([I4, K4, J4]); rhsRic.append(ric2); rhsRiem.append(riem2)
    results[nf] = (fit(rowsR, rhsR, ["I2"]),
                   fit(rows4, rhsRic, ["I4", "K4", "J4"]),
                   fit(rows4, rhsRiem, ["I4", "K4", "J4"]))
    cR, cRic, cRiem = results[nf]
    print(f"      n = {nf}:  R_Y = {cR['I2']}*I2")
    print(f"               |Ric_Y|^2 = {cRic}")
    print(f"               |Riem_Y|^2 = {cRiem}")

cR2, cRic2, cRiem2 = results[2]
KILLS["K2"] = (cR2["I2"] != sp.Rational(-1, 4))
check("K2: R_Y = -(1/4) F^a_{mn}F^{a mn}, the standard KK result",
      cR2["I2"] == sp.Rational(-1, 4))
check("hence the monolith's G equals (1/4)F.F, so R_Y = R_X + R_F - G",
      cR2["I2"] == sp.Rational(-1, 4))
KILLS["K3"] = (results[2] != results[3])
check("K3: the fitted coefficients are identical for n = 2 and n = 3 "
      "(fibre-dimension independent)", results[2] == results[3])
check("|Ric_Y|^2 = (1/4)K4 + (1/16)J4",
      cRic2 == {"I4": 0, "K4": sp.Rational(1, 4), "J4": sp.Rational(1, 16)})
check("|Riem_Y|^2 = (1/8)I4 + (1/2)K4 + (3/8)J4",
      cRiem2 == {"I4": sp.Rational(1, 8), "K4": sp.Rational(1, 2),
                 "J4": sp.Rational(3, 8)})

# ----------------------------------------------------------------------
print("\n[2] Assemble the a_4 gauge-quartic sector")
# ----------------------------------------------------------------------
t1, t2, t3 = sp.Rational(5, 4), sp.Integer(-2), sp.Rational(-7, 4)
I2s, I4s, K4s, J4s = sp.symbols("I2sq I4 K4 J4")
RY2 = sp.Rational(1, 16) * I2s                     # (-(1/4) I2)^2 = (1/16) I2^2
RIC2 = sp.Rational(1, 4) * K4s + sp.Rational(1, 16) * J4s
RIEM2 = sp.Rational(1, 8) * I4s + sp.Rational(1, 2) * K4s + sp.Rational(3, 8) * J4s
a4q = sp.expand(t1 * RY2 + t2 * RIC2 + t3 * RIEM2)
print(f"      a_4|quartic = {a4q}")
coeffs = {s: sp.expand(a4q).coeff(s) for s in (I2s, I4s, K4s, J4s)}
check("coefficient of (F.F)^2 is 5/64", coeffs[I2s] == sp.Rational(5, 64))
check("coefficient of tr(F^a F^b F^a F^b) is -7/32", coeffs[I4s] == sp.Rational(-7, 32))
check("coefficient of tr(F^a F^a F^b F^b) is -11/8", coeffs[K4s] == sp.Rational(-11, 8))
check("coefficient of (F^a.F^b)^2 is -25/32", coeffs[J4s] == sp.Rational(-25, 32))
check("in the monolith's normalisation G = (1/4)F.F, the universal G^2 piece "
      "carries coefficient t1 = 5/4", sp.Rational(5, 64) * 16 == t1)

print("\n" + "=" * 74)
print("VERDICT")
print("=" * 74)
fired = [k for k, v in KILLS.items() if v]
print(f"""  pre-registered kills fired: {fired if fired else 'NONE'}

  DELIVERED -- the gauge-quartic sector of a_4, exactly, per bundle component
  and in units of the (4 pi)^(-d/2)/360 prefactor:

      a_4|quartic = (5/64)(F.F)^2 - (7/32) tr(F^a F^b F^a F^b)
                    - (11/8) tr(F^a F^a F^b F^b) - (25/32) (F^a.F^b)^2

  obtained from the exactly computed reductions
      R_Y        = R_X + R_F - (1/4) F.F
      |Ric_Y|^2  = |Ric_X|^2 + |Ric_F|^2 + (1/4)K4 + (1/16)J4
      |Riem_Y|^2 = |Riem_X|^2 + |Riem_F|^2 + (1/8)I4 + (1/2)K4 + (3/8)J4
  fitted against the complete quartic basis and verified independent of the
  fibre dimension (n = 2 and n = 3 agree exactly).  The -(1/4) in R_Y confirms
  that the monolith's G is (1/4)F.F, so R_Y = R_X + R_F - G as written.

  NOT DELIVERED, and these are the harder half:
   * sector (ii), the G-LINEAR terms -- the kinetic-term renormalisation, and
     the one Route A actually needs a number for.  It is generated by
     fibre-curvature x gauge cross terms.  For a non-abelian homogeneous fibre
     the gauge index (in k) and the fibre index are different index sets and
     the reduction runs through Killing vectors; the torus model used here
     identifies them, so it cannot produce those terms.  This is a genuine
     limitation of the model, not an oversight in the fit.
   * the non-abelian completion of the quartic sector: structure-constant
     contributions, and the replacement of the flavour traces above by the
     k-invariants d^{{abcd}} and tr_S(Sigma^4).  What is fixed here is the
     Lorentz-index structure and its coefficients.
   * sector (v), the sigma-model sector.

  So one of the four open sectors is now closed and three remain.  The next
  step is the homogeneous-space (Killing-vector) reduction, which is what
  sector (ii) requires.""")
print(f"\nSummary: {PASS} PASS, {FAIL} FAIL")
raise SystemExit(0 if (FAIL == 0 and not fired) else 1)
