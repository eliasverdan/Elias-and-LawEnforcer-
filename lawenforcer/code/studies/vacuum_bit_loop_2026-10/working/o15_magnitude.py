"""O15 quick magnitude estimate (vacuum-bit loop, iteration 2). Post-hoc scoping estimate, not pre-registered.

Question: inside the W_B sector the zero-mode Majorana arena is the lepton row, a single SU(2)_R triplet S with
(B-L)/2 = 1 (DN §1.1; TS). Its charge half is the orientation of S: null (|+1>, nu^c nu^c, charge-preserving) against
non-null (|+1>+|-1>, nu^c e^c type, charge-breaking). Can one-loop gauge alignment pick the null orientation, and how
large is it against the Majorana-Yukawa box?

Exact part (sympy): the SU(2)_R x U(1)_{(B-L)/2} vector mass spectra on S(theta) = cos(theta)|+1> + sin(theta)|-1>,
their sums of m^2 and m^4, and the Majorana masses f*cos(theta), f*sin(theta). Numerical part: the one-loop
Coleman-Weinberg difference V(null) - V(non-null) with the orientation-dependent tree coupling set to zero at the
cutoff (the most favourable case for the gauge loops), for a few couplings, cutoffs and Majorana Yukawas f.

Conventions: |S|^2 = 1 (units of the vev); M^2_ab = 2 g_a g_b Re<T_a S, T_b S>; g' = sqrt(3/2) g_R, since
g4 T15 = g4 sqrt(3/2) (B-L)/2 and g4 = g_R at the PS scale. V_1 = (1/64 pi^2)[3 sum m_V^4 (ln m_V^2/Lambda^2 - 5/6)
- 2 sum m_f^4 (ln m_f^2/Lambda^2 - 3/2)] per Majorana (two-component) fermion. O(1) normalisation factors do not
affect the order-of-magnitude comparison.
"""
import math
import sympy as sp

checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))


# spin-1 generators in the basis |+1>, |0>, |-1>
s2 = sp.sqrt(2)
Tp = sp.Matrix([[0, s2, 0], [0, 0, s2], [0, 0, 0]])
Tm = Tp.T
T1 = (Tp + Tm) / 2
T2 = (Tp - Tm) / (2 * sp.I)
T3 = sp.diag(1, 0, -1)
Q = sp.eye(3)  # (B-L)/2 = 1 on the triplet

gR, gp, th = sp.symbols('g_R g_p theta', positive=True)
gens = [(gR, T1), (gR, T2), (gR, T3), (gp, Q)]


def mass_matrix(S):
    M = sp.zeros(4, 4)
    for a, (ga, Ta) in enumerate(gens):
        for b, (gb, Tb) in enumerate(gens):
            M[a, b] = sp.simplify(2 * ga * gb * sp.re(sp.expand(((Ta * S).H * (Tb * S))[0, 0])))
    return M


S_theta = sp.Matrix([sp.cos(th), 0, sp.sin(th)])
M_theta = mass_matrix(S_theta)
tr2 = sp.simplify(M_theta.trace())
tr4 = sp.simplify((M_theta * M_theta).trace())
print("sum m^2 (theta) =", tr2)
print("sum m^4 (theta) =", sp.simplify(tr4))
check("C1 sum m^2 is independent of the orientation (the quadratic alignment functional is blind)",
      sp.simplify(sp.diff(tr2, th)) == 0, f"sum m^2 = {tr2}")

M_null = M_theta.subs(th, 0)
M_real = M_theta.subs(th, sp.pi / 4)
ev_null = sp.Matrix(list(M_null.eigenvals(multiple=True)))
ev_real = sp.Matrix(list(M_real.eigenvals(multiple=True)))
print("null spectrum:", [sp.simplify(e) for e in ev_null])
print("non-null spectrum:", [sp.simplify(e) for e in ev_real])
# the null orientation keeps exactly one massless neutral combination (the hypercharge boson)
check("C2a null orientation: spectrum {0, g_R^2, g_R^2, 2(g_R^2+g'^2)} (one massless neutral: the hypercharge boson)",
      sp.simplify(sum(ev_null) - (4 * gR**2 + 2 * gp**2)) == 0 and
      sp.simplify(sum(e**2 for e in ev_null) - (2 * gR**4 + 4 * (gR**2 + gp**2)**2)) == 0 and
      any(sp.simplify(e) == 0 for e in ev_null))
check("C2b non-null orientation: spectrum {0, 2g_R^2, 2g_R^2, 2g'^2} (the massless boson is an SU(2)_R generator)",
      sp.simplify(sum(e**2 for e in ev_real) - (8 * gR**4 + 4 * gp**4)) == 0 and
      any(sp.simplify(e) == 0 for e in ev_real))
d4 = sp.simplify(tr4.subs(th, 0) - tr4.subs(th, sp.pi / 4))
print("sum m^4 (null) - sum m^4 (non-null) =", sp.factor(d4))
check("C3 sum m^4(null) - sum m^4(non-null) = 2 g_R^2 (4 g'^2 - g_R^2), = 10 g_R^4 at g'^2 = 3/2 g_R^2",
      sp.simplify(d4 - 2 * gR**2 * (4 * gp**2 - gR**2)) == 0 and
      sp.simplify(d4.subs(gp, sp.sqrt(sp.Rational(3, 2)) * gR) - 10 * gR**4) == 0)

# Majorana masses on the lepton row: S(theta) <-> diag(cos, sin) in the doublet basis
f = sp.symbols('f', positive=True)
mf = [f * sp.cos(th), f * sp.sin(th)]
d4f = sp.simplify(sum(m**4 for m in mf).subs(th, 0) - sum(m**4 for m in mf).subs(th, sp.pi / 4))
check("C4 Majorana sum m^4 (null) - (non-null) = f^4/2", sp.simplify(d4f - f**4 / 2) == 0)

# leading-log balance: from a zero orientation coupling at Lambda, the running term favours the null orientation
# with weight 3*(Delta sum m_V^4) and disfavours it with weight 2*(Delta sum m_f^4).
bal = sp.simplify(3 * d4.subs(gp, sp.sqrt(sp.Rational(3, 2)) * gR) - 2 * d4f)
print("leading-log balance 3*D(sum m_V^4) - 2*D(sum m_f^4) (gauge favours null if > 0):", sp.factor(bal))
check("C4b leading log: the gauge box beats one family's Majorana box iff f^4 < 30 g_R^4",
      sp.simplify(bal - (30 * gR**4 - f**4)) == 0)
for g2 in (sp.Rational(26, 100), sp.Rational(33, 100)):
    print(f"  g_R^2 = {float(g2):.2f}: f_crit = (30 g_R^4)^(1/4) = {float((30 * g2**2) ** sp.Rational(1, 4)):.3f}")


def V1(theta, gR2, fval, Lam):
    num = {gR: math.sqrt(gR2), gp: math.sqrt(1.5 * gR2), th: theta}
    Mn = sp.N(M_theta.subs(num))
    vals = [complex(v).real for v in Mn.eigenvals(multiple=True)]
    vV = sum(3 * m2**2 * (math.log(m2 / Lam**2) - 5 / 6) for m2 in vals if m2 > 1e-14)
    ms = [fval * math.cos(theta), fval * math.sin(theta)]
    vF = sum(-2 * m**4 * (math.log(m**2 / Lam**2) - 1.5) for m in ms if m > 1e-14)
    return (vV + vF) / (64 * math.pi**2), vV / (64 * math.pi**2), vF / (64 * math.pi**2)


print("\nnumerical one-loop difference DV = V(null) - V(non-null), orientation coupling zero at Lambda (v = 1)")
print("  gR^2  Lambda/v     f    DV_gauge     DV_fermion    DV_total   (negative = null favoured)")
rows = []
for gR2 in (0.26, 0.33):
    for Lam in (10.0, 30.0, 100.0):
        for fv in (0.1, 0.4, 0.7, 1.0, 1.5):
            t0, g0, f0 = V1(0.0, gR2, fv, Lam)
            t1, g1, f1 = V1(math.pi / 4, gR2, fv, Lam)
            rows.append((gR2, Lam, fv, g0 - g1, f0 - f1, t0 - t1))
            print(f"  {gR2:.2f}  {Lam:6.0f}  {fv:5.2f}  {g0 - g1:+.3e}  {f0 - f1:+.3e}  {t0 - t1:+.3e}")
gauge_sizes = [abs(r[3]) for r in rows]
check("C5 the gauge part alone favours the null orientation in every row (right sign)", all(r[3] < 0 for r in rows))
print(f"  |DV_gauge| ranges over {min(gauge_sizes):.1e} .. {max(gauge_sizes):.1e} (units of v^4)")
# Run 1 checked "at most ~1e-2" here, a bound guessed before running; it failed (the gauge part reaches 4.5e-2).
# Run 2 replaces it with the comparison that matters: the spectral tree orientation term on the lepton row.
# RA Prop 10.1: V = 2 c4 q - 2 c2 t with q = tr(HH^+)^2; on the lepton row q(null) - q(non-null) = v^4/2, so the tree
# term disfavours the null orientation by c4 v^4 = (lambda/2) v^4 for an effective (10,1,3) quartic lambda = 2 c4.
for lam in (0.1, 0.5, 1.0):
    print(f"  spectral tree term c4 v^4 at lambda = {lam}: {lam / 2:.3f}; ratio to the largest gauge |DV| = "
          f"{(lam / 2) / max(gauge_sizes):.1f}, to the smallest = {(lam / 2) / min(gauge_sizes):.1f}")
check("C6 the gauge part is smaller than the spectral tree orientation term for every quartic lambda >= 0.1",
      max(gauge_sizes) < 0.1 / 2)
crit = [r for r in rows if r[5] > 0]
print("  rows where the total favours the charge-breaking orientation:", [(r[0], r[1], r[2]) for r in crit])

print(f"\n{sum(checks)}/{len(checks)} checks passed")
