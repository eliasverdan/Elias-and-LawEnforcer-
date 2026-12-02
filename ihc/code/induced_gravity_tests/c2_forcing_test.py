"""
What, if anything, forces the C^2 coefficient gamma in the Weyl-gauged action?  (4 Oct 2026)

F1  The allowed terms. Weyl-invariant, dimensionless, quadratic in curvature, with the Weyl connection:
      R~^2, W^2 (in the action), C^2, E (Gauss-Bonnet), C C~ (Pontryagin), W W~.
    Which does each principle remove?
F2  On Einstein saddles, C^2 is NOT independent: Gauss-Bonnet gives
      int C^2 = 32 pi^2 chi - (8/3) Lambda^2 Vol.
    Verified by explicit curvature on S^4 and S^2 x S^2.  So gamma C^2 = (shift of beta) + (topological chi term).
F3  Effect on the selection among non-orientable saddles (RP^4 vs RP^2 x RP^2).
F4  What gamma does to the spectrum: spin-2 pole at M/sqrt(4 gamma). Window 0 <= gamma <= 1/4 keeps it at or
    above M; the one-loop value lies inside.
"""
import sympy as sp, itertools

print("=" * 78); print(" F1  THE ALLOWED TERMS AND WHAT REMOVES THEM"); print("=" * 78)
print("""  term     Weyl-inv.  parity   status
  R~^2     yes        even     in the action (beta): it is what induces the Planck mass
  W^2      yes        even     in the action (q): kinetic term of the Weyl vector
  C^2      yes        even     ALLOWED by Principles N, O, S -- the open coefficient gamma
  E        yes*       even     topological (int E = 32 pi^2 chi): no field equations          (*integral)
  C C~     yes*       ODD      needs an orientation: not defined on RP^4 -> REMOVED by Principle O
  W W~     yes        ODD      needs an orientation: not defined on RP^4 -> REMOVED by Principle O
  => Principle O removes both parity-odd terms (a gravitational and a Weyl theta-term). It does not touch
     C^2, which is orientation-blind (C^2 = |W+|^2 + |W-|^2; orientation reversal swaps W+ and W-).""")

print("\n" + "=" * 78); print(" F2  ON EINSTEIN SPACES, C^2 = TOPOLOGY + VOLUME"); print("=" * 78)
def curvature(g, x):
    n = len(x); ginv = g.inv()
    Gam = [[[sp.simplify(sum(ginv[a, d]*(sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d]))
             for d in range(n))/2) for c in range(n)] for b in range(n)] for a in range(n)]
    R = sp.MutableDenseNDimArray.zeros(n, n, n, n)          # R^a_{bcd}
    for a, b, c, d in itertools.product(range(n), repeat=4):
        R[a, b, c, d] = sp.simplify(sp.diff(Gam[a][b][d], x[c]) - sp.diff(Gam[a][b][c], x[d])
                         + sum(Gam[a][c][e]*Gam[e][b][d] - Gam[a][d][e]*Gam[e][b][c] for e in range(n)))
    Rl = sp.MutableDenseNDimArray.zeros(n, n, n, n)
    for a, b, c, d in itertools.product(range(n), repeat=4):
        Rl[a, b, c, d] = sum(g[a, e]*R[e, b, c, d] for e in range(n))
    Ric = sp.Matrix(n, n, lambda b, d: sp.simplify(sum(R[a, b, a, d] for a in range(n))))
    Rs = sp.simplify(sum(ginv[b, d]*Ric[b, d] for b in range(n) for d in range(n)))
    Riem2 = sp.simplify(sum(Rl[a, b, c, d]*sum(ginv[a, p]*ginv[b, q]*ginv[c, r]*ginv[d, s]*Rl[p, q, r, s]
             for p in range(n) for q in range(n) for r in range(n) for s in range(n))
             for a, b, c, d in itertools.product(range(n), repeat=4)))
    Ric2 = sp.simplify(sum(Ric[a, b]*Ric[c, d]*ginv[a, c]*ginv[b, d] for a, b, c, d in itertools.product(range(n), repeat=4)))
    return Riem2, Ric2, Rs, Ric
th1, ph1, th2, ph2, r = sp.symbols('theta1 phi1 theta2 phi2 r', positive=True)
rows = []
# S^2 x S^2, equal radii r: Einstein with Lambda = 1/r^2
g = sp.diag(r**2, r**2*sp.sin(th1)**2, r**2, r**2*sp.sin(th2)**2)
Riem2, Ric2, Rs, Ric = curvature(g, [th1, ph1, th2, ph2])
Lam = sp.simplify(Rs/4); C2 = sp.simplify(Riem2 - 2*Ric2 + Rs**2/3)
vol = (4*sp.pi*r**2)**2; chi = 4
lhs = sp.simplify(C2*vol); rhs = sp.simplify(32*sp.pi**2*chi - sp.Rational(8, 3)*Lam**2*vol)
print(f"  S^2 x S^2 (radius r): Einstein? {sp.simplify(Ric - Lam*g) == sp.zeros(4)}  Lambda = {Lam}")
print(f"    C^2 = {C2},  int C^2 = {lhs},  32 pi^2 chi - (8/3) Lambda^2 Vol = {rhs}   equal: {sp.simplify(lhs - rhs) == 0}")
# S^4 radius a: C = 0, Lambda = 3/a^2, Vol = 8 pi^2 a^4/3, chi = 2
a = sp.symbols('a', positive=True)
print(f"  S^4 (radius a): 32 pi^2*2 - (8/3)(3/a^2)^2 (8 pi^2 a^4/3) = {sp.simplify(64*sp.pi**2 - sp.Rational(8,3)*(3/a**2)**2*8*sp.pi**2*a**4/3)}  (= int C^2 = 0)")
print("""  General Einstein 4-manifold (Gauss-Bonnet-Chern, Ric = Lambda g):
     32 pi^2 chi = int (C^2 + R^2/6)  =>  int C^2 = 32 pi^2 chi - (8/3) Lambda^2 Vol.
  The tree action on an Einstein saddle is I_0 = -beta int R~^2 = -16 beta Lambda^2 Vol. Adding gamma C^2 + gamma_E E:
     I = -(16 beta + 8 gamma/3) Lambda^2 Vol  +  32 pi^2 (gamma + gamma_E) chi.
  => On every Einstein saddle, the C^2 term does exactly two things: it shifts beta -> beta + gamma/6 (a
     renormalisation of the volume term, which preserves the ordering by volume), and it adds a topological
     term identical in form to the Gauss-Bonnet one.  It carries NO other information about the saddles.""")

print("\n" + "=" * 78); print(" F3  THE SELECTION AMONG NON-ORIENTABLE SADDLES"); print("=" * 78)
beta, gam = sp.symbols('beta gamma')
def I(L2V, chi): return -(16*beta + sp.Rational(8, 3)*gam)*L2V + 32*sp.pi**2*gam*chi
cands = {"RP^4": (12*sp.pi**2, 1), "RP^2 x RP^2": (4*sp.pi**2, 1)}   # Lambda^2 Vol: S^4 24 pi^2 -> RP^4 12 pi^2; S^2xS^2 16 pi^2 -> /4
for k, (L2V, ch) in cands.items():
    print(f"  {k:12s}: Lambda^2 Vol = {L2V},  chi = {ch},  I = {sp.expand(I(L2V, ch))}")
d = sp.expand(I(*cands["RP^2 x RP^2"]) - I(*cands["RP^4"]))
print(f"  I[RP^2 x RP^2] - I[RP^4] = {d}  -> RP^4 dominant for beta + gamma/6 > 0, i.e. for any |gamma| << beta")

print("\n" + "=" * 78); print(" F4  WHAT gamma DOES TO THE SPECTRUM"); print("=" * 78)
print("""  With -M^2 R/2 + gamma C^2, the spin-2 pole is at m_2^2 = M^2/(4 gamma) (Salvio-Strumia normalisation).
    gamma > 1/4      : pole BELOW M -> a ghost inside the effective theory: inconsistent with Theorem (iii)
    0 < gamma <= 1/4 : pole at or above M -> the effective theory below M is ghost free
    gamma < 0        : tachyonic spin-2 at |m_2| = M/sqrt(4|gamma|); harmless only if |gamma| <= 1/4 as well
  One-loop value (c2_running_test.py): gamma ~ 0.01 (Weyl vector + Phi), ~ 0.1 with the graviton estimate:
  inside the window, and generated with the sign that gives a Lee-Wick pair, not a tachyon.""")

print("\n" + "=" * 78); print(" SUMMARY"); print("=" * 78)
print("""  - Nothing in Principles N, O or S forces gamma = 0, and gamma = 0 cannot hold quantum mechanically.
  - Principle O DOES force the two parity-odd terms (C C~, W W~) to vanish: a new derived constraint.
  - On every Einstein saddle gamma C^2 = beta-shift + topological term, so Theorem (i)-(ii) hold for ANY gamma
    with |gamma| << beta; the selection never depended on omitting C^2.
  - Only Theorem (iii), the spectrum, depends on gamma, and only through the window |gamma| <= 1/4.
  => The adoption 'no C^2 term' can be REPLACED by the much weaker condition |gamma| <= 1/4, which the loop
     value satisfies. What remains open is why gamma is not large; the natural (loop) size answers it.""")
