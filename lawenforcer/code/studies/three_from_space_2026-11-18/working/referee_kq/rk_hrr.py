# rk_hrr.py -- referee KQ, 20 Nov 2026.  Run: py -3.11 rk_hrr.py > rk_hrr_output.txt 2> rk_hrr_err.txt
# The NUMERICAL indices by Hirzebruch-Riemann-Roch on the quadric, with no torus weights at all:
#   Q4 = smooth quadric in CP^5 (= oriented two-planes of R^6), h = hyperplane class, int_Q4 h^4 = 2 (degree 2).
#   gamma (x) C = O(1) + O(-1)   [the oriented plane is an isotropic line of C^6];  V_+ (x) C = trivial C^6,
#   so gamma-perp (x) C = 6 - gamma (x) C in K-theory;  T^{1,0} = 6 O(1) - O - O(2) (Euler + normal sequence).
#   A-hat = prod over the Chern roots of T^{1,0} of (x/2)/sinh(x/2);  ch(S+ + S-) = prod 2 cosh(x/2);
#   ch(S+ - S-) = c_top(T^{1,0}) / A-hat.   Lambda^2, Sym^2 by Adams operations (psi^2: h -> 2h).
#   X = Q4 / Z2 (free, orientation-preserving, h -> -h): int_X = (1/2) int_Q4 on pulled-back classes.
# This checks every integer of the KINDEX table that belongs to a bundle on X, by a method that shares nothing
# with the Bott / fixed-point / Frobenius codes.  It also computes p1(TX)^2, p2(TX), p1(gamma)^2 on X, and tests
# whether X can carry ANY almost complex structure (characteristic-number argument; hand logic, printed).
#
# MY PREDICTIONS (before the first run):
#  H1 int_X p1(gamma)^2 = 1; int_X p1(TX)^2 = 4, int_X p2(TX) = 7; p1(TX) = 2 p1(gamma); A-hat(X) = 1 - p/12.
#  H2 numbers on X: Euler 3, signature 1, A-hat 0, D x T -1, D x S+ 2, D x S- -1, D x gamma 0, D x gamma-perp 0,
#     D x Sym2 gamma 1, D x L2 gamma-perp 1, D x Sym2 gamma-perp 0, D x L2 T 1, D x Sym2 T -13, sig x T 0,
#     sig x gamma 6, sig x gamma-perp 0, dR x gamma 6, dR x gamma-perp 12, dR x T 24, D x S x S 48;
#     D x (S+ + Sym2 gamma) 3.  Todd(Q4) = 1.
#  H3 X admits no almost complex structure (either orientation fails a necessary condition).
import sympy as sp

h = sp.symbols('h')
N = 4
def tr(e):
    return sp.expand(sp.series(e, h, 0, N + 1).removeO())
def adams(e, k):
    return tr(e.subs(h, k * h))
def intQ(e):
    return 2 * sp.Poly(tr(e), h).coeff_monomial(h ** 4)
def intX(e):
    return sp.Rational(1, 2) * intQ(e)

def f_ahat(x): return (x / 2) / sp.sinh(x / 2)
AHAT = tr(f_ahat(h) ** 6 / f_ahat(2 * h))            # O term contributes f(0) = 1
cT = tr((1 + h) ** 6 / (1 + 2 * h))
ctop = sp.Poly(cT, h).coeff_monomial(h ** 4) * h ** 4
chT10 = tr(6 * sp.exp(h) - 1 - sp.exp(2 * h))
chTC = tr(chT10 + chT10.subs(h, -h))
chS = tr((2 * sp.cosh(h / 2)) ** 6 / (2 * 2 * sp.cosh(h)))
chSD = tr(ctop / AHAT)
chSP = tr((chS + chSD) / 2); chSM = tr((chS - chSD) / 2)
chG = tr(sp.exp(h) + sp.exp(-h))
chP = tr(6 - chG)
def L2(e): return tr((e * e - adams(e, 2)) / 2)
def S2(e): return tr((e * e + adams(e, 2)) / 2)

print('A-hat(Q4) =', AHAT, ';  c(T^{1,0}) =', cT, ';  chi(Q4) =', intQ(ctop))
p1T = sp.Poly(chTC, h).coeff_monomial(h ** 2) * h ** 2            # ch_2 of a complexified real bundle = p1
p1g = sp.Poly(chG, h).coeff_monomial(h ** 2) * h ** 2
p2T = sp.expand((p1T ** 2 - 12 * sp.Poly(chTC, h).coeff_monomial(h ** 4) * h ** 4) / 2)   # ch_4 = (p1^2 - 2 p2)/12
print('p1(gamma) =', p1g, ' p1(TX) =', p1T, ' p2(TX) =', p2T)
print('int_X p1(gamma)^2 =', intX(p1g ** 2), ';  int_X p1(TX)^2 =', intX(p1T ** 2), ';  int_X p2(TX) =', intX(p2T))
print('signature X by L-genus (7 p2 - p1^2)/45 =', (7 * intX(p2T) - intX(p1T ** 2)) / 45,
      ';  A-hat X (7 p1^2 - 4 p2)/5760 =', (7 * intX(p1T ** 2) - 4 * intX(p2T)) / 5760)

def ind(e):
    return intQ(AHAT * e), intX(AHAT * e)
rows = [('Euler  D x (S+ - S-)', chSD, 3), ('signature  D x S', chS, 1), ('A-hat  D', sp.Integer(1), 0),
        ('D x T', chTC, -1), ('D x S+', chSP, 2), ('D x S-', chSM, -1), ('D x gamma', chG, 0), ('D x gamma-perp', chP, 0),
        ('D x Sym2 gamma', S2(chG), 1), ('D x L2 gamma-perp', L2(chP), 1), ('D x Sym2 gamma-perp', S2(chP), 0),
        ('D x L2 T', L2(chTC), 1), ('D x Sym2 T', S2(chTC), -13), ('signature x T', chS * chTC, 0),
        ('signature x gamma', chS * chG, 6), ('signature x gamma-perp', chS * chP, 0), ('de Rham x gamma', chSD * chG, 6),
        ('de Rham x gamma-perp', chSD * chP, 12), ('de Rham x T', chSD * chTC, 24), ('D x S x S', chS * chS, 48),
        ('D x (S+ + Sym2 gamma)', chSP + S2(chG), 3), ('D x (S+ + L2 T)', chSP + L2(chTC), 3)]
allok = True
for nm, e, want in rows:
    q, x = ind(e)
    ok = (x == want); allok &= ok
    print('  %-26s Q4 %4s   X %4s   (KINDEX / expected %4d)  %s' % (nm, q, x, want, 'OK' if ok else 'MISMATCH'))
print('all rows agree:', allok)
print('Todd(Q4) = int Td = ind(D x K^{-1/2}) =', intQ(AHAT * tr(sp.exp(2 * h))))

print()
print('H3. almost complex structures on X (hand argument, numbers from above).')
print('  H^2(X;Q) = H^6(X;Q) = 0, so for any almost complex J: c1 = c3 = 0 rationally, p1 = -2 c2, p2 = c2^2 + 2 c4,')
print('  and int c4 = chi = 3 in the orientation o_J defined by J.')
for o, s in [('o+ (complex orientation of Q4 descended)', 1), ('o- (reversed)', -1)]:
    P1sq = s * intX(p1T ** 2); P2 = s * intX(p2T); sig = s * 1
    c2sq = P1sq / 4
    cons = (c2sq + 6 == P2)
    print('  %-42s int p1^2 = %3s, int p2 = %3s -> c2^2 = %5s, needs int p2 = c2^2 + 6 = %5s : %s;  chi - sigma = %d (must be'
          ' = -4 chi^1, divisible by 4): %s' % (o, P1sq, P2, c2sq, c2sq + 6, cons, 3 - sig, (3 - sig) % 4 == 0))
print('  -> no orientation passes both tests: X = Gr_2(R^6) carries no almost complex structure at all.')
