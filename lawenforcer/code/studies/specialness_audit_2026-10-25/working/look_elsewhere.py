"""Closing section: a rough look-elsewhere estimate for the "one fact" (29 Oct 2026).

The one fact: the internal quadratic space is 10-dimensional with signature (6,4), (4,6) or definite (the set HIT).
Each null ensemble below is stated explicitly; the numbers are only as meaningful as the ensemble.

E1  Natural Lorentz modules: real representations of SO+(1,3) built from DISTINCT irreducible tensorial summands
    (j1, j2), j1 + j2 integer, of real dimension N <= NMAX, each with every signature class a nondegenerate
    invariant symmetric form can have.  Rules (checked in natural_objects.py on every case built there):
      real type (j,j): unique form up to sign; signature (sum of 2l+1 over even l, over odd l), l = 0..2j, or reversed;
      complex type (j1,j2)+(j2,j1), j1 != j2: forms Re(z B), signature (d, d), d = (2j1+1)(2j2+1).
E2  The record's two constructions, and the gauge algebras, over every base signature (p,q) with p + q = n,
    2 <= n <= 8: Sym^2 with the two signs of 1 + n*lambda; Lambda^1 + Lambda^2 with every invariant form; and the
    real forms so(p',q') with p' + q' = n + 1 (minus their Killing forms).
E3  A random signature for a 10-dimensional space: the 11 signatures (10,0) ... (0,10) equally likely; and the 9
    indefinite ones.
E4  The 10-dimensional semisimple real Lie algebras with (minus) their Killing forms.
Run: python look_elsewhere.py > look_elsewhere_output.txt
"""
import itertools
from fractions import Fraction as Fr

HIT = {(6, 4), (4, 6), (10, 0), (0, 10)}
NMAX = 30


def real_type_sig(j2):          # j2 = 2j
    ls = range(0, j2 + 1)
    return (sum(2 * l + 1 for l in ls if l % 2 == 0), sum(2 * l + 1 for l in ls if l % 2 == 1))


irr = []                        # (label, dim, list of signature options)
for j2 in range(0, 9):          # (j,j), j = j2/2
    d = (j2 + 1) ** 2
    if d <= NMAX:
        s = real_type_sig(j2)
        irr.append(('(%g,%g)' % (j2 / 2, j2 / 2), d, sorted({s, s[::-1]})))
for a in range(0, 16):          # 2*j1
    for b in range(0, a):       # 2*j2 < 2*j1
        if (a + b) % 2:
            continue            # spinorial: carries no symmetric invariant form
        d = (a + 1) * (b + 1)
        if 2 * d <= NMAX:
            irr.append(('(%g,%g)+cc' % (a / 2, b / 2), 2 * d, [(d, d)]))
print('E1: irreducible tensorial real Lorentz modules with N <= %d:' % NMAX)
for lab, d, s in irr:
    print('    %-14s N = %2d  signatures %s' % (lab, d, s))

mods = []
for r in range(1, len(irr) + 1):
    for sub in itertools.combinations(irr, r):
        N = sum(x[1] for x in sub)
        if N > NMAX:
            continue
        sigs = set()
        for choice in itertools.product(*[x[2] for x in sub]):
            sigs.add((sum(c[0] for c in choice), sum(c[1] for c in choice)))
        mods.append((sub, N, sigs))


def stats(sel, label):
    pairs = sum(len(m[2]) for m in sel)
    hits = sum(len(m[2] & HIT) for m in sel if m[1] == 10)
    mod_any = sum(1 for m in sel if m[1] == 10 and m[2] & HIT)
    mod_all = sum(1 for m in sel if m[1] == 10 and m[2] <= HIT)
    n10 = sum(1 for m in sel if m[1] == 10)
    print('  %-46s modules %4d (N = 10: %2d) | (module, signature) pairs %4d, hits %2d = %5.1f %% | '
          'modules with a hit %2d = %5.1f %%, hit for every form %d'
          % (label, len(sel), n10, pairs, hits, 100.0 * hits / pairs, mod_any, 100.0 * mod_any / len(sel), mod_all))
    return hits / pairs, mod_any / len(sel)


print()
print('E1 results (multiplicity-free tensorial Lorentz modules):')
stats(mods, 'all, N <= %d' % NMAX)
stats([m for m in mods if len(m[0]) <= 2], 'at most two irreducible summands')
stats([m for m in mods if len(m[0]) == 1], 'irreducible only')
ten = [m for m in mods if m[1] == 10]
print('  the N = 10 modules:')
for sub, N, sigs in ten:
    print('    %-40s signatures %s  hits %s' % (' + '.join(x[0] for x in sub), sorted(sigs, reverse=True),
                                               sorted(sigs & HIT, reverse=True)))
p10 = sum(len(m[2] & HIT) for m in ten) / sum(len(m[2]) for m in ten)
print('  conditional on N = 10: %d of %d (module, signature) pairs hit = %.2f; by module: %s'
      % (sum(len(m[2] & HIT) for m in ten), sum(len(m[2]) for m in ten), p10,
         ', '.join('%s %d/%d' % (' + '.join(x[0] for x in m[0]), len(m[2] & HIT), len(m[2])) for m in ten)))
fracN = {}
for m in mods:
    fracN[m[1]] = fracN.get(m[1], 0) + 1
print('  share of modules with N = 10: %d / %d = %.3f' % (fracN.get(10, 0), len(mods), fracN.get(10, 0) / len(mods)))

# ------------------------------------------------------------------------------------------------- E2
print()
print('E2: the constructions over every base signature (p,q), n = p + q:')


def sym2_sig(p, q, sign):
    """Sym^2(R^{p,q}) with G_lambda; sign = sign of 1 + n*lambda.  Traceless part: G_0 restricted.
    G_0 = tr(g^-1 h g^-1 h): +1 on h_ii, h_ij with g_i g_j > 0; -1 on h_ij with g_i g_j < 0."""
    n = p + q
    pos = p * (p + 1) // 2 + q * (q + 1) // 2       # all h_ij with g_i g_j > 0 (including diagonal)
    neg = p * q
    # remove the trace direction g (a G_0-positive vector: G_0(g,g) = n) and add it back with the sign of 1+n lam
    pos -= 1
    return (pos + (1 if sign > 0 else 0), neg + (1 if sign < 0 else 0))


def killing_minus_sig(p, q):
    """-Killing on so(p,q): positive on the compact so(p)+so(q), negative on the p*q boosts."""
    return (p * (p - 1) // 2 + q * (q - 1) // 2, p * q)


def l1l2_sigs(p, q):
    """Lambda^1 + Lambda^2 over R^{p,q} with every so(p,q)-invariant form: on Lambda^1 +-g; on Lambda^2 the
    Killing-type form (each simple ideal separately when so(p,q) is not simple)."""
    n = p + q
    l1 = {(p, q), (q, p)}
    comp, nonc = p * (p - 1) // 2 + q * (q - 1) // 2, p * q
    if n == 4:
        # so(4,0) = su2+su2 (two 3-dim definite ideals); so(2,2) = sl2+sl2 ((1,2) each); so(1,3): Re(z kappa) = (3,3)
        if (p, q) in ((4, 0), (0, 4)):
            l2 = {(a + b, 6 - a - b) for a in (0, 3) for b in (0, 3)}
        elif (p, q) == (2, 2):
            l2 = {(a + b, 6 - a - b) for a in (1, 2) for b in (1, 2)}
        else:
            l2 = {(3, 3)}
    else:
        l2 = {(comp, nonc), (nonc, comp)}
    return {(a[0] + b[0], a[1] + b[1]) for a in l1 for b in l2}


rows = []
for n in range(2, 9):
    for p in range(n, -1, -1):
        q = n - p
        if p < q:
            continue                                 # (p,q) ~ (q,p) up to the overall sign of the base metric
        for sign in (+1, -1):
            s = sym2_sig(p, q, sign)
            rows.append(('Sym^2', n, (p, q), 'sign(1+n lam)=%+d' % sign, {s}))
        rows.append(('L1+L2', n, (p, q), 'all forms', l1l2_sigs(p, q)))
    for p in range(n + 1, -1, -1):
        q = n + 1 - p
        if p < q:
            continue
        rows.append(('so(%d,%d)' % (q, p) if q else 'so(%d)' % p, n, None, '-Killing', {killing_minus_sig(p, q)}))
hitrows = [r for r in rows if r[4] & HIT and (r[4] and next(iter(r[4]))[0] + next(iter(r[4]))[1] == 10)]
tot = len(rows)
for r in rows:
    N = sum(next(iter(r[4])))
    if N == 10:
        print('    %-8s n=%d base %-7s %-18s N = %d signatures %-40s %s'
              % (r[0], r[1], r[2], r[3], N, sorted(r[4], reverse=True), 'HIT ' + str(sorted(r[4] & HIT, reverse=True))
                 if r[4] & HIT else 'miss'))
print('  over 2 <= n <= 8: %d (construction, base, class) rows; N = 10 occurs only at n = 4; rows with a hit: %d'
      % (tot, len(hitrows)))

# ------------------------------------------------------------------------------------------------- E3, E4
print()
print('E3: random signature of a 10-dim space: P(HIT) = 4/11 = %.2f; among indefinite signatures 2/9 = %.2f'
      % (4 / 11, 2 / 9))
print('E4: 10-dim semisimple real Lie algebras.  Simple real algebras have dimension 3, 6 (sl(2,C)), 8 or 10, and')
print('    3a + 6b + 8c = 10 has no solution, so every 10-dim semisimple real Lie algebra is simple of type B2 = C2:')
for nm, (p, q) in (('so(5) = sp(2)', (5, 0)), ('so(1,4) = sp(1,1)', (4, 1)), ('so(2,3) = sp(4,R)', (3, 2))):
    s = killing_minus_sig(p, q)
    print('    %-20s -Killing signature %s  %s' % (nm, s, 'HIT' if s in HIT else 'miss'))
print('    All three real forms hit: for a 10-dim semisimple Lie algebra the one fact holds automatically.')
sols = [(a, b, c) for a in range(4) for b in range(2) for c in range(2) if 3 * a + 6 * b + 8 * c == 10]
assert sols == []
print()
print('Reading: per natural object, P(one fact) is set by P(N = 10) (a few per cent in E1) times roughly one half')
print('(conditional on N = 10, E1 and E2); for Lie algebras it is certain once N = 10.  With several natural 10-dim')
print('objects on a 4D base (Sym^2, Lambda^1+Lambda^2, Weyl), the chance that at least one shows the fact is of order one.')
