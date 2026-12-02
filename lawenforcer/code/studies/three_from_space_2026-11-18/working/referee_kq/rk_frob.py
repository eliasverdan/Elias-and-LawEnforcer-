# rk_frob.py -- referee KQ, 20 Nov 2026.  Run: py -3.11 rk_frob.py > rk_frob_output.txt 2> rk_frob_err.txt
# Independent recomputation of REPORT_KINDEX by Frobenius reciprocity in the SU(4) picture (rk_lib.py).
#
# MY PREDICTIONS (written before the first run of this script):
#  R1 sanity: S- = T (x) C as H0-modules; S+ = Sym^2_0 gamma + Lambda^2_+ gamma-perp + Lambda^2_- gamma-perp
#     (four H0-irreducibles of dims 1,1,3,3).  All basic bundles sigma-invariant (bundles on X).
#  R2 numbers: Euler 6/3, signature +2/+1 (complex orientation), A-hat 0/0, D x T -2/-1, D x S+ 4/2,
#     D x S- -2/-1, all with trivial K-character; Dolbeault O(0) -> 1, O(1) -> 6, O(-4) -> 1, T^{1,0} -> 15.
#  R3 every row of the KINDEX table (part B) reproduces as a K-character, both columns.
#  R4 multiplets: for each lambda with l1 <= 4, exactly six H0-irreducibles in the box have non-zero
#     multiplicity, each +-1, signs four + and two -; sigma pairs them with equal signs; X signs (+,+,-).
#  R5 every irreducible H0-twist in the small box has index 0 or +-(one irreducible); sigma-self-conjugate
#     ones have index 0.
#  R6 KINDEX scan 2 reproduces: 219 twists, 29 with some multiplicity +-3, none pure.
#  R7 counterexamples to the KINDEX headline: D x (S+ + Sym^2 gamma) and D x (S+ + Lambda^2 T) give exactly
#     +3.1 on X; times 4| they give exactly 3.4; D x (S+ (x) 4| + S- (x) 4bar|) gives 2.4 - 1.4bar on X.
import itertools, sys, time
from rk_lib import *

t0 = time.time()
def P(*a):
    print(*a); sys.stdout.flush()

def hstr(hw):
    return 'U' + str(tuple(hw))

P('=' * 110)
P('R1. H0-content of the basic bundles (W4 highest weights; dims)')
for nm, ch in [('S+', SP), ('S-', SM), ('gamma', GAMMA), ('gamma-perp', PERP), ('T(x)C', TANG),
               ('4|', FOUR), ('4bar|', FOURB), ('6|', SIX), ('Sym2 gamma', sym2(GAMMA)), ('L2 perp', ext2(PERP))]:
    d = h0_decomp(ch)
    P('  %-11s dim %3d = %s   sigma-invariant: %s' % (nm, cdim(ch), ' + '.join('%d x %s[%d]' % (m, hstr(k), h0_dim(k))
      for k, m in sorted(d.items(), reverse=True)), is_sigma_inv(ch)))
P('  S- == T(x)C as characters:', SM == TANG)
P('  S+ == Sym^2_0 gamma + Lambda^2 gamma-perp:', SP == cadd(cadd(sym2(GAMMA), ONE, -1), ext2(PERP)))

P('=' * 110)
P('R2/R3. TABLE  (index on Q4 | index on X = half, for sigma-invariant twists)   lam range l1 <= 7')
L = 7
rows = [
    ('Dirac, untwisted', ONE), ('signature D x S', SS), ('de Rham D x (S+ - S-)', SD), ('D x S+', SP), ('D x S-', SM),
    ('D x T', TANG), ('D x gamma', GAMMA), ('D x gamma-perp', PERP), ('D x Sym2 gamma', sym2(GAMMA)),
    ('D x L2 gamma-perp', ext2(PERP)), ('D x Sym2 gamma-perp', sym2(PERP)), ('D x L2 T', ext2(TANG)),
    ('D x Sym2 T', sym2(TANG)), ('signature x T', cmul(SS, TANG)), ('signature x gamma', cmul(SS, GAMMA)),
    ('signature x gamma-perp', cmul(SS, PERP)), ('de Rham x gamma', cmul(SD, GAMMA)), ('de Rham x gamma-perp', cmul(SD, PERP)),
    ('de Rham x T', cmul(SD, TANG)), ('D x S x S (ungraded forms)', cmul(SS, SS)),
]
for nm, W in [('4', FOUR), ('4bar', FOURB), ('6', SIX), ('15', FIFTEEN)]:
    rows += [('D x %s|' % nm, W), ('signature x %s|' % nm, cmul(SS, W)), ('de Rham x %s|' % nm, cmul(SD, W)),
             ('D x T x %s|' % nm, cmul(TANG, W))]
res = {}
for nm, E in rows:
    iq = index_Q4(E, L)
    ix = halve(iq) if is_sigma_inv(E) else None
    res[nm] = (iq, ix)
    P('  %-28s | Q4: %-40s %5d | X: %-40s %5s' % (nm, istr(iq), idim(iq), istr(ix) if ix is not None else '(not on X)',
                                              idim(ix) if ix is not None else ''))
P('  Dolbeault on Q4 = D x (E (x) K^{-1/2}),  K^{-1/2} = O(2) = e^{rho_m}; O(1) = det B:')
for k in range(-6, 4):
    E = {tuple(k * x + y for x, y in zip(wt(0, 0, 1, 1), RHO_M)): 1}
    iq = index_Q4(E, L)
    P('    O(%2d) -> %-30s %5d' % (k, istr(iq), idim(iq)))
T10 = {b: 1 for b in BETA}
iq = index_Q4(cmul(T10, {RHO_M: 1}), L); P('    T^{1,0} -> %s' % istr(iq))
chiy = []
for p in range(5):
    Om = defaultdict(int)
    for I in itertools.combinations(range(4), p):
        Om[tuple(-sum(BETA[i][k] for i in I) for k in range(4))] += 1
    iq = index_Q4(cmul(dict(Om), {RHO_M: 1}), L); chiy.append(idim(iq))
    P('    Omega^%d -> %s' % (p, istr(iq)))
P('    chi_y coefficients', chiy, ' sum (signature) =', sum(chiy), ' alternating (Euler) =', sum((-1) ** p * c for p, c in enumerate(chiy)))

P('  KINDEX values (their part B, X column) for comparison, typed from kindex_main_output.txt:')
kin = {'Dirac, untwisted': {}, 'signature D x S': {(0, 0, 0): 1}, 'de Rham D x (S+ - S-)': {(0, 0, 0): 3},
       'D x S+': {(0, 0, 0): 2}, 'D x S-': {(0, 0, 0): -1}, 'D x T': {(0, 0, 0): -1}, 'D x gamma': {}, 'D x gamma-perp': {},
       'D x Sym2 gamma': {(0, 0, 0): 1}, 'D x L2 gamma-perp': {(0, 0, 0): 1}, 'D x Sym2 gamma-perp': {},
       'D x L2 T': {(0, 0, 0): 1}, 'D x Sym2 T': {(0, 0, 0): 2, (2, 1, 1): -1}, 'signature x T': {},
       'signature x gamma': {(1, 1, 0): 1}, 'signature x gamma-perp': {}, 'de Rham x gamma': {(1, 1, 0): 1},
       'de Rham x gamma-perp': {(1, 1, 0): 2}, 'de Rham x T': {(0, 0, 0): -6, (2, 1, 1): 2},
       'D x S x S (ungraded forms)': {(0, 0, 0): -2, (2, 1, 1): 2, (2, 2, 0): 1}}
for nm, W in [('4', (1, 0, 0)), ('4bar', (1, 1, 1)), ('6', (1, 1, 0)), ('15', (2, 1, 1))]:
    kin['D x %s|' % nm] = {}; kin['signature x %s|' % nm] = {W: 1}; kin['de Rham x %s|' % nm] = {W: 3}
    kin['D x T x %s|' % nm] = {W: -1}
bad = [nm for nm in kin if res[nm][1] != kin[nm]]
P('  rows compared:', len(kin), '  mismatches (4 and 4bar may be swapped by convention):', bad)

P('=' * 110)
P('R4. MULTIPLETS: for each lambda (l1 <= 4), all H0-irreducibles U_mu in the box with non-zero multiplicity')
BOX = [(a, b, c) for a in range(0, 11) for b in range(0, 11) for c in range(-10, 11)]
def mu_of(a, b, c):
    return h0_hw((c + a, c), (b, 0))
dSD = {}
for (a, b, c) in BOX:
    mu = mu_of(a, b, c)
    dSD[mu] = h0_decomp(cmul(h0_char(mu), SD))
allok = True
nbound = 0
for lam in partitions(4):
    br = branch(lam)
    hits = []
    for mu, d in dSD.items():
        m = pair(br, d)
        if m:
            hits.append((mu, m))
    signs = [m for _, m in hits]
    ok6 = len(hits) == 6 and all(abs(m) == 1 for m in signs) and sum(signs) == 2
    sg = dict(hits); pairs = []; seen = set(); okpair = True
    for mu, m in hits:
        if mu in seen: continue
        mu2 = h0_sigma(mu)
        if mu2 not in sg or mu2 == mu or sg[mu2] != m:
            okpair = False; continue
        seen |= {mu, mu2}; pairs.append((mu, mu2, m))
    xs = sorted([p[2] for p in pairs], reverse=True)
    ok = ok6 and okpair and xs == [1, 1, -1]
    allok = allok and ok
    # distance of the hits from the box boundary (in actual units)
    for mu, _ in hits:
        pass
    P('  %-12s: %d hits, signs %s, sigma-pairs %d, X signs %s, ranks %s  %s' % (
        lname(lam), len(hits), ''.join('+' if s > 0 else '-' for s in sorted(signs, reverse=True)), len(pairs), xs,
        [2 * h0_dim(p[0]) for p in pairs], 'OK' if ok else 'FAIL'))
P('  all multiplets: six members +-1, Q4 signs ++++--, sigma-pairs with equal signs, X signs (+,+,-):', allok)

P('=' * 110)
P('R5. every irreducible H0-twist in the small box (a,b <= 4, |c| <= 4): index on Q4 over lam with l1 <= 8')
L8 = 8
small = [(a, b, c) for a in range(5) for b in range(5) for c in range(-4, 5)]
cnt = {'zero': 0, 'single': 0, 'other': 0}; sc_nonzero = 0; others = []
for (a, b, c) in small:
    mu = mu_of(a, b, c)
    d = dSD[mu]
    ind = {}
    for lam in partitions(L8):
        m = pair(branch(lam), d)
        if m: ind[lam] = m
    if not ind: cnt['zero'] += 1
    elif len(ind) == 1 and abs(list(ind.values())[0]) == 1: cnt['single'] += 1
    else: cnt['other'] += 1; others.append((mu, ind))
    if h0_sigma(mu) == mu and ind: sc_nonzero += 1
P('  twists:', len(small), cnt, '  sigma-self-conjugate with non-zero index:', sc_nonzero)
for mu, ind in others[:10]:
    P('   OTHER:', mu, istr(ind))

P('=' * 110)
P('R6. KINDEX scan 2 reproduced: products of up to three basic bundles (dim <= 3000), index on X, lam l1 <= 7')
basics = [('gam', GAMMA), ('perp', PERP), ('S+', SP), ('S-', SM), ('Sym2gam', sym2(GAMMA)), ('L2perp', ext2(PERP)),
          ('Sym2perp', sym2(PERP)), ('4|', FOUR), ('4b|', FOURB)]
ntw = 0; hits = []; pure = []
for r in (1, 2, 3):
    for comb in itertools.combinations_with_replacement(range(len(basics)), r):
        ch = cprod([basics[i][1] for i in comb])
        if cdim(ch) > 3000: continue
        ntw += 1
        ix = halve(index_Q4(ch, 7))
        if any(abs(v) == 3 for v in ix.values()):
            hits.append((' x '.join(basics[i][0] for i in comb), ix))
            if len(ix) == 1: pure.append(hits[-1])
P('  twists scanned:', ntw, '  with some multiplicity +-3:', len(hits), '  pure +-3.V:', len(pure))
for nm, ix in hits[:6]:
    P('   %-28s -> %s' % (nm, istr(ix)))

P('=' * 110)
P('R7. reducible ungraded twists with a repeated irreducible summand; and the conjugate-module twist')
S2g = sym2(GAMMA)
for nm, E in [('S+ + Sym2 gamma', cadd(SP, S2g)), ('S+ + L2 T', cadd(SP, ext2(TANG))),
              ('S+ + L2 gamma-perp', cadd(SP, ext2(PERP))), ('Sym2 gamma x 3 (three copies)', cscale(S2g, 3)),
              ('(S+ + Sym2 gamma) x 4|', cmul(cadd(SP, S2g), FOUR)), ('(S+ + Sym2 gamma) x 4bar|', cmul(cadd(SP, S2g), FOURB)),
              ('S+ x 4| + S- x 4bar|', cadd(cmul(SP, FOUR), cmul(SM, FOURB))),
              ('S+ x 4bar| + S- x 4|', cadd(cmul(SP, FOURB), cmul(SM, FOUR))),
              ('Lambda^even T = S+S+ + S-S- (ungraded)', cadd(cmul(SP, SP), cmul(SM, SM))),
              ('Lambda^odd T = S+S- + S-S+ (ungraded)', cadd(cmul(SP, SM), cmul(SM, SP)))]:
    iq = index_Q4(E, 7)
    P('  D x %-36s  X: %-44s (sigma-inv %s)' % (nm, istr(halve(iq)) if is_sigma_inv(E) else '-', is_sigma_inv(E)))
P('  irreducible content of S+ + Sym2 gamma:', {k: m for k, m in sorted(h0_decomp(cadd(SP, S2g)).items(), reverse=True)})
P('elapsed %.1f s' % (time.time() - t0))
