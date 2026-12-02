# kindex_main.py -- K-equivariant indices of homogeneous operators on Gr_2(V_+) and its oriented double cover.
# 19 Nov 2026, sub-agent.  Run: py -3.11 kindex_main.py > kindex_main_output.txt     (needs kindex_lib.py beside it)
#
# ======================================================================================================================
# PRE-REGISTRATION (written before the first run of this script; the library had only been smoke-tested on the Euler
# number 6, the signature 2 and one twisted example of the double cover Q4)
# ----------------------------------------------------------------------------------------------------------------------
# Space: X = Gr_2(R^6) = SO(6)/S(O(2)xO(4)), Euler number 3, with double cover Q4 = SO(6)/(SO(2)xSO(4)) (Euler 6).
# Group: K = Spin(6) x Spin(4), acting through SO(6).  Operators: Dirac, signature, de Rham on both; Dolbeault on Q4 only.
# My expectation (sub-agent), item by item:
#   P1. For an IRREDUCIBLE homogeneous twist the Dirac index is 0 or +-(one irreducible K-module), on Q4 and on X.
#       Multiplicity three never occurs for an irreducible twist.
#   P2. For each irreducible SU(4)-module V there are exactly three irreducible twists on X with index +-V, and the
#       signs are (+,+,-) up to the overall orientation: the Euler count 3 = 2 + 1 and the signature count 1 = 2 - 1.
#   P3. Twisting by a bundle induced from a K-module W (the 16, V) multiplies the index by W:  Dirac -> 0,
#       signature -> 1.W, de Rham -> 3.W, Dirac x T -> -+1.W.  So "3 x 16" appears ONLY for the de Rham (Euler) grading.
#   P4. Twisting the Dirac operator by the pieces of the 16 restricted to the stabiliser gives 0 for every piece.
#   P5. In large reducible twists (tensor products of tautological bundles) a multiplicity 3 will occur by accident
#       for some module, never as the whole index of a natural irreducible or K-induced twist.
#   P6. Verdict expected: NOT-THREE in the sense asked (no index with net chirality three on a K-trivial multiplicity
#       space other than the Euler-graded count, which is the plain count 3 already in the record).
#   Drafter's expectation, for the record: net one copy, not three.
# ======================================================================================================================
import itertools, sys
from kindex_lib import *

def P(*a): print(*a); sys.stdout.flush()
def is_hhat(chi): return {w_g(k): v for k, v in chi.items()} == chi
def row(label, chi, check=True, frob=True):
    indQ = dirac_index_Q(chi)
    err = check_fixed_point(chi, indQ) if check else float('nan')
    fr = ''
    if frob and all(max(abs(x) for x in l) <= 8 for l in indQ) and pdim(chi) <= 300:
        ok = all(frobenius_mult(l, chi) == c for l, c in indQ.items())
        # also test a few modules that should be absent
        for l in [(0, 0, 0), (2, 0, 0), (1, 1, 1), (1, 1, -1), (2, 2, 0), (4, 0, 0)]:
            if l not in indQ: ok = ok and frobenius_mult(l, chi) == 0
        fr = 'frob ok' if ok else 'FROB FAIL'
    if is_hhat(chi):
        indX = halve(indQ); sx = '%-34s %5d' % (istr(indX), idim(indX))
    else:
        indX = None; sx = '%-34s %5s' % ('(not a bundle on X)', '')
    P('%-30s | %-38s %5d | %s | fp err %.1e %s' % (label, istr(indQ), idim(indQ), sx, err, fr))
    return indQ, indX

P('=' * 150)
P('A. SANITY: H0-content of the basic bundles')
for nm, chi in [('S+', SP), ('S-', SM), ('gamma', GAMMA), ('gamma-perp', PERP), ('T (x) C', TM), ('4 |H0', FOUR),
                ('4bar |H0', FOURB), ('6 |H0', SIX)]:
    d = decomp_H(chi)
    P('  %-10s dim %2d  = ' % (nm, pdim(chi)) + ' + '.join('%d x U%s' % (c, wstr(mu)) for mu, c in sorted(d.items(), reverse=True)),
      '   H^-stable' if is_hhat(chi) else '   NOT H^-stable')

P('=' * 150)
P('B. TABLE: Dirac operator twisted by E.   index on Q4 (K-character, number) | index on X = Gr_2(R^6) (K-character, number)')
P('   notation  mult.dim[A3 Dynkin label];  1[0,0,0] trivial, 4[1,0,0]/4[0,0,1] the two spinors, 6[0,1,0] = V_+, 15[1,0,1] adjoint')
P('-' * 150)
tab = {}
tab['dirac'] = row('Dirac, untwisted (A-hat)', ONE)
tab['sig'] = row('x S = signature', SS)
tab['eul'] = row('x (S+ - S-) = de Rham (Euler)', SD)
tab['sp'] = row('x S+', SP)
tab['sm'] = row('x S-', SM)
tab['T'] = row('x T (Rarita-Schwinger type)', TM)
tab['g'] = row('x gamma', GAMMA)
tab['gp'] = row('x gamma-perp', PERP)
row('x Sym^2 gamma', sym_power(GAMMA, 2))
row('x Lambda^2 gamma-perp', ext_power(PERP, 2))
row('x Sym^2 gamma-perp', sym_power(PERP, 2))
row('x Lambda^2 T', ext_power(TM, 2), frob=False)
row('x Sym^2 T', sym_power(TM, 2), frob=False)
row('x S (x) T', pmul(SS, TM), frob=False)
row('x S (x) gamma', pmul(SS, GAMMA))
row('x S (x) gamma-perp', pmul(SS, PERP))
row('x S (x) S   (forms, ungraded)', pmul(SS, SS), frob=False)
row('x (S+-S-) (x) T', pmul(SD, TM), frob=False)
P('-' * 150)
P('   twists induced from K-modules W (restricted to the stabiliser): expectation index = W (x) index(untwisted)')
for nm, W in [('4', FOUR), ('4bar', FOURB), ('6 = V_+', SIX), ('15', char_G((2, 2, 0)))]:
    row('Dirac x %s|' % nm, W)
    row('signature x %s|' % nm, pmul(SS, W))
    row('de Rham x %s|' % nm, pmul(SD, W))
    row('Dirac x T x %s|' % nm, pmul(TM, W), frob=False)
P('-' * 150)
P('   the H0-irreducible pieces of the spinors 4, 4bar (the SU(4) part of the 16 = (4,2,1) + (4bar,1,2)) and of 6')
for nm, W in [('4', FOUR), ('4bar', FOURB), ('6', SIX)]:
    for mu, c in sorted(decomp_H(W).items(), reverse=True):
        chi = char_H(mu)
        row('Dirac x U%s of %s' % (wstr(mu), nm), chi)
        row('signature x U%s of %s' % (wstr(mu), nm), pmul(SS, chi))
        row('de Rham x U%s of %s' % (wstr(mu), nm), pmul(SD, chi))
    P('   and the pieces of S (x) %s| one by one (H0-irreducibles; index on Q4):' % nm)
    for mu, c in sorted(decomp_H(pmul(SS, W)).items(), reverse=True):
        r = bott(mu)
        P('      %d x U%-14s -> %s' % (c, wstr(mu), '0' if r is None else ('%+d.' % r[1]) + name(r[0])))

P('=' * 150)
P('C. DOLBEAULT on Q4 (complex quadric; X is not complex).  sum_q (-1)^q H^q(Q4, E) as a K-character')
KHALF_INV = {(4, 0, 0): 1}        # K^{-1/2} = O(2): weight 2 e1  (doubled (4,0,0))
def dolb(chi): return dirac_index_Q(pmul(chi, KHALF_INV))
for k in range(-6, 4):
    ind = dolb({(2 * k, 0, 0): 1}); P('  O(%2d)   %-30s %6d' % (k, istr(ind), idim(ind)))
T10c = {k: v for k, v in T10.items()}
ind = dolb(T10c); P('  T^{1,0}  %-30s %6d   (holomorphic vector fields = so(6) expected)' % (istr(ind), idim(ind)))
chiy = []
for p in range(5):
    Om = pconj(ext_power(T10c, p)); ind = dolb(Om); chiy.append(idim(ind))
    P('  Omega^%d  %-30s %6d' % (p, istr(ind), idim(ind)))
P('  chi_y coefficients', chiy, '  chi_1 (signature) =', sum(chiy), '  chi_-1 (Euler) =', sum((-1) ** p * c for p, c in enumerate(chiy)))
for nm, mu in [('spinor bundle (2,1)_{+1/2}', (1, 1, 1)), ('spinor bundle (1,2)_{+1/2}', (1, 1, -1)),
               ('spinor bundle (2,1)_{-1/2}', (-1, 1, 1)), ('spinor bundle (1,2)_{-1/2}', (-1, 1, -1))]:
    ind = dolb(char_H(mu)); P('  %-28s %-24s %6d' % (nm, istr(ind), idim(ind)))

P('=' * 150)
P('D. CROSS-CHECK of the numbers against the classical genera')
exp = [('Euler Q4', idim(tab['eul'][0]), 6), ('Euler X', idim(tab['eul'][1]), 3), ('signature Q4', idim(tab['sig'][0]), 2),
       ('signature X', idim(tab['sig'][1]), 1), ('A-hat Q4', idim(tab['dirac'][0]), 0), ('A-hat X', idim(tab['dirac'][1]), 0),
       ('Todd Q4', idim(dolb(ONE)), 1), ('index(D x T) X  [referee: 24 A-hat - sign = -+1]', idim(tab['T'][1]), -1)]
for nm, got, want in exp: P('  %-52s computed %3d   expected %3d   %s' % (nm, got, want, 'OK' if got == want else 'MISMATCH'))
P('  K-character of Euler, signature, Todd: trivial character only ->',
  all(set(x) <= {(0, 0, 0)} for x in [tab['eul'][0], tab['sig'][0], dolb(ONE)]))

P('=' * 150)
P('E. THE MULTIPLETS (Gross-Kostant-Ramond-Sternberg): for each K-module V_lam the six H0-irreducibles U_mu with')
P('   Dirac index +-V_lam on Q4, and their pairing by the outer element of H^ into three irreducible bundles on X')
def multiplet(lam):
    out = []
    for w in WG:
        v = act(w, add(lam, RHO_G))
        if h_dominant_strict(v): out.append((sub(v, RHO_H), w[2]))
    assert len(out) == 6
    return out
def wg_mu(mu):
    v = w_g(add(mu, RHO_H))            # rho_H is w_g-invariant; bring back to the H-dominant chamber
    for w in WH:
        u = act(w, v)
        if h_dominant_strict(u): return sub(u, RHO_H)
allok = True
for lam in [(0, 0, 0), (1, 1, 1), (1, 1, -1), (2, 0, 0), (2, 2, 0), (4, 0, 0), (2, 2, 2), (3, 1, 1), (4, 2, 0), (3, 3, 1)]:
    ms = multiplet(lam); signs = dict(ms); pairs = []; seen = set()
    for mu, s in ms:
        if mu in seen: continue
        mu2 = wg_mu(mu); assert mu2 in signs and mu2 != mu and signs[mu2] == s
        seen |= {mu, mu2}; pairs.append((mu, mu2, s, pdim(char_H(mu))))
        assert bott(mu) == (lam, s) and bott(mu2) == (lam, s)
    sg = sorted([p[2] for p in pairs], reverse=True)
    allok = allok and sg == [1, 1, -1] and sum(s for _, s in ms) == 2
    P('  %-12s: ' % name(lam) + ';  '.join('%+d [U%s + U%s, rank %d]' % (s, wstr(a), wstr(b), 2 * d) for a, b, s, d in pairs))
P('  every multiplet: Q4 signs (+,+,+,+,-,-), X signs (+,+,-):', allok)

P('=' * 150)
P('F. SCAN 1: every irreducible H0-twist U_mu in a box (|m| <= 6, b2 <= 6): index is 0 or +-(one irreducible)?')
cnt = {0: 0, 1: 0}; selfconj_nonzero = 0; mult = {}
for m2 in range(-12, 13):
    for b2 in range(0, 13):
        for b3 in range(-b2, b2 + 1):
            if (m2 - b2) % 2 or (b2 - b3) % 2: continue
            mu = (m2, b2, b3); r = bott(mu)
            cnt[0 if r is None else 1] += 1
            if r is not None:
                mult.setdefault(r[0], []).append(r[1])
                if wg_mu(mu) == mu: selfconj_nonzero += 1
P('  twists scanned:', cnt[0] + cnt[1], '  index zero:', cnt[0], '  index +-irreducible:', cnt[1],
  '  self-conjugate under H^ with non-zero index:', selfconj_nonzero)
full = [l for l, s in mult.items() if len(s) == 6]
P('  modules reached by all six members inside the box:', len(full), '  all with signs summing to +2:',
  all(sum(s) == 2 for l, s in mult.items() if len(s) == 6))

P('=' * 150)
P('G. SCAN 2: reducible natural twists on X (products of up to three of the tautological / spinor / form bundles).')
P('   Listed: every twist whose index on X contains a module with multiplicity +-3; PURE = the index is exactly +-3.V')
basics = [('gam', GAMMA), ('perp', PERP), ('S+', SP), ('S-', SM), ('Sym2gam', sym_power(GAMMA, 2)),
          ('L2perp', ext_power(PERP, 2)), ('Sym2perp', sym_power(PERP, 2)), ('4|', FOUR), ('4b|', FOURB)]
ntw = 0; hits = []; pure = []
for r in (1, 2, 3):
    for comb in itertools.combinations_with_replacement(range(len(basics)), r):
        chi = pprod([basics[i][1] for i in comb]); nm = ' x '.join(basics[i][0] for i in comb)
        if pdim(chi) > 3000: continue
        indX = halve(dirac_index_Q(chi)); ntw += 1
        three = [l for l, c in indX.items() if abs(c) == 3]
        if three:
            hits.append((nm, indX, three))
            if len(indX) == 1: pure.append((nm, indX))
P('  twists scanned:', ntw, '  with some multiplicity +-3:', len(hits), '  PURE +-3.V:', len(pure))
for nm, indX, three in hits[:40]:
    s = istr(indX)
    P('   %-26s -> %s' % (nm, s if len(s) < 110 else s[:107] + '...'))
if len(hits) > 40: P('   ... (%d more)' % (len(hits) - 40))
for nm, indX in pure: P('   PURE: %-26s -> %s' % (nm, istr(indX)))
P('=' * 150)
P('done')
