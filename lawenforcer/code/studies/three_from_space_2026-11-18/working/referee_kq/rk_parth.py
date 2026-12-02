# rk_parth.py -- referee KQ, 20 Nov 2026.  Run: py -3.11 rk_parth.py > rk_parth_output.txt 2> rk_parth_err.txt
# Kernels, not only indices.  On the symmetric space Q4 the Dirac operator twisted by an irreducible H0-module
# U_mu (Levi-Civita = canonical connection) satisfies, on the V_lam-isotypic part of the sections,
#     D^2 = |lam + rho_G|^2 - |mu + rho_H|^2          (Parthasarathy's formula; quoted from memory [L]),
# so the kernel is the sum of the isotypic parts with equality, and Frobenius gives their S+ / S- dimensions.
# Used to decide whether the zero modes behind an index are all of one chirality (no mirrors) or not.
# Kernels on X = the deck-invariant part of the kernel on Q4 for the pulled-back bundle (hand: X = Q4/Z2).
#
# MY PREDICTIONS (before the first run):
#  K1 positivity: whenever Hom_H0(V_lam, U_mu (x) S) != 0 (scan l1 <= 8, small box of mu), |lam+rho_G|^2 >=
#     |mu+rho_H|^2.  (A failure would mean my formula or my rho's are wrong.)
#  K2 concentration: for each irreducible twist, the equality set carries Hom on ONE side only, equal to the
#     index found in rk_frob R5 (kernel = index; Kostant / Landweber, from memory).
#  K3 untwisted: no harmonic spinors (min of D^2 = |rho_G|^2 - |rho_H|^2 > 0).
#  K4 zero modes, trivial K-character: D x S+ : 2 (+), 0 (-);  D x S- : 0 (+), 1 (-);  D x S : 2 (+), 1 (-)
#     (one mirror, T1);  D x (S+ + Sym^2 gamma) : 3 (+), 0 (-)  (three of one chirality, ungraded twist);
#     D x (S+ + Lambda^2 T) : 3 (+), 0 (-).  The same with 4| attached: 3 copies of 4, one chirality.
#     D x (S+ (x) 4| + S- (x) 4bar|): 2 x 4 in (+) and 1 x 4bar in (-).
import sys, time
from rk_lib import *

t0 = time.time()
def P(*a):
    print(*a); sys.stdout.flush()

RHO_G = (6, 2, -2, -6)       # W4 coordinates (4 x actual)
RHO_H = (2, -2, 2, -2)
def n2(v): return sum(x * x for x in v)
def add(a, b): return tuple(x + y for x, y in zip(a, b))
def d2(lam, mu):
    return n2(add(W4(tuple(lam) + (0,)), RHO_G)) - n2(add(mu, RHO_H))

LAMS = partitions(8)
def kernel(E_irreps):
    """E given as dict hw -> multiplicity (an H0-module). Returns (#V in kernel on S+ side, on S- side) per lam,
    using D^2 = 0 exactly on the isotypic parts with d2 = 0; also returns the positivity violations."""
    kp, km, viol = {}, {}, []
    for mu, mult in E_irreps.items():
        Up = h0_decomp(cmul(h0_char(mu), SP)); Um = h0_decomp(cmul(h0_char(mu), SM))
        for lam in LAMS:
            b = branch(lam)
            hp, hm = pair(b, Up), pair(b, Um)
            if hp == 0 and hm == 0:
                continue
            dd = d2(lam, mu)
            if dd < 0:
                viol.append((mu, lam, dd))
            if dd == 0:
                if hp: kp[lam] = kp.get(lam, 0) + mult * hp
                if hm: km[lam] = km.get(lam, 0) + mult * hm
    return kp, km, viol

P('K1/K2/K3. scan of irreducible twists U_mu, small box a,b <= 4, |c| <= 4; lam with l1 <= 8')
small = [(a, b, c) for a in range(5) for b in range(5) for c in range(-4, 5)]
nviol = 0; nconc = 0; nnon = 0; nzero = 0; mixed = []
for (a, b, c) in small:
    mu = h0_hw((c + a, c), (b, 0))
    kp, km, viol = kernel({mu: 1})
    nviol += len(viol)
    if not kp and not km:
        nzero += 1
    elif (kp and not km) or (km and not kp):
        tot = list(kp.values()) + list(km.values())
        if len(tot) == 1 and tot[0] == 1:
            nconc += 1
        else:
            mixed.append((mu, kp, km))
    else:
        nnon += 1; mixed.append((mu, kp, km))
P('  twists %d: kernel zero %d; kernel = one irreducible on one side %d; other %d; positivity violations %d'
  % (len(small), nzero, nconc, nnon + len(mixed) - nnon, nviol))
for m in mixed[:10]:
    P('   OTHER', m)
mins = min(d2(lam, (0, 0, 0, 0)) for lam in LAMS if pair(branch(lam), h0_decomp(SS)))
P('  untwisted: min D^2 over lam with Hom(V_lam, S) != 0 = %d (W4 units; |rho_G|^2 - |rho_H|^2 = %d)'
  % (mins, n2(RHO_G) - n2(RHO_H)))

P()
P('K4. zero modes of reducible twists on Q4 (and on X = half, deck-invariant part)')
def show(nm, E):
    dec = h0_decomp(E)
    assert all(m > 0 for m in dec.values()), 'not a genuine bundle'
    kp, km, viol = kernel(dec)
    half = lambda d: {k: v // 2 for k, v in d.items()} if is_sigma_inv(E) else None
    P('  %-34s Q4 (+): %-22s (-): %-22s | X (+): %-20s (-): %-20s viol %d' % (
        nm, istr(kp), istr(km), istr(half(kp)), istr(half(km)), len(viol)))
S2g = sym2(GAMMA)
for nm, E in [('S+', SP), ('S-', SM), ('S = S+ + S-  (forms, Hodge grading)', SS), ('T', TANG),
              ('Sym2 gamma', S2g), ('L2 gamma-perp', ext2(PERP)), ('L2 T', ext2(TANG)),
              ('S+ + Sym2 gamma', cadd(SP, S2g)), ('S+ + L2 T', cadd(SP, ext2(TANG))),
              ('(S+ + Sym2 gamma) x 4|', cmul(cadd(SP, S2g), FOUR)),
              ('S+ x 4| + S- x 4bar|', cadd(cmul(SP, FOUR), cmul(SM, FOURB))),
              ('S x 4|  (forms x 4, Hodge grading)', cmul(SS, FOUR))]:
    show(nm, E)
P()
P('  de Rham (form-parity grading) = Dirac twisted by S with the twist grading: zero modes = harmonic forms;')
P('  kernel on S+-twist side (+) and S--twist side (-) of D x S+ and D x S- combined with the extra sign:')
kp1, km1, _ = kernel(h0_decomp(SP)); kp2, km2, _ = kernel(h0_decomp(SM))
P('    D x S+ : (+) %s (-) %s ;  D x S- : (+) %s (-) %s  -> parity-even zero modes = (+ of S+) + (- of S-) = %s'
  % (istr(kp1), istr(km1), istr(kp2), istr(km2), istr(cadd(kp1, km2))))
P('elapsed %.1f s' % (time.time() - t0))
