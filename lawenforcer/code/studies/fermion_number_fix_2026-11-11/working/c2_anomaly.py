# C2/C3: anomaly conditions for Z_n inside U(1)_X (X = fermion number) with N_gen families of
# (4,2,1)_{X=+1} + (4bar,1,2)_{X=-1}, and for the surviving Z_3 below m_R on Standard Model fields.
# Conditions used (sources in REPORT.txt):
#  (a) pure Z_n on spin manifolds, n odd: Garcia-Etxebarria--Montero (GEM) eq. (4.7a), (4.7b):
#        sum (s^3 - (n^2+3)/4 s) = 0 mod 6n ,  sum s = 0 mod n ;  for n = 3 this is (4.10): sum s = 0 mod 9, s = +-1,0
#  (b) mixed Z_n - G^2, GEM (4.5), (4.28), (4.29) with X_4 = S^4 carrying one G instanton:
#        sum_fermions index * s = 0 mod n ; index = 2 T(R) = 1 per fundamental
#  (c) perturbative coefficients of U(1)_X for comparison.
from fractions import Fraction

def ps_content(N):
    # list of (multiplicity, X, index SU(4), index SU(2)_L, index SU(2)_R) for left-handed Weyl fermions
    return [(8 * N, +1, None), (8 * N, -1, None)], dict(
        su4=N * (2 * (+1) + 2 * (-1)),      # (4,2,1): 2 quartets of X=+1 ; (4bar,1,2): 2 antiquartets of X=-1
        su2L=N * 4 * (+1),                  # 4 doublets of X=+1
        su2R=N * 4 * (-1),                  # 4 doublets of X=-1
        grav=N * (8 - 8), cubic=N * (8 - 8))

print('PERTURBATIVE U(1)_X coefficients per family (index 1 per fundamental):')
_, c = ps_content(1)
print('  SU(4)^2 X = %d, SU(2)_L^2 X = %d, SU(2)_R^2 X = %d, grav^2 X = %d, X^3 = %d' %
      (c['su4'], c['su2L'], c['su2R'], c['grav'], c['cubic']))
print()

def pure_odd(n, charges):
    # GEM (4.7a,b); charges = list of (multiplicity, s)
    a = sum(m * (Fraction(s ** 3) - Fraction(n * n + 3, 4) * s) for m, s in charges)
    b = sum(m * s for m, s in charges)
    return (a % (6 * n) == 0), (b % n == 0), a, b

print('Z_n inside U(1)_X, Pati-Salam phase. Columns: n, N_gen, pure (4.7a), pure (4.7b), mixed SU(4), SU(2)_L, SU(2)_R,')
print('all, forbids X=4 and X=8 (i.e. the 38 quartics), element of the SU(4) centre (n divides 4)')
table = {}
for n in range(2, 25):
    for N in range(1, 7):
        ch, c = ps_content(N)
        charges = [(m, s) for m, s, _ in ch]
        if n % 2:
            p1, p2, a, b = pure_odd(n, charges)
        else:
            p1 = p2 = True   # vector-like under Z_n alone (8N of +1, 8N of -1): argued, not from a formula
        mix = [c['su4'] % n == 0, c['su2L'] % n == 0, c['su2R'] % n == 0]
        ok = p1 and p2 and all(mix)
        forb = (4 % n != 0) and (8 % n != 0)
        table[(n, N)] = (ok, forb)
        if n <= 13 or ok:
            print('  n=%2d N=%d  %s %s  %s %s %s  free=%s  forbids38=%s  in_centre=%s' %
                  (n, N, 'Y' if p1 else 'n', 'Y' if p2 else 'n', *['Y' if x else 'n' for x in mix],
                   'YES' if ok else 'no ', 'YES' if forb else 'no ', 'yes' if 4 % n == 0 else 'no'))
print()
print('For each N_gen: all n (2..24) that are anomaly-free AND forbid the 38 quartics:')
for N in range(1, 7):
    print('  N_gen = %d : %s' % (N, [n for n in range(2, 25) if table[(n, N)] == (True, True)]))
print('  (n | 4 N_gen always; the new part modulo the SU(4) centre Z_4 is Z_{4N}/Z_4 = Z_N)')
print()
print('Z_3: anomaly-free for N_gen =', [N for N in range(1, 13) if (4 * N) % 3 == 0], '(of 1..12)')
print()

# ---- below m_R: the unbroken element g' = exp(2 pi i X/3) * exp(2 pi i (B-L)/3) = exp(2 pi i 4B/3),
# times a hypercharge element exp(-2 pi i (4/9) 6Y) to make it act by cube roots of unity.
print('BELOW m_R: surviving element exp(2 pi i [4B/3 - (4/9) 6Y]) on Standard Model Weyl fermions (left-handed)')
SM = [  # name, colour mult, weak mult, B, 6Y
    ('Q', 3, 2, Fraction(1, 3), 1), ('u^c', 3, 1, Fraction(-1, 3), -4), ('d^c', 3, 1, Fraction(-1, 3), 2),
    ('L', 1, 2, Fraction(0), -3), ('e^c', 1, 1, Fraction(0), 6), ('nu^c', 1, 1, Fraction(0), 0)]
tot = 0; tot_no_nu = 0; mixL = 0; mix3 = 0
for nm, nc, nw, B, y6 in SM:
    ph = Fraction(4, 3) * B - Fraction(4, 9) * y6
    s3 = ph * 3
    assert s3.denominator == 1, (nm, ph)
    s = int(s3) % 3
    s = s - 3 if s == 2 else s
    print('   %-5s phase/(2 pi) = %-6s -> Z_3 charge %+d   (GEM table 1 triality: minus this)' % (nm, ph, s))
    tot += nc * nw * s
    if nm != 'nu^c': tot_no_nu += nc * nw * s
    if nw == 2: mixL += nc * s
    if nc == 3: mix3 += nw * s
print('   per generation: sum s = %+d (with nu^c), %+d (without); GEM (4.10) needs sum = 0 mod 9' % (tot, tot_no_nu))
print('   mixed SU(2)_L: sum over doublets = %+d per generation (need 0 mod 3); mixed SU(3): %+d' % (mixL, mix3))
for N in range(1, 7):
    print('   N_gen = %d : pure %s, SU(2)_L %s, SU(3) %s' % (N, 'ok' if (N * tot) % 9 == 0 else 'ANOMALOUS',
          'ok' if (N * mixL) % 3 == 0 else 'ANOMALOUS', 'ok' if (N * mix3) % 3 == 0 else 'ANOMALOUS'))
print()
# ---- selection rules
print('SELECTION RULES. Any PS-invariant operator has X = 0 mod 4 (X = quadrality mod 4 on every field).')
print('With Z_3: X = 0 mod 12. B - L is gauged, so Delta(B-L) = 0 before the vacuum, and 4B = X + (B-L).')
print('After D5 (vev with X = +2, B-L = -2): only 4B survives; allowed Delta B obey 4 Delta B = 0 mod 3 (and mod 4 from')
print('the centre, automatic for integer B):')
for dB in range(0, 7):
    print('   Delta B = %d : %s' % (dB, 'allowed' if (4 * dB) % 3 == 0 else 'FORBIDDEN'))
print('Delta L is unconstrained by the surviving Z_3 (Delta L = 2 Majorana masses and leptogenesis allowed);')
print('electroweak instanton: Delta B = Delta L = N_gen = 3, X = 12: allowed.')
