"""Can group theory fix the su(8)-adjoint exchange data in D5's window? (29 Oct 2026)

Two numbers must come out right (record: vacuum_bit_loop ITER_04 l.409-440; vacuum_e2e_2026-10 NOTE):
  kappa = c/b, the exchange strength over the spectral single trace: tree window 1 < kappa < 8/7; the full one-loop
          band where D5 is the global minimum is about [1.01, 1.063] (NLL, one family, R);
  eta_eff = c1 + c3/2 - (3/2) c13 > 0, the imbalance between the couplings of the (15,1,1), (1,1,3) and (15,1,3)
          pieces of the su(8) adjoint (D5 iff the currents couple more strongly than the (15,1,3)).
This script (i) counts how densely simple rationals fill the kappa band (the look-elsewhere control), and
(ii) evaluates eta_eff for natural group-theoretic coupling assignments.
"""
from fractions import Fraction as Fr

print('(i) simple rationals p/q (q <= Q) inside the NLL band [1.01, 1.063] and the tree window (1, 8/7):')
for Q in (10, 20, 40, 64):
    band = sorted({Fr(p, q) for q in range(1, Q + 1) for p in range(q, 2 * q) if 1.01 <= p / q <= 1.063})
    tree = sorted({Fr(p, q) for q in range(1, Q + 1) for p in range(q, 2 * q) if 1 < p / q < 8 / 7})
    print('  q <= %2d: %3d in the band, %3d in the tree window; e.g. %s'
          % (Q, len(band), len(tree), ', '.join(str(x) for x in band[:6])))
print('  -> any ratio (n+1)/n with 16 <= n <= 99 lies in the band: a group-theory "hit" there carries no weight')
print('     unless a mechanism computes c and b from the same object.')
print()

# PS data for the three pieces of the su(8) adjoint: (15,1,1), (1,1,3), (15,1,3)
pieces = {'(15,1,1)': dict(dim=15, C4=4, C2=0), '(1,1,3)': dict(dim=3, C4=0, C2=2), '(15,1,3)': dict(dim=45, C4=4, C2=2)}
cas = {k: v['C4'] + v['C2'] for k, v in pieces.items()}          # quadratic Casimir sum (SU(4) adj = 4, SU(2) adj = 2)
assign = {
    'equal (su(8)-symmetric)': {k: Fr(1) for k in pieces},
    'proportional to the Casimir': {k: Fr(cas[k]) for k in pieces},
    'inverse Casimir': {k: Fr(1, cas[k]) for k in pieces},
    'proportional to dimension': {k: Fr(v['dim']) for k, v in pieces.items()},
    'inverse dimension': {k: Fr(1, v['dim']) for k, v in pieces.items()},
    'gauge-like: currents g^2, (15,1,3) zero': {'(15,1,1)': Fr(1), '(1,1,3)': Fr(1), '(15,1,3)': Fr(0)},
}
print('(ii) eta_eff = c1 + c3/2 - (3/2) c13 for natural coupling patterns (normalised to c1 = 1 where possible):')
for name, a in assign.items():
    eta = a['(15,1,1)'] + a['(1,1,3)'] / 2 - Fr(3, 2) * a['(15,1,3)']
    norm = a['(15,1,1)'] if a['(15,1,1)'] else 1
    print('  %-42s eta_eff/c1 = %8s  -> %s' % (name, eta / norm,
          'D5 (if kappa also in band)' if eta > 0 else ('degenerate' if eta == 0 else 'entangled point, not D5')))
print()
print('Reading: the sign of eta_eff flips between "Casimir" and "inverse Casimir" (and between dimension and inverse')
print('dimension), so group theory supplies a sign only once a mechanism says WHICH quantity the couplings follow.')
print('The gauge-like pattern (only the PS currents exchanged) gives eta_eff > 0, but that pattern is the PS gauge bosons')
print('themselves, whose one-loop alignment the record already found has the wrong sign (Peskin-Preskill, X6), and')
print('their tree exchange is not an independent c: it is fixed by g, so kappa would be fixed by g^2 and c4 together.')
