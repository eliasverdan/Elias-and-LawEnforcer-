"""Does Workstream 1's choice of direction depend on the reading? (6 Nov 2026, after the W1 referee read; a check, not
a test, so no protocol.) The crux paper finds that on the orbit of rank one the loops' tilt of eta_eff has opposite
signs in the mass-independent reading and under a positive momentum cutoff, because the cutoff's Lambda^2 gauge term,
proportional to tr M_V^2, is larger at D5 than at E (Remark sign:loops).

Under a momentum cutoff the one-loop Lambda^2 terms are proportional to tr M_V^2 (vectors), tr V'' (scalars) and
tr(M_F M_F^dag) (fermions). Each is a quadratic form in the fields invariant under the gauge group, so on an irreducible
multiplet it is a multiple of the norm (Schur's lemma): it cannot tell directions inside the decuplet apart. THEOREM.
The log-level terms are the same in both readings to leading log: (3/64 pi^2) tr M^4 ln(M^2/Lambda_b^2) equals the
running's -(3/2)(1/16 pi^2) tr M^4 ln(Lambda_b/M).

Checked here numerically for the vector term: at unit norm tr M_V^2 is the same for every direction in the decuplet
(10,1,3), and for every direction in the sextet (6,1,1), at several couplings. E is 3/4 decuplet and 1/4 sextet, so it
takes the weighted value; the paper's reading dependence enters through the sextet. The fermion term is f^2 |H|^2 on all
of Sym^2(C^8)."""
import sys
import numpy as np
from pscore import P10, P6, trM2_trM4, e8
sys.stdout.reconfigure(encoding='utf-8')
rng = np.random.default_rng(7)

def unit(H):
    return H / np.linalg.norm(H)

def random_sym():
    A = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    return A + A.T

z = (e8(0, 0) + e8(1, 1)) / np.sqrt(2)
E = unit(np.outer(z, z))
named = {'D5': unit(np.outer(e8(3, 0), e8(3, 0))), 'S8': unit(np.eye(8, dtype=complex)), 'E': E}
for g4, gR in ((1.0, 1.0), (0.568090, 0.540755), (1.0, 2.0), (0.3, 1.1)):
    dec = np.array([trM2_trM4(unit(P10(random_sym())), g4, gR)[0] for _ in range(20)])
    sex = np.array([trM2_trM4(unit(P6(random_sym())), g4, gR)[0] for _ in range(20)])
    nm = {k: trM2_trM4(v, g4, gR)[0] for k, v in named.items()}
    w10, w6 = np.linalg.norm(P10(E))**2, np.linalg.norm(P6(E))**2
    print(f'g4 = {g4}, gR = {gR}: decuplet tr M_V^2 = {dec.mean():.12f} (spread {np.ptp(dec):.1e} over 20 random directions); '
          f'sextet {sex.mean():.12f} (spread {np.ptp(sex):.1e}); D5 {nm["D5"]:.6f}, S8 {nm["S8"]:.6f}, E {nm["E"]:.6f} '
          f'= {w10:.2f} x decuplet + {w6:.2f} x sextet = {w10 * dec.mean() + w6 * sex.mean():.6f}')
