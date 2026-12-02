# Scoping TFS part 2, 18 Nov 2026 (side session). Three as a COUNT (an index or an Euler number) of a space fixed by
# the three spatial directions or by the internal structure.
# Run: py -3.11 tfs_index.py > tfs_index_output.txt
from math import factorial, comb
def W(t, n):                                   # order of the Weyl group
    return {'A': factorial(n + 1), 'B': 2 ** n * factorial(n), 'C': 2 ** n * factorial(n),
            'D': 2 ** (n - 1) * factorial(n), 'T': 1}[t]
def chi(G, H, rkG, rkH):                       # Euler number of G/H, H connected: |W_G|/|W_H| at equal rank, else 0
    if rkG != rkH: return 0
    wg = 1
    for f in G: wg *= W(*f)
    wh = 1
    for f in H: wh *= W(*f)
    return wg // wh
rows = [
 # name, G factors, H factors, rank G, rank H, where the space comes from
 ('S^2 = SO(3)/SO(2)',                [('A', 1)], [('T', 0)], 1, 1, 'spatial axes with a sense; the celestial sphere of null directions'),
 ('SO(3)',                            [('A', 1)], [],          1, 0, 'spatial frames'),
 ('SU(3)/SO(3)',                      [('A', 2)], [('A', 1)],  2, 1, 'compact dual of the unimodular spatial metrics'),
 ('CP^2 = SU(3)/U(2)',                [('A', 2)], [('A', 1)],  2, 2, 'complex spatial directions; unordered pairs of null directions; colour lines'),
 ('SU(3)/T^2',                        [('A', 2)], [('T', 0)],  2, 2, 'flags in complexified space or in colour'),
 ('SU(4)/SO(4)',                      [('A', 3)], [('A', 1), ('A', 1)], 3, 2, 'compact dual of the unimodular metrics (Euclidean form)'),
 ('CP^3 = SO(6)/U(3)',                [('D', 3)], [('A', 2)],  3, 3, 'complex structures on the positive six: choices of colour su(3)'),
 ('S^2 = SO(4)/U(2)',                 [('D', 2)], [('A', 1)],  2, 2, 'complex structures on the negative four'),
 ('SO(10)/U(5)',                      [('D', 5)], [('A', 4)],  5, 5, 'pure spinors of the compact form'),
 ('SO(10)/SO(6)xSO(4)',               [('D', 5)], [('D', 3), ('D', 2)], 5, 5, 'compact dual of the space of K-reductions'),
 ('K/(SU(3)xSU(2)xU(1))',             [('D', 3), ('D', 2)], [('A', 2), ('A', 1)], 5, 4, 'orbit of the D5 vacuum'),
 ('K/maximal torus',                  [('D', 3), ('D', 2)], [('T', 0)], 5, 5, 'flags of K'),
]
print('1. Euler numbers (the count of harmonic forms with sign; a connected group acts trivially on them)')
for name, G, H, rg, rh, src in rows:
    print(f'   {name:24s} chi = {chi(G, H, rg, rh):5d}   {src}')
print('2. Holomorphic counts on the same spaces are representations, not multiplicities')
print('   CP^1, sections of O(k): dimension k+1, the spin-k/2 module of the rotations:', [k + 1 for k in range(5)])
print('   CP^2, sections of O(k): dimension (k+1)(k+2)/2, the module Sym^k of the triplet:', [comb(k + 2, 2) for k in range(4)])
print('   CP^3, sections of O(k): dimension, the module Sym^k of the 4 of SU(4):', [comb(k + 3, 3) for k in range(4)])
print('   three occurs once, on CP^2 at k = 1, and it is the triplet itself.')
print('3. Fixed points of baryon-minus-lepton number on CP^3 (the 4 = 3 + 1): a point and a CP^2; Euler numbers 1 + 3 = 4.')
print('4. Odd-dimensional compact spaces (SO(3), SU(3)/SO(3), SU(4)/SO(4), the D5 orbit) have Euler number and index 0.')
