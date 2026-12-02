"""Referee: matter content of (8,2) and (6,4) read off from the Fock-space weights (uses gammas() of ref_spin.py only).
In the Fock basis the generator (1/2) g_{2k} g_{2k+1} is diagonal with eigenvalue i(n_k - 1/2); weights h_k = n_k - 1/2.
S = even total parity. Block 1 = first p/2 oscillators, block 2 = the rest.
Run: py -3.11 ref_content.py > ref_content_output.txt
"""
import itertools
from fractions import Fraction as Fr
from collections import Counter
H = Fr(1, 2)
def S(m):
    return [w for w in itertools.product((H, -H), repeat=m) if sum(1 for x in w if x < 0) % 2 == 0]
print("(8,2): so(8) chirality (sign of prod of 2h_k over block 1) vs so(2) charge")
c = Counter()
for w in S(5):
    chir = 1
    for x in w[:4]: chir *= int(2 * x)
    c[(chir, w[4])] += 1
print("  ", dict(c))
W = S(5); Q = [w[4] for w in W]
print("   Tr Q =", sum(Q), " Tr Q^3 =", sum(q**3 for q in Q))
for i in range(4):
    print(f"   Tr Q h{i+1}^2 =", sum(w[4] * w[i]**2 for w in W), end=';')
print()
print("   all cubic torus monomials vanish:", all(sum(w[i]*w[j]*w[k] for w in W) == 0 for i in range(5) for j in range(i,5) for k in range(j,5)))
print("   so(8) has no cubic Casimir and so(8)+so(2) has the single linear invariant Q, so the independent conditions are")
print("   Tr Q = Tr Q^3 = 0 and Tr(Q T_a T_b) = 0 (U(1)-Spin(8)^2); all hold. Cross-check with all d_abc: ref_spin_output.txt.")
print("(6,4): su(2)_a weight (h4+h5)/2-type sectors")
c = Counter(); cub = Counter()
for w in S(5):
    ja = (w[3] + w[4]); jb = (w[3] - w[4])      # twice the J3 of the two su(2)
    sector = 'doublet of su2a, singlet of su2b' if jb == 0 else 'singlet of su2a, doublet of su2b'
    c[sector] += 1
    cub[sector] += w[0] * w[1] * w[2]
print("  ", dict(c)); print("   sum of h1 h2 h3 by sector (sign = 4 versus 4bar of su(4) = so(6)):", dict(cub))
print("   su(2) doublet counts: 4 and 4 (even): no Witten anomaly; su(4)^3: 2 A(4) + 2 A(4bar) = 0")
