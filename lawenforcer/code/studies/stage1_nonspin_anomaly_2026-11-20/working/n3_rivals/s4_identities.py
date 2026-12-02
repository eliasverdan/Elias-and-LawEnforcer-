"""s4_identities.py - Test NSA / N3 (20 Nov 2026). Run: py -3.11 s4_identities.py > s4_output.txt

Why. s3 (run to 96) found that the step-3 condition removed nothing. This script tests the three identities that
would make that a theorem for every multiset built from the irreducibles covered, whatever its total dimension:
  (i)   for every irreducible (R,m,n) with c = -1: the new parity along B1 = ((3,1),2,2) equals dim/8 mod 2, and
        every other condition (new along A1, A2, B2; old along all 20 homomorphisms; Witten L, R) is even;
  (ii)  for every SU(4) irreducible R of odd quadrality: dim R = 0 mod 4 and A(R) = dim R / 4 mod 2;
  (iii) m n is even (one of m, n is even because quadrality + m + n is even: immediate).
Then for a multiset with multiplicities k_i:  total dim / 8 = sum k_i (d_i/4)(m_i n_i/2) = sum k_i A_i (m_i n_i/2)
= (1/2) sum k_i A_i m_i n_i mod 2, which is 0 when the SU(4)^3 anomaly cancels.

PRE-REGISTERED EXPECTATION (written before the first run, after seeing s3 output up to 96)
  I1  (i) holds for every c = -1 irreducible of total dimension <= 400 (it held up to 96 in s3).
  I2  (ii) holds for every SU(4) irreducible of odd quadrality and dimension <= 1500. Not checked by hand beyond
      4 (A = 1), 20 (7), 20'' (35).
  If either fails the first counterexample is printed and the claim is withdrawn.
"""
import nsa_lib as L

D1, D2 = 400, 1500
irr = [r for r in L.all_irreps(D1) if L.c_sign(r) == -1]
B1 = ((3, 1), 2, 2)
iB1 = 2 + L.C_HOMS.index(B1)
bad = []
for r in irr:
    b = L.cond_bits(r)
    if ((b >> iB1) & 1) != (L.dim(r) // 8) % 2 or L.dim(r) % 8 or (b & ~(1 << iB1)):
        bad.append(r)
print(f"(i)  c = -1 irreducibles of dimension <= {D1}: {len(irr)}; SU(4) parts: "
      f"{len({r[0] for r in irr})}; largest SU(2) dimension: {max(max(r[1], r[2]) for r in irr)}")
print(f"     counterexamples: {len(bad)} {[L.label(r) for r in bad[:5]]}")

su4 = [d for d in L.su4_irreps(D2) if L.quad(d) % 2 == 1]
bad2 = [d for d in su4 if L.su4_dim(d) % 4 or (L.su4_anom(d) - L.su4_dim(d) // 4) % 2]
print(f"(ii) SU(4) irreducibles of odd quadrality and dimension <= {D2}: {len(su4)}")
print(f"     counterexamples: {len(bad2)} {bad2[:5]}")
print("     sample: name, Dynkin, dim, A, dim/4 mod 2, A mod 2")
for d in sorted(su4, key=L.su4_dim)[:16]:
    print(f"       {L.su4_name(d):8s} {d} {L.su4_dim(d):5d} {L.su4_anom(d):8d} {(L.su4_dim(d) // 4) % 2} {L.su4_anom(d) % 2}")
print(f"I1 holds: {not bad}; I2 holds: {not bad2}")
