"""S3-b (vacuum-bit loop, iteration 3), disposition of referee M4: where can the signed Dirac index's twist count be
non-zero? Post hoc, a two-line count.

[A] For the virtual K-module I(16) = 16 (x) (S+ - S-), the signed twist count is
    T_I(s) = (2/3) (dim I - Re chi_I(g_s)),  dim I = 0,  chi_I(g) = chi_16(g) (chi_S+ - chi_S-)(g),
and chi_S+ - chi_S- is, up to sign, the product over positive noncompact roots of (e^{a/2} - e^{-a/2}). It vanishes at
a torus element g exactly when e^a(g) = 1 for some noncompact root a, i.e. when g fixes a vector of p = (6,2,2). So T_I
can be non-zero only in sectors whose holonomy fixes no vector of p. This script lists those sectors (NGE's exponent
conventions), and, for comparison, the sectors whose holonomy fixes no vector of V+ (X69's condition, class B).
"""
SU4 = {'A': (0, 0, 0, 0), 'B': (1, 1, 1, 0), 'C': (0, 0, 1, 2), 'D': (1, 1, 2, 2)}   # nge_common.SU4
SU2 = {'I': (0, 0), 'w': (1, 2)}                                                   # nge_common.SU2
free_p, free_v = [], []
for X, e in SU4.items():
    for L, fl in SU2.items():
        for R, fr in SU2.items():
            fixed_p = sum(1 for i in range(4) for j in range(i + 1, 4) for a in range(2) for b in range(2)
                          if (e[i] + e[j] + fl[a] + fr[b]) % 3 == 0)
            fixed_v = sum(1 for i in range(4) for j in range(i + 1, 4) if (e[i] + e[j]) % 3 == 0)
            print(f"{X}-{L}-{R}: holonomy-fixed vectors in p = (6,2,2): {fixed_p:2d} of 24;  in V+ = (6,1,1): {fixed_v}")
            if fixed_p == 0:
                free_p.append(f"{X}-{L}-{R}")
            if fixed_v == 0:
                free_v.append(f"{X}-{L}-{R}")
print("\nno fixed vector in p:", free_p)
print("no fixed vector in V+ (X69's condition):", free_v)
both = sorted(set(free_p) & set(free_v))
print("both:", both)
ok = free_p == ['A-I-w', 'A-w-I', 'B-I-I'] and both == ['B-I-I']
print(f"\n[{'PASS' if ok else 'FAIL'}] T_I can be non-zero only in A-I-w, A-w-I and B-I-I; with X69's V+ condition, B-I-I alone")
