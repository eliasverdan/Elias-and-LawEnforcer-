# Selection rule: with the benchmark's fields, can a gauge- and Lorentz-invariant local operator have odd dimension?
# Necessary conditions only (so "none found" is a proof of absence, given the content):
#   SU(4) quadrality = 0 mod 4; even number of SU(2)_L doublets; even number of SU(2)_R doublets;
#   Lorentz: even number of undotted and even number of dotted spinor indices (a derivative carries one of each;
#   a field strength carries two of one kind, so it does not change either parity).
# Fields (left-handed Weyl notation): F_L (4,2,1), F_Rc (4bar,1,2) and their conjugates; Delta_R (10,1,3),
# Delta_L (10bar,3,1), Phi (1,2,2), Sigma (15,2,2) (conjugates have the same gradings mod the moduli used,
# since quadrality 2 = -2 mod 4); gauge field strengths; covariant derivatives.
from itertools import combinations_with_replacement

# name: (2*dim, quadrality, nL doublet, nR doublet, undotted, dotted)
F = {
    "F_L":    (3, 1, 1, 0, 1, 0),
    "F_L^+":  (3, 3, 1, 0, 0, 1),
    "F_Rc":   (3, 3, 0, 1, 1, 0),
    "F_Rc^+": (3, 1, 0, 1, 0, 1),
    "Delta":  (2, 2, 0, 0, 0, 0),   # Delta_R, Delta_L and conjugates
    "Phi/Sig": (2, 0, 1, 1, 0, 0),  # Phi, Sigma and conjugates
    "Fmunu":  (4, 0, 0, 0, 0, 0),
    "D":      (2, 0, 0, 0, 1, 1),
}
names = list(F)
found = {}
for n in range(1, 8):
    for combo in combinations_with_replacement(names, n):
        d2 = sum(F[x][0] for x in combo)
        if d2 > 14:
            continue
        q = sum(F[x][1] for x in combo) % 4
        nl = sum(F[x][2] for x in combo) % 2
        nr = sum(F[x][3] for x in combo) % 2
        u = sum(F[x][4] for x in combo) % 2
        dd = sum(F[x][5] for x in combo) % 2
        if q == 0 and nl == 0 and nr == 0 and u == 0 and dd == 0:
            if all(x == "D" for x in combo):
                continue
            found.setdefault(d2, []).append(combo)
for d2 in sorted(found):
    tag = "ODD" if d2 % 4 else "even"
    print(f"dimension {d2 / 2:.1f} ({tag}): {len(found[d2])} field-type combinations pass the necessary conditions")
odd = [d2 for d2 in found if d2 % 4 != 0 and d2 % 2 == 0]   # 2*dim = 2 mod 4 means odd dimension
half = [d2 for d2 in found if d2 % 2 == 1]
print("half-integer dimensions passing:", half)
print("odd dimensions passing:", [d / 2 for d in odd])
print("examples at dimension 6:")
for c in found.get(12, [])[:12]:
    print("   ", " ".join(c))
print("RESULT:", "no operator of odd dimension up to 7" if not odd and not half else "ODD-DIMENSION CANDIDATES EXIST")
