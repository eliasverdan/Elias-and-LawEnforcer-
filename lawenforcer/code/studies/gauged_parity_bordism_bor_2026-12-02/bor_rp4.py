"""Scoping BOR: elementary checks on RP^4 (M1) and control C7.
1. Flat sectors P, P.z, P.J on RP^4: admissibility (TM + V spin) and all degree-4 Stiefel-Whitney numbers of
   (TM, V_6, V_4); w_1^4 and w_4(V_6) separate the sectors.
2. Group elements: g = (1, -1_L, 1) satisfies g P(g)^{-1} = c (mod the G_PS quotient) and commutes with z;
   images of z, J in SO(6) x SO(4); c acts as -1 on the 16.
3. C7: Pin- RP^2: twisting the quadratic enhancement by w_1 inverts the ABK invariant.
"""
import itertools, numpy as np
from math import comb

out = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
PASS = []
def check(name, cond):
    PASS.append((name, bool(cond))); say(("PASS " if cond else "FAIL ") + name)

# ---------------------------------------------------------------- 1. SW classes over RP^4: H^* = F2[a]/a^5
def poly_pow_line(n, k):          # w(kL) = (1+a)^k truncated, as list of coefficients mod 2 (deg 0..4)
    return [comb(k, i) % 2 for i in range(5)]
def mul(p, q):
    r = [0] * 5
    for i in range(5):
        for j in range(5 - i):
            r[i + j] ^= p[i] & q[j]
    return r
wTM = poly_pow_line(4, 5)          # T RP^4 + 1 = 5L
sectors = {
    "P   (V6 = 6, V4 = 1+3L)": (0, 3),
    "P.z (V6 = 6L, V4 = 3+L)": (6, 1),
    "P.J (V6 = 2L+4, V4 = 1+3L)": (2, 3),
}
for name, (k6, k4) in sectors.items():
    w6, w4 = poly_pow_line(4, k6), poly_pow_line(4, k4)
    tot = mul(mul(wTM, w6), w4)
    spin = tot[1] == 0 and tot[2] == 0
    # degree-4 SW numbers: monomials in w_i(TM), w_i(V6), w_i(V4) of total degree 4
    classes = {}
    for b, wb in (("TM", wTM), ("V6", w6), ("V4", w4)):
        for i in range(1, 5):
            classes[f"w{i}({b})"] = (i, wb[i])
    nonzero = []
    keys = list(classes)
    for r in range(1, 5):
        for combo in itertools.combinations_with_replacement(keys, r):
            if sum(classes[c][0] for c in combo) == 4:
                val = 1
                for c in combo:
                    val &= classes[c][1]
                if val:
                    nonzero.append("*".join(combo))
    say(f"sector {name}: w(TM+V) = {tot}, admissible (TM+V spin) = {spin}")
    if spin:
        say(f"   nonzero degree-4 SW numbers ({len(nonzero)}): w1(TM)^4 in list: "
            f"{'w1(TM)*w1(TM)*w1(TM)*w1(TM)' in nonzero}; w4(V6) in list: {'w4(V6)' in nonzero}")
        sectors[name] = (k6, k4, set(nonzero))
check("sector P admissible on RP^4", isinstance(sectors["P   (V6 = 6, V4 = 1+3L)"], tuple) and len(sectors["P   (V6 = 6, V4 = 1+3L)"]) == 3)
check("sector P.z admissible on RP^4", len(sectors["P.z (V6 = 6L, V4 = 3+L)"]) == 3)
check("sector P.J NOT admissible on RP^4 (needs Pin-)", len(sectors["P.J (V6 = 2L+4, V4 = 1+3L)"]) == 2)
nP = sectors["P   (V6 = 6, V4 = 1+3L)"][2]; nZ = sectors["P.z (V6 = 6L, V4 = 3+L)"][2]
check("w1(TM)^4 = 1 in both sectors (both classes nonzero)", "w1(TM)*w1(TM)*w1(TM)*w1(TM)" in nP and "w1(TM)*w1(TM)*w1(TM)*w1(TM)" in nZ)
check("w4(V6) = 0 on P, = 1 on P.z (classes distinct)", "w4(V6)" not in nP and "w4(V6)" in nZ)
# Euler class of V4: V4 has a trivial summand in both sectors -> e(V4) = 0 (free invariant vanishes)
say("   e(V4): V4 = 1+3L resp. 3+L has a nowhere-zero section, so the twisted Euler number is 0 in both sectors")

# ---------------------------------------------------------------- 2. group elements
I2, I4 = np.eye(2), np.eye(4)
def elt(a, b, c): return (np.array(a, complex), np.array(b, complex), np.array(c, complex))
def gmul(x, y): return tuple(p @ q for p, q in zip(x, y))
def ginv(x): return tuple(np.linalg.inv(p) for p in x)
def swap(x): return (x[0], x[2], x[1])          # P: SU(2)_L <-> SU(2)_R, SU(4) fixed
def equal_mod_center(x, y):                     # G_PS = (SU4 x SU2 x SU2)/<(-1,-1,-1)>
    return all(np.allclose(p, q) for p, q in zip(x, y)) or all(np.allclose(p, -q) for p, q in zip(x, y))
c = elt(-I4, I2, I2)
g = elt(I4, -I2, I2)
z = elt(1j * I4, I2, -I2)
lhs = gmul(g, ginv(swap(g)))
check("g P(g)^{-1} = c in G_PS, g = (1,-1_L,1)", equal_mod_center(lhs, c))
check("g commutes with z", equal_mod_center(gmul(g, z), gmul(z, g)))
# (Pz)^2 = P z P^{-1} z = swap(z) z
check("(P z)^2 = 1 in G_PS (so P.z defines a Pin+ sector like P)", equal_mod_center(gmul(swap(z), z), elt(I4, I2, I2)))
# action on the 16 = (4,2,1) + (4bar,1,2): c acts as -1
def act16(x):
    A, B, C = x
    return np.block([[np.kron(A, B), np.zeros((8, 8))], [np.zeros((8, 8)), np.kron(A.conj(), C)]])
check("c acts as -1 on the 16 (c = fermion parity)", np.allclose(act16(c), -np.eye(16)))
check("z acts as i on the 16", np.allclose(act16(z), 1j * np.eye(16)))
# SO(6) image of an SU(4) element: eigenvalues on Lambda^2 C^4
def lam2_eigs(A):
    ev = np.linalg.eigvals(A)
    return sorted(np.round([ev[i] * ev[j] for i in range(4) for j in range(i + 1, 4)], 8), key=lambda v: (v.real, v.imag))
Jm = np.kron(I2, np.array([[0, -1], [1, 0]]))   # real, J^2 = -1
say("   Lambda^2 eigenvalues of i 1_4:", lam2_eigs(1j * I4), " of J:", lam2_eigs(Jm.astype(complex)))
check("z -> (-1_6, ...) and J -> diag(-1,-1,1,1,1,1) in SO(6)",
      np.allclose(lam2_eigs(1j * I4), -1) and sorted(np.real(lam2_eigs(Jm.astype(complex)))) == [-1, -1, 1, 1, 1, 1])
# SO(4) image of (1,-1): q -> 1 q (-1)^{-1} = -q
check("(1,-1) in SU(2)xSU(2) acts as -1 on the (2,2)", np.allclose(np.kron(I2, -I2), -np.eye(4)))

# ---------------------------------------------------------------- 3. C7: Pin- RP^2
# H^1(RP^2;Z2) = Z2 = <x>, x.x = 1. Quadratic enhancements q: H^1 -> Z4 with q(x) = +-1. ABK = sum_y i^{q(y)} / sqrt|H^1|
def abk(qx):
    s = (1j ** 0) + (1j ** qx)
    return s / np.sqrt(2)
w1 = 1  # w1(RP^2) = x
q_plus = 1
q_twist = (q_plus + 2 * w1) % 4          # twisting the Pin- structure by w1 changes q by 2<w1, .>
a1, a2 = abk(q_plus), abk(q_twist)
say(f"   ABK(RP^2, q) = {a1:.4f} ; ABK(RP^2, q + 2w1) = {a2:.4f}")
check("C7: twisting by w1 inverts the ABK invariant (e^{+-2 pi i/8})", np.isclose(a1 * a2, 1) and np.isclose(a1, np.exp(2j * np.pi / 8)))

say(f"SUMMARY: {sum(p for _, p in PASS)} PASS, {sum(not p for _, p in PASS)} FAIL")
open("bor_rp4_output.txt", "w").write("\n".join(out) + "\n")
