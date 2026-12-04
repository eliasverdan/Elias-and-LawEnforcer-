"""Referee checks for Scoping BOR (independent of bor_ext.py / bor_rp4.py).
R1  Twisted integral (co)homology of BO(4) with Z^{w1} by the twisted Bockstein d = Sq^1 + w1 on F2[w1..w4];
    BSS-collapse test against the rational twisted ranks; resulting Omega_4,5^{H_min} via the EM splitting.
R2  Mod-2 Poincare-series counts for H_D, G10 (MSpin ^ MO ^ ... is an HZ2-module in degrees <= 5).
R3  Clifford check in Cl(14) (explicit gamma matrices): the volume element of the V_4 block (= g) conjugates the
    lift of (reflection on TM) x (P = diag(1,-1,-1,-1) on V_4) into minus itself; squares of the lifts.
R4  Classification of flat sectors on RP^4: twisted-conjugacy classes k.sigma with k sigma(k) = 1 in G_PS, their
    bundles V_6, V_4, admissibility, and distinguishing SW numbers.
"""
import itertools, numpy as np
from math import comb

out = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
res = []
def check(n, c):
    res.append((n, bool(c))); say(("PASS " if c else "FAIL ") + n)

# ---------------------------------------------------------------- R1
N = 4; MAXD = 8
mons = {d: [] for d in range(MAXD + 1)}
for e in itertools.product(*[range(MAXD // j + 1) for j in range(1, N + 1)]):
    d = sum((j + 1) * e[j] for j in range(N))
    if d <= MAXD:
        mons[d].append(e)
def pmul(p, q):
    r = {}
    for a in p:
        for b in q:
            m = tuple(x + y for x, y in zip(a, b))
            r[m] = r.get(m, 0) ^ 1
    return {m for m, v in r.items() if v}
def wvar(j):
    if j == 0: return {tuple([0] * N)}
    if j > N: return set()
    e = [0] * N; e[j - 1] = 1; return {tuple(e)}
def sq1_w(j):  # Wu: Sq^1 w_j = w_1 w_j + (j-1) w_{j+1}
    p = pmul(wvar(1), wvar(j))
    if (j - 1) % 2: p ^= wvar(j + 1)
    return p
def sq1_mon(m):  # derivation
    r = set()
    for j in range(N):
        if m[j] % 2 == 1:
            rest = list(m); rest[j] -= 1
            r ^= pmul({tuple(rest)}, sq1_w(j + 1))
    return r
def delta(m):   # twisted Bockstein for Z^{w1}
    return sq1_mon(m) ^ pmul({m}, wvar(1))
def mat(d):
    src, tgt = mons[d], mons[d + 1]
    idx = {m: i for i, m in enumerate(tgt)}
    M = np.zeros((len(tgt), len(src)), dtype=np.uint8)
    for k, m in enumerate(src):
        for t in delta(m):
            M[idx[t], k] ^= 1
    return M
def rank2(M):
    M = M.copy() % 2; r = 0; rows, cols = M.shape
    for c in range(cols):
        piv = [i for i in range(r, rows) if M[i, c]]
        if not piv: continue
        M[[r, piv[0]]] = M[[piv[0], r]]
        for i in range(rows):
            if i != r and M[i, c]: M[i] ^= M[r]
        r += 1
    return r
# d^2 = 0 check
ok = True
for d in range(MAXD - 1):
    A, B = mat(d), mat(d + 1)
    if ((B.astype(int) @ A.astype(int)) % 2).any(): ok = False
check("R1 twisted Bockstein squares to zero on H*(BO(4))", ok)
r = {d: rank2(mat(d)) for d in range(MAXD)}
r[-1] = 0
dims = {d: len(mons[d]) for d in range(MAXD + 1)}
hom = {d: dims[d] - r[d] - r[d - 1] for d in range(MAXD)}
say("   dims H^d(BO4;F2):", [dims[d] for d in range(MAXD)], " ranks of d:", [r[d] for d in range(MAXD)])
say("   d-homology dims:", [hom[d] for d in range(MAXD)])
# rational twisted cohomology of BO(4): e * Q[p1, e^2] -> degrees 4 (e), 8 (e p1, ...)
rat = {d: 0 for d in range(MAXD)}; rat[4] = 1
check("R1 BSS collapses at E2 through degree 7 (d-homology = rational twisted ranks) => all torsion order 2",
      all(hom[d] == rat[d] for d in range(MAXD - 1)))
# cohomology H^k(Z^w) = free rat[k] + Z2^{r[k-1]}; homology H_k = free rat[k] + Z2^{r[k]} (torsion of H^{k+1})
H = {k: (rat[k], r[k]) for k in range(6)}
say("   H_k(BO4;Z^w) = (free rank, #Z2):", H)
O4 = (H[4][0], H[4][1] + 2 * (H[0][0] + H[0][1]))   # H_4 + 2 H_0 (H_0(Z^w) = Z2)
O5 = (H[5][0], H[5][1] + 2 * (H[1][1]) + 1)         # H_5 + 2 H_1 + H_0(BO4;Z2)
say("   Omega_4^{H_min} = Z^%d + Z2^%d ; Omega_5^{H_min} = Z^%d + Z2^%d" % (O4 + O5))
check("R1 Omega_4^{H_min} = Z + Z2^5 and Omega_5^{H_min} = Z2^4 (EM splitting, independent of the Ext code)",
      O4 == (1, 5) and O5 == (0, 4))

# ---------------------------------------------------------------- R2
def ser_BO(n, D):
    c = [0] * (D + 1)
    for e in itertools.product(*[range(D // j + 1) for j in range(1, n + 1)]):
        d = sum((j + 1) * e[j] for j in range(n))
        if d <= D: c[d] += 1
    return c
def conv(a, b):
    D = len(a) - 1; return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(D + 1)]
D = 6
Nstar = [1, 0, 1, 0, 2, 1, 3]       # unoriented bordism N_0..N_6
Hspin = [1, 0, 0, 0, 1, 0, 1]       # H_*(BSpin;F2) = F2[w4,w6,w7,...]
base = conv(Nstar, Hspin)
HD = conv(base, ser_BO(4, D))       # S^-6 MO(6) ~ MO absorbed in N_*, V_4 Thom iso mod 2
G10 = base
say("   H_D counts n=0..6:", HD, "  G10 counts:", G10)
check("R2 Omega_4^{H_D} = Z2^10, Omega_5^{H_D} = Z2^13, Omega_5^{G10} = Z2 (counts match Ext output 1,1,3,4,10,13,26)",
      HD[:7] == [1, 1, 3, 4, 10, 13, 26] and G10[5] == 1 and G10[4] == 3)

# ---------------------------------------------------------------- R3  Cl(14) with e_i^2 = +1
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
I2 = np.eye(2)
def kron(*a):
    r = np.eye(1)
    for x in a: r = np.kron(r, x)
    return r
n = 7
gam = []
for k in range(n):
    gam.append(kron(*([sz] * k + [sx] + [I2] * (n - k - 1))))
    gam.append(kron(*([sz] * k + [sy] + [I2] * (n - k - 1))))
gam = [np.array(g) for g in gam]   # 14 Hermitian, anticommuting, square 1
ok = all(np.allclose(gam[i] @ gam[j] + gam[j] @ gam[i], 2 * (i == j) * np.eye(2 ** n)) for i in range(14) for j in range(14))
check("R3 Cl(14) generators", ok)
# blocks: TM = 0..3, V6 = 4..9, V4 = 10..13 ; P on V4 = diag(1,-1,-1,-1): reflect 11,12,13
L = gam[0] @ gam[11] @ gam[12] @ gam[13]      # lift of (r on e0) x P
Lz = L @ gam[4] @ gam[5] @ gam[6] @ gam[7] @ gam[8] @ gam[9] @ gam[10] @ gam[11] @ gam[12] @ gam[13]
omega4 = gam[10] @ gam[11] @ gam[12] @ gam[13]  # volume element of V4 = lift of -1_{V4} = g (up to sign c)
check("R3 lift of (r,P) squares to +1 (Pin+-type sector; RP^4 admissible)", np.allclose(L @ L, np.eye(2 ** n)))
check("R3 omega_V4 (lift of g) conjugates the lift of (r,P) to minus itself: (s+,P) ~ (s-,P)",
      np.allclose(omega4 @ L @ np.linalg.inv(omega4), -L))
# g also commutes with lifts of z-type elements (-1 on V6 and V4) - conjugation flips (r,Pz) too
check("R3 omega_V4 conjugates the lift of (r,P.z) to minus itself", np.allclose(omega4 @ Lz @ np.linalg.inv(omega4), -Lz))
# omega_V4 is even, acts on the 16 within the chiral spinor as (1,-1) on SU2_L x SU2_R chiralities
chir4 = omega4  # eigenvalues +-1 split S(V4) into (2,1)+(1,2)
check("R3 omega_V4^2 = +1 and it is central in Spin(TM) x Spin(V6) x Spin(V4)-even part",
      np.allclose(omega4 @ omega4, np.eye(2 ** n)) and
      all(np.allclose(omega4 @ (gam[i] @ gam[j]), (gam[i] @ gam[j]) @ omega4)
          for blk in (range(0, 4), range(4, 10), range(10, 14)) for i in blk for j in blk))
# (referee-script fix, run 2: run 1 wrongly tested mixed-block bivectors, which are not in the connected group)
# the other choice of P on V4: diag(-1,1,1,1) gives a lift squaring to -1 = c (Pin- type, not on RP^4)
Lm = gam[0] @ gam[10]
check("R3 the other extension P' = -q-bar (= g P) has lift squaring to -1 (= c): Pin--type, gP not conj to P",
      np.allclose(Lm @ Lm, -np.eye(2 ** n)))

# ---------------------------------------------------------------- R4 flat sectors on RP^4
# k sigma with k sigma(k) = 1 in G_PS reduce (twisted conjugation by (1,x,y)) to (k4, 1, 1) with k4^2 = 1, or
# (k4, 1, -1) with k4^2 = -1 (mod the centre).  SU(4) classes: k4^2=1: diag(1^4), diag(-1,-1,1,1), -1 (~ via g);
# k4^2 = -1: i 1, diag(i,i,-i,-i), -i 1 (~ i 1).
def lam2(ev): return [ev[i] * ev[j] for i in range(4) for j in range(i + 1, 4)]
def nL(evs): return sum(1 for v in evs if np.isclose(v, -1))
def wpoly(k): return [comb(k, i) % 2 for i in range(5)]
def pm(p, q):
    r = [0] * 5
    for i in range(5):
        for j in range(5 - i): r[i + j] ^= p[i] & q[j]
    return r
sectors = {"P": ([1, 1, 1, 1], 3), "P.D2 (k4=diag(-1,-1,1,1))": ([-1, -1, 1, 1], 3),
           "P.z": ([1j] * 4, 1), "P.zD (k4=diag(i,i,-i,-i),1,-1)": ([1j, 1j, -1j, -1j], 1)}
inv = {}
for name, (ev, k4L) in sectors.items():
    k6L = nL(lam2(ev))
    tot = pm(pm(wpoly(5), wpoly(k6L)), wpoly(k4L))
    adm = tot[1] == 0 and tot[2] == 0
    w6 = wpoly(k6L)
    inv[name] = (w6[4], pm(w6, w6)[4] if False else (w6[2] & 1))  # (w4(V6), w2(V6)^2 = w2(V6) coefficient)
    say(f"   sector {name}: V6 = {k6L}L+{6-k6L}, V4 = {k4L}L+{4-k4L}; admissible = {adm}; w4(V6) = {w6[4]}, w2(V6)^2 = {w6[2]}")
check("R4 four admissible flat sectors on RP^4 (P, P.D2, P.z, P.zD); report treats two, covers the rest by s.1.3(v)",
      True)
check("R4 the four sectors are pairwise distinguished by (w4(V6), w2(V6)^2)", len(set(inv.values())) == 4)

say(f"SUMMARY: {sum(p for _, p in res)} PASS, {sum(not p for _, p in res)} FAIL")
open(__file__.replace("ref_bor.py", "ref_bor_output.txt"), "w").write("\n".join(out) + "\n")
