"""E2: D5 versus massless-photon conditions.
 (a) kernels of the observed charge Q (= Y on the right-handed carrier) on C^8 and Sym^2(C^8);
 (b) which U(1) generators force D5 (kernel structure), scan over rational Cartan generators;
 (c) CCM's [D, C_F] = 0 ALONE (no order one) on the Majorana block and on a general colour-dependent Dirac block;
 (d) photon versus colour on the Dirac block."""
import itertools
from fractions import Fraction as Fr
from e_common import *
rng = np.random.default_rng(7)

print("=== E2.a observed charges on the right-handed carrier C^8 (index 2*colour + slot) ===")
print("  Q = T3R + (B-L)/2 on C^8:", dict(zip(NAMES8, np.round(Y8, 4))))
ker8 = [NAMES8[i] for i in range(8) if abs(Y8[i]) < 1e-12]
kerS = [(NAMES8[i], NAMES8[j]) for i in range(8) for j in range(i, 8) if abs(Y8[i] + Y8[j]) < 1e-12]
print("  neutral states in C^8:", ker8, "   neutral Majorana bilinears in Sym^2(C^8):", kerS)
print("  -> dim ker Q = 1 on C^8 and 1 on Sym^2(C^8); so Ad_g Q kills H  <=>  H in g.(nu_R nu_R)  <=>  D5 (all three arenas)")
# uniqueness of the charge assignment: X = A (x) 1 + 1 (x) B with spectrum {2/3 x3, -1/3 x3, 0, -1} forces A ~ diag(1/6,1/6,1/6,-1/2), B ~ diag(1/2,-1/2)
sols = set()
grid = [Fr(k, 6) for k in range(-9, 10)]
for b in [Fr(k, 6) for k in range(0, 10)]:
    # eigenvalues a_I + b, a_I - b ; need multiset {2/3,2/3,2/3,-1/3,-1/3,-1/3,0,-1}
    target = sorted([Fr(2, 3)]*3 + [Fr(-1, 3)]*3 + [Fr(0), Fr(-1)])
    for aa in itertools.combinations_with_replacement(grid, 4):
        if sum(aa) != 0: continue
        spec = sorted([a + b for a in aa] + [a - b for a in aa])
        if spec == target: sols.add((tuple(aa), b))
print("  Cartan solutions (a_1..a_4 ; b) with the observed spectrum on (4,1,2):", [(tuple(str(x) for x in a), str(b)) for a, b in sols])

print("\n=== E2.b which U(1)s force D5?  scan X = diag(a) (x) 1 + 1 (x) diag(b,-b), a_i, b in (1/6)Z, |.| <= 1, sum a = 0 ===")
grid = [Fr(k, 6) for k in range(-6, 7)]
count = {'total': 0, 'has neutral RH state': 0, 'unique neutral RH state': 0, 'unique neutral RH & 1-dim neutral bilinears': 0,
         'unique neutral RH but extra neutral bilinears': 0}
examples_bad = []
for aa in itertools.product(grid, repeat=3):
    a4 = -sum(aa); a = list(aa) + [a4]
    if abs(a4) > 1: continue
    for b in [Fr(k, 6) for k in range(0, 7)]:
        x = [a[i] + (b if s == 0 else -b) for i in range(4) for s in range(2)]
        if all(v == 0 for v in x): continue
        count['total'] += 1
        nz = [i for i in range(8) if x[i] == 0]
        if not nz: continue
        count['has neutral RH state'] += 1
        if len(nz) == 1:
            count['unique neutral RH state'] += 1
            pairs = [(i, j) for i in range(8) for j in range(i, 8) if x[i] + x[j] == 0]
            if len(pairs) == 1: count['unique neutral RH & 1-dim neutral bilinears'] += 1
            else:
                count['unique neutral RH but extra neutral bilinears'] += 1
                if len(examples_bad) < 2: examples_bad.append(([str(v) for v in x], [(NAMES8[i], NAMES8[j]) for i, j in pairs]))
print("  counts:", count)
print("  examples with a unique neutral RH state but further neutral bilinears (these allow non-D5 H on the LINEAR arena only):")
for ex in examples_bad: print("    charges", ex[0], " neutral bilinears", ex[1])
# explicit check for one such example: H = sum of the extra neutral bilinear, commutant
if examples_bad:
    pr = [p for p in examples_bad[0][1] if p[0] != p[1]][0]
    i, j = NAMES8.index(pr[0]), NAMES8.index(pr[1])
    H = np.zeros((8, 8), complex); H[i, j] = H[j, i] = 1
    print("    neutral bilinear", pr, " -> commutant", commutant_dim(D_full(H=H)), "(not 24: that U(1) is unbroken on a non-D5 vacuum)")

print("\n=== E2.c CCM condition [D, C_F] = 0 ALONE (no order one), standard embedding ===")
unk = []
for i in range(8):
    for j in range(i, 8):
        for ph in (1, 1j):
            H = np.zeros((8, 8), complex); H[i, j] += ph; H[j, i] += ph if i != j else 0
            unk.append(('H', NAMES8[i], NAMES8[j], ph, D_full(H=H)))
NL = ['q%d/%s' % (i+1, 'uL' if b == 0 else 'dL') if i < 3 else 'lep/%s' % ('nuL' if b == 0 else 'eL') for i in range(4) for b in range(2)]
for r in range(8):
    for c in range(8):
        for ph in (1, 1j):
            P = np.zeros((8, 8), complex); P[c, r] = ph     # Phi: R index r -> L index c
            unk.append(('Phi', NAMES8[r], NL[c], ph, D_full(Phi=P)))
def solve(conds_alg, extra=None):
    G = np.zeros((len(unk), len(unk)))
    for c in conds_alg:
        cols = [rvec(u[4] @ c - c @ u[4]) for u in unk]
        Mc = np.array(cols).T; G += Mc.T @ Mc
    if extra is not None: G += extra
    ev, U = np.linalg.eigh(G)
    return U[:, ev < 1e-9*ev.max()]
K = solve(BCF)
nH = sum(1 for u in unk if u[0] == 'H')
KH = solve(BCF)[:nH]
print("  total solution space (72 real Majorana + 128 real Dirac unknowns): real dim", K.shape[1])
def support(K, part):
    s = set()
    for k in range(K.shape[1]):
        for n in range(len(unk)):
            if unk[n][0] == part and abs(K[n, k]) > 1e-6: s.add((unk[n][1], unk[n][2]))
    return sorted(s)
print("  Majorana entries allowed:", support(K, 'H'))
sp = support(K, 'Phi')
print("  Dirac entries allowed (R -> L):", len(sp), "complex entries;")
qq = [p for p in sp if p[0].startswith('q') and p[1].startswith('q')]
print("     quark-quark entries:", len(qq), "  of which colour-off-diagonal (colour-octet components):",
      len([p for p in qq if p[0][:2] != p[1][:2]]))
print("     lepton-lepton entries:", [p for p in sp if p[0].startswith('lep')])
print("     lepto-quark entries:", [p for p in sp if p[0][:1] != p[1][:1]])

print("\n=== E2.d photon versus colour on the Dirac block: a colour-octet neutral Dirac vev ===")
Hnu = np.zeros((8, 8), complex); Hnu[idx(LEP, UP), idx(LEP, UP)] = 1
Phi_oct = np.zeros((8, 8), complex); Phi_oct[idx(1, 0), idx(0, 0)] = 1; Phi_oct[idx(0, 0), idx(1, 0)] = 1   # u_R^1 <-> u_L^2 (both ways)
Phi_ccm = np.zeros((8, 8), complex)
for i in range(3): Phi_ccm[idx(i, 0), idx(i, 0)] = 1.0; Phi_ccm[idx(i, 1), idx(i, 1)] = 0.1
Phi_ccm[idx(3, 0), idx(3, 0)] = 0.5; Phi_ccm[idx(3, 1), idx(3, 1)] = 0.02
Phi_ch = np.zeros((8, 8), complex); Phi_ch[idx(3, 0), idx(3, 1)] = 1   # nu_R -> e_L: charged
for nm, P in (('CCM form (k_u, k_d, k_nu, k_e)', Phi_ccm), ('colour-octet, neutral', Phi_oct), ('charged (nu_R -> e_L)', Phi_ch)):
    D = D_full(H=Hnu, Phi=P)
    CFok = max(np.linalg.norm(D @ c - c @ D) for c in BCF) < 1e-12
    # colour: commutes with the su(3) action?  colour acts through m (x) 1 on antiparticles
    col = [pi(np.zeros((2, 2)), np.zeros((2, 2)), np.pad(1j*g*2, ((0, 1), (0, 1)))) for g in gm(3)]
    colok = max(np.linalg.norm(D @ c - c @ D) for c in col) < 1e-12
    print("  %-34s [D, C_F] = 0: %-5s  colour su(3) commutes: %-5s  commutant in A_PS = %d  order-one defect wrt A_SM = %.2e"
          % (nm, CFok, colok, commutant_dim(D), order_one_defect(D)))
print("DONE")
