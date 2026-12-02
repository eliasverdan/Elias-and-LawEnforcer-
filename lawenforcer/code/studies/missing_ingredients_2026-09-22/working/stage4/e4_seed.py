"""E4: the general seed with the Dirac (bidoublet, (15,2,2)) block.
 (a) order one w.r.t. A_SM (the D5 equalizer) on H (72 real) + a general colour-dependent Dirac block Phi (128 real); then + C_F;
 (b) maximal commutant with the nu_R Majorana vacuum and Phi != 0 (the D5 principle extended to the whole D_F);
 (c) inner-fluctuation image of the Dirac block at a CCM point: w.r.t. A_SM (equalizer) versus A_PS (count doublets)."""
import itertools
from e_common import *
rng = np.random.default_rng(11)
NL = ['q%d/%s' % (i+1, 'uL' if b == 0 else 'dL') if i < 3 else 'lep/%s' % ('nuL' if b == 0 else 'eL') for i in range(4) for b in range(2)]

unk = []
for i in range(8):
    for j in range(i, 8):
        for ph in (1, 1j):
            H = np.zeros((8, 8), complex); H[i, j] += ph; H[j, i] += ph if i != j else 0
            unk.append(('H', NAMES8[i], NAMES8[j], ph, D_full(H=H)))
for r in range(8):
    for c in range(8):
        for ph in (1, 1j):
            P = np.zeros((8, 8), complex); P[c, r] = ph
            unk.append(('Phi', NAMES8[r], NL[c], ph, D_full(Phi=P)))
Dk = [u[4] for u in unk]
def gram_order_one(alg):
    G = np.zeros((len(Dk), len(Dk)))
    JB = [Jc(b) for b in alg]
    for a in alg:
        for jb in JB:
            cols = []
            for D in Dk:
                Ca = D @ a - a @ D; C = Ca @ jb - jb @ Ca; cols.append(rvec(C))
            Mc = np.array(cols).T; G += Mc.T @ Mc
    return G
def gram_comm(alg):
    G = np.zeros((len(Dk), len(Dk)))
    for c in alg:
        Mc = np.array([rvec(D @ c - c @ D) for D in Dk]).T; G += Mc.T @ Mc
    return G
def kernel(G):
    ev, U = np.linalg.eigh(G); return U[:, ev < 1e-9*ev.max()]
def describe(K, part):
    s = set()
    for k in range(K.shape[1]):
        for n in range(len(unk)):
            if unk[n][0] == part and abs(K[n, k]) > 1e-6: s.add((unk[n][1], unk[n][2]))
    return sorted(s)
def rank_on(K, part):
    rows = [n for n in range(len(unk)) if unk[n][0] == part]
    return np.linalg.matrix_rank(K[rows], tol=1e-8)

print("=== E4.a order one w.r.t. A_SM with a general colour-dependent Dirac block ===")
G1 = gram_order_one(BSM)
K1 = kernel(G1)
print("  solution space real dim:", K1.shape[1], " (Majorana part rank %d, Dirac part rank %d)" % (rank_on(K1, 'H'), rank_on(K1, 'Phi')))
sp = describe(K1, 'Phi')
print("  Dirac entries appearing:", sp)
# is the Dirac colour structure diag(alpha 1_3, beta)?  test: kernel vectors restricted to Phi, colour-off-diagonal weight
offc = 0.0
for k in range(K1.shape[1]):
    for n in range(len(unk)):
        if unk[n][0] == 'Phi' and unk[n][1][:3] != unk[n][2][:3]: offc += abs(K1[n, k])**2
print("  total weight on colour-off-diagonal Dirac entries:", "%.1e" % offc)
# quark-universality: in each kernel vector, are the three quark colour copies equal?
rowsP = {(unk[n][1], unk[n][2], unk[n][3]): n for n in range(len(unk)) if unk[n][0] == 'Phi'}
viol = 0.0
for k in range(K1.shape[1]):
    for a in ('up', 'dn'):
        for b in ('uL', 'dL'):
            for ph in (1, 1j):
                vals = [K1[rowsP[('q%d/%s' % (i+1, a), 'q%d/%s' % (i+1, b), ph)], k] for i in range(3)]
                viol += np.var(vals)
print("  quark colour-universality violation of the Dirac kernel:", "%.1e" % viol, "(0 => quark block = alpha 1_3 (x) phi_q, lepton block free)")
G2 = G1 + gram_comm(BCF)
K2 = kernel(G2)
print("\n  + [D, C_F] = 0: solution space real dim", K2.shape[1], " (Majorana rank %d, Dirac rank %d)" % (rank_on(K2, 'H'), rank_on(K2, 'Phi')))
print("  Majorana entries:", describe(K2, 'H'))
print("  Dirac entries:", describe(K2, 'Phi'))
print("  -> CCM Def. 2.20 classification (one family): k_u (quark up, colour-universal), k_d, k_nu, k_e complex + Majorana nu_R nu_R")

print("\n=== E4.b maximal commutant with the nu_R Majorana vacuum and a nonzero Dirac block ===")
Hnu = np.zeros((8, 8), complex); Hnu[idx(LEP, UP), idx(LEP, UP)] = 1
print("  Phi = 0: commutant", commutant_dim(D_full(H=Hnu)))
units = []
for r in range(8):
    for c in range(8):
        P = np.zeros((8, 8), complex); P[c, r] = 1; units.append(((NAMES8[r], NL[c]), P))
res = {}
for nm, P in units: res[(nm,)] = commutant_dim(D_full(H=Hnu, Phi=P))
for (n1, P1), (n2, P2) in itertools.combinations(units, 2):
    res[(n1, n2)] = commutant_dim(D_full(H=Hnu, Phi=P1 + P2))
vals = np.array(list(res.values()))
print("  single- and two-entry Phi (64 + 2016): max commutant", vals.max(), " histogram", {int(v): int(np.sum(vals == v)) for v in sorted(set(vals))})
arg1 = [k for k, v in res.items() if v == vals.max() and len(k) == 1]
arg2 = [k for k, v in res.items() if v == vals.max() and len(k) == 2]
print("  argmax single entries:", arg1)
print("  number of argmax two-entry Phi:", len(arg2), "; examples:", arg2[:8])
# classify argmax two-entry sets: CCM form up to an SU(2)_L rotation <=> all entries map R-up to one L-slot and R-down to the other, lepton/quark blocks colour-diagonal & quark part universal-compatible
def ccm_up_to_su2L(k):
    ups = set(); dns = set(); colok = True
    for (r, c) in k:
        if r[:3] != c[:3]: colok = False
        slotL = c.split('/')[1] in ('uL', 'nuL')
        (ups if r.endswith('up') else dns).add(slotL)
    return colok and len(ups) <= 1 and len(dns) <= 1 and not (ups and dns and ups == dns)
print("  all argmax two-entry sets are colour-diagonal with R-up and R-down sent to distinct L-slots (CCM form up to SU(2)_L):",
      all(ccm_up_to_su2L(k) for k in arg2))
nonmax_ccm = [k for k, v in res.items() if len(k) == 2 and ccm_up_to_su2L(k) and v < vals.max()]
print("  two-entry sets of that form that are NOT maximal:", nonmax_ccm[:6], "(count %d)" % len(nonmax_ccm))
# random CCM-form (generic Yukawas) and random general Phi
def Phi_ccm(ku, kd, knu, ke):
    P = np.zeros((8, 8), complex)
    for i in range(3): P[idx(i, 0), idx(i, 0)] = ku; P[idx(i, 1), idx(i, 1)] = kd
    P[idx(3, 0), idx(3, 0)] = knu; P[idx(3, 1), idx(3, 1)] = ke
    return P
c = rng.normal(size=4) + 1j*rng.normal(size=4)
print("  generic CCM form:", commutant_dim(D_full(H=Hnu, Phi=Phi_ccm(*c))),
      "| k_d = k_e = 0 (only up-type):", commutant_dim(D_full(H=Hnu, Phi=Phi_ccm(c[0], 0, c[2], 0))),
      "| k_u = k_nu = 0 (only down-type):", commutant_dim(D_full(H=Hnu, Phi=Phi_ccm(0, c[1], 0, c[3]))))
th = 0.7; U = np.array([[np.cos(th), np.sin(th)], [-np.sin(th), np.cos(th)]], complex)
PU = np.kron(np.eye(4), U) @ Phi_ccm(*c)
print("  CCM form rotated by SU(2)_L:", commutant_dim(D_full(H=Hnu, Phi=PU)),
      "| general random Phi:", commutant_dim(D_full(H=Hnu, Phi=rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)))))
Pmis = Phi_ccm(*c); Pmis[:6, :6] = np.kron(np.eye(3), U) @ Pmis[:6, :6]
print("  quark block rotated by SU(2)_L relative to the lepton block (charge-misaligned):", commutant_dim(D_full(H=Hnu, Phi=Pmis)))

print("\n=== E4.c inner-fluctuation image of the Dirac block at a CCM point (one family) ===")
D0 = D_full(H=0.7*Hnu, Phi=Phi_ccm(*c))
PL = np.zeros((32, 32)); PR = np.zeros((32, 32))
for i in range(4):
    for b in range(2): PL[4*i+b, 4*i+b] = 1; PR[4*i+2+b, 4*i+2+b] = 1
def dirac_block(A):   # particle R -> L block of the full fluctuation D + A + J A J^-1
    F = A + Jc(A)
    return (PL @ F @ PR)[np.ix_([4*i+b for i in range(4) for b in range(2)], [4*i+2+b for i in range(4) for b in range(2)])]
def maj_block(A):
    F = A + Jc(A)
    return F[np.ix_([4*i+2+b for i in range(4) for b in range(2)], [16+4*i+2+b for i in range(4) for b in range(2)])]
for name, alg in (('A_SM (D5 equalizer)', BSM), ('A_PS', BPS)):
    vecsD, vecsM = [], []
    for a in alg:
        for b in alg:
            w = a @ (D0 @ b - b @ D0)
            A = (w + dag(w))/2                      # self-adjoint part (real span closed under *)
            vecsD.append(rvec(dirac_block(A))); vecsM.append(rvec(maj_block(A)))
    rD = np.linalg.matrix_rank(np.array(vecsD), tol=1e-8); rM = np.linalg.matrix_rank(np.array(vecsM), tol=1e-8)
    # count doublets: which R rows receive fluctuations?
    VD = np.array(vecsD); U_, s_, Vt_ = np.linalg.svd(VD); Bs = Vt_[:rD]
    rowload = np.zeros(8)
    for v in Bs:
        Mx = (v[:64] + 1j*v[64:]).reshape(8, 8)
        rowload += np.sum(np.abs(Mx)**2, axis=0)
    print("  %-22s Dirac-block fluctuation real rank = %2d ; Majorana-block fluctuation real rank = %2d" % (name, rD, rM))
    print("      load per R column (%s): %s" % (NAMES8, np.round(rowload, 3)))
print("DONE")
