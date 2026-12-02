"""E1: D5 (maximal first-order equalizer / commutant) versus 'the vacuum preserves an SU(3) subgroup of SU(4)'.
Arenas: Majorana line H = z z^T; composite cone H(X) (crossed); linear Sym^2(C^8)."""
import itertools
from e_common import *
rng = np.random.default_rng(20260923)

def Hline(Z):   # z = vec(Z), Z 4x2 (colour x R), index 2i+a
    z = Z.reshape(-1); return np.outer(z, z)

print("=== E1.0 reproduction of known numbers ===")
Zr1 = np.outer(e4(LEP), f2(UP))
Zr2 = 0.8*np.outer(e4(0), f2(UP)) + 0.6*np.outer(e4(1), f2(DN))
Zr2eq = (np.outer(e4(0), f2(UP)) + np.outer(e4(1), f2(DN)))/np.sqrt(2)
print("  commutant (= KO-6 equalizer E_Z) at nu_R line (rank one)          :", commutant_dim(D_full(H=Hline(Zr1))), "  [paper 24]")
print("  commutant at Schmidt-rank-two line (s = 0.8, 0.6)                 :", commutant_dim(D_full(H=Hline(Zr2))), "  [paper 13]")
print("  commutant at Schmidt-rank-two line, equal Schmidt values          :", commutant_dim(D_full(H=Hline(Zr2eq))), "  [paper 13]")
print("  commutant on the cone at rank one / generic / max spread          :", commutant_dim(D_full(H=comp(Zr1))),
      commutant_dim(D_full(H=comp(np.array([[0, .3], [0, 0], [0, 0], [.9, 0]], complex)))),
      commutant_dim(D_full(H=comp(np.array([[0, 1], [0, 0], [0, 0], [1, 0]], complex)/np.sqrt(2)))), "  [r4: 24 / 14 / 16]")

print("\n=== E1.1 fixed spaces of the standard su(3) (fixing the lepton colour) ===")
su3 = [np.kron(np.pad(g, ((0, 1), (0, 1))), np.eye(2)) for g in gm(3)]
def fixed_dim_C8(gens):
    K = np.vstack([np.block([[G.real, -G.imag], [G.imag, G.real]]) for G in gens])
    s = np.linalg.svd(K, compute_uv=False); return 16 - int(np.sum(s > 1e-9))
def fixed_basis_Sym(gens):
    M = np.vstack([np.array([rH(G @ cH(e) + cH(e) @ G.T) for e in np.eye(72)]).T for G in gens])
    U, s, Vt = np.linalg.svd(M); r = int(np.sum(s > 1e-9)); return Vt[r:]
print("  real dim of su(3)-fixed subspace of C^8        :", fixed_dim_C8(su3), " (expect 4 = the lepton column c (x) C^2_R)")
FB = fixed_basis_Sym(su3)
print("  real dim of su(3)-fixed subspace of Sym^2(C^8) :", FB.shape[0], " (expect 6 = e4 e4^T (x) Sym^2(C^2_R))")
supp = set()
for v in FB:
    Hh = cH(v); nz = np.argwhere(np.abs(Hh) > 1e-9)
    for (i, j) in nz: supp.add((NAMES8[i], NAMES8[j]))
print("  support of the fixed subspace:", sorted(supp))

print("\n=== E1.2 does some su(3) lie in the Lie stabiliser?  (stab dims in su(4)+su(2)_R; su(3) needs >= 8 and an su(3) ideal) ===")
def su3_in_stab(H):
    d, B = lie_stab_H(H)
    # su(3) contained <=> the stabiliser algebra contains a simple 8-dim ideal; test via derived algebra dimension of stab
    if d < 8: return d, False, 0
    mats = [sum(c[k]*GEN8[k] for k in range(len(GEN8))) for c in B.T]
    comms = [A @ Bm - Bm @ A for A, Bm in itertools.combinations(mats, 2)]
    if not comms: return d, False, 0
    R = np.array([rvec(C) for C in comms]).T
    der = np.linalg.matrix_rank(R, tol=1e-8)
    return d, der >= 8, der
tests = {
  'line/cone rank one  nu_R nu_R': Hline(Zr1),
  'line rank two (0.8, 0.6)': Hline(Zr2),
  'line rank two equal Schmidt': Hline(Zr2eq),
  'cone rank two generic': comp(np.array([[0, .3], [0, 0], [0, 0], [.9, 0]], complex)),
  'cone max spread': comp(np.array([[0, 1], [0, 0], [0, 0], [1, 0]], complex)/np.sqrt(2)),
}
for nm, H in tests.items():
    d, has, der = su3_in_stab(H)
    print("  %-34s stab dim = %d, derived-algebra dim = %d, contains su(3): %s" % (nm, d, der, has))

print("\n=== E1.3 linear arena: SU(3)-invariant H = e4 e4^T (x) S, S in Sym^2(C^2_R) ===")
def Hlep(S): return np.kron(np.outer(e4(LEP), e4(LEP)), S)
Ss = {'S = f1 f1^T  (nu_R nu_R, rank one)': np.outer(f2(UP), f2(UP)),
      'S = f2 f2^T  (e_R e_R, rank one)': np.outer(f2(DN), f2(DN)),
      'S = f1 f2^T + f2 f1^T  (nu_R e_R, rank two)': np.outer(f2(UP), f2(DN)) + np.outer(f2(DN), f2(UP)),
      'S = 1_2  (nu_R nu_R + e_R e_R, rank two)': np.eye(2, dtype=complex),
      'S generic complex symmetric (rank two)': (lambda A: A + A.T)(rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)))}
for nm, S in Ss.items():
    H = Hlep(S)
    d, B = lie_stab_H(H)
    _, has, _ = su3_in_stab(H)
    # abelian part of the stabiliser orthogonal to su(3): report its generator's charges on C^8
    mats = [sum(c[k]*GEN8[k] for k in range(len(GEN8))) for c in B.T]
    # project out su(3) (first 8 of T4 padded): keep components commuting with su(3)
    ab = []
    for Mx in mats:
        if all(np.linalg.norm(Mx @ g - g @ Mx) < 1e-9 for g in su3): ab.append(Mx)
    ch = [np.round(np.linalg.eigvalsh((A+A.conj().T)/2), 3) for A in ab]
    Ykill = np.linalg.norm(np.diag(Y8) @ H + H @ np.diag(Y8)) < 1e-12
    print("  %-46s commutant = %d | Lie stab = %2d (PS +3 = %2d) | su(3) inside: %s | Y kills H: %s | eigenvalues on C^8 of the su(3)-commuting stabiliser elements: %s"
          % (nm, commutant_dim(D_full(H=H)), d, d+3, has, Ykill, ch))

print("\n=== E1.4 linear arena: exhaustive structured scan of the commutant dimension ===")
units = []
for i in range(8):
    for j in range(i, 8):
        E = np.zeros((8, 8), complex); E[i, j] = 1; E[j, i] = 1; units.append(((i, j), E))
res = {}
for (ij, E) in units:
    res[(ij,)] = commutant_dim(D_full(H=E))
for (a, Ea), (b, Eb) in itertools.combinations(units, 2):
    res[(a, b)] = commutant_dim(D_full(H=Ea + Eb))
vals = np.array(list(res.values()))
print("  single-entry and two-entry H (36 + 630 points): max commutant =", vals.max(), "; value histogram:",
      {int(v): int(np.sum(vals == v)) for v in sorted(set(vals))})
arg = [k for k, v in res.items() if v == vals.max()]
print("  argmax set (entries as (colour/slot, colour/slot)):", [[(NAMES8[p[0]], NAMES8[p[1]]) for p in k] for k in arg])
def colour_support(H):
    Ht = H.reshape(4, 2, 8)
    Mc = np.einsum('iab,jab->ij', Ht, Ht.conj())
    return np.linalg.matrix_rank(Mc, tol=1e-9)
byw = {}
for k in range(400):
    w = 1 + k % 4
    C = rng.normal(size=(4, w)) + 1j*rng.normal(size=(4, w))
    # random symmetric H with range inside (span C) (x) C^2
    P = np.kron(C, np.eye(2))              # 8 x 2w
    A = rng.normal(size=(2*w, 2*w)) + 1j*rng.normal(size=(2*w, 2*w)); A = A + A.T
    if k % 8 >= 4:                          # sparse/structured variant
        A = np.diag(rng.normal(size=2*w)).astype(complex)
    H = P @ A @ P.T
    byw.setdefault(colour_support(H), []).append(commutant_dim(D_full(H=H)))
for w in sorted(byw):
    print("  random H with colour support w = %d: commutant dims observed %s   (analytic bound: w=1 -> 24 or 23; w>=2 -> <= 8 + 2(4-w)^2 = %d)"
          % (w, sorted(set(byw[w])), 8 + 2*(4-w)**2))

print("\n=== E1.5 the u(1)s surviving at Schmidt rank two (line arena) and their right-handed neutral multiplicity ===")
for nm, Z in (('rank two (0.8, 0.6)', Zr2), ('rank two equal', Zr2eq)):
    d, B = lie_stab_H(Hline(Z))
    mats = [sum(c[k]*GEN8[k] for k in range(len(GEN8))) for c in B.T]
    print("  %s: stab dim %d" % (nm, d))
    diag_ab = [Mx for Mx in mats if np.linalg.norm(Mx - np.diag(np.diag(Mx))) < 1e-9]
    # find the diagonal (Cartan) elements of the stabiliser by solving inside the Cartan subalgebra
    cart = [G for G in GEN8 if np.linalg.norm(G - np.diag(np.diag(G))) < 1e-12]
    Mcart = np.array([rH(-1j*(G @ Hline(Z) + Hline(Z) @ G.T)) for G in cart]).T
    U, s, Vt = np.linalg.svd(Mcart); r = int(np.sum(s > 1e-9))
    for c in Vt[r:]:
        X = sum(c[k]*cart[k] for k in range(len(cart))); ch = np.real(np.diag(X)); ch = ch/np.max(np.abs(ch))
        print("     Cartan u(1) in the stabiliser, charges on C^8 %s: %s ; neutral right-handed states: %d"
              % (NAMES8, np.round(ch, 3), int(np.sum(np.abs(ch) < 1e-9))))
print("DONE")
