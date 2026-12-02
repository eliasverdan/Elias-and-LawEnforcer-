"""Referee R1(b): J-compatibility of chiral-bag boundary conditions chi = chi_M (x) chi_F on M4 x F (KO 4 + 6).
Own explicit construction (no stage-3 import):
  Euclidean Hermitian gammas g1..g4, g5 = g1 g2 g3 g4; D_M = i g^mu d_mu  =>  J_M must satisfy J_M g^mu J_M^-1 = -g^mu.
  J_M = C o K, C found numerically (C g^mu* C^-1 = -g^mu).
  Boundary normal = direction 1: chi_M = i g1 g5.
  Finite: 4 sectors (pL, pR, aL, aR), one state each (the nu block); J_F = swap(p<->a) o K; gamma_F = (+,-,-,+).
Frames: gamma5 frame D = D_M (x) 1 + g5 (x) D_F with J = J_M (x) J_F;  CC frame D = D_M (x) gamma_F + 1 (x) D_F with J = J_M g5 (x) J_F.
For all 16 sector-diagonal sign patterns chi_F: J-compatibility, hermiticity (chi anticommutes with the normal symbol),
and which finite blocks are ACTIVE (the mass term anticommutes with chi, so it enters the Robin endomorphism).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[6]  # public repository root
import sys; sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np, itertools

s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
g = [np.kron(sx, s0), np.kron(sy, s0), np.kron(sz, sx), np.kron(sz, sy)]   # Hermitian, anticommuting
g5 = g[0] @ g[1] @ g[2] @ g[3]
assert np.allclose(g5, g5.conj().T) and np.allclose(g5 @ g5, np.eye(4))
# find C with C g^* C^-1 = -g for all mu : solve linear system
rows = []
for gm in g:
    # C gm^* + gm C = 0  -> (gm^*^T (x) 1 + 1 (x) gm) vec(C) = 0
    rows.append(np.kron(gm.conj().T, np.eye(4)) + np.kron(np.eye(4), gm))
from scipy.linalg import null_space
ns = null_space(np.vstack(rows))
C = ns[:, 0].reshape(4, 4, order='F'); C = C/np.sqrt(abs(np.linalg.det(C)))**0.5
def Jconj(A, Cm):   # J A J^-1 for J = Cm o K
    return Cm @ A.conj() @ np.linalg.inv(Cm)
print("J_M^2 = C C^* =", np.round((C @ C.conj())[0, 0], 6), "(expect -1 for KO 4)")
print("J_M g^mu J_M^-1 = -g^mu:", all(np.allclose(Jconj(gm, C), -gm) for gm in g))
print("J_M g5 J_M^-1 = g5:", np.allclose(Jconj(g5, C), g5))
chiM = 1j*g[0] @ g5
print("chi_M Hermitian, square 1:", np.allclose(chiM, chiM.conj().T), np.allclose(chiM @ chiM, np.eye(4)))
print("J_M chi_M J_M^-1 = +chi_M:", np.allclose(Jconj(chiM, C), chiM), "  {chi_M, g5} = 0:", np.allclose(chiM @ g5 + g5 @ chiM, 0),
      "  {chi_M, g1} = 0:", np.allclose(chiM @ g[0] + g[0] @ chiM, 0), "  [chi_M, g2] = 0:", np.allclose(chiM @ g[1] - g[1] @ chiM, 0))

# finite nu block
m, M = 0.37, 1.1
DF = np.array([[0, m, 0, 0], [m, 0, 0, M], [0, 0, 0, m], [0, M, m, 0]], complex)
SW = np.array([[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]], complex)
gF = np.diag([1, -1, -1, 1]).astype(complex)
print("\nJ_F D_F J_F^-1 = D_F:", np.allclose(Jconj(DF, SW), DF), "  J_F gamma_F = -gamma_F J_F:", np.allclose(Jconj(gF, SW), -gF),
      "  D_F odd:", np.allclose(DF @ gF + gF @ DF, 0))
Dir = DF.copy(); Dir[1, 3] = Dir[3, 1] = 0          # Dirac part
Maj = DF - Dir                                        # Majorana part

names = {(1, 1, 1, 1): '1', (1, -1, 1, -1): 'chi_-', (1, -1, -1, 1): 'gamma_F', (1, 1, -1, -1): 'chi_+'}
def analyse(frame):
    res = []
    for sgn in itertools.product((1, -1), repeat=4):
        if sgn[0] == -1: continue      # overall sign chi -> -chi only swaps Pi_+-, identical physics
        chiF = np.diag(sgn).astype(complex)
        chi = np.kron(chiM, chiF)
        if frame == 'g5':
            J = np.kron(C, SW); normal = np.kron(g[0], np.eye(4)); massop = lambda D: np.kron(g5, D)
        else:
            J = np.kron(g5 @ C, SW)   # J_M g5 (x) J_F  (antilinear part: conjugation)
            normal = np.kron(g[0], gF); massop = lambda D: np.kron(np.eye(4), D)
        Jc = lambda A: J @ A.conj() @ np.linalg.inv(J)
        jcomm = np.allclose(Jc(chi), chi); janti = np.allclose(Jc(chi), -chi)
        herm = np.allclose(chi @ normal + normal @ chi, 0)
        act = lambda D: np.linalg.norm(massop(D) @ chi + chi @ massop(D)) < 1e-9   # mass term ANTIcommutes with chi -> enters S
        inert = lambda D: np.linalg.norm(massop(D) @ chi - chi @ massop(D)) < 1e-9  # commutes -> S gets nothing
        st = lambda D: 'active' if act(D) else ('inert' if inert(D) else 'mixed')
        res.append((sgn, names.get(sgn, ''), 'commutes' if jcomm else ('ANTI' if janti else 'neither'), herm, st(Dir), st(Maj), int(np.real(np.trace(chiF)))))
    return res
# consistency of the two product J's with the two D's
Dm_sym = np.kron(g[1], np.eye(4))   # a representative symbol direction (tangential)
for frame in ('g5', 'CC'):
    print(f"\n=== frame {frame} ===   (pattern on (pL,pR,aL,aR); J relation; hermitian BC; Dirac block; Majorana block; tr chi_F)")
    for r in analyse(frame):
        print("  ", r)
# frame map U = P+ (x) 1 + P- (x) gamma_F takes CC frame -> g5 frame
Pp = (np.eye(4) + g5)/2; Pm = (np.eye(4) - g5)/2
U = np.kron(Pp, np.eye(4)) + np.kron(Pm, gF)
D_CC = np.kron(g[1], gF) + np.kron(np.eye(4), DF)     # tangential kinetic symbol representative + mass
D_g5 = np.kron(g[1], np.eye(4)) + np.kron(g5, DF)
print("\nU D_CC U^-1 = D_g5 (symbol g2 + mass):", np.allclose(U @ D_CC @ np.linalg.inv(U), D_g5))
print("U (chi_M (x) 1) U^-1 = chi_M (x) gamma_F:", np.allclose(U @ np.kron(chiM, np.eye(4)) @ np.linalg.inv(U), np.kron(chiM, gF)))
Jcc = np.kron(g5 @ C, SW); Jg5 = np.kron(C, SW)
print("U J_CC U^-1 = J_g5 (as antilinear maps):", np.allclose(U @ Jcc @ np.linalg.inv(U.conj()), Jg5) or np.allclose(U @ Jcc @ np.linalg.inv(U.conj()), -Jg5))
