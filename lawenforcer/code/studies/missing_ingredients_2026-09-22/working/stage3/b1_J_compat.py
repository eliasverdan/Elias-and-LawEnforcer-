"""B1/B2: which boundary chiralities chi = chi_M (x) chi_F are compatible with the real structure J (KO-dim 6
finite space, 4D Euclidean base), and which part of D_F each one puts into the Robin endomorphism S ("active").

Frames:  gamma5 frame  D = D_M (x) 1 + gamma5 (x) D_F,  J = J_M (x) J_F
         CC frame      D = D_M (x) gamma_F + 1 (x) D_F, J = J_M gamma5 (x) J_F   (Chamseddine-Connes 1008.3980 sec. 5)
chi_M = i gamma^n gamma5 (Hermitian involution, anticommutes with gamma^n, commutes with tangential gammas).
In CC's paper (eq. 13) chi = -(sqrt h/3!) eps^{abc} gamma_a gamma_b gamma_c, gamma5 = chi gamma_n: the same operator up to sign.
Active part of D_F (enters S): the part whose mass term ANTICOMMUTES with chi (CC eq. 34: S = Pi+ (gamma_n Phi) Pi+).
"""
import numpy as np
from b_common import *

rng = np.random.default_rng(11)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2)
# Hermitian Euclidean gammas, chiral rep
g = [np.block([[np.zeros((2, 2)), -1j*s], [1j*s, np.zeros((2, 2))]]) for s in (s1, s2, s3)]
g.append(np.block([[np.zeros((2, 2)), I2], [I2, np.zeros((2, 2))]]))
for a in range(4):
    for b in range(4):
        assert np.allclose(g[a]@g[b] + g[b]@g[a], 2*(a == b)*np.eye(4))
g5 = g[0]@g[1]@g[2]@g[3]
assert np.allclose(g5, dag(g5)) and np.allclose(g5@g5, np.eye(4))
# charge conjugation J_M = C o K with C conj(g^mu) C^-1 = -g^mu (J_M anticommutes with Hermitian gammas: Iochum-Levy sec 5.2)
rows = []
for gm in g:
    # C conj(gm) + gm C = 0  -> linear in vec(C) (column-major): (conj(gm)^T (x) I + I (x) gm) vec C = 0
    rows.append(np.kron(gm.conj().T, np.eye(4)) + np.kron(np.eye(4), gm))
A = np.vstack(rows)
u, s, vh = np.linalg.svd(A)
C = vh[-1].conj().reshape(4, 4, order='F')
C = C/np.sqrt(abs(np.linalg.det(C)))**0.5
CC_ = C@dag(C); print("CHECK C unitary-ish:", np.allclose(CC_, CC_[0, 0]*np.eye(4)), " null dim:", int(np.sum(s < 1e-10)))
C = C/np.sqrt((C@dag(C))[0, 0].real)
JM2 = C @ C.conj()
print("J_M^2 =", np.round(JM2[0, 0], 6), "(KO-dim 4 expects -1)")
def Jconj_M(Op):  # J_M Op J_M^-1
    return C @ Op.conj() @ np.linalg.inv(C)
for gm in g:
    assert np.allclose(Jconj_M(gm), -gm)
print("CHECK J_M g5 J_M^-1 = g5:", np.allclose(Jconj_M(g5), g5))
n = 3  # normal direction = gamma^4
chiM = 1j*g[n]@g5
assert np.allclose(chiM, dag(chiM)) and np.allclose(chiM@chiM, np.eye(4))
print("CHECK chi_M anticommutes with gamma^n:", np.allclose(chiM@g[n] + g[n]@chiM, 0),
      "; commutes with tangential gammas:", all(np.allclose(chiM@g[a] - g[a]@chiM, 0) for a in range(3)),
      "; anticommutes with gamma5:", np.allclose(chiM@g5 + g5@chiM, 0))
print("J_M chi_M J_M^-1 = +chi_M ?", np.allclose(Jconj_M(chiM), chiM), " (Iochum-Levy 1001.3927 sec 5.2: d/2 even => J chi = chi J)")

# finite space
print("\nFinite space checks (one family, reading-A/CCvS PS D_E):")
X = rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)); phi = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2))
DF = DE(phi, composite(X))
Ddir = DE(phi, 0*composite(X)); Dmaj = DE(0*phi, composite(X))
print("  J_F D_F = D_F J_F:", np.allclose(JF_conj(DF), DF), "; J_F gamma_F = -gamma_F J_F:", np.allclose(JF_conj(GAMMA_F), -GAMMA_F),
      "; J_F^2 = 1:", np.allclose(PSWAP@PSWAP.conj(), np.eye(32)), "; D_F odd:", np.allclose(GAMMA_F@DF + DF@GAMMA_F, 0))
names = {'1': ONE, 'gamma_F': GAMMA_F, 'chi_+': CHI_P, 'chi_-': CHI_M}
print("\n  chi_F     J_F-even?  [gamma5 frame] active (commutes with chi_F): Dirac  Majorana | [CC frame] active (anticommutes): Dirac  Majorana")
for nm, cf in names.items():
    Jev = np.allclose(JF_conj(cf), cf)
    Jodd = np.allclose(JF_conj(cf), -cf)
    def frac_active(D, commute):
        Dc, Da = split(D, cf)
        part = Dc if commute else Da
        return np.linalg.norm(part)/np.linalg.norm(D)
    print(f"  {nm:8s}  {'even' if Jev else ('odd' if Jodd else '??'):5s}      "
          f"{frac_active(Ddir, True):.2f}   {frac_active(Dmaj, True):.2f}      |          "
          f"{frac_active(Ddir, False):.2f}   {frac_active(Dmaj, False):.2f}")

# full 128-dim product check
print("\nProduct (128-dim) checks:")
def Jconj_full(Op, frame):
    if frame == 'g5':
        Cf = np.kron(C, PSWAP)
    else:  # J = J_M gamma5 (x) J_F : antilinear with matrix C conj(g5) (x) PSWAP
        Cf = np.kron(C @ g5.conj(), PSWAP)
    return Cf @ Op.conj() @ np.linalg.inv(Cf)
DM_n = np.kron(1j*g[n], np.eye(32))  # the normal part of D_M (i gamma^n d_n) as a matrix symbol
for frame in ('g5', 'CC'):
    if frame == 'g5':
        Dmass = np.kron(g5, DF); Dsym = [np.kron(1j*gm, np.eye(32)) for gm in g]
    else:
        Dmass = np.kron(np.eye(4), DF); Dsym = [np.kron(1j*gm, GAMMA_F) for gm in g]
    okJD = np.allclose(Jconj_full(Dmass, frame), Dmass)
    # symbol i gamma^mu k_mu with real k: J (i gamma k) J^-1 = i gamma k required (k real, J antilinear flips i)
    okJsym = all(np.allclose(Jconj_full(Ds, frame), Ds) for Ds in Dsym)  # conj of i*gamma: J(i gamma)J^-1 = -i J gamma J^-1; D_M = i gamma d, d real anti-hermitian -> need J (i gamma) J^-1 = -(i gamma)?? see note
    print(f"  frame {frame}: J mass J^-1 = mass: {okJD};  J (i gamma^mu (x) .) J^-1 = +(i gamma^mu (x) .): {okJsym}  (=> J D_M = D_M J since d_mu is real)")
    for nm, cf in names.items():
        chi = np.kron(chiM, cf)
        herm_ok = np.allclose(chi@Dsym[n] + Dsym[n]@chi, 0)
        Jc = Jconj_full(chi, frame)
        rel = 'commutes' if np.allclose(Jc, chi) else ('ANTIcommutes' if np.allclose(Jc, -chi) else '??')
        # active part of the mass term: part anticommuting with chi
        act = 0.5*(Dmass + chi@Dmass@chi)
        actD = np.linalg.norm(0.5*(np.kron(g5 if frame == 'g5' else np.eye(4), Ddir) - chi@np.kron(g5 if frame == 'g5' else np.eye(4), Ddir)@chi))
        actM = np.linalg.norm(0.5*(np.kron(g5 if frame == 'g5' else np.eye(4), Dmaj) - chi@np.kron(g5 if frame == 'g5' else np.eye(4), Dmaj)@chi))
        print(f"     chi = chi_M (x) {nm:8s}: anticommutes with boundary symbol: {herm_ok}; J {rel:12s}; "
              f"mass anticommuting with chi (ACTIVE, enters S): Dirac {actD/np.linalg.norm(np.kron(np.eye(4),Ddir)):.2f} Majorana {actM/np.linalg.norm(np.kron(np.eye(4),Dmaj)):.2f}")
# frame map U = P+ (x) 1 + P- (x) gamma_F
Pp = (np.eye(4) + g5)/2; Pm = (np.eye(4) - g5)/2
U = np.kron(Pp, np.eye(32)) + np.kron(Pm, GAMMA_F)
Dg5 = [np.kron(1j*gm, np.eye(32)) for gm in g]; DCC = [np.kron(1j*gm, GAMMA_F) for gm in g]
print("\n  CHECK U maps frames: U(i g^mu x 1)U^dag = i g^mu x gamma_F:", all(np.allclose(U@a@dag(U), b) for a, b in zip(Dg5, DCC)),
      "; U(g5 x D_F)U^dag = 1 x D_F:", np.allclose(U@np.kron(g5, DF)@dag(U), np.kron(np.eye(4), DF)))
for nm, cf in names.items():
    img = U@np.kron(chiM, cf)@dag(U)
    match = [k for k, c2 in names.items() if np.allclose(img, np.kron(chiM, c2))]
    print(f"   U (chi_M x {nm}) U^dag = chi_M x {match}")
