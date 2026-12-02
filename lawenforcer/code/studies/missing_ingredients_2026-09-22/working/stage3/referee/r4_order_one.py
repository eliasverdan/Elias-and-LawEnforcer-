"""Referee R4: O's 'decisive calculation' for the pure-spinor / order-one constraint, done directly.
Own construction of the CCvS Pati-Salam finite triple action (one family), in the conventions:
  H_F = particle(16) + antiparticle(16); index 4*colour + weak, weak slots (L1, L2, R1, R2); colour 3 = lepton.
  a = (qR, qL, m) in H_R + H_L + M_4(C):  pi(a) = [1_4 (x) diag(qL, qR)] on particles,  [m (x) 1_4] on antiparticles.
  J = swap(p <-> a) o K;  J pi(b) J^-1 = [m_b^* (x) 1] on particles, [1 (x) diag(qL_b^*, qR_b^*)] on antiparticles.
  Majorana block: M = T H T^T (particle R slots <- antiparticle R slots), D = [[A, M], [M^dag, A^*]].
  A_SM = C + H + M_3(C) embedded as qR = diag(lam, conj lam), qL = q, m = diag(m3, lam).
Questions:
 (1) solution space {H symmetric (and bidoublet phi)} of the order-one condition [[D, a], J b J^-1] = 0 for all a, b in A_SM;
 (2) order zero check [a, J b J^-1] = 0;
 (3) real dimension of the commutant {a in A_PS : [D(H), pi(a)] = 0} for several vacua (NCG 'unbroken algebra'),
     compared with the Lie stabiliser dimensions quoted by O (SM 12, spread 9, real sextet 16);
 (4) order-one violation along the aligned cone ray X = cos(th) e_lep(x)e_up + sin(th) e_q1(x)e_down.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[6]  # public repository root
import sys; sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.linalg import null_space

def dag(A): return A.conj().T
T = np.zeros((16, 8), complex)
for i in range(4):
    for a in range(2):
        T[4*i+2+a, 2*i+a] = 1
def D_of(H, phi=np.zeros((2, 2), complex)):
    h = np.block([[np.zeros((2, 2)), phi], [dag(phi), np.zeros((2, 2))]])
    A = np.kron(np.eye(4), h)
    M = T @ H @ T.T
    return np.block([[A, M], [dag(M), A.conj()]])
def quat(c):   # c = (c0, c1, c2, c3) real -> 2x2 complex quaternion c0 + c1 i s1 + c2 i s2 + c3 i s3
    s1 = np.array([[0, 1], [1, 0]]); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1])
    return c[0]*np.eye(2) + 1j*(c[1]*s1 + c[2]*s2 + c[3]*s3)
def pi(qR, qL, m):
    Z = np.zeros((16, 16), complex)
    wk = np.block([[qL, np.zeros((2, 2))], [np.zeros((2, 2)), qR]])
    return np.block([[np.kron(np.eye(4), wk), Z], [Z, np.kron(m, np.eye(4))]])
SW = np.block([[np.zeros((16, 16)), np.eye(16)], [np.eye(16), np.zeros((16, 16))]]).astype(complex)
def Jc(A): return SW @ A.conj() @ SW

# real bases
def basis_PS():
    B = []
    for k in range(4):
        c = np.zeros(4); c[k] = 1; B.append(pi(quat(c), np.zeros((2, 2)), np.zeros((4, 4))))
    for k in range(4):
        c = np.zeros(4); c[k] = 1; B.append(pi(np.zeros((2, 2)), quat(c), np.zeros((4, 4))))
    for i in range(4):
        for j in range(4):
            for ph in (1, 1j):
                m = np.zeros((4, 4), complex); m[i, j] = ph; B.append(pi(np.zeros((2, 2)), np.zeros((2, 2)), m))
    return B
def basis_SM():
    B = []
    for ph in (1, 1j):   # lambda
        lam = ph
        m = np.zeros((4, 4), complex); m[3, 3] = lam
        B.append(pi(np.diag([lam, np.conj(lam)]), np.zeros((2, 2)), m))
    for k in range(4):
        c = np.zeros(4); c[k] = 1; B.append(pi(np.zeros((2, 2)), quat(c), np.zeros((4, 4))))
    for i in range(3):
        for j in range(3):
            for ph in (1, 1j):
                m = np.zeros((4, 4), complex); m[i, j] = ph; B.append(pi(np.zeros((2, 2)), np.zeros((2, 2)), m))
    return B
BPS, BSM = basis_PS(), basis_SM()
print("real dims: A_PS =", len(BPS), " A_SM =", len(BSM))
print("(2) order zero [a, J b J^-1] = 0 on A_PS x A_PS:", max(np.linalg.norm(a @ Jc(b) - Jc(b) @ a) for a in BPS[::3] for b in BPS[::3]) < 1e-12)

# unknowns: symmetric H (36 complex = 72 real) + bidoublet phi (4 complex = 8 real)
Hbasis = []
for i in range(8):
    for j in range(i, 8):
        for ph in (1, 1j):
            H = np.zeros((8, 8), complex); H[i, j] += ph; H[j, i] += ph if i != j else 0
            Hbasis.append(('H', i, j, ph, H))
for i in range(2):
    for j in range(2):
        for ph in (1, 1j):
            p = np.zeros((2, 2), complex); p[i, j] = ph
            Hbasis.append(('phi', i, j, ph, p))
def D_unknown(entry):
    if entry[0] == 'H': return D_of(entry[4])
    return D_of(np.zeros((8, 8), complex), entry[4])
Dk = [D_unknown(e) for e in Hbasis]
G = np.zeros((len(Dk), len(Dk)))
JB = [Jc(b) for b in BSM]
for a in BSM:
    for jb in JB:
        cols = []
        for D in Dk:
            Ca = D @ a - a @ D
            C = Ca @ jb - jb @ Ca
            cols.append(np.concatenate([C.real.reshape(-1), C.imag.reshape(-1)]))
        Mcol = np.array(cols).T
        G += Mcol.T @ Mcol
ev, U = np.linalg.eigh(G)
ker = U[:, ev < 1e-9*ev.max()]
print(f"\n(1) order-one solution space w.r.t. A_SM: real dimension {ker.shape[1]} (of {len(Dk)} unknowns)")
names = ['lep' if i//2 == 3 else f'q{i//2+1}' for i in range(8)]
rw = ['up', 'down']
for k in range(ker.shape[1]):
    v = ker[:, k]
    big = [(Hbasis[n][0], (names[Hbasis[n][1]] + '/' + rw[Hbasis[n][1] % 2]) if Hbasis[n][0] == 'H' else Hbasis[n][1],
            (names[Hbasis[n][2]] + '/' + rw[Hbasis[n][2] % 2]) if Hbasis[n][0] == 'H' else Hbasis[n][2], Hbasis[n][3], round(float(v[n]), 3))
           for n in range(len(v)) if abs(v[n]) > 1e-6]
    print("   kernel vector", k, ":", big)
# restrict to Majorana unknowns only
nH = sum(1 for e in Hbasis if e[0] == 'H')
evH = np.linalg.eigvalsh(G[:nH, :nH])
print("   Majorana-only kernel dimension:", int(np.sum(evH < 1e-9*evH.max())), "(expect 2 = complex multiples of the nu_R nu_R entry)")

# (3) commutants
def commutant_dim(H, phi=np.zeros((2, 2), complex)):
    D = D_of(H, phi)
    cols = [np.concatenate([(D @ a - a @ D).real.reshape(-1), (D @ a - a @ D).imag.reshape(-1)]) for a in BPS]
    Mc = np.array(cols).T
    s = np.linalg.svd(Mc, compute_uv=False)
    return int(np.sum(s < 1e-9*max(s.max(), 1)))
def comp(X):
    H = np.zeros((8, 8), complex)
    for i in range(4):
        for a in range(2):
            for j in range(4):
                for b in range(2):
                    H[2*i+a, 2*j+b] = X[j, a]*X[i, b]
    return H
Xr1 = np.zeros((4, 2), complex); Xr1[3, 0] = 1
Xsp = np.zeros((4, 2), complex); Xsp[3, 0] = 1/np.sqrt(2); Xsp[0, 1] = 1/np.sqrt(2)
Xgen = np.zeros((4, 2), complex); Xgen[3, 0] = 0.9; Xgen[0, 1] = 0.3
w_ent = np.zeros(8, complex); w_ent[2*3+0] = 1/np.sqrt(2); w_ent[2*0+1] = 1/np.sqrt(2)   # (lep,up) + (q1,down): entangled rank one
S = np.zeros((4, 4)); S[0, 1] = 1; S[1, 0] = -1; S[2, 3] = 1; S[3, 2] = -1
eps2 = np.array([[0, 1], [-1, 0]])
H_sext = np.kron(S, eps2).astype(complex)       # (e12 + e34) x eps: symmetric, real sextet
cases = [('nu_R vacuum (rank one, SM)', comp(Xr1)), ('cone generic delta>0', comp(Xgen)), ('cone max-spread', comp(Xsp)),
         ('rank-one entangled w w^T', np.outer(w_ent, w_ent)), ('real sextet (e12+e34) x eps', H_sext), ('H = 1_8', np.eye(8, dtype=complex)),
         ('H = 0 (symmetric)', np.zeros((8, 8), complex))]
print("\n(3) real dimension of the commutant {a in A_PS : [D_F, a] = 0} (Majorana block only; A_PS has dim 40)")
for nm, H in cases:
    print(f"   {nm:32s}: {commutant_dim(H)}")
print("   with a colour-universal bidoublet vev phi = diag(1, 0.2) added to the nu_R vacuum:", commutant_dim(comp(Xr1), np.diag([1, 0.2]).astype(complex)))

# (4) order-one violation along the aligned ray
print("\n(4) order-one violation V(th) = sum_{a,b in A_SM basis} ||[[D,a],JbJ^-1]||^2 along X = cos th e_lep(x)e_up + sin th e_q1(x)e_down")
for th in (0.0, 0.05, 0.2, 0.5, np.pi/4):
    X = np.zeros((4, 2), complex); X[3, 0] = np.cos(th); X[0, 1] = np.sin(th)
    H = comp(X); D = D_of(H)
    V = 0.0
    for a in BSM:
        Ca = D @ a - a @ D
        for jb in JB:
            C = Ca @ jb - jb @ Ca; V += np.linalg.norm(C)**2
    Xd = X.conj().T @ X; delta = np.real(np.linalg.det(Xd))/np.real(np.trace(Xd))**2
    print(f"   th = {th:.3f}  delta = {delta:.4f}  V = {V:.4e}")

# (5) add CCM's Definition 2.20 extra condition: D commutes with C_F = {(lam, lam, 0)} (massless photon, CCM Remark 2.19)
print("\n(5) order one w.r.t. A_SM PLUS [D, C_F] = 0 (CCM hep-th/0610241 Def. 2.20, eq. 2.30)")
CF = []
for ph in (1, 1j):
    m = np.zeros((4, 4), complex); m[3, 3] = ph
    CF.append(pi(np.diag([ph, np.conj(ph)]), np.diag([ph, np.conj(ph)]), m))
G2 = G.copy()
for c in CF:
    cols = [np.concatenate([(D @ c - c @ D).real.reshape(-1), (D @ c - c @ D).imag.reshape(-1)]) for D in Dk]
    Mc = np.array(cols).T; G2 += Mc.T @ Mc
ev2, U2 = np.linalg.eigh(G2)
ker2 = U2[:, ev2 < 1e-9*ev2.max()]
print("   solution space real dimension:", ker2.shape[1])
for k in range(ker2.shape[1]):
    v = ker2[:, k]
    print("   ", [(Hbasis[n][0], Hbasis[n][1], Hbasis[n][2], Hbasis[n][3], round(float(v[n]), 3)) for n in range(len(v)) if abs(v[n]) > 1e-6])
# slice direction u_R e_R is order-one compatible: explicit check of linearity along the cone
X = np.zeros((4, 2), complex); X[3, 0] = 1; X[0, 1] = 0.3
Hx = comp(X); Hlin = comp(Xr1) + 0.3*(comp(np.array([[0, 1], [0, 0], [0, 0], [1, 0]], complex)) - comp(np.array([[0, 1], [0, 0], [0, 0], [0, 0]], complex)) - comp(Xr1))
print("   cone point y = 0.3: H(X) - [nu_R nu_R + y (u_R e_R)] has support only on the d_R d_R entry:",
      np.round(np.abs(Hx - Hlin)[np.abs(Hx - Hlin) > 1e-12], 4), " (0.09 = y^2)")
