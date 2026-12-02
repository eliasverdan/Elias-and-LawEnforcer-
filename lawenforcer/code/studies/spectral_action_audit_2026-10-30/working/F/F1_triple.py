"""
Auditor F, check F1 (and trace inputs for F2).
Independent construction of the finite triple, from the definitions only:
  (a) RS sec:finitegeom explicit model: H_F = C^16 + C^16, pi = diag(1_4 x diag(qL,qR), m x 1_4),
      gamma_F, J_F = swap + conj, D_E(phi,H) = [[A, M],[M^dag, conj A]], M = T H T^T.
  (b) RA sec2/sec3 Clifford model: Cl(6,4) on C^8 x C^4, J_+ found by solving the intertwining
      equations (not copied), pi_CC, D_dir = i sum y_b (1 x gamma_{6+b}), D_maj = |J l><l| + h.c.
Checks: KO-6 signs, order zero, odd/Hermitian/J-real D, first-order equalizer dimensions
(record: 40 / 24 / 13 / 24), gauge trace C per family (record: C = 12 for three families),
Tr D^2 and Tr D^4 on the composite cone (record: 32u+2z^2, 32u^2+8uz^2+2p2^2),
and the correlated fluctuation image dimension (record: 20 real for the special seed).
Every check has a control that must FAIL.
"""
import numpy as np
from numpy.linalg import matrix_rank, norm, eigvalsh
rng = np.random.default_rng(20261030)
np.set_printoptions(precision=6, suppress=True, linewidth=160)

def kron(*ms):
    out = np.array([[1.0+0j]])
    for m in ms:
        out = np.kron(out, m)
    return out

s0 = np.eye(2, dtype=complex); s1 = np.array([[0,1],[1,0]],dtype=complex)
s2 = np.array([[0,-1j],[1j,0]]); s3 = np.array([[1,0],[0,-1]],dtype=complex)

def quat(a):
    """real 4-vector -> 2x2 quaternion [[al, be],[-conj be, conj al]]"""
    al = a[0] + 1j*a[1]; be = a[2] + 1j*a[3]
    return np.array([[al, be], [-np.conj(be), np.conj(al)]])

REPORT = []
def rep(s):
    print(s); REPORT.append(s)

def check(name, ok, detail=""):
    rep(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}")
    return ok

# ---------------------------------------------------------------------------
# (a) RS explicit model
# ---------------------------------------------------------------------------
# particle index: (I, s) with I colour 0..3 (3 = lepton), s weak slot 0..3 = (L1, L2, R1, R2)
NP = 16
def pidx(I, s): return 4*I + s
def J_apply(X):
    """J X J^-1 for J(psi,zeta) = (conj zeta, conj psi): returns swap-conj"""
    n = X.shape[0]//2
    P = np.zeros_like(X)
    P[:n,:n] = np.conj(X[n:,n:]); P[n:,n:] = np.conj(X[:n,:n])
    P[:n,n:] = np.conj(X[n:,:n]); P[n:,:n] = np.conj(X[:n,n:])
    return P

def pi_RS(m, qL, qR, Nf=1):
    q = np.zeros((4,4), dtype=complex); q[:2,:2] = qL; q[2:,2:] = qR
    top = np.kron(np.eye(4), q); bot = np.kron(m, np.eye(4))
    Z = np.zeros((16,16))
    blk = np.block([[top, Z],[Z, bot]])
    return np.kron(blk, np.eye(Nf)) if Nf > 1 else blk

gam_p = np.diag([1,1,-1,-1]*4).astype(complex)       # particle: L +1, R -1
gam_a = -gam_p                                         # antiparticle: R +1, L -1
GAMMA = np.block([[gam_p, np.zeros((16,16))],[np.zeros((16,16)), gam_a]])

# T: C^8 = C^4(colour) x C^2(right slot) -> right slots of C^16
T = np.zeros((16, 8))
for I in range(4):
    for a in range(2):
        T[pidx(I, 2+a), 2*I + a] = 1.0

def D_E(phi, H):
    A = np.kron(np.eye(4), np.block([[np.zeros((2,2)), phi],[phi.conj().T, np.zeros((2,2))]]))
    M = T @ H @ T.T
    return np.block([[A, M],[M.conj().T, np.conj(A)]])

def rand_c(*shape): return rng.normal(size=shape) + 1j*rng.normal(size=shape)

rep("=== (a) RS explicit model ===")
# KO-6 signs: J^2 = 1 (swap-conj twice), J gamma = - gamma J, J D = D J
check("J gamma J^-1 = -gamma (KO-6 epsilon''=-1)", norm(J_apply(GAMMA) + GAMMA) < 1e-12)
check("control: J gamma J^-1 = +gamma must be false", not norm(J_apply(GAMMA) - GAMMA) < 1e-12, "(control)")
phi = rand_c(2,2); Hs = rand_c(8,8); Hs = Hs + Hs.T
D = D_E(phi, Hs)
check("D_E Hermitian", norm(D - D.conj().T) < 1e-12)
check("D_E odd", norm(D @ GAMMA + GAMMA @ D) < 1e-12)
check("D_E J-real (H symmetric)", norm(J_apply(D) - D) < 1e-12)
Ha = rand_c(8,8)  # non-symmetric control
check("control: non-symmetric H must break J-reality", norm(J_apply(D_E(phi, Ha)) - D_E(phi, Ha)) > 1e-6, "(control)")

# order zero
def rand_alg():
    return rand_c(4,4), quat(rng.normal(size=4)), quat(rng.normal(size=4))
ok = True
for _ in range(20):
    a = pi_RS(*rand_alg()); b = pi_RS(*rand_alg())
    bo = J_apply(b.conj().T)
    ok &= norm(a @ bo - bo @ a) < 1e-10
check("order zero [pi(a), J pi(b)* J^-1] = 0", ok)
# control: left-right assignment pi_LR (M4 on L slots of particles, quaternions on R slots, as in RA prop:orderzero)
def pi_LR(m, qL, qR):
    # particle space C^16 = colour x weak. Left: m acts on colour of left slots; right: q acts on weak of right slots.
    top = np.zeros((16,16), dtype=complex)
    PL = np.diag([1,1,0,0]).astype(complex); PR = np.diag([0,0,1,1]).astype(complex)
    q = np.zeros((4,4),dtype=complex); q[2:,2:] = qR  # schematic: right weak block
    top = np.kron(m, PL) + np.kron(np.eye(4), q)
    bot = np.conj(top)
    return np.block([[top, np.zeros((16,16))],[np.zeros((16,16)), bot]])
okc = True
for _ in range(5):
    a = pi_LR(*rand_alg()); b = pi_LR(*rand_alg()); bo = J_apply(b.conj().T)
    okc &= norm(a @ bo - bo @ a) < 1e-10
check("control: a left/right support assignment must fail order zero", not okc, "(control)")

# real basis of A_F (dim 40)
def alg_basis():
    B = []
    for i in range(4):
        for j in range(4):
            for c in (1.0, 1j):
                m = np.zeros((4,4),dtype=complex); m[i,j] = c
                B.append((m, np.zeros((2,2)), np.zeros((2,2))))
    for k in range(4):
        e = np.zeros(4); e[k] = 1
        B.append((np.zeros((4,4)), quat(e), np.zeros((2,2))))
    for k in range(4):
        e = np.zeros(4); e[k] = 1
        B.append((np.zeros((4,4)), np.zeros((2,2)), quat(e)))
    return B
BAS = alg_basis()
check("dim_R A_F = 40", len(BAS) == 40)

def equalizer_dim(Dm, pifun=pi_RS):
    PI = [pifun(*b) for b in BAS]
    BO = [J_apply(p.conj().T) for p in PI]
    cols = []
    for p in PI:
        C = Dm @ p - p @ Dm
        v = np.concatenate([(C @ bo - bo @ C).ravel() for bo in BO])
        cols.append(np.concatenate([v.real, v.imag]))
    Mt = np.array(cols).T
    return 40 - matrix_rank(Mt, tol=1e-9)

e_nu = np.zeros(8); e_nu[2*3 + 0] = 1.0                 # colour 3 (lepton), right slot 0 (T3R=+1/2)
H_rank1 = np.outer(e_nu, e_nu).astype(complex)
# Schmidt rank two line l' = (e_2 x r0 + e_3 x r1)/sqrt2 ; Majorana block H = l' l'^T
lp = np.zeros(8); lp[2*2+0] = 1/np.sqrt(2); lp[2*3+1] = 1/np.sqrt(2)
H_rank1_s2 = np.outer(lp, lp).astype(complex)
q1 = quat(np.array([0.7, 0.2, -0.4, 0.3]))
rep("first-order equalizer dims (record RA prop:eq: Dirac 40, Segre Majorana 24, Schmidt-2 Majorana 13, full 24):")
d_dir = equalizer_dim(D_E(q1, np.zeros((8,8))))
d_maj = equalizer_dim(D_E(np.zeros((2,2)), H_rank1))
d_s2 = equalizer_dim(D_E(np.zeros((2,2)), H_rank1_s2))
d_full = equalizer_dim(D_E(q1, H_rank1))
rep(f"   Dirac(quaternion) {d_dir}, Majorana Segre {d_maj}, Majorana Schmidt-2 {d_s2}, full {d_full}")
check("equalizer dims = (40, 24, 13, 24)", (d_dir, d_maj, d_s2, d_full) == (40, 24, 13, 24))
d_gen = equalizer_dim(D_E(rand_c(2,2), np.zeros((8,8))))
rep(f"   (extra) general complex bidoublet alone: {d_gen}")
Hgen = rand_c(8,8); Hgen = Hgen + Hgen.T
rep(f"   (extra) generic symmetric H: {equalizer_dim(D_E(np.zeros((2,2)), Hgen))}")
check("control: equalizer of D_maj with an arbitrary non-Majorana perturbation differs from 24",
      equalizer_dim(D_E(np.zeros((2,2)), H_rank1 + 0.3*np.outer(lp,lp))) != 24, "(control)")

# ---------------------------------------------------------------------------
# gauge trace C: Tr_{H_F} (rho(T^a) rho(T^b)), rho(X) = pi(X) + J pi(X) J^-1, X = i T^a anti-Hermitian
# ---------------------------------------------------------------------------
rep("=== gauge traces (per family, H_F = 32 incl. antiparticles) ===")
def gell_mann_su(n):
    gens = []
    for i in range(n):
        for j in range(i+1, n):
            E = np.zeros((n,n),dtype=complex); E[i,j]=1; E[j,i]=1; gens.append(E/2)
            E = np.zeros((n,n),dtype=complex); E[i,j]=-1j; E[j,i]=1j; gens.append(E/2)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        gens.append(np.diag(d/np.sqrt(2*k*(k+1))).astype(complex))
    return gens
G4 = gell_mann_su(4); G2 = gell_mann_su(2)
for g in G4: assert abs(np.trace(g@g) - 0.5) < 1e-12
def rho(piX): return piX + J_apply(piX)
Z2 = np.zeros((2,2)); Z4 = np.zeros((4,4))
C4 = [np.trace(rho(pi_RS(1j*t, Z2, Z2)) @ rho(pi_RS(1j*t, Z2, Z2))).real for t in G4]
CL = [np.trace(rho(pi_RS(Z4, 1j*t, Z2)) @ rho(pi_RS(Z4, 1j*t, Z2))).real for t in G2]
CR = [np.trace(rho(pi_RS(Z4, Z2, 1j*t)) @ rho(pi_RS(Z4, Z2, 1j*t))).real for t in G2]
rep(f"   -Tr rho(iT)^2 for su(4): {sorted(set(np.round(-np.array(C4),10)))}; su(2)_L: {sorted(set(np.round(-np.array(CL),10)))}; su(2)_R: {sorted(set(np.round(-np.array(CR),10)))}")
check("C per family = 4 for su(4), su(2)_L, su(2)_R (=> C = 12 for N_f = 3)",
      np.allclose(-np.array(C4), 4) and np.allclose(-np.array(CL), 4) and np.allclose(-np.array(CR), 4))
# su(2)_L generators are quaternions: i T^a = i sigma_a/2 is a quaternion (imaginary unit quaternion/2)
for t in G2:
    X = 1j*t
    assert norm(X - quat(np.array([X[0,0].real, X[0,0].imag, X[0,1].real, X[0,1].imag]))) < 1e-12
check("control: particle-only trace (no J doubling) gives 2, not 4",
      not np.allclose(-np.trace(pi_RS(1j*G4[0],Z2,Z2)@pi_RS(1j*G4[0],Z2,Z2)).real*2 - 4, 4), "(control)")
rep(f"   particle-only trace per family su(4): {-np.trace(pi_RS(Z4,Z2,Z2)[:16,:16]).real + -np.trace((rho(pi_RS(1j*G4[0],Z2,Z2))[:16,:16])@(rho(pi_RS(1j*G4[0],Z2,Z2))[:16,:16])).real}")

# ---------------------------------------------------------------------------
# Tr D^2, Tr D^4 on the composite cone, general (phi, H) formulas
# ---------------------------------------------------------------------------
rep("=== finite traces ===")
def H_of_X(X):
    H = np.zeros((8,8), dtype=complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    H[2*I+a, 2*J+b] = X[J,a]*X[I,b]
    return H
okA = okB = True
for _ in range(10):
    al, be = rand_c(2)
    ph = np.array([[al, be],[-np.conj(be), np.conj(al)]])
    X = rand_c(4,2)
    H = H_of_X(X)
    Dm = D_E(ph, H)
    u = 0.5*np.trace(ph.conj().T@ph).real
    Q = X.conj().T @ X; z = np.trace(Q).real; p2 = np.trace(Q@Q).real
    t2 = np.trace(Dm@Dm).real; t4 = np.trace(Dm@Dm@Dm@Dm).real
    okA &= abs(t2 - (32*u + 2*z**2)) < 1e-8*max(1,t2)
    okB &= abs(t4 - (32*u**2 + 8*u*z**2 + 2*p2**2)) < 1e-8*max(1,t4)
    # shape identities
    x2, y2 = np.linalg.svd(X, compute_uv=False)**2
    tk = np.sort(np.linalg.svd(H, compute_uv=False))
    okA &= np.allclose(np.sort(tk[tk>1e-9]), np.sort([x2, y2, np.sqrt(x2*y2), np.sqrt(x2*y2)]))
check("Tr D^2 = 32u + 2z^2 on the cone (and Takagi values x^2, y^2, xy, xy)", okA)
check("Tr D^4 = 32u^2 + 8uz^2 + 2p2^2 on the cone", okB)
check("control: Tr D^4 with cross term 4uz^2 must fail",
      abs(np.trace(np.linalg.matrix_power(D_E(quat(np.ones(4)), H_of_X(np.ones((4,2)))),4)).real
          - (32*4**2 + 4*4*(8)**2 + 2*(np.trace((np.ones((2,4))@np.ones((4,2)))@(np.ones((2,4))@np.ones((4,2)))).real)**2)) > 1e-6, "(control)")
# general complex bidoublet and linear H:
ph = rand_c(2,2); H = rand_c(8,8); H = H+H.T; Dm = D_E(ph, H)
t2 = np.trace(Dm@Dm).real
pred2 = 2*4*2*np.trace(ph.conj().T@ph).real + 2*np.trace(H.conj().T@H).real
rep(f"   general: Tr D^2 = {t2:.6f}, 16 tr(phi^dag phi) + 2 tr(H^dag H) = {pred2:.6f}")
check("general Tr D^2 = 16 tr(phi^dag phi) + 2 tr(H^dag H)", abs(t2-pred2) < 1e-8*t2)

# ---------------------------------------------------------------------------
# (b) RA Clifford model
# ---------------------------------------------------------------------------
rep("=== (b) RA Clifford model ===")
g6 = [kron(s1,s0,s0), kron(s2,s0,s0), kron(s3,s1,s0), kron(s3,s2,s0), kron(s3,s3,s1), kron(s3,s3,s2)]
g4 = [1j*kron(s1,s0), 1j*kron(s2,s0), 1j*kron(s3,s1), 1j*kron(s3,s2)]
chi6 = 1j*g6[0]@g6[1]@g6[2]@g6[3]@g6[4]@g6[5]
chi4 = g4[0]@g4[1]@g4[2]@g4[3]
I8 = np.eye(8); I4 = np.eye(4)
Gam = [np.kron(g, I4) for g in g6] + [np.kron(chi6, g) for g in g4]
ok = all(norm(Gam[a]@Gam[b] + Gam[b]@Gam[a] - 2*(1 if a<=5 else -1)*(a==b)*np.eye(32)) < 1e-12 for a in range(10) for b in range(10))
check("Cl(6,4) relations Gamma_a Gamma_b + Gamma_b Gamma_a = 2 G_ab", ok)
chip = np.kron(chi6, I4); chim = np.kron(I8, chi4); gF = chip@chim
check("gamma_F = i Gamma_0...Gamma_9", norm(gF - 1j*np.linalg.multi_dot(Gam)) < 1e-12)
# solve U conj(Gamma_a) = Gamma_a U  (J = U o conj with J Gamma J^-1 = +Gamma)
def solve_J(sign):
    rows = []
    for Gm in Gam:
        # vec(U Gb - sign*Gm U) = (Gb^T x 1 - sign*1 x Gm) vec(U)  (column-major vec)
        Gb = np.conj(Gm)
        rows.append(np.kron(Gb.T, np.eye(32)) - sign*np.kron(np.eye(32), Gm))
    A = np.vstack(rows)
    _, sv, vh = np.linalg.svd(A)
    v = vh[-1].conj()
    assert sv[-1] < 1e-9 and sv[-2] > 1e-6
    U = v.reshape(32,32, order='F')
    U = U/np.sqrt(np.trace(U.conj().T@U).real/32)
    return U
Up = solve_J(+1)
Jsq = Up @ np.conj(Up)
check("J_+ unitary", norm(Up.conj().T@Up - np.eye(32)) < 1e-9)
c = Jsq[0,0]
check("J_+^2 = +1 (up to phase choice: U conj(U) = +1)", norm(Jsq - np.eye(32)) < 1e-9, f"(U conj U)[0,0] = {c:.4f}")
check("J_+ gamma_F = - gamma_F J_+", norm(Up@np.conj(gF) + gF@Up) < 1e-9)
check("J_+ anticommutes with chi_+ and commutes with chi_-", norm(Up@np.conj(chip) + chip@Up) < 1e-9 and norm(Up@np.conj(chim) - chim@Up) < 1e-9)
def JC(X): return Up @ np.conj(X) @ Up.conj().T     # J X J^-1
def Jv(v): return Up @ np.conj(v)
# projectors
P4 = (np.eye(32)+chip)/2; P4b = (np.eye(32)-chip)/2
# Cl^0(V+) on C^8: span of even products; take basis gamma_i gamma_j (i<j) and 1 and products of 4, 6
from itertools import combinations
even6 = [np.eye(8, dtype=complex)]
for k in (2,4,6):
    for S in combinations(range(6), k):
        even6.append(np.linalg.multi_dot([g6[i] for i in S]) if k>1 else g6[S[0]])
even4 = [np.eye(4, dtype=complex)]
for k in (2,4):
    for S in combinations(range(4), k):
        even4.append(np.linalg.multi_dot([g4[i] for i in S]))
check("real dims: Cl^0(V+) = 32, Cl^0(V-) = 8", len(even6) == 32 and len(even4) == 8)
def pi_CC(cm, cq):
    mh = sum(c*e for c,e in zip(cm, even6)); qh = sum(c*e for c,e in zip(cq, even4))
    return P4b @ np.kron(mh, I4) + P4 @ np.kron(I8, qh)
BAS_CC = []
for k in range(32):
    e = np.zeros(32); e[k] = 1; BAS_CC.append((e, np.zeros(8)))
for k in range(8):
    e = np.zeros(8); e[k] = 1; BAS_CC.append((np.zeros(32), e))
def equalizer_dim_CC(Dm, Jfun):
    PI = [pi_CC(*b) for b in BAS_CC]
    BO = [Jfun(p.conj().T) for p in PI]
    cols = []
    for p in PI:
        C = Dm@p - p@Dm
        v = np.concatenate([(C@bo - bo@C).ravel() for bo in BO]); cols.append(np.concatenate([v.real, v.imag]))
    return 40 - matrix_rank(np.array(cols).T, tol=1e-9)
ok = True
for _ in range(10):
    a = pi_CC(rng.normal(size=32), rng.normal(size=8)); b = pi_CC(rng.normal(size=32), rng.normal(size=8))
    bo = JC(b.conj().T); ok &= norm(a@bo - bo@a) < 1e-9
check("Clifford model: order zero holds for pi_CC with J_+", ok)
def pi_LRc(cm, cq):
    mh = sum(c*e for c,e in zip(cm, even6)); qh = sum(c*e for c,e in zip(cq, even4))
    PL = (np.eye(32)+chim)/2; PR = (np.eye(32)-chim)/2
    return PL @ np.kron(mh, I4) + PR @ np.kron(I8, qh)
ok = True
for _ in range(5):
    a = pi_LRc(rng.normal(size=32), rng.normal(size=8)); b = pi_LRc(rng.normal(size=32), rng.normal(size=8))
    bo = JC(b.conj().T); ok &= norm(a@bo - bo@a) < 1e-9
check("control: pi_LR fails order zero in the Clifford model", not ok, "(control)")
# Dirac and Majorana blocks
y = rng.normal(size=4)
Ddir = 1j*sum(y[b]*np.kron(I8, g4[b]) for b in range(4))
check("D_dir Hermitian, odd, J_+-real", norm(Ddir-Ddir.conj().T)<1e-12 and norm(Ddir@gF+gF@Ddir)<1e-12 and norm(JC(Ddir)-Ddir)<1e-9)
check("D_dir^2 = |y|^2 1 (quaternionic bidoublet)", norm(Ddir@Ddir - (y@y)*np.eye(32)) < 1e-9)
# l in (4,1,2): chi6=+1 colour vector, chi4=-1 weak vector
w6, V6 = np.linalg.eigh(chi6); w4, V4 = np.linalg.eigh(chi4)
c4 = V6[:, w6 > 0][:, 0]; r2 = V4[:, w4 < 0][:, 0]
ell = np.kron(c4, r2)
Dmaj = np.outer(Jv(ell), ell.conj()) + np.outer(ell, Jv(ell).conj())
check("D_maj Hermitian, odd, J_+-real", norm(Dmaj-Dmaj.conj().T)<1e-12 and norm(Dmaj@gF+gF@Dmaj)<1e-12 and norm(JC(Dmaj)-Dmaj)<1e-9)
c4b = V6[:, w6 > 0][:, 1]; r2b = V4[:, w4 < 0][:, 1]
ell2 = (np.kron(c4, r2) + np.kron(c4b, r2b))/np.sqrt(2)
Dmaj2 = np.outer(Jv(ell2), ell2.conj()) + np.outer(ell2, Jv(ell2).conj())
dd = equalizer_dim_CC(Ddir, JC); dm = equalizer_dim_CC(Dmaj, JC); d2 = equalizer_dim_CC(Dmaj2, JC); df = equalizer_dim_CC(Ddir+Dmaj, JC)
rep(f"   Clifford-model equalizer dims: Dirac {dd}, Segre Majorana {dm}, Schmidt-2 {d2}, full {df}")
check("Clifford-model equalizer dims = (40, 24, 13, 24)", (dd, dm, d2, df) == (40, 24, 13, 24))
# spectra cross-check between the two models
ev_c = np.sort(eigvalsh((Ddir+Dmaj)@(Ddir+Dmaj)))
yq = quat(np.array([y[0], y[1], y[2], y[3]]))  # any quaternion with |q|^2 = |y|^2
ev_r = np.sort(eigvalsh(D_E(yq, H_rank1)@D_E(yq, H_rank1)))
check("spec D_F^2 equal in the two models (Dirac |y|, Majorana unit)", np.allclose(ev_c, ev_r, atol=1e-9))
rep(f"   spec D_F^2 distinct values: {np.unique(np.round(ev_c, 8))}")

with open(__file__.replace('.py', '_output.txt'), 'w') as fh:
    fh.write("\n".join(REPORT) + "\n")
