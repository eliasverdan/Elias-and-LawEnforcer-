"""r_jor_matrix_model.py -- referee check of Test JOR's decisive computations, in Boyle-Farnsworth's own 8 x 8 picture
(31 Oct 2026). Not the test's construction: no C^16 + C^16 basis, no Clifford module, no copied code.

H_F = block-off-diagonal complex 8 x 8 matrices Psi = [[0, P], [Q, 0]] (BF eq. (4)/(17)): P = Psi_UR (rows weak
L1, L2, R1, R2; columns colour 1..4, colour 4 = lepton), Q = Psi_LL (rows colour, columns weak). C^32 = vec(P) + vec(Q).
 - algebra elements A = diag(cL, cR | c4) (BF eq. (15)); left multiplication A Psi, right multiplication Psi A;
 - Jordan action L(a) Psi = (A Psi + Psi A)/2 for Hermitian a (BF: anticommutator on Psi);
 - J Psi = Psi^dag (BF p.6); grading gamma of BF eq. (8);
 - associative action of A_PS = H_L + H_R + M4(C) (quaternions as 2 x 2 complex matrices): left multiplication;
 - D_F menu: Majorana block M = sum_ab H_ab |J r_a><r_b| (r_a = particle R state, a = 2 i + t) plus M^dag;
   colour-universal bidoublet P_L <- phi P_R plus its Hermitian conjugate and J-image.
Computed: Jordan commutant dims, associative commutant dims, first order wrt A_PS (K1), Grothendieck order one wrt
the Jordan action (K2) and its symmetric part (K2s), the Jacobi consequence of K2, the F2 span and its PS closure F3.
Writes r_jor_matrix_model_output.txt.
"""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = open(os.path.join(HERE, 'r_jor_matrix_model_output.txt'), 'w', encoding='utf-8')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')
    OUT.flush()


rng = np.random.default_rng(7350)
I4 = np.eye(4)
NV = 32


def iP(w, c):
    return 4 * w + c


def iQ(c, w):
    return 16 + 4 * c + w


def left(A):
    """Psi -> A Psi for A = diag(Wk (4x4 weak), C4 (4x4 colour))."""
    Wk, C4 = A
    X = np.zeros((NV, NV), complex)
    X[:16, :16] = np.kron(Wk, I4)          # P -> Wk P
    X[16:, 16:] = np.kron(C4, I4)          # Q -> C4 Q
    return X


def right(A):
    Wk, C4 = A
    X = np.zeros((NV, NV), complex)
    X[:16, :16] = np.kron(I4, C4.T)        # P -> P C4
    X[16:, 16:] = np.kron(I4, Wk.T)        # Q -> Q Wk
    return X


Cmat = np.zeros((NV, NV))
for w in range(4):
    for c in range(4):
        Cmat[iP(w, c), iQ(c, w)] = 1
        Cmat[iQ(c, w), iP(w, c)] = 1


def Jop(X):
    return Cmat @ np.conj(X) @ Cmat.T


gamma = np.diag([(-1 if w < 2 else 1) for w in range(4) for c in range(4)] +
                [(1 if w < 2 else -1) for c in range(4) for w in range(4)]).astype(complex)


def blk(cL, cR):
    Wk = np.zeros((4, 4), complex)
    Wk[:2, :2] = cL
    Wk[2:, 2:] = cR
    return Wk


def herm_basis(n):
    B = []
    for i in range(n):
        E = np.zeros((n, n), complex); E[i, i] = 1; B.append(E)
        for j in range(i + 1, n):
            E = np.zeros((n, n), complex); E[i, j] = E[j, i] = 1; B.append(E)
            E = np.zeros((n, n), complex); E[i, j] = -1j; E[j, i] = 1j; B.append(E)
    return B


Z2, Z4 = np.zeros((2, 2), complex), np.zeros((4, 4), complex)
JB = ([(blk(b, Z2), Z4) for b in herm_basis(2)] + [(blk(Z2, b), Z4) for b in herm_basis(2)]
      + [(blk(Z2, Z2), b) for b in herm_basis(4)])                       # 24 real
Lops = [0.5 * (left(A) + right(A)) for A in JB]
quat = [np.eye(2), 1j * np.array([[0, 1], [1, 0]]), 1j * np.array([[0, -1j], [1j, 0]]), 1j * np.diag([1, -1])]
M4b = []
for i in range(4):
    for j in range(4):
        for cc in (1, 1j):
            E = np.zeros((4, 4), complex); E[i, j] = cc; M4b.append(E)
APS = [(blk(q, Z2), Z4) for q in quat] + [(blk(Z2, q), Z4) for q in quat] + [(blk(Z2, Z2), E) for E in M4b]   # 40
piA = [left(A) for A in APS]
JpiA = [Jop(p) for p in piA]


def pR(a):
    i, t = divmod(a, 2)
    return iP(2 + t, i)


def qR(a):
    i, t = divmod(a, 2)
    return iQ(i, 2 + t)


def D_maj(H):
    D = np.zeros((NV, NV), complex)
    for a in range(8):
        for b in range(8):
            D[qR(a), pR(b)] += H[a, b]
    return D + D.conj().T


def D_yuk(phi):
    Y = np.zeros((NV, NV), complex)
    for s in range(2):
        for t in range(2):
            for c in range(4):
                Y[iP(s, c), iP(2 + t, c)] += phi[s, t]
    Z = Y + Y.conj().T
    return Z + Jop(Z)


def mx(X):
    return float(np.max(np.abs(X)))


Hr = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)); Hr = (Hr + Hr.T) / 2
ph = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
Dt = D_maj(Hr) + D_yuk(ph)
sv = np.linalg.svd(Hr, compute_uv=False)
say(f'[model] J^2 = 1: {np.allclose(Cmat @ Cmat, np.eye(NV))}; J gamma = -gamma J: {np.allclose(Jop(gamma), -gamma)}; '
    f'D Hermitian {np.allclose(Dt, Dt.conj().T)}, J-real {np.allclose(Jop(Dt), Dt)}, odd {np.allclose(Dt @ gamma, -gamma @ Dt)}; '
    f'spec D_maj(H) = +-Takagi + 16 zeros: {np.allclose(np.sort(np.linalg.eigvalsh(D_maj(Hr))), np.sort(np.r_[sv, -sv, np.zeros(16)]))}')
say(f'[model] L(a) Hermitian {all(np.allclose(L, L.conj().T) for L in Lops)}, J-real {all(np.allclose(Jop(L), L) for L in Lops)}, '
    f'commutes with gamma {all(np.allclose(L @ gamma, gamma @ L) for L in Lops)} (BF condition (iii)); '
    f'kernel element (1_2, 1_2 | -1_4): |L| = {mx(0.5 * (left((np.eye(4), -I4)) + right((np.eye(4), -I4))))}')


def real_null_dim(cols):
    """dim_R of {c in R^m : sum_k c_k X_k = 0}, X_k complex arrays."""
    A = np.array([np.r_[np.real(X).ravel(), np.imag(X).ravel()] for X in cols]).T
    s = np.linalg.svd(A, compute_uv=False)
    return A.shape[1] - int(np.sum(s > 1e-9 * s[0]))


def jordan_commutant(D):
    return real_null_dim([D @ L - L @ D for L in Lops])


def assoc_commutant(D):
    return real_null_dim([D @ p - p @ D for p in piA])


e = np.eye(8)
c4l = np.eye(4)[3]
up, dn = np.eye(2)[0], np.eye(2)[1]
v = lambda c, r: np.kron(c, r).astype(complex)
wE = (v(c4l, up) + v(np.eye(4)[0], dn)) / np.sqrt(2)
REF = {'D5': np.outer(v(c4l, up), v(c4l, up)), 'E': np.outer(wE, wE), 'S8': np.eye(8) / np.sqrt(8),
       'Sinv_dec': np.kron(np.outer(c4l, c4l), np.eye(2)) / np.sqrt(2)}
say('\n=== commutants (dim_R; Jordan: of the 24-dim J incl. the trivially acting kernel element; associative: of the 40-dim A_PS)')
for k, H in REF.items():
    D = D_maj(H)
    say(f'  {k:9s}: Jordan {jordan_commutant(D):2d}   associative {assoc_commutant(D):2d}')
for t in range(3):
    w = rng.normal(size=8) + 1j * rng.normal(size=8); w /= np.linalg.norm(w)
    say(f'  random rank one #{t}: Jordan {jordan_commutant(D_maj(np.outer(w, w)))}   associative {assoc_commutant(D_maj(np.outer(w, w)))}')
say('  report (JOR/REPORT.txt l.46-47, l.147): Jordan D5 16, E 13, S8 17, Sinv_dec 17; associative D5 24, E 13, Sinv_dec 23')

say('\n=== linear conditions on the 80-direction menu (72 Majorana + 8 bidoublet real directions)')
menu = []
for a in range(8):
    for b in range(a, 8):
        for cc in (1, 1j):
            E = np.zeros((8, 8), complex); E[a, b] += cc; E[b, a] += cc if a != b else 0
            if a == b:
                E[a, a] = cc
            menu.append(D_maj(E))
for s in range(2):
    for t in range(2):
        for cc in (1, 1j):
            P_ = np.zeros((2, 2), complex); P_[s, t] = cc
            menu.append(D_yuk(P_))
menu = np.array(menu)
assert len(menu) == 80


def solution_dims(pairs):
    G = np.zeros((80, 80))
    for A, B in pairs:
        X = menu @ A - A @ menu
        R = X @ B - B @ X
        Rf = R.reshape(80, -1)
        G += np.real(Rf.conj() @ Rf.T)
    def nul(Gs):
        ev = np.linalg.eigvalsh(Gs)
        return int(np.sum(ev < 1e-10 * max(ev[-1], 1e-300)))
    return nul(G), nul(G[:72, :72]), nul(G[72:, 72:])


k1 = solution_dims([(A, B) for A in piA for B in JpiA])
say(f'  K1 first order wrt A_PS [[D, pi(a)], J pi(b) J^-1] = 0: total {k1[0]}, Majorana {k1[1]} of 72, bidoublet {k1[2]} of 8')
k2 = solution_dims([(A, B) for A in Lops for B in Lops])
say(f'  K2 Grothendieck order one [[D, L(a)], L(b)] = 0: total {k2[0]}, Majorana {k2[1]} of 72, bidoublet {k2[2]} of 8')
pairs_s = []
for i in range(24):
    for j in range(i, 24):
        pairs_s.append((Lops[i], Lops[j], Lops[j], Lops[i]))
G = np.zeros((80, 80))
for A, B, A2, B2 in pairs_s:
    X = menu @ A - A @ menu
    R = X @ B - B @ X
    X2 = menu @ A2 - A2 @ menu
    R = R + X2 @ B2 - B2 @ X2
    Rf = R.reshape(80, -1)
    G += np.real(Rf.conj() @ Rf.T)
ev = np.linalg.eigvalsh(G)
say(f'  K2s symmetric part: total {int(np.sum(ev < 1e-10 * ev[-1]))} of 80')
# Jacobi: [[D,La],Lb] - [[D,Lb],La] = [D,[La,Lb]], so K2 implies [D, X] = 0 for X in span [La, Lb] (the PS generators)
comms = [Lops[i] @ Lops[j] - Lops[j] @ Lops[i] for i in range(24) for j in range(i + 1, 24)]
G = np.zeros((80, 80))
for Xc in comms:
    R = menu @ Xc - Xc @ menu
    Rf = R.reshape(80, -1)
    G += np.real(Rf.conj() @ Rf.T)
ev = np.linalg.eigvalsh(G)
A_ = np.array([np.r_[np.real(X).ravel(), np.imag(X).ravel()] for X in comms])
say(f'  Jacobi consequence of K2: menu directions commuting with all [L(a), L(b)] (real span {np.linalg.matrix_rank(A_, tol=1e-9)} '
    f'= the PS Lie algebra): {int(np.sum(ev < 1e-10 * ev[-1]))} of 80  => K2 can only keep PS-singlet D_F, and the menu has none')
say('  report (l.48-50, l.142-144): K1 Majorana 0 of 72, bidoublet 8 of 8; K2 0 of 80; K2s 0 of 80')

say('\n=== fluctuations at the nu_R seed (D5): F2 = span of L(a)[D0, L(b)] Hermitised and J-symmetrised; F3 = PS closure')
D0 = D_maj(REF['D5'])
hs, rest = [], 0.0
for A in Lops:
    for B in Lops:
        X = A @ (D0 @ B - B @ D0)
        X = X + X.conj().T
        X = 0.5 * (X + Jop(X))
        h = np.array([[X[qR(a), pR(b)] for b in range(8)] for a in range(8)])
        Xr = X - D_maj(h)
        rest = max(rest, mx(Xr))
        hs.append(h)


def P10(H):
    t = H.reshape(4, 2, 4, 2)
    return ((t + t.transpose(2, 1, 0, 3)) / 2).reshape(8, 8)


def rspan(mats):
    A = np.array([np.r_[np.real(m).ravel(), np.imag(m).ravel()] for m in mats])
    s = np.linalg.svd(A, compute_uv=False)
    return int(np.sum(s > 1e-9 * s[0])), A


dF2, A2 = rspan(hs)
sym_dev = max(mx(h - h.T) for h in hs)
d10 = rspan([P10(h) for h in hs])[0]
d6 = rspan([h - P10(h) for h in hs])[0]
say(f'  F2: real span {dF2} of 72 (decuplet part {d10}, sextet part {d6}); symmetric (dev {sym_dev:.0e}); '
    f'remainder outside the Majorana block {rest:.0e}')
# PS closure: H -> W H W^T, W = V (x) conj(U_R), V in SU(4), U_R in SU(2)


def rand_su(n):
    Zm = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, R = np.linalg.qr(Zm)
    Q = Q @ np.diag(np.diag(R) / np.abs(np.diag(R)))
    return Q / np.linalg.det(Q) ** (1 / n)


u_, s_, vt_ = np.linalg.svd(A2, full_matrices=False)
basis = [(vt_[k, :64] + 1j * vt_[k, 64:]).reshape(8, 8) for k in range(dF2)]
cur = list(basis)
dims = [dF2]
for it in range(6):
    new = list(cur)
    for _ in range(4):
        Wm = np.kron(rand_su(4), np.conj(rand_su(2)))
        new += [Wm @ h @ Wm.T for h in cur]
    d, An = rspan(new)
    u_, s_, vt_ = np.linalg.svd(An, full_matrices=False)
    cur = [(vt_[k, :64] + 1j * vt_[k, 64:]).reshape(8, 8) for k in range(d)]
    dims.append(d)
say(f'  F3: span after successive PS closures: {dims}  (report l.164-166: F2 30 = 24 + 6, F3 72)')
# PS orbit span of the seed (F1)
orb = []
for _ in range(200):
    Wm = np.kron(rand_su(4), np.conj(rand_su(2)))
    orb.append(Wm @ REF['D5'] @ Wm.T)
say(f'  F1: real span of the PS orbit of the seed: {rspan(orb)[0]} (report l.163: 60 = (10,1,3))')
OUT.close()
