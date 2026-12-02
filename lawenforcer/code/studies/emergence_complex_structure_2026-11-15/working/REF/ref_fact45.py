# ref_fact45.py - Referee of Scoping EMJ. Fact 4 (E1 dimension count, non-fixing), Fact 5 (E2 rows: Kaehler, Weyl
# pair), Fact 6 (a J is not PS-invariant).
import numpy as np, itertools
from collections import Counter
from ref_common import *

rng = np.random.default_rng(42)
np.set_printoptions(precision=4, suppress=True, linewidth=140)
ROTf = [to_f(rho(X)) for X in ROT]


def stab_dim(J, gens):
    M = np.array([(G @ J - J @ G).ravel() for G in gens]).T
    return len(gens) - rank(M)


def so_basis(form):
    """Basis of {X : X^T form + form X = 0} (real, f-coords)."""
    n = form.shape[0]; out = []
    for i in range(n):
        for j in range(i + 1, n):
            A = np.zeros((n, n)); A[i, j] = 1; A[j, i] = -1
            out.append(np.linalg.inv(form) @ A)        # X = form^-1 A, A antisymmetric
    return out


so64 = so_basis(EPS); so10 = so_basis(np.eye(10))
k_ = [X for X in so64 if np.linalg.norm(X[:6, 6:]) < 1e-12]
print("=" * 100)
print("4a. Dimension count for the D5-class J (and Fact 6: a J is not PS-invariant)")
print("=" * 100)
print(f"  dim so(6,4) = {len(so64)}, dim k = so(6)+so(4) = {len(k_)}")
s_k, s_64, s_10 = stab_dim(JREF, k_), stab_dim(JREF, so64), stab_dim(JREF, so10)
print(f"  dim stab_k(J) = {s_k} -> PS-orbit dim {len(k_) - s_k};  dim stab_so(6,4)(J) = {s_64} -> orbit {45 - s_64};"
      f"  dim stab_so(10)(J) at T = {s_10} -> orbit {45 - s_10}")
chk("PS-orbit = CP^3 x CP^1 (6 + 2 = 8); O(6,4)/U(3,2) and SO(10)/U(5) components of dim 20",
    len(k_) - s_k == 8 and 45 - s_64 == 20 and 45 - s_10 == 20)
chk("Fact 6: a D5-class J is not PS-invariant (stab_k(J) = u(3)+u(2), dim 13 < 21)", s_k == 13)

print("\n" + "=" * 100)
print("4b. Non-fixing: commutants (real) of SO(3)_u on V_L and of SO(4)_E on V_T")
print("=" * 100)


def commutant(gens, n=10):
    rows = []
    for G in gens:
        rows.append(np.array([(G @ E - E @ G).ravel() for E in [np.eye(n)[:, [i]] @ np.eye(n)[[j], :]
                                                                    for i in range(n) for j in range(n)]]).T)
    ns = nullspace(np.vstack(rows))
    return [ns[:, k].reshape(n, n) for k in range(ns.shape[1])]


comm3 = commutant(ROTf)
w3 = np.linalg.eigvalsh(-sum(R @ R for R in ROTf))
print(f"  SO(3)_u on V_L: Casimir multiplicities {dict(Counter(np.round(w3, 6)))}; dim commutant {len(comm3)}")
print("  [A] an invariant J preserves the Casimir eigenspaces of dims 5 and 3 (odd): impossible (record Test 3).")
# SO(4)_E on V_T: real basis of V_T in f-coords: f1..f6, i f7..i f10
BT = np.hstack([np.eye(10)[:, :6], 1j * np.eye(10)[:, 6:]])
KEf = [to_f(rho(X)) for X in KE]
gensT = [np.linalg.inv(BT) @ X @ BT for X in ROTf + KEf]
print(f"  SO(4)_E generators are real on V_T: max imaginary part {max(np.abs(np.imag(G)).max() for G in gensT):.1e}")
gensT = [np.real(G) for G in gensT]
commT = commutant(gensT)
wT = np.linalg.eigvalsh(-sum(G @ G for G in gensT))
print(f"  SO(4)_E on V_T: Casimir multiplicities {dict(Counter(np.round(wT, 6)))}; dim real commutant {len(commT)}")
okJ = True
for _ in range(2000):
    c = rng.normal(size=len(commT)); A = sum(ci * Ci for ci, Ci in zip(c, commT))
    okJ &= np.linalg.norm(A @ A + np.eye(10)) > 1e-3
chk("no element of the SO(4)_E commutant on V_T squares to -1 (commutant = R P9 + R P1)", okJ and len(commT) == 2)

print("\n" + "=" * 100)
print("5a. Kaehler row: I = L_tau,x + L_y,z (self-dual), u = e_tau")
print("=" * 100)
Dm = np.diag([-1j, 1, 1, 1])     # x_L = D x_E  (t = -i tau)


def Leu(a, b):
    M = np.zeros((4, 4), complex); M[a, b] = -1; M[b, a] = 1     # L_ab: e_a -> e_b, e_b -> -e_a
    return Dm @ M @ np.linalg.inv(Dm)


SD = [Leu(0, 1) + Leu(2, 3), Leu(0, 2) + Leu(3, 1), Leu(0, 3) + Leu(1, 2)]
ASD = [Leu(0, 1) - Leu(2, 3), Leu(0, 2) - Leu(3, 1), Leu(0, 3) - Leu(1, 2)]
I_L = SD[0]
chk("[SD_i, ASD_j] = 0 (in Lorentzian components)", max(np.linalg.norm(a @ b - b @ a) for a in SD for b in ASD) < 1e-12)
chk("I^2 = -1 on C^4", np.linalg.norm(I_L @ I_L + np.eye(4)) < 1e-12)
rI = to_f(rho(I_L))
chk("rho(I) in so(G_C)", np.linalg.norm(rI.T @ EPS + EPS @ rI) < 1e-12)
evI = np.linalg.eigvals(rI)
print(f"  eigenvalues of rho(I): {dict(Counter(np.round(evI, 6)))}")
w_, V_ = np.linalg.eig(rI)
Wanti = V_[:, np.abs(w_) > 1e-6]; Winv = V_[:, np.abs(w_) < 1e-6]


def real_pts(W, c):
    cols = []
    for k in range(W.shape[1]):
        v = W[:, k]; cols += [v + c(v), 1j * (v - c(v))]
    M = np.array(cols).T
    u, s, vh = np.linalg.svd(M)
    r = int((s > 1e-8 * s[0]).sum())
    # pick r independent real vectors
    out = []
    for k in range(M.shape[1]):
        trial = np.array(out + [M[:, k]]).T
        if rank(trial) > len(out):
            out.append(M[:, k])
        if len(out) == r:
            break
    return np.array(out).T


for name, W in (("V_I^anti", Wanti), ("V_I^inv", Winv)):
    for sl, c in (("E", cE), ("T", cT)):
        B = real_pts(W, c)
        Gm = B.T @ EPS @ B
        print(f"  {name} (dim {W.shape[1]}): G on its {sl}-real points: inertia {inertia(np.real(Gm))}, max |Im| {np.abs(np.imag(Gm)).max():.1e}")
print(f"  dim_C(V_I^anti cap V+) = {12 - rank(np.hstack([Wanti, np.eye(10)[:, :6]])) - 0 if False else Wanti.shape[1] + 6 - rank(np.hstack([Wanti, np.eye(10)[:, :6]]))},"
      f" (cap V-) = {Wanti.shape[1] + 4 - rank(np.hstack([Wanti, np.eye(10)[:, 6:]]))};"
      f" V_I^inv cap V+ = {Winv.shape[1] + 6 - rank(np.hstack([Winv, np.eye(10)[:, :6]]))},"
      f" cap V- = {Winv.shape[1] + 4 - rank(np.hstack([Winv, np.eye(10)[:, 6:]]))};  ||[rho(I), R]|| = {np.linalg.norm(rI @ EPS - EPS @ rI):.3f}")
Jn = rI / 2
P_anti = Wanti @ np.linalg.pinv(Wanti)
chk("J_nat = rho(I)/2 squares to -1 on V_I^anti", np.linalg.norm((Jn @ Jn + np.eye(10)) @ Wanti) < 1e-10)
# U(2) = U(1)_I x SU(2)_- commutant inside so(G_C)
u2 = [rI] + [to_f(rho(A)) for A in ASD]
soC = so_basis(EPS)
rows = [np.array([(G @ X - X @ G).ravel() for X in soC]).T for G in u2]
ns = nullspace(np.vstack(rows))
comm_u2 = [sum(ns[k, j] * soC[k] for k in range(len(soC))) for j in range(ns.shape[1])]
print(f"  commutant of rho(u(2)) in so(G_C): complex dim {len(comm_u2)}; proportional to rho(I): "
      f"{all(rank(np.array([c.ravel(), rI.ravel()]).T) == 1 for c in comm_u2)}; rho(I) on V_I^inv: {np.linalg.norm(rI @ Winv):.1e}")
print("  => no U(2)-invariant G-compatible J on V (the commutant vanishes on V_I^inv).")
# with u: the stabiliser of (u, I) in SO(4)_E is the rotation about n = I u; count invariant D5-class J's
n_vec = np.real(np.linalg.inv(Dm) @ I_L @ Dm @ np.array([1.0, 0, 0, 0]))
print(f"  I u (Euclidean components) = {n_vec}  -> axis n = Iu (x axis)")
stab_uI = [R for R, X in zip(ROTf, ROT) if np.linalg.norm(X @ I_L - I_L @ X) < 1e-12]
print(f"  rotations in SO(3)_u commuting with I: {len(stab_uI)} (the rotation about x)")
Rx = stab_uI[0]
w2, V2 = np.linalg.eigh(-(Rx @ Rx))
choices = []
for val in sorted(set(np.round(w2, 6))):
    cols = V2[:, np.abs(w2 - val) < 1e-6]
    for sl in (slice(0, 6), slice(6, 10)):
        sub = cols[:, np.linalg.norm(cols[sl, :], axis=0) > 0.5]
        if sub.shape[1]:
            q, _ = np.linalg.qr(sub); a, b = q[:, 0], q[:, 1]
            Jb = np.outer(b, a) - np.outer(a, b); choices.append([Jb, -Jb])
cnt = Counter()
for signs in itertools.product([0, 1], repeat=len(choices)):
    J = sum(choices[k][signs[k]] for k in range(len(choices)))
    if np.linalg.norm(J @ J + np.eye(10)) < 1e-10 and is_orth(J) and np.linalg.norm(J @ Rx - Rx @ J) < 1e-10:
        s = pure_spinor(plus_i_space(J))[:, 0]
        cnt[(classes(s)[1:], tuple(np.round((J @ np.eye(10)[:, 9])[6:9], 3)))] += 1
print(f"  SO(2)_n-invariant D5-type J's (n = x): {sum(cnt.values())}; per (class, J g^): {dict(cnt)}")
print("  => u + I fixes D5's class up to discrete choices (4 per class with n = +Iu oriented): an axis datum.")

print("\n" + "=" * 100)
print("5b. Weyl-pair row: T^2 = U(1)_P1 x U(1)_P2, P1 = (tau,x), P2 = (y,z); extremal fibre spinors")
print("=" * 100)
S1 = spin(to_f(rho(Leu(0, 1)))); S2 = spin(to_f(rho(Leu(2, 3))))
chk("[S(P1), S(P2)] = 0", np.linalg.norm(S1 @ S2 - S2 @ S1) < 1e-10)
P16 = np.linalg.eigh(CHI)[1][:, np.abs(np.linalg.eigh(CHI)[0] - 1) < 1e-6]
Hc = P16.conj().T @ (S1 + np.pi * S2) @ P16          # generic combination: joint eigenbasis
wq, Vq = np.linalg.eig(Hc)
vecs = P16 @ Vq
weights = []
for k in range(16):
    v = vecs[:, k]; v = v / np.linalg.norm(v)
    q1 = np.vdot(v, S1 @ v) / 1j; q2 = np.vdot(v, S2 @ v) / 1j
    weights.append((round(float(np.real(q1)), 4), round(float(np.real(q2)), 4)))
print(f"  T^2 weights on the 16 (q1, q2): {dict(Counter(weights))}")
Sp = [spin(to_f(rho(A))) for A in SD]; Sm = [spin(to_f(rho(A))) for A in ASD]
cp = -sum(P16.conj().T @ S @ S @ P16 for S in Sp); cm = -sum(P16.conj().T @ S @ S @ P16 for S in Sm)
jp = Counter(np.round((-1 + np.sqrt(1 + np.real(np.linalg.eigvals(cp)))) / 2, 3))
jm = Counter(np.round((-1 + np.sqrt(1 + np.real(np.linalg.eigvals(cm)))) / 2, 3))
print(f"  (with the normalisation of SD/ASD = 2 x su(2) generators) j+ multiplicities {dict(jp)}, j- {dict(jm)}")
rows = []
for k, (q1, q2) in enumerate(weights):
    if abs(abs(q1) + abs(q2) - 3) < 1e-6:
        s = vecs[:, k] / np.linalg.norm(vecs[:, k])
        W = annihilator(s)
        rows.append(((q1, q2), W.shape[1], real_index(W, cL) if W.shape[1] == 5 else None,
                     real_index(W, cE) if W.shape[1] == 5 else None, real_index(W, cT) if W.shape[1] == 5 else None,
                     round(ev(C6, s), 4), round(ev(C4, s), 4)))
for r in rows:
    print(f"  extremal weight {r[0]}: annihilator dim {r[1]} (pure iff 5); real index L/E/T = {r[2]}/{r[3]}/{r[4]}; <C6> = {r[5]}, <C4> = {r[6]}")
chk("all 8 extremal weight vectors pure, L-R mixed, real index E = 1, T = 0, L in {2,4}",
    len(rows) == 8 and all(r[1] == 5 and r[3] == 1 and r[4] == 0 and r[2] in (2, 4) and abs(r[5]) < 1e-6 and abs(r[6]) < 1e-6 for r in rows))
