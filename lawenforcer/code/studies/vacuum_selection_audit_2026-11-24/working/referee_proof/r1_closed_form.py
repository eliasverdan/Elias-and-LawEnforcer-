import numpy as np
from refcommon import *

rng = np.random.default_rng(20261124)
# generator normalisation
G = np.array([[np.trace(a @ b).real for b in T4] for a in T4])
print("tr TaTb = delta/2:", np.abs(G - 0.5 * np.eye(15)).max())
# spin-1 algebra in the real basis
Jm = [np.array([[-1j * EPS[j, i, k] for k in range(3)] for i in range(3)]) for j in range(3)]
print("[J1,J2]=iJ3:", np.abs(Jm[0] @ Jm[1] - Jm[1] @ Jm[0] - 1j * Jm[2]).max(), " J^2=2:", np.abs(sum(J @ J for J in Jm) - 2 * np.eye(3)).max())

mW, vec, unvec = model_W()
worst = 0; worst2 = 0; worstim = 0
for (x, y) in [(1, 0.906), (1, 5.5), (0.37, 2.9), (1.0, 7.0), (2.0, 0.0), (0.5, 0.1)]:
    mW.set(x, y)
    for _ in range(60):
        H = rand_H(rng)
        fb = F_brute(H, x, y); fc = F_closed(H, x, y); fm = mW.F(vec(H))
        worst = max(worst, abs(fb - fc)); worst2 = max(worst2, abs(fb - fm)); worstim = max(worstim, invariants(H)[4])
print("closed form vs brute force, max diff:", worst, " matrix model vs brute:", worst2, " imag parts of u3,u5:", worstim)

# blocks separately
def blocks(H):
    d = deltas_W(H)
    M = np.array([[ip(d[a], d[b]).real for b in range(18)] for a in range(18)])
    return np.sum(M[:15, :15] ** 2), np.sum(M[15:, 15:] ** 2), np.sum(M[:15, 15:] ** 2)
wb = np.zeros(3)
for _ in range(100):
    H = rand_H(rng); u2, u3, u4, u5, _ = invariants(H)
    b = blocks(H)
    wb = np.maximum(wb, np.abs(np.array(b) - np.array([0.75 + u2 + 2 * u4, 1 + 0.5 * u2 + 0.5 * u3, 2 * u4 - 2 * u5 - 0.25 * u2 + 0.25 * u3 - (u4 - u5) * 0 - 0])))
# mixed block alone (once): 2(u4-u5) - (u2-u3)/2
print("block diffs (SU4, SU2, mixed-once vs 2(u4-u5)-(u2-u3)/2):", wb[0], wb[1])
wm = 0
for _ in range(100):
    H = rand_H(rng); u2, u3, u4, u5, _ = invariants(H)
    wm = max(wm, abs(blocks(H)[2] - (2 * (u4 - u5) - 0.5 * (u2 - u3))))
print("mixed block diff:", wm)

# L_j identities, D-term identity, P45
wl = np.zeros(5)
for _ in range(100):
    H = rand_H(rng); u2, u3, u4, u5, _ = invariants(H)
    L = [-1j * sum(EPS[j, i, k] * H[k] @ H[i].conj().T for i in range(3) for k in range(3)) for j in range(3)]
    herm = max(np.abs(Lj - Lj.conj().T).max() for Lj in L)
    s1 = sum(np.trace(Lj @ Lj).real for Lj in L); s2 = sum(np.trace(Lj).real ** 2 for Lj in L)
    d = deltas_W(H)
    mix = max(abs(ip(d[a], d[15 + j]) - 2 * np.trace(T4[a] @ L[j])) for a in range(15) for j in range(3))
    dterm = sum(ip(H, d[a]).real ** 2 for a in range(15))
    wl = np.maximum(wl, [herm, abs(s1 - (u4 - u5)), abs(s2 - (u2 - u3)), mix, abs(dterm - (2 * u4 - 0.5))])
print("L_j hermitian, sum trL^2=u4-u5, sum (trL)^2=u2-u3, <T H,J H>=2tr(T L), D-term=2u4-1/2:", wl)

# Casimir route, fully independent: operator K = sum_a Ta(x)Ta on W(x)W and projectors by eigenvalue
D = mW.D
K4 = sum(np.kron(D[a], D[a]) for a in range(15))
K2 = sum(np.kron(D[a], D[a]) for a in range(15, 18))
ev4 = np.linalg.eigvalsh((K4 + K4.conj().T) / 2); ev2 = np.linalg.eigvalsh((K2 + K2.conj().T) / 2)
def spec(ev):
    vals, counts = np.unique(np.round(ev, 8), return_counts=True)
    return dict(zip(vals, counts))
print("K4 spectrum on 10x10 (x9 for the triplet indices):", {k: v // 9 for k, v in spec(ev4).items()})
print("K2 spectrum on 3x3 (x100):", {k: v // 100 for k, v in spec(ev2).items()})
print("antihermitian part of K4,K2:", np.abs(K4 - K4.conj().T).max(), np.abs(K2 - K2.conj().T).max())
wq = 0; wp = 0
for (x, y) in [(1, 0.906), (1, 5.5)]:
    Q = (x * K4 + y * K2) @ (x * K4 + y * K2) + x * x * K4 + 0.5 * y * y * K2
    mW.set(x, y)
    for _ in range(20):
        H = rand_H(rng); h = vec(H); hh = np.kron(h, h)
        wq = max(wq, abs((hh.conj() @ Q @ hh).real - mW.F(h)))
        # weights
        u2, u3, u4, u5, _ = invariants(H)
        w4, v4 = np.linalg.eigh((K4 + K4.conj().T) / 2)
        p45 = np.sum(np.abs(v4[:, np.abs(w4 + 0.5) < 1e-6].conj().T @ hh) ** 2)
        p20 = np.sum(np.abs(v4[:, np.abs(w4 + 1.5) < 1e-6].conj().T @ hh) ** 2)
        wp = max(wp, abs(p45 - 0.5 * (1 - u2)), abs(p20 - (1 / 3 + u2 / 3 - 2 * u4 / 3)))
print("F = <HH|(xK4+yK2)^2 + x^2 K4 + y^2 K2/2|HH> diff:", wq, "  P45=(1-u2)/2 and P20'=(1+u2-2u4)/3 diff:", wp)

# SM point and real-c point
H = sm_point()
print("SM invariants:", invariants(H)[:4])
for t in [0.906, 5.5, 6.5]:
    e = np.zeros(4); e[0] = 1
    Hr = np.array([c * np.outer(e, e) for c in [1, 0, 0]], complex)
    print("t", t, "F_brute(SM)", F_brute(H, 1, t), "formula", F_SM(1, t), " real-c F-F(SM)", F_brute(Hr, 1, t) - F_SM(1, t), "claimed", t / 2 * (t - 6))
# highest-weight check: J3 eigenvalue of c
c = np.array([1, 1j, 0]) / np.sqrt(2)
print("J3 c = +c:", np.abs(Jm[2] @ c - c).max())
# stabiliser dimension at SM point: rank of the 18 variations over R
d = deltas_W(H)
Mat = np.array([np.concatenate([v.real.ravel(), v.imag.ravel()]) for v in d])
print("orbit dimension at SM point (rank of i*delta_A H over R):", np.linalg.matrix_rank(np.concatenate([(1j * v).real.ravel().tolist() + (1j * v).imag.ravel().tolist() for v in d]).reshape(18, -1), tol=1e-9))

# embedding into Sym^2(C^8)
m8, vec8, unvec8 = model_S8()
we = 0
for (x, y) in [(1, 0.906), (1, 5.5)]:
    m8.set(x, y)
    for _ in range(20):
        H = rand_H(rng)
        we = max(we, abs(m8.F(vec8(embed_W_in_S8(H))) - F_brute(H, x, y)))
print("F on Sym2(C8) of the embedded decuplet vs F on W:", we)
