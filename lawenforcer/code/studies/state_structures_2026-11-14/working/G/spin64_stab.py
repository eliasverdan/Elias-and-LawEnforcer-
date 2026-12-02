# Agent G: stabiliser dimensions of R-sector Majorana states x in Sym^2(16) under PS = so(6)+so(4), under the
# fibre real form so(6,4) (= k + i p) and under compact so(10). Michel-type check for the FIBRE group.
import numpy as np
s1 = np.array([[0,1],[1,0]], complex); s2 = np.array([[0,-1j],[1j,0]]); s3 = np.diag([1.,-1]).astype(complex); I2 = np.eye(2)
def kron(*a):
    out = np.eye(1)
    for m in a: out = np.kron(out, m)
    return out
G = []
for k in range(5):
    pre = [s3]*k; post = [I2]*(4-k)
    G.append(kron(*pre, s1, *post)); G.append(kron(*pre, s2, *post))
G = np.array(G)  # Gamma_1..Gamma_10 (index 0..9); 0..5 -> the 6 (positive), 6..9 -> the 4 (negative)
chi = (-1j)**5 * np.linalg.multi_dot(list(G))
M = {(a,b): 0.25*(G[a]@G[b] - G[b]@G[a]) for a in range(10) for b in range(a+1,10)}  # anti-Hermitian so(10)
w, V = np.linalg.eigh(chi); P16 = V[:, w > 0]  # 32 x 16
def r16(X): return P16.conj().T @ X @ P16
K = [r16(M[(a,b)]) for (a,b) in M if (a < 6 and b < 6) or (a >= 6 and b >= 6)]
Pb = [r16(M[(a,b)]) for (a,b) in M if a < 6 <= b]
print("k dim", len(K), " p dim", len(Pb))
# SO(4) chirality on 16 splits L/R sectors
g4 = r16(G[6]@G[7]@G[8]@G[9]); ws, Vs = np.linalg.eigh((g4 + g4.conj().T)/2)
# Cartan: J6 = M01+M23+M45 (B-L direction), J4R candidates M67 +- M89
J6 = r16(M[(0,1)] + M[(2,3)] + M[(4,5)]); JA = r16(M[(6,7)] + M[(8,9)]); JB = r16(M[(6,7)] - M[(8,9)])
# simultaneous diagonalisation via a generic combination
Hc = 1j*(0.37*J6 + 0.11*JA + 0.053*JB) + 0.017*g4
ev, U = np.linalg.eig(Hc)
cols = []
for i in range(16):
    u = U[:, i]/np.linalg.norm(U[:, i])
    q = [np.real(np.vdot(u, (1j*X) @ u)) for X in (J6, JA, JB)] + [np.real(np.vdot(u, g4 @ u))]
    cols.append((np.round(q, 3), u))
# R-sector: choose the g4 sign whose states carry charge under one of JA/JB only
for q, u in cols: pass
sec = {}
for q, u in cols: sec.setdefault(q[3], []).append((q, u))
for s in sec: print("g4 =", s, " J6, JA, JB charges:", [tuple(q[:3]) for q, _ in sec[s]])

# ---- stabilisers ----
R = sec[-1.0]  # call the g4 = -1 sector "R" (convention); lepton has J6 = -1.5 there, B-L = (2/3) J6
PR = np.array([u for q, u in R]).T  # 16 x 8 basis of R-sector (weight vectors)
def vec(q6, qa, k=0):
    c = [u for q, u in R if abs(q[0]-q6) < 1e-6 and abs(q[1]-qa) < 1e-6]
    return c[k]
lu, ld = vec(-1.5, 1), vec(-1.5, -1)
qu = [vec(0.5, 1, k) for k in range(3)]
# make colour bases consistent: define down partners by the SU(2) lowering operator in the JA factor
# so(4) generators acting on R: find E- as the combination lowering JA by 2 (charge units of JA here are +-1)
S4 = [r16(M[(a,b)]) for (a,b) in M if a >= 6]
JAm = 1j*JA
A = np.array([ (X @ JAm - JAm @ X).flatten() for X in S4 ]).T   # [JA, X]
# solve [JAm, E] = -2 E within span(S4) complexified: eigenvectors of ad(JAm)
adm = np.linalg.lstsq(np.array([X.flatten() for X in S4]).T, A, rcond=None)[0]  # matrix of ad in S4 basis
eva, eve = np.linalg.eig(adm)
def lower_op():
    for i, lam in enumerate(eva):
        E = sum(c*X for c, X in zip(eve[:, i], S4))
        if np.linalg.norm(E @ lu) > 1e-6 and np.linalg.norm(E @ lu - (np.vdot(ld, E @ lu))*ld) < 1e-6:
            return E
Em = lower_op()
def down(u):
    w = Em @ u; return w/np.linalg.norm(w)
ld = down(lu); qd = [down(u) for u in qu]
def sym(a, b): return 0.5*(np.outer(a, b) + np.outer(b, a))
# PS Casimirs on Sym^2(16) restricted: compute with K (21 generators: so6 15 + so4 6)
K6 = [r16(M[(a,b)]) for (a,b) in M if a < 6 and b < 6]
def cas(gens, x): return -sum(X @ (X @ x + x @ X.T) + (X @ x + x @ X.T) @ X.T for X in gens)
def casval(gens, x): return np.real(np.vdot(x, cas(gens, x))/np.vdot(x, x))
# SU(2) factor acting on R: the so(4) generators that act nontrivially on R
SR = [X for X in [r16(M[(6,7)] + s*M[(8,9)]) for s in (1,-1)] ]
def stab(x, gens):
    vs = []
    for X in gens:
        y = X @ x + x @ X.T; vs.append(np.concatenate([y.real.flatten(), y.imag.flatten()]))
    return len(gens) - np.linalg.matrix_rank(np.array(vs), tol=1e-8)
so64 = K + [1j*X for X in Pb]; so10 = K + Pb
D5 = np.outer(lu, lu)
sext_null = sym(qu[0], qd[1]) - sym(qd[0], qu[1])
sext_sp4 = sext_null + (sym(lu, qd[2]) - sym(ld, qu[2]))
rng = np.random.default_rng(3)
Z = rng.normal(size=(8,8)) + 1j*rng.normal(size=(8,8)); Uq, _ = np.linalg.qr(Z)
spread_rand = PR @ (Uq @ Uq.T) @ PR.T   # symmetric unitary on R: all singular values equal
ent = sym((lu + qd[0])/np.sqrt(2), (lu + qd[0])/np.sqrt(2))
states = [("D5", D5), ("null sextet", sext_null), ("Sp(4) sextet", sext_sp4), ("random spread (sym. unitary)", spread_rand),
          ("entangled rank-1", ent)]
for name, x in states:
    print(f"{name:30s} C_so6 = {casval(K6, x):6.3f}  stab: PS {stab(x, K):2d}/21,  so(6,4) {stab(x, so64):2d}/45,  so(10) {stab(x, so10):2d}/45")

# ---- fixed subspace of each state's so(6,4)-stabiliser inside Sym^2(16) (complex dim) ----
def stab_basis(x, gens):
    vs = []
    for X in gens:
        y = X @ x + x @ X.T; vs.append(np.concatenate([y.real.flatten(), y.imag.flatten()]))
    A = np.array(vs).T; u, s, vh = np.linalg.svd(A)
    null = vh[np.sum(s > 1e-8):]
    return [sum(c*X for c, X in zip(row, gens)) for row in null]
symb = []
for a in range(16):
    for b in range(a, 16):
        E = np.zeros((16,16), complex); E[a,b] = 1; E[b,a] = 1; symb.append(E/np.linalg.norm(E))
SB = np.array([e.flatten() for e in symb]).T
def fixed_dim(x, gens):
    St = stab_basis(x, gens)
    rows = []
    for X in St:
        Mx = np.array([SB.conj().T @ (X @ e + e @ X.T).flatten() for e in symb]).T  # 136x136
        rows.append(Mx)
    if not rows: return 136
    Mall = np.vstack(rows)
    s = np.linalg.svd(Mall, compute_uv=False)
    return 136 - np.sum(s > 1e-8)
for name, x in states:
    print(f"{name:30s} complex dim of Sym^2(16)^Stab_so(6,4) = {fixed_dim(x, so64)}")
