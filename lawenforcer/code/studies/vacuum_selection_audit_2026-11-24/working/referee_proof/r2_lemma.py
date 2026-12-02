import numpy as np, itertools
from scipy.optimize import minimize
from refcommon import *

rng = np.random.default_rng(7)

def lemma_sides(H):
    """general tuple H shape (k,m,n): lhs = sum |n|^2 computed from minors directly, rhs = 2[(tr rho)^2 - tr rho^2]"""
    k, m, n = H.shape
    nt = np.einsum('iac,ibd->abcd', H, H) - np.einsum('iad,ibc->abcd', H, H)
    lhs = np.sum(np.abs(nt) ** 2)
    rho = sum(A @ A.conj().T for A in H)
    rhs = 2 * (np.trace(rho).real ** 2 - np.trace(rho @ rho).real)
    return lhs, rhs

# 1. sum|n|^2 = 2u3 - 2u5 (general, not only symmetric) and random test of lemma, mixed sizes
w = 0; worst_ratio = 0
for trial in range(6000):
    k = rng.integers(1, 6); m = rng.integers(2, 7); n = rng.integers(2, 7)
    H = rng.normal(size=(k, m, n)) + 1j * rng.normal(size=(k, m, n))
    if trial % 3 == 0:  # low-rank / correlated structure
        base = rng.normal(size=(m, n)) + 1j * rng.normal(size=(m, n))
        H = np.array([base * (rng.normal() + 1j * rng.normal()) + 0.2 * H[i] for i in range(k)])
    if trial % 3 == 1:  # real matrices
        H = H.real.astype(complex)
    lhs, rhs = lemma_sides(H)
    u2, u3, u4, u5, _ = invariants(H)
    w = max(w, abs(lhs - (2 * u3 - 2 * u5)) / max(1, lhs))
    worst_ratio = max(worst_ratio, lhs / rhs if rhs > 1e-12 else 0)
print("sum|n|^2 = 2u3-2u5 for general tuples, max rel diff:", w)
print("random mixed tuples: max lhs/rhs:", worst_ratio)

# 2. adversarial: maximise lhs - rhs at unit norm, 3 x (4x4), general and symmetric; also k=2,4 and 3x3,5x5
def adv(k, m, n, sym, nstart=40):
    best = -1e9; bestr = 0
    def obj(r):
        H = (r[:k * m * n] + 1j * r[k * m * n:]).reshape(k, m, n)
        if sym:
            H = H + H.transpose(0, 2, 1)
        H = H / np.sqrt(ip(H, H).real)
        lhs, rhs = lemma_sides(H)
        return -(lhs - rhs)
    for s in range(nstart):
        r0 = rng.normal(size=2 * k * m * n)
        res = minimize(obj, r0, method='L-BFGS-B', options={'maxiter': 3000, 'ftol': 1e-15, 'gtol': 1e-10})
        best = max(best, -res.fun)
    return best
for (k, m, n, sym) in [(3, 4, 4, True), (3, 4, 4, False), (2, 4, 4, True), (4, 3, 3, False), (3, 2, 2, False), (2, 3, 5, False), (5, 4, 4, True)]:
    print("adversarial max of (sum|n|^2 - 2[(tr rho)^2 - tr rho^2]) at unit norm, k,m,n,sym =", (k, m, n, sym), ":", adv(k, m, n, sym, 25))

# 3. step (v): ||Pi(psi ^ phi)||^2 <= 1/3 computed with an explicit projector
def wedge_basis(N):
    return list(itertools.combinations(range(N), 2))
def wedge(u, v, pairs):
    return np.array([u[a] * v[b] - u[b] * v[a] for a, b in pairs])
N = 12; P12 = wedge_basis(12); P4 = wedge_basis(4)
# iota matrix: column (c<d) -> sum_i (e_c f_i)^(e_d f_i); index of e_c (x) f_i = 3*c + i
idx = {p: q for q, p in enumerate(P12)}
iota = np.zeros((len(P12), len(P4)))
for q, (c, d) in enumerate(P4):
    for i in range(3):
        iota[idx[(3 * c + i, 3 * d + i)], q] += 1
print("iota^dag iota = 3:", np.abs(iota.T @ iota - 3 * np.eye(6)).max())
Pi = iota @ iota.T / 3
mx = 0
for _ in range(20000):
    psi = rng.normal(size=12) + 1j * rng.normal(size=12); psi /= np.linalg.norm(psi)
    phi = rng.normal(size=12) + 1j * rng.normal(size=12); phi -= (psi.conj() @ phi) * psi; phi /= np.linalg.norm(phi)
    xi = wedge(psi, phi, P12)
    mx = max(mx, 3 * np.linalg.norm(Pi @ xi) ** 2)
print("random: max 3||Pi(psi^phi)||^2:", mx, " (|psi^phi|=1 check:", np.linalg.norm(xi), ")")
def objv(r):
    psi = r[:12] + 1j * r[12:24]; phi = r[24:36] + 1j * r[36:]
    psi = psi / np.linalg.norm(psi); phi = phi - (psi.conj() @ phi) * psi; phi = phi / np.linalg.norm(phi)
    return -3 * np.linalg.norm(Pi @ wedge(psi, phi, P12)) ** 2
best = 0
for s in range(40):
    res = minimize(objv, rng.normal(size=48), method='L-BFGS-B', options={'maxiter': 5000, 'ftol': 1e-15})
    best = max(best, -res.fun)
print("adversarial max 3||Pi(psi^phi)||^2:", best)

# 4. steps (i)-(iii) numerically: ||Lambda^2 AA||^2 = (1-u4)/2 ; ||(Lambda^2 AA) iota||^2 = (u3-u5)/2
w1 = w2 = w3 = 0
for _ in range(50):
    H = rand_H(rng) if _ % 2 else (lambda Z: Z / np.sqrt(ip(Z, Z).real))(rng.normal(size=(3, 4, 4)) + 1j * rng.normal(size=(3, 4, 4)))
    AA = np.zeros((4, 12), complex)
    for c in range(4):
        for i in range(3):
            AA[:, 3 * c + i] = H[i][:, c]
    L2 = np.array([[AA[a, I] * AA[b, J] - AA[a, J] * AA[b, I] for (I, J) in P12] for (a, b) in P4])
    u2, u3, u4, u5, _ = invariants(H)
    w1 = max(w1, abs(np.sum(np.abs(L2) ** 2) - 0.5 * (1 - u4)))
    w2 = max(w2, abs(np.sum(np.abs(L2 @ iota) ** 2) - 0.5 * (u3 - u5)))
    Gam = AA.conj().T @ AA
    L2G = L2.conj().T @ L2
    w3 = max(w3, abs(3 * np.trace(L2G @ Pi).real - 0.5 * (u3 - u5)))
print("(i) ||L2 A||^2=(1-u4)/2:", w1, " (ii) ||L2A iota||^2=(u3-u5)/2:", w2, " (iii) 3 tr(L2Gamma Pi):", w3)

# 5. antisymmetric singular value pairing
mxp = 0
for _ in range(2000):
    b = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); b = b - b.T
    s = np.linalg.svd(b, compute_uv=False)
    mxp = max(mxp, abs(s[0] - s[1]), abs(s[2] - s[3]))
print("antisymmetric 4x4 singular values paired:", mxp)

# 6. Marcus-Lopes route: ||sum_i L2(A_i)|| <= sum_i e2(A_i A_i^dag)^(1/2) <= e2(rho)^(1/2)
def e2(R):
    return 0.5 * (np.trace(R).real ** 2 - np.trace(R @ R).real)
bad = 0
for _ in range(5000):
    k = rng.integers(1, 6); m = rng.integers(2, 6); n = rng.integers(2, 6)
    H = rng.normal(size=(k, m, n)) + 1j * rng.normal(size=(k, m, n))
    lhs, rhs = lemma_sides(H)  # lhs = 4 ||sum L2 A_i||^2 ; rhs = 4 e2(rho)
    mid = sum(np.sqrt(max(e2(A @ A.conj().T), 0)) for A in H)
    if not (np.sqrt(lhs / 4) <= mid * (1 + 1e-12) and mid <= np.sqrt(rhs / 4) * (1 + 1e-12)):
        bad += 1
print("Marcus-Lopes chain violations (of 5000):", bad)

# 7. the Casimir reading p(20',1) <= p(20',5)/2 + p(45,3)/3 is algebraically the lemma: p(20',1) = (2/9)(u3-u5)
mW, vec, unvec = model_W()
D = mW.D
K4 = sum(np.kron(D[a], D[a]) for a in range(15)); K2 = sum(np.kron(D[a], D[a]) for a in range(15, 18))
w4, v4 = np.linalg.eigh(K4 + 10 * K2)   # joint labels: K4 in {1.5,-1.5,-.5}, K2 in {-2,-1,1}
def proj(k4, k2):
    return v4[:, np.abs(w4 - (k4 + 10 * k2)) < 1e-6]
P201 = proj(-1.5, -2); P205 = proj(-1.5, 1); P453 = proj(-0.5, -1); P351 = proj(1.5, -2); P355 = proj(1.5, 1)
print("dims (20',1),(20',5),(45,3),(35,1),(35,5):", P201.shape[1], P205.shape[1], P453.shape[1], P351.shape[1], P355.shape[1])
wc = 0; viol = 0
for _ in range(200):
    H = rand_H(rng); h = vec(H); hh = np.kron(h, h)
    p = [np.sum(np.abs(P.conj().T @ hh) ** 2) for P in (P201, P205, P453, P351, P355)]
    u2, u3, u4, u5, _ = invariants(H)
    wc = max(wc, abs(p[0] - 2 / 9 * (u3 - u5)), abs(sum(p) - 1), abs(p[0] + p[3] - u3 / 3))
    if p[0] > p[1] / 2 + p[2] / 3 + 1e-12: viol += 1
print("p(20',1)=(2/9)(u3-u5), sum p = 1, p(35,1)+p(20',1)=u3/3: max diff", wc, " violations of Casimir form:", viol)
