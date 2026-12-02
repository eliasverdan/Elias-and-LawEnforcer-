# Side session, 18 Nov 2026. The last check on the BRST line (DISPOSITIONS_BRST.txt, "one well-posed check is left"):
# the cohomology of the BRST operator Q(k) in the Clifford-Weyl (spinor-oscillator) module of the 10|8 space.
# Run: py -3.11 cw_cohomology.py > cw_cohomology_output.txt
#
# PREDICTION, written before the first run: two-dimensional in both polarisations (Q is a Koszul or de Rham
# differential tensored with the C^2 of the graviton plane); never sixteen.
#
# In the Clifford-Weyl algebra of (V, G) (+) (ghosts, omega) the odd element is  Q = sum_mu c(n_mu) (x) w_mu,
# n_mu = k (.) e_mu the gauge directions, w_mu four mutually commuting Weyl generators (one Lagrangian half of the ghost
# space). Its graded commutator with c(h) is sum_mu 2 G(h, n_mu) w_mu, the de Donder functional, and Q^2 = sum
# G(n_mu, n_nu) w_mu w_nu = 0 by nullness. Module: S (32) (x) polynomials in four variables, with w_mu acting
#   (I)  as multiplication by x_mu,     (II) as the derivative d/dx_mu.
import itertools, numpy as np
np.set_printoptions(linewidth=150, suppress=True, precision=4)
eta = np.diag([-1.0, 1, 1, 1])
def Gf(h, hp): return np.trace(eta @ h @ eta @ hp) - 0.5 * np.trace(eta @ h) * np.trace(eta @ hp)
def sym(a, b): return np.outer(a, b) + np.outer(b, a)
idx = [(i, j) for i in range(4) for j in range(i, 4)]
E = []
for (i, j) in idx:
    M = np.zeros((4, 4)); M[i, j] = 1; M[j, i] = 1; E.append(M)
Gram = np.array([[Gf(a, b) for b in E] for a in E]); w, O = np.linalg.eigh(Gram)
f = [sum(O[a, c] * E[a] for a in range(10)) / np.sqrt(abs(w[c])) for c in range(10)]; sg = np.sign(w)
s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def kron(*a):
    m = np.eye(1, dtype=complex)
    for x in a: m = np.kron(m, x)
    return m
Gam = []
for j in range(5):
    Gam.append(kron(*([sz] * j + [sx] + [s0] * (4 - j)))); Gam.append(kron(*([sz] * j + [sy] + [s0] * (4 - j))))
gam = [Gam[c] if sg[c] > 0 else 1j * Gam[c] for c in range(10)]
def cl(v): return sum(sg[c] * Gf(f[c], v) * gam[c] for c in range(10))
chi = np.eye(32, dtype=complex)
for c in range(10): chi = chi @ gam[c]
chi = chi / np.sqrt((chi @ chi)[0, 0])
k = np.array([1.0, 0, 0, 1]); l = np.array([-0.5, 0, 0, 0.5]); e1 = np.array([0.0, 1, 0, 0]); e2 = np.array([0.0, 0, 1, 0])
a = [cl(n) for n in (sym(k, k) / 2, sym(k, e1), sym(k, e2), sym(k, l))]
assert all(np.allclose(a[i] @ a[j] + a[j] @ a[i], 0) for i in range(4) for j in range(4))
def rk(M, tol=1e-9):
    if M.size == 0: return 0
    s = np.linalg.svd(M, compute_uv=False); return int((s > tol * max(1.0, s[0])).sum())
def monos(q): return [m for m in itertools.product(range(q + 1), repeat=4) if sum(m) == q]
def mult(q):          # x_mu : P_q -> P_{q+1}
    src, dst = monos(q), monos(q + 1); pos = {m: i for i, m in enumerate(dst)}
    out = []
    for mu in range(4):
        M = np.zeros((len(dst), len(src)))
        for j, m in enumerate(src):
            t = list(m); t[mu] += 1; M[pos[tuple(t)], j] = 1
        out.append(M)
    return out
def deriv(q):         # d/dx_mu : P_q -> P_{q-1}
    src, dst = monos(q), monos(q - 1); pos = {m: i for i, m in enumerate(dst)}
    out = []
    for mu in range(4):
        M = np.zeros((len(dst), len(src)))
        for j, m in enumerate(src):
            if m[mu] > 0:
                t = list(m); t[mu] -= 1; M[pos[tuple(t)], j] = m[mu]
        out.append(M)
    return out
QMAX = 6
print('polarisation (I): Q = sum c(n_mu) (x) x_mu, raising the polynomial degree')
QI = {q: sum(np.kron(a[mu], mult(q)[mu]) for mu in range(4)) for q in range(QMAX)}
assert all(np.allclose(QI[q + 1] @ QI[q], 0) for q in range(QMAX - 1))
tot = 0
for q in range(QMAX):
    dimker = 32 * len(monos(q)) - rk(QI[q]) if q < QMAX else None
    im = rk(QI[q - 1]) if q > 0 else 0
    h = dimker - im; tot += h
    line = f'    degree {q}: dim {32 * len(monos(q)):5d}, cohomology {h}'
    if h > 0:
        # representatives and their chirality
        u, s, vh = np.linalg.svd(QI[q]); r = int((s > 1e-9).sum()); Kq = vh[r:].conj().T
        if q > 0:
            Im = QI[q - 1]; C = Kq.conj().T @ Im
            uu, ss, vv = np.linalg.svd(C); rr = int((ss > 1e-9).sum()); H = Kq @ uu[:, rr:]
        else: H = Kq
        ch = np.kron(chi, np.eye(len(monos(q))))
        ev = np.round(np.linalg.eigvals(np.linalg.lstsq(H, ch @ H, rcond=None)[0]).real, 4)
        line += f'; chiralities of the spinor factor {sorted(ev)}'
    print(line)
print('    total up to degree', QMAX - 1, ':', tot)
print('polarisation (II): Q = sum c(n_mu) (x) d/dx_mu, lowering the polynomial degree')
QII = {q: sum(np.kron(a[mu], deriv(q)[mu]) for mu in range(4)) for q in range(1, QMAX + 1)}
assert all(np.allclose(QII[q] @ QII[q + 1], 0) for q in range(1, QMAX))
tot = 0
for q in range(QMAX):
    dimker = 32 * len(monos(q)) - (rk(QII[q]) if q > 0 else 0)
    im = rk(QII[q + 1])
    h = dimker - im; tot += h
    line = f'    degree {q}: dim {32 * len(monos(q)):5d}, cohomology {h}'
    if h > 0 and q == 0:
        Im = QII[1]; uu, ss, vv = np.linalg.svd(Im); rr = int((ss > 1e-9).sum()); H = uu[:, rr:]
        ev = np.round(np.linalg.eigvals(np.linalg.lstsq(H, chi @ H, rcond=None)[0]).real, 4)
        line += f'; chiralities of the spinor factor {sorted(ev)}'
    print(line)
print('    total up to degree', QMAX - 1, ':', tot)
print('for comparison: the half-spin module has dimension 16.')
