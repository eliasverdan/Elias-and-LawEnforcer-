"""Does 'maximise tr M_V^4 at fixed norm' pick the highest-weight orbit in other unified groups?

Generic engine: Hermitian generators T_a of a representation (one coupling), F(H) = sum_ab (Re <T_a H, T_b H>)^2.
Cases: SO(10) 16, SO(10) 126 (built as the Casimir eigenspace of Sym^2(16)), SU(5) 10, SU(5) 15, SU(5) 5, SU(5) 24 (real).
For each: F at the highest-weight vector, multistart maximum, mass spectrum and number of massless vectors at both.
"""
import itertools
import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(11)


def F_and_grad(H, Ts):
    V = np.array([T @ H for T in Ts])               # (nG, d)
    M = np.real(V.conj() @ V.T)
    F = np.sum(M * M)
    W = M @ V                                        # sum_b M_ab T_b H
    g = 4 * sum(T @ w for T, w in zip(Ts, W))        # dF/d conj(H) (times 2 for real coords below)
    return F, g, M


def maximise(Ts, d, nstart=40, real=False, seed_vecs=()):
    def f(v):
        H = v[:d] + (0 if real else 1j * v[d:])
        nrm = np.linalg.norm(H)
        Hn = H / nrm
        F, g, _ = F_and_grad(Hn, Ts)
        # gradient of F(H/|H|) w.r.t. real coords: project out radial part
        g = g - np.real(np.vdot(Hn, g)) * Hn
        g = g / nrm
        gr = np.real(g) if real else np.concatenate([np.real(g), np.imag(g)])
        return -F, -gr
    out = []
    for s in range(nstart):
        if s < len(seed_vecs):
            H0 = seed_vecs[s] + 0.05 * (rng.normal(size=d) + (0 if real else 1j * rng.normal(size=d)))
        else:
            H0 = rng.normal(size=d) + (0 if real else 1j * rng.normal(size=d))
        v0 = np.real(H0) if real else np.concatenate([np.real(H0), np.imag(H0)])
        r = minimize(f, v0, jac=True, method='L-BFGS-B', options={'maxiter': 5000, 'gtol': 1e-11, 'ftol': 1e-15})
        H = r.x[:d] + (0 if real else 1j * r.x[d:])
        out.append((-r.fun, H / np.linalg.norm(H)))
    out.sort(key=lambda z: -z[0])
    return out


def describe(H, Ts, label):
    F, _, M = F_and_grad(H / np.linalg.norm(H), Ts)
    ev = np.sort(np.linalg.eigvalsh(M))[::-1]
    nz = ev[ev > 1e-8]
    vals, counts = np.unique(np.round(nz, 5), return_counts=True)
    spec = ', '.join(f'{c}x{v:g}' for v, c in sorted(zip(vals, counts), reverse=True))
    print(f'   {label}: F = {F:.6f}  tr M2 = {ev.sum():.6f}  massless = {len(ev) - len(nz)}  massive spectrum: {spec}')
    return F


# ---------- so(10) spinor ----------
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1.0]).astype(complex)
I2 = np.eye(2, dtype=complex)

def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out

gam = []
for k in range(5):
    gam.append(kron(*([sz] * k + [sx] + [I2] * (4 - k))))
    gam.append(kron(*([sz] * k + [sy] + [I2] * (4 - k))))
g11 = kron(sz, sz, sz, sz, sz)
Sig = [(-0.25j) * (gam[i] @ gam[j] - gam[j] @ gam[i]) for i, j in itertools.combinations(range(10), 2)]
w, U = np.linalg.eigh(g11)
P16 = U[:, w > 0]
T16 = [P16.conj().T @ S @ P16 for S in Sig]
assert all(np.allclose(T, T.conj().T) for T in T16)
print('so(10) 16: tr T_a T_b =', np.real(np.trace(T16[0] @ T16[0])), ' (index of the 16)')

# highest-weight vector of the 16: common +1/2 eigenvector of the Cartan generators Sigma_{12}, Sigma_{34}, ...
cart = [(-0.25j) * (gam[2 * k] @ gam[2 * k + 1] - gam[2 * k + 1] @ gam[2 * k]) for k in range(5)]
cart16 = [P16.conj().T @ C @ P16 for C in cart]
A = sum((k + 1.37) * C for k, C in enumerate(cart16))
wA, UA = np.linalg.eigh(A)
hw16 = UA[:, -1]
print('   Cartan weights of hw16:', [round(float(np.real(np.vdot(hw16, C @ hw16))), 3) for C in cart16])

print('== SO(10), 16 ==')
Fh = describe(hw16, T16, 'highest weight (pure spinor, SU(5))')
res = maximise(T16, 16, nstart=30)
describe(res[0][1], T16, 'multistart maximum')
print('   max - F(hw) =', res[0][0] - Fh, '  spread of maxima:', res[0][0] - res[-1][0])

print('== SO(10), 126 (inside Sym^2 16) ==')
d = 16
# symmetric subspace basis of 16 x 16
basis = []
for i in range(d):
    for j in range(i, d):
        v = np.zeros((d, d), complex)
        if i == j:
            v[i, i] = 1
        else:
            v[i, j] = v[j, i] = 1 / np.sqrt(2)
        basis.append(v.ravel())
B = np.array(basis).T                                  # (256, 136)
TS = [B.conj().T @ (np.kron(T, np.eye(d)) + np.kron(np.eye(d), T)) @ B for T in T16]
Cas = sum(T @ T for T in TS)
wc, Uc = np.linalg.eigh(Cas)
vals, counts = np.unique(np.round(wc, 6), return_counts=True)
print('   Casimir eigenvalues on Sym^2(16):', dict(zip(vals.tolist(), counts.tolist())))
P126 = Uc[:, np.abs(wc - vals[np.argmax(counts)]) < 1e-6]
T126 = [P126.conj().T @ T @ P126 for T in TS]
hw126 = P126.conj().T @ (B.conj().T @ np.kron(hw16, hw16))
hw126 /= np.linalg.norm(hw126)
Fh = describe(hw126, T126, 'highest weight (nu_R nu_R, SU(5))')
res = maximise(T126, 126, nstart=24, seed_vecs=[hw126])
describe(res[0][1], T126, 'multistart maximum')
Fs = np.array([r[0] for r in res])
print('   max - F(hw) =', res[0][0] - Fh, '  distinct end values:', np.unique(np.round(Fs, 4)))

# ---------- su(5) ----------
def suN(n):
    gens = []
    for a in range(n):
        for b in range(a + 1, n):
            m = np.zeros((n, n), complex); m[a, b] = m[b, a] = 0.5; gens.append(m)
            m = np.zeros((n, n), complex); m[a, b] = -0.5j; m[b, a] = 0.5j; gens.append(m)
    for k in range(1, n):
        dd = np.zeros(n); dd[:k] = 1; dd[k] = -k
        gens.append(np.diag(dd).astype(complex) / np.sqrt(2 * k * (k + 1)))
    return gens

def tensor2(gens, n, sym):
    basis = []
    for i in range(n):
        for j in range(i if sym else i + 1, n):
            v = np.zeros((n, n), complex)
            if i == j:
                v[i, i] = 1
            else:
                v[i, j] = 1 / np.sqrt(2); v[j, i] = (1 if sym else -1) / np.sqrt(2)
            basis.append(v.ravel())
    Bm = np.array(basis).T
    return [Bm.conj().T @ (np.kron(T, np.eye(n)) + np.kron(np.eye(n), T)) @ Bm for T in gens], Bm

for n in (3, 4, 5, 6, 8):
    g = suN(n)
    for sym, name in ((True, 'Sym^2'), (False, 'Lambda^2')):
        if not sym and n < 4:
            continue
        Ts, Bm = tensor2(g, n, sym)
        dd = Ts[0].shape[0]
        e = np.zeros((n, n), complex)
        if sym:
            e[0, 0] = 1
        else:
            e[0, 1] = 1 / np.sqrt(2); e[1, 0] = -1 / np.sqrt(2)
        hw = Bm.conj().T @ e.ravel()
        print(f'== SU({n}), {name} (dim {dd}) ==')
        Fh = describe(hw, Ts, 'highest weight')
        res = maximise(Ts, dd, nstart=20)
        describe(res[0][1], Ts, 'multistart maximum')
        print('   max - F(hw) =', res[0][0] - Fh)

print('== SU(5), 24 (real adjoint): tr ad_H^4 ==')
g5 = suN(5)
f = np.zeros((24, 24, 24))
for a in range(24):
    for b in range(24):
        c_ab = g5[a] @ g5[b] - g5[b] @ g5[a]
        for c in range(24):
            f[a, b, c] = np.real(-2j * np.trace(c_ab @ g5[c]))
Tad = [-1j * f[a] for a in range(24)]
def vec_of(Hm):
    return np.array([2 * np.real(np.trace(Hm @ g)) for g in g5])
sm = vec_of(np.diag([2, 2, 2, -3, -3]).astype(complex)); su4 = vec_of(np.diag([1, 1, 1, 1, -4]).astype(complex))
describe(sm.astype(complex), Tad, 'SM direction diag(2,2,2,-3,-3)')
describe(su4.astype(complex), Tad, 'SU(4)xU(1) direction diag(1,1,1,1,-4)')
res = maximise(Tad, 24, nstart=20, real=True)
describe(res[0][1].astype(complex), Tad, 'multistart maximum over real adjoint')
