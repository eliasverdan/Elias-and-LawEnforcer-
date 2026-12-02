"""Referee check r2: model M1 (Sp(32) on C^2 x C^16, rho = su(2) x 1, S^3 only), by another construction.

Differences from the note's code:
  - S^3 is presented as (SU(2)_L x SU(2)_R)/SU(2)_diag (P_a = (t_a, -t_a), Q_a = (t_a, t_a)), not SO(4)/SO(3);
  - sp(32) is built in block form [[A, B], [-conj(B), conj(A)]] and the scalar space is found by solving the
    equivariance equations numerically in a randomly rotated basis (no tau (x) S ansatz);
  - V is evaluated by brute-force 32 x 32 commutators and compared with closed forms;
  - minimisation by a hand-written gradient flow on Sigma (and on H for the carrier slice), not L-BFGS on coordinates.
Also: the cubic couplings at a vacuum (the A1 caveat) and the even-rule content on N.
"""
import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(11)
out = []


def say(s=''):
    print(s, flush=True)
    out.append(s)


sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex)
t = [-0.5j * s for s in (sx, sy, sz)]                      # [t_a, t_b] = eps_abc t_c
eps = np.zeros((3, 3, 3))
for a, b, c in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
    eps[a, b, c], eps[b, a, c] = 1, -1
I16 = np.eye(16)
rho = [np.kron(tt, I16) for tt in t]


def comm(A, B):
    return A @ B - B @ A


def nrm2(A):
    return float(np.real(np.vdot(A, A)))


# ---------------- sp(32) cap u(32), block form, orthonormal basis, randomly rotated
basis = []
for i in range(16):
    for j in range(i, 16):
        for c in ((1j,) if i == j else (1.0, 1j)):
            A = np.zeros((16, 16), complex)
            if i == j:
                A[i, i] = c
            else:
                A[i, j] = c; A[j, i] = -np.conj(c)
            basis.append(np.block([[A, np.zeros((16, 16))], [np.zeros((16, 16)), A.conj()]]))
for i in range(16):
    for j in range(i, 16):
        for c in (1.0, 1j):
            B = np.zeros((16, 16), complex); B[i, j] += c; B[j, i] += c if i != j else 0
            basis.append(np.block([[np.zeros((16, 16)), B], [-B.conj(), np.zeros((16, 16))]]))
Om = np.block([[np.zeros((16, 16)), I16], [-I16, np.zeros((16, 16))]])
M = np.array([b.ravel() for b in basis])
Mr = np.concatenate([M.real, M.imag], axis=1)
Q_, R_ = np.linalg.qr(Mr.T)
Q_ = Q_[:, np.abs(np.diag(R_)) > 1e-9]
say(f'sp(32) cap u(32): dim {Q_.shape[1]} (expect 528)')
Rot = np.linalg.qr(rng.standard_normal((Q_.shape[1], Q_.shape[1])))[0]
Q_ = Q_ @ Rot
gb = [(q[:1024] + 1j * q[1024:]).reshape(32, 32) for q in Q_.T]
chk = max(np.abs(X.T @ Om + Om @ X).max() + np.abs(X.conj().T + X).max() for X in gb[::17])
say(f'  basis is symplectic and anti-Hermitian: max defect {chk:.1e}; rho(t_a) in sp(32): '
    f'{max(np.abs(r.T @ Om + Om @ r).max() for r in rho):.1e}')


def coords(X):
    v = X.ravel()
    return Q_.T @ np.concatenate([v.real, v.imag])


ad = [np.array([coords(comm(r, b)) for b in gb]).T for r in rho]   # ad(rho(Q_I)) on g, 528 x 528
# equivariance: [rho(Q_I), phi_a] = eps_{I a c} phi_c, unknowns phi_a in g (3 x 528)
n = len(gb)
rows = []
for I in range(3):
    for a in range(3):
        blk = np.zeros((n, 3 * n))
        blk[:, a * n:(a + 1) * n] += ad[I]
        for c in range(3):
            blk[:, c * n:(c + 1) * n] -= eps[I, a, c] * np.eye(n)
        rows.append(blk)
Aeq = np.vstack(rows)
s = np.linalg.svd(Aeq, compute_uv=False)
kdim = int(np.sum(s < 1e-9 * s[0])) + max(0, Aeq.shape[1] - len(s))
say(f'dim Hom_R(T, sp(32)) from the equivariance equations: {kdim} (note: 136)')
U, S, Vt = np.linalg.svd(Aeq, full_matrices=True)
ker = Vt[-kdim:].T
Cas = sum(a_ @ a_ for a_ in ad)
ev = np.round(np.linalg.eigvalsh((Cas + Cas.T) / 2), 6)
vals, cnts = np.unique(ev, return_counts=True)
say(f'  Casimir of ad(rho) on g: eigenvalues {dict(zip(vals.tolist(), cnts.tolist()))} (0: so(16) = 120; -2: 3 x 136)')


def phi_from_x(x):
    return [sum(xx * b for xx, b in zip(x[a * n:(a + 1) * n], gb)) for a in range(3)]


# every kernel element is t_a (x) Sigma for a real symmetric Sigma?
def sigma_of(phis):
    # project phi_a onto t_a (x) M: M = 2 * Tr_C2((t_a^dag (x) 1) phi_a)
    Ms = [2 * np.einsum('ij,iajb->ab', t[a].conj(), phis[a].reshape(2, 16, 2, 16)) for a in range(3)]
    return Ms


worst = 0.0
for k in range(10):
    x = ker @ rng.standard_normal(kdim)
    ph = phi_from_x(x)
    Ms = sigma_of(ph)
    rec = max(np.abs(np.kron(t[a], Ms[0]) - ph[a]).max() for a in range(3))
    worst = max(worst, rec, np.abs(Ms[0] - Ms[0].T).max(), np.abs(Ms[0].imag).max(), np.abs(Ms[1] - Ms[0]).max())
say(f'  every solution is phi_a = t_a (x) Sigma with one real symmetric Sigma: max defect {worst:.1e}')


# ---------------- the potential, brute force
def V_brute(Sigma):
    ph = [np.kron(tt, Sigma) for tt in t]
    tot = 0.0
    for a in range(3):
        for b in range(a + 1, 3):
            F = sum(eps[a, b, c] * rho[c] for c in range(3)) - comm(ph[a], ph[b])
            tot += nrm2(F)
    return tot


def V_closed(Sigma):
    D = Sigma @ Sigma - I16
    return 1.5 * float(np.trace(D @ D))


dev = 0.0
for k in range(20):
    Sg = rng.standard_normal((16, 16)) * 0.5; Sg = (Sg + Sg.T) / 2
    dev = max(dev, abs(V_brute(Sg) - V_closed(Sg)) / V_closed(Sg))
say(f'V(Sigma) = (3/2) Tr((Sigma^2 - 1)^2): max relative deviation over 20 random Sigma {dev:.1e}; V(0) = {V_brute(np.zeros((16, 16))):.4f}')

# ---------------- D5, E, conjugacy
J = np.block([[np.zeros((8, 8)), -np.eye(8)], [np.eye(8), np.zeros((8, 8))]])


def realify_vec(v):
    return np.concatenate([v.real, v.imag])


vD = np.zeros(8, complex); vD[2 * 3 + 0] = 1.0                 # e_nu = e4 (x) e_up, index 2c + s
vE = np.zeros(8, complex); vE[2 * 2 + 0] = vE[2 * 3 + 1] = 1 / np.sqrt(2)   # (e3 up + e4 dn)/sqrt2
eD, eE = realify_vec(vD), realify_vec(vE)
SD = I16 - 2 * np.outer(eD, eD)
SE = I16 - 2 * np.outer(eE, eE)


def Hpart(S):
    Sodd = (S - J @ S @ J.T) / 2            # J-anticommuting part = [[X, Y], [Y, -X]]
    return Sodd[:8, :8] + 1j * Sodd[:8, 8:]


say(f'D5-type Sigma_D = 1 - 2 e e^T: V = {V_brute(SD):.1e}; H-part = -v v^T: {np.allclose(Hpart(SD), -np.outer(vD, vD))};'
    f' Schmidt {np.round(np.linalg.svd(vD.reshape(4, 2), compute_uv=False), 4).tolist()}')
say(f'entangled  Sigma_E:              V = {V_brute(SE):.1e}; H-part = -v v^T: {np.allclose(Hpart(SE), -np.outer(vE, vE))};'
    f' Schmidt {np.round(np.linalg.svd(vE.reshape(4, 2), compute_uv=False), 4).tolist()}')
# rotation in the (eD, eE) plane
c_ = eD @ eE; w_ = eE - c_ * eD; w_ /= np.linalg.norm(w_)
th = np.arccos(c_)
Rm = I16 + np.sin(th) * (np.outer(w_, eD) - np.outer(eD, w_)) + (np.cos(th) - 1) * (np.outer(eD, eD) + np.outer(w_, w_))
say(f'  R in SO(16) with R Sigma_D R^T = Sigma_E: {np.allclose(Rm @ SD @ Rm.T, SE)}, det R = {np.linalg.det(Rm):.6f}; '
    f'R commutes with J (in U(8)): {np.allclose(Rm @ J, J @ Rm)}')
# also the current (J-even) parts of the two vacua
Aev = lambda S: (S + J @ S @ J.T) / 2
say(f'  current part of Sigma_D: eigenvalues {np.unique(np.round(np.linalg.eigvalsh(Aev(SD)), 6)).tolist()} (O(1) current vevs)')

# ---------------- multistart on Sigma (gradient flow, own code)
def grad_closed(Sg):
    D = Sg @ Sg - I16
    return 1.5 * 2 * (D @ Sg + Sg @ D)


def flow(Sg, steps=6000, lr=0.01):
    for _ in range(steps):
        Sg = Sg - lr * grad_closed(Sg)
        Sg = (Sg + Sg.T) / 2
    return Sg


sig_count = {}
for k in range(30):
    S0 = rng.standard_normal((16, 16)) * 0.5; S0 = (S0 + S0.T) / 2
    Sf = flow(S0)
    e_ = np.linalg.eigvalsh(Sf)
    key = (round(V_closed(Sf), 9), int(np.sum(e_ > 0)), int(np.sum(e_ < 0)))
    sig_count[key] = sig_count.get(key, 0) + 1
say(f'multistart (gradient flow, 30 starts): (V, #+1, #-1) -> {dict(sorted(sig_count.items()))}')

# ---------------- A3 at Sigma_D: Hessian kernel
def hess_closed(Sg):
    # V = 1.5 Tr((S^2-1)^2); second variation at S^2 = 1: 1.5 * 2 * Tr((S s + s S)^2) (+ terms with D = 0)
    symb = []
    for i in range(16):
        for j in range(i, 16):
            E_ = np.zeros((16, 16)); E_[i, j] = E_[j, i] = 1.0 if i == j else 1 / np.sqrt(2)
            symb.append(E_)
    L = np.array([(Sg @ e + e @ Sg).ravel() for e in symb]).T
    return 3.0 * L.T @ L


hD = np.linalg.eigvalsh(hess_closed(SD))
say(f'A3 at Sigma_D: Hessian zero modes {int(np.sum(hD < 1e-9))} (note: 15 = dim so(16) - dim so(15)); smallest nonzero {hD[hD > 1e-9].min():.3f}')

# ---------------- A1 caveat: cubic couplings at a vacuum
def cubic_coeff(S0, s1, s2=None):
    # coefficient of t^3 in V(S0 + t s1) (s2 None) by exact polynomial fit
    ts = np.linspace(-1, 1, 9)
    vals = [V_closed(S0 + tt * s1) for tt in ts]
    return np.polyfit(ts, vals, 4)[::-1][3]


sA = Aev(rng.standard_normal((16, 16))); sA = (sA + sA.T) / 2
sH0 = rng.standard_normal((16, 16)); sH0 = (sH0 + sH0.T) / 2; sH = (sH0 - J @ sH0 @ J.T) / 2
for name, S0 in (('phi = 0', np.zeros((16, 16))), ('Sigma_D (D5-type vacuum)', SD), ('Sigma = 1 (vacuum)', I16)):
    # term linear in the current fluctuation and quadratic in the carrier fluctuation:
    # d/dx d^2/dy^2 V(S0 + x sA + y sH) at 0, exact from the closed form: 1.5 * [Tr terms]
    h = 1e-3
    f = lambda x, y: V_closed(S0 + x * sA + y * sH)
    d = (f(h, h) - 2 * f(h, 0) + f(h, -h) - f(-h, h) + 2 * f(-h, 0) - f(-h, -h)) / (2 * h * h * h)
    say(f'cubic coupling (current) x (carrier)^2 at {name}: d^3V/dx dy^2 = {d:+.4f}; pure cubic along a random direction '
        f'{cubic_coeff(S0, sA + sH):+.4f}')

# ---------------- carrier slice (the note's M1-Z2 rule: carrier only)
def SH(H):
    return np.block([[H.real, H.imag], [H.imag, -H.real]])


Hr = rng.standard_normal((8, 8)) + 1j * rng.standard_normal((8, 8)); Hr = (Hr + Hr.T) / 4
G_ = Hr @ Hr.conj().T
say(f'carrier slice: V(SH(H)) / Tr((HH^dag - 1)^2) = {V_closed(SH(Hr)) / np.trace((G_ - np.eye(8)) @ (G_ - np.eye(8))).real:.6f} (note: 3)')
e8 = np.eye(4); up = np.array([1.0, 0.0])
comp = {'D5': np.outer(vD, vD), 'E': np.outer(vE, vE),
        'S-invertible decuplet': np.kron(np.outer(e8[3], e8[3]), np.eye(2)),
        'rank-two colour T': np.kron(np.outer(e8[2], e8[2]) + np.outer(e8[3], e8[3]), np.outer(up, up)),
        'real sextet (not in the note)': np.kron(np.outer(e8[0], e8[1]) - np.outer(e8[1], e8[0]), np.array([[0, 1], [-1, 0]])),
        'spread H = 1': np.eye(8)}
for k_, H in comp.items():
    H = H / np.linalg.norm(H)
    r = minimize(lambda s_: V_closed(SH(s_[0] * H)), [1.0], method='Nelder-Mead', options={'xatol': 1e-12, 'fatol': 1e-14})
    say(f'  slice V_min over scale, {k_}: {r.fun:.6f}')
# multistart on the slice over complex symmetric H (own gradient flow)
def flowH(H, steps=8000, lr=0.01):
    for _ in range(steps):
        G = H @ H.conj().T
        gr = 3 * 2 * ((G - np.eye(8)) @ H + H @ (G - np.eye(8)).T) / 1   # dV/dH* for V = 3 Tr((HH^+ - 1)^2), H symmetric
        H = H - lr * gr
        H = (H + H.T) / 2
    return H


qs = {}
for k in range(30):
    H0 = (rng.standard_normal((8, 8)) + 1j * rng.standard_normal((8, 8))) * 0.4; H0 = (H0 + H0.T) / 2
    Hf = flowH(H0)
    G = Hf @ Hf.conj().T
    key = (round(3 * float(np.trace((G - np.eye(8)) @ (G - np.eye(8))).real), 9), round(float(np.trace(G @ G).real / np.trace(G).real ** 2), 6))
    qs[key] = qs.get(key, 0) + 1
say(f'  slice multistart (30 starts): (V, purity q) -> {qs}  (note: all at V = 0, q = 1/8)')

# ---------------- the even rule on N: currents only
Aherm = rng.standard_normal((8, 8)) + 1j * rng.standard_normal((8, 8)); Aherm = (Aherm + Aherm.conj().T) / 2
SA = np.block([[Aherm.real, -Aherm.imag], [Aherm.imag, Aherm.real]])
say(f'even rule (scalars on N with tau = J are the currents): SA commutes with J: {np.allclose(SA @ J, J @ SA)}; '
    f'V(SA)/Tr((A^2-1)^2) = {V_closed(SA) / np.trace((Aherm @ Aherm - np.eye(8)) @ (Aherm @ Aherm - np.eye(8))).real:.6f}; '
    f'vacua A^2 = 1 for every signature, no carrier.')

open(__file__.replace('.py', '_output.txt'), 'w').write('\n'.join(out) + '\n')
