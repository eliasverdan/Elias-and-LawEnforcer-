"""Referee check r8: the controls C0b (SO(7) over S^5, Mexican hat) and M5 (SU(3) over S^3 = SU(2)/1).

C0b: closed form V = 20 (|z|^2 - 1)^2 derived by hand ([E(a,5), E(b,5)] = -E(a,b), 10 pairs, |E|^2 = 2) and checked by
brute force with base point e0 instead of e5. M5: S^3 = SU(2) with Pauli-based generators normalised |m|^2 = 1; vacua are
Lie homomorphisms su(2) -> su(3); unbroken dimensions from the centraliser; cubic term at phi = 0 nonzero.
"""
import numpy as np

rng = np.random.default_rng(13)
out = []


def say(s=''):
    print(s, flush=True)
    out.append(s)


def E(i, j, n):
    M = np.zeros((n, n)); M[i, j], M[j, i] = 1.0, -1.0
    return M


def comm(A, B):
    return A @ B - B @ A


# C0b with base point e0 of R^6; rho(so(5) on e1..e5) -> so(7) on e1..e5; scalars z1 E(a,0) + z2 E(a,6)
def V7(z):
    ph = [z[0] * E(a, 0, 7) + z[1] * E(a, 6, 7) for a in range(1, 6)]
    tot = 0.0
    for i in range(5):
        for j in range(i + 1, 5):
            Pij = comm(E(0, i + 1, 7), E(0, j + 1, 7))        # rho([P_a, P_b]) with P_a = E(0, a) embedded
            F = Pij - comm(ph[i], ph[j])
            tot += np.sum(F * F)
    return tot


dev = max(abs(V7(z) - 20 * (z @ z - 1) ** 2) for z in rng.standard_normal((20, 2)) * 1.3)
say(f'C0b: V(z) = 20 (|z|^2 - 1)^2, max deviation {dev:.1e}; V(0) = {V7(np.zeros(2)):.4f} (note: 20)')

# M5
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex)
m = [1j * s / np.sqrt(2) for s in (sx, sy, sz)]
f = np.zeros((3, 3, 3))
for a in range(3):
    for b in range(3):
        C = comm(m[a], m[b])
        f[a, b] = [np.real(np.trace(C @ mm.conj().T)) for mm in m]
say(f'M5: |f_ab^c| max = {np.abs(f).max():.4f} (note: 1.41)')


def V5(ph):
    tot = 0.0
    for a in range(3):
        for b in range(a + 1, 3):
            F = sum(f[a, b, c] * ph[c] for c in range(3)) - comm(ph[a], ph[b])
            tot += float(np.real(np.vdot(F, F)))
    return tot


def embed2(X):
    Z = np.zeros((3, 3), complex); Z[:2, :2] = X
    return Z


L = [E(1, 2, 3).astype(complex), E(2, 0, 3).astype(complex), E(0, 1, 3).astype(complex)]   # so(3) in su(3)


def fit_hom(gens):
    # find c, sign/permutation-free: solve phi_a = sum_b M_ab gens_b with [phi_a, phi_b] = f_ab^c phi_c by least squares
    from scipy.optimize import least_squares
    def res(x):
        Mx = x.reshape(3, 3)
        ph = [sum(Mx[a, b] * gens[b] for b in range(3)) for a in range(3)]
        r = []
        for a in range(3):
            for b in range(a + 1, 3):
                D = sum(f[a, b, c] * ph[c] for c in range(3)) - comm(ph[a], ph[b])
                r.extend(np.concatenate([D.real.ravel(), D.imag.ravel()]))
        return np.array(r)
    best = None
    for _ in range(40):
        sol = least_squares(res, 2.0 * rng.standard_normal(9))
        if np.linalg.norm(sol.x) < 0.5:          # exclude the trivial homomorphism phi = 0
            continue
        if best is None or sol.cost < best.cost:
            best = sol
    Mx = best.x.reshape(3, 3)
    return [sum(Mx[a, b] * gens[b] for b in range(3)) for a in range(3)]


su3 = []
for i in range(3):
    for j in range(i + 1, 3):
        A = np.zeros((3, 3), complex); A[i, j], A[j, i] = 1, -1; su3.append(A)
        B = np.zeros((3, 3), complex); B[i, j], B[j, i] = 1j, 1j; su3.append(B)
su3 += [1j * np.diag([1, -1, 0]).astype(complex), 1j * np.diag([1, 1, -2]).astype(complex)]


def unbroken(ph):
    cols = [np.concatenate([np.concatenate([comm(h, p).real.ravel(), comm(h, p).imag.ravel()]) for p in ph]) for h in su3]
    return 8 - np.linalg.matrix_rank(np.array(cols).T, tol=1e-8)


for name, ph in (('phi = 0', [np.zeros((3, 3), complex)] * 3), ('2+1 embedding', fit_hom([embed2(x) for x in m])),
                 ('principal (spin 1)', fit_hom(L))):
    say(f'  {name}: V = {V5(ph):.2e}, unbroken dim {unbroken(ph)} (note: 8, 1, 0)')
# cubic term at phi = 0
u = [sum(c * g for c, g in zip(rng.standard_normal(8), su3)) for _ in range(3)]
ts = np.linspace(-1, 1, 9)
c = np.polyfit(ts, [V5([t * x for x in u]) for t in ts], 4)[::-1]
say(f'  cubic coefficient of V(t u) at phi = 0 along a random direction: {c[3]:+.4f} (nonzero: non-symmetric presentation)')
open(__file__.replace('.py', '_output.txt'), 'w').write('\n'.join(out) + '\n')
