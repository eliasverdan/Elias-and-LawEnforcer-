import numpy as np
from refcommon import *

mW, vec, unvec = model_W()
h0 = vec(sm_point()); r0 = np.concatenate([h0.real, h0.imag]); N = 30

def gradF(r):
    F, G = mW.Fg(r[:N] + 1j * r[N:])
    return F, np.concatenate([G.real, G.imag])

def sphere_hessian_F(r0):
    n = len(r0); eps = 1e-4
    Hm = np.zeros((n, n))
    for i in range(n):
        e = np.zeros(n); e[i] = eps
        Hm[:, i] = (gradF(r0 + e)[1] - gradF(r0 - e)[1]) / (2 * eps)
    Hm = (Hm + Hm.T) / 2
    F, g = gradF(r0)
    P = np.eye(n) - np.outer(r0, r0)
    return P @ (Hm - (r0 @ g) * np.eye(n)) @ P, F, g

def bound_fn(r, t):
    r = r / np.linalg.norm(r)
    H = unvec(r[:N] + 1j * r[N:])
    G = np.array([[np.trace(H[i].conj().T @ H[j]) for j in range(3)] for i in range(3)])
    rho = sum(A @ A.conj().T for A in H)
    B = sum(np.kron(A, A) for A in H)
    return (1 - t + t * t / 2) * (1 - np.trace(G @ G).real), 2 * (1 - np.trace(rho @ rho).real), (t / 2) * (6 - t) * np.sum(np.abs(B) ** 2)

def num_hessian(f, r0, eps=1e-3):
    n = len(r0); Hm = np.zeros((n, n)); f0 = f(r0)
    fp = [f(r0 + eps * np.eye(n)[i]) for i in range(n)]; fm = [f(r0 - eps * np.eye(n)[i]) for i in range(n)]
    for i in range(n):
        Hm[i, i] = (fp[i] - 2 * f0 + fm[i]) / eps ** 2
        for j in range(i):
            ei = eps * np.eye(n)[i]; ej = eps * np.eye(n)[j]
            Hm[i, j] = Hm[j, i] = (f(r0 + ei + ej) - f(r0 + ei - ej) - f(r0 - ei + ej) + f(r0 - ei - ej)) / (4 * eps ** 2)
    return Hm

# orbit tangent space at SM point
d = deltas_W(sm_point())
Tan = np.array([np.concatenate([(1j * vec(v)).real, (1j * vec(v)).imag]) for v in d])
print("orbit dimension:", np.linalg.matrix_rank(Tan, tol=1e-9), " transverse dimension in the unit sphere:", 59 - np.linalg.matrix_rank(Tan, tol=1e-9))
U, s, Vt = np.linalg.svd(Tan); tanb = Vt[:9]

def mult(ev, tol=1e-5):
    out = []
    for v in sorted(ev):
        if out and abs(out[-1][0] - v) < tol: out[-1][1] += 1
        else: out.append([v, 1])
    return [(round(float(a), 5), b) for a, b in out]

P = np.eye(60) - np.outer(r0, r0)
for t in [0.906, 3.0, 5.5, 5.99, 6.0, 6.5, 0.0, 0.05]:
    mW.set(1.0, t)
    Hs, F, g = sphere_hessian_F(r0)
    # stationarity on the sphere
    gs = g - (g @ r0) * r0
    ev, evec = np.linalg.eigh(Hs)
    # remove the radial zero
    nz = np.sum(np.abs(ev) < 1e-5) - 1
    npos = np.sum(ev > 1e-5); nneg = np.sum(ev < -1e-5)
    # are the zero modes exactly the tangent space?
    Z = evec[:, np.abs(ev) < 1e-5]
    resid = np.linalg.norm(tanb @ Z @ Z.T - tanb)
    print("t=%-5g |grad on sphere|=%.1e  Hessian of F on sphere: zero modes (excl. radial)=%d, positive=%d, negative=%d, tangent-in-kernel resid=%.1e" % (t, np.linalg.norm(gs), nz, npos, nneg, resid))
    print("        eigenvalues of -Hess F (with multiplicity):", mult(-ev))
    # Hessian of the lower bound, total and term by term
    Hb = [P @ num_hessian(lambda r, k=k: bound_fn(r, t)[k], r0) @ P for k in range(3)]
    Htot = sum(Hb)
    evb = np.linalg.eigvalsh(Htot)
    print("        Hessian of the item-3 bound: zero modes (excl. radial)=%d, negative=%d, smallest nonzero=%.5f ; ranks of the three terms: %s" % (np.sum(np.abs(evb) < 1e-4) - 1, np.sum(evb < -1e-4), min([v for v in evb if abs(v) > 1e-4], default=float('nan')), [int(np.sum(np.abs(np.linalg.eigvalsh(h)) > 1e-4)) for h in Hb]))
    # -Hess F  >=  Hess(bound) ?  (x=1)
    dd = np.linalg.eigvalsh(-Hs - Htot)
    print("        min eig of (-Hess F - Hess bound) = %.2e ; eigenvalues of Hess bound: %s" % (dd.min(), mult(evb, 1e-3)))
