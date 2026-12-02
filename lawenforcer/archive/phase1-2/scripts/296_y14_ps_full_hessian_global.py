#!/usr/bin/env python3
"""SC296 -- full fundamental-field Hessian and global composite-potential audit."""

import numpy as np


def tilde_phi(phi):
    sigma2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    return sigma2 @ phi.conjugate() @ sigma2


def composites(phi, delta, sigma4, yn, ye, yu, yd, yr):
    phit = tilde_phi(phi)
    lepton = yn * phi + ye * phit
    quark = yu * phi + yd * phit
    s = np.kron(lepton, sigma4) + np.kron(quark, np.eye(4) - sigma4)
    h = np.zeros((8, 8), dtype=complex)
    for a in range(2):
        for i in range(4):
            for b in range(2):
                for j in range(4):
                    h[4*a+i, 4*b+j] = yr * delta[a, j] * delta[b, i]
    return h, s


def potential(phi, delta, sigma4, yn, ye, yu, yd, yr, mu=1.0):
    h, s = composites(phi, delta, sigma4, yn, ye, yu, yd, yr)
    x = h.conjugate().T @ h
    y = s @ s.conjugate().T
    return float(np.real(
        0.5 * np.trace(x @ x)
        + 2 * np.trace(x @ y)
        + np.trace(y @ y)
        - mu * np.trace(x)
        - 2 * mu * np.trace(y)
    ))


def unpack(z):
    phi = (z[0:4] + 1j*z[4:8]).reshape(2, 2)
    delta = (z[8:16] + 1j*z[16:24]).reshape(2, 4)
    sigma = np.zeros((4, 4), dtype=complex)
    sigma[np.diag_indices(4)] = z[24:28]
    k = 28
    for i in range(4):
        for j in range(i+1, 4):
            sigma[i, j] = z[k] + 1j*z[k+1]
            sigma[j, i] = z[k] - 1j*z[k+1]
            k += 2
    return phi, delta, sigma


def pack(phi, delta, sigma):
    z = np.zeros(40)
    z[0:4] = phi.real.ravel()
    z[4:8] = phi.imag.ravel()
    z[8:16] = delta.real.ravel()
    z[16:24] = delta.imag.ravel()
    z[24:28] = np.diag(sigma).real
    k = 28
    for i in range(4):
        for j in range(i+1, 4):
            z[k] = sigma[i, j].real
            z[k+1] = sigma[i, j].imag
            k += 2
    return z


def finite_gradient(fun, z, h=1e-6):
    out = np.zeros_like(z)
    for i in range(len(z)):
        zp, zm = z.copy(), z.copy()
        zp[i] += h
        zm[i] -= h
        out[i] = (fun(zp) - fun(zm)) / (2*h)
    return out


def finite_hessian(fun, z, h=2e-4):
    n = len(z)
    out = np.zeros((n, n))
    f0 = fun(z)
    for i in range(n):
        zp, zm = z.copy(), z.copy()
        zp[i] += h
        zm[i] -= h
        out[i, i] = (fun(zp) - 2*f0 + fun(zm)) / h**2
        for j in range(i+1, n):
            zpp, zpm, zmp, zmm = z.copy(), z.copy(), z.copy(), z.copy()
            zpp[i] += h; zpp[j] += h
            zpm[i] += h; zpm[j] -= h
            zmp[i] -= h; zmp[j] += h
            zmm[i] -= h; zmm[j] -= h
            out[i, j] = out[j, i] = (
                fun(zpp) - fun(zpm) - fun(zmp) + fun(zmm)
            ) / (4*h**2)
    return out


yu, yd = 1.0, 2.0
ye = np.sqrt(17/5)
yn, yr = 0.0, 1.0
v = np.sqrt(5/17)
w = 1.0
u = 1.0

phi0 = np.zeros((2, 2), dtype=complex)
phi0[0, 0] = v
delta0 = np.zeros((2, 4), dtype=complex)
delta0[0, 0] = w
sigma0 = np.zeros((4, 4), dtype=complex)
sigma0[0, 0] = u
z0 = pack(phi0, delta0, sigma0)

fun = lambda z: potential(*unpack(z), yn, ye, yu, yd, yr)
g = finite_gradient(fun, z0)
hess = finite_hessian(fun, z0)
eig = np.linalg.eigvalsh(hess)

print("V(SM-aligned) =", fun(z0))
print("gradient norm =", np.linalg.norm(g))
print("largest gradient components:")
for i in np.argsort(np.abs(g))[-8:][::-1]:
    print(i, g[i])
print("Hessian eigenvalues:")
print(eig)
print("negative/zero/positive =",
      np.sum(eig < -1e-5), np.sum(abs(eig) <= 1e-5), np.sum(eig > 1e-5))

# Global square-completion candidate: H=0 and SS*=mu I_8.
p = 1 / (yu + yd)
phi_g = p * np.eye(2, dtype=complex)
delta_g = np.zeros((2, 4), dtype=complex)
sigma_g = np.zeros((4, 4), dtype=complex)
h_g, s_g = composites(phi_g, delta_g, sigma_g, yn, ye, yu, yd, yr)
print("global candidate ||H|| =", np.linalg.norm(h_g))
print("global candidate ||SS*-I|| =",
      np.linalg.norm(s_g @ s_g.conjugate().T - np.eye(8)))
print("V(global candidate) =", potential(
    phi_g, delta_g, sigma_g, yn, ye, yu, yd, yr))
