"""Gauge-first composite metric (17 Nov 2026, exploratory, NOT registered).
Urbantke's metric of a triple of two-forms B^i (the curvature of an SU(2) connection in the pure-connection form
of gravity):   gt_{mu nu} = eps^{ijk} eps^{abcd} B^i_{mu a} B^j_{b c} B^k_{d nu}   (a densitised metric).
Euclidean signature, so that the self-dual background is real.  Questions:
 U1  at the self-dual background, is gt proportional to delta?
 U2  rank of the linearised map  delta B (18 components) -> delta gt (10): do the composite metric's variations
     fill the whole of Sym^2?
 U3  at fixed momentum k, delta B^i = k ^ a^i (a = connection perturbation, 12 components): rank of a -> delta gt,
     and its kernel; is k.xi (the diffeomorphism symbol) in the image, produced by a^i = iota_xi Sigma^i?
Run: py -3.11 gf_urbantke.py > gf_urbantke_output.txt
"""
import itertools
import numpy as np
rng = np.random.default_rng(20261123)

def perm_sign(p):
    s = 1
    p = list(p)
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]; p[i], p[j] = p[j], p[i]; s = -s
    return s

eps4 = np.zeros((4, 4, 4, 4)); eps3 = np.zeros((3, 3, 3))
for p in itertools.permutations(range(4)):
    eps4[p] = perm_sign(p)
for p in itertools.permutations(range(3)):
    eps3[p] = perm_sign(p)

# self-dual 't Hooft symbols, indices (i; mu, nu), mu = 0 is the fourth direction
Sig = np.zeros((3, 4, 4))
for i in range(3):
    Sig[i, 0, i + 1] = 1; Sig[i, i + 1, 0] = -1
    for j in range(3):
        for k in range(3):
            Sig[i, j + 1, k + 1] += eps3[i, j, k]

def urb(B):
    return np.einsum('ijk,abcd,ima,jbc,kdn->mn', eps3, eps4, B, B, B)

g0 = urb(Sig)
print("U1  gt at the background:\n", np.round(g0, 10))
print("    symmetric:", np.allclose(g0, g0.T), "  proportional to delta:", np.allclose(g0, g0[0, 0] * np.eye(4)))

def dgt(dB):
    """linearisation of urb at Sig"""
    e = 1e-6
    return (urb(Sig + e * dB) - urb(Sig - e * dB)) / (2 * e)

def sym_vec(h):
    return np.array([h[m, n] for m in range(4) for n in range(m, 4)])

# U2
cols = []
for i in range(3):
    for m in range(4):
        for n in range(m + 1, 4):
            dB = np.zeros((3, 4, 4)); dB[i, m, n] = 1; dB[i, n, m] = -1
            h = dgt(dB)
            assert np.allclose(h, h.T, atol=1e-6)
            cols.append(sym_vec(h))
J = np.array(cols).T
sv = np.linalg.svd(J, compute_uv=False)
print("\nU2  singular values of delta B -> delta gt:", np.round(sv, 6))
print("    rank:", int((sv > 1e-6 * sv[0]).sum()), "of 10")

# U3
for trial in range(3):
    k = rng.normal(size=4)
    cols = []
    for i in range(3):
        for m in range(4):
            a = np.zeros((3, 4)); a[i, m] = 1
            dB = np.einsum('m,in->imn', k, a) - np.einsum('n,im->imn', k, a)
            cols.append(sym_vec(dgt(dB)))
    Jk = np.array(cols).T
    sv = np.linalg.svd(Jk, compute_uv=False)
    rk = int((sv > 1e-6 * sv[0]).sum())
    # diffeomorphism: a^i_mu = xi^nu Sigma^i_{nu mu}
    res = []
    for _ in range(3):
        xi = rng.normal(size=4)
        a = np.einsum('n,inm->im', xi, Sig)
        dB = np.einsum('m,in->imn', k, a) - np.einsum('n,im->imn', k, a)
        h = dgt(dB)
        target = np.outer(k, xi) + np.outer(xi, k)
        # densitised metric: delta(sqrt g g) = sqrt g (h + (1/2) tr h g); compare up to the trace part and a factor
        A = np.array([sym_vec(target), sym_vec(np.eye(4))]).T
        coef, r, *_ = np.linalg.lstsq(A, sym_vec(h), rcond=None)
        res.append((np.linalg.norm(A @ coef - sym_vec(h)) / np.linalg.norm(sym_vec(h)), coef[0], coef[1] / (k @ xi)))
    print(f"\nU3  trial {trial}: rank of a -> delta gt at fixed k: {rk} (12 components, 3 gauge)")
    print("    a = iota_xi Sigma gives delta gt = c1 (k.xi symbol) + c2 (k,xi) delta; (residual, c1, c2):")
    for r in res:
        print("      residual %.1e   c1 = %.4f   c2 = %.4f" % r)
