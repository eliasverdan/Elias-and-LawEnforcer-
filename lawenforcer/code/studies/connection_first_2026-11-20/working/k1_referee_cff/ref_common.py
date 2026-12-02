"""Referee K1 (Scoping CFF): shared helpers, written independently of cff_checks.py.
Euclidean signature, real two-forms.  rho[sig, a] is a one-form with values in V* (row vector), lambda in V.
  Y^I_tau = eps^{mu nu sig tau} B^I_{mu nu} rho_sig        (the three-form B^I ^ rho, dualised)
  kinetic symbol  M[(sig,a), b] = eps^{mu nu sig tau} B^I_{mu nu} (T_I)_{ab} k_tau
"""
import itertools
import numpy as np


def levi(n):
    e = np.zeros((n,) * n)
    for p in itertools.permutations(range(n)):
        inv = sum(1 for i in range(n) for j in range(i + 1, n) if p[i] > p[j])
        e[p] = -1.0 if inv % 2 else 1.0
    return e


E4 = levi(4)
E3 = levi(3)


def thooft(sign):
    """sign=+1 self-dual, -1 anti-self-dual; S[i, mu, nu]"""
    S = np.zeros((3, 4, 4))
    for i in range(3):
        S[i, 0, i + 1] = sign
        S[i, i + 1, 0] = -sign
        S[i, 1:, 1:] += E3[i]
    return S


SD = thooft(+1)
ASD = thooft(-1)


def sigma_of(e, S=SD):
    return np.einsum('iab,am,bn->imn', S, e, e)


def wedge(B1, B2):
    """X^{IJ} = eps^{mnst} B1^I_mn B2^J_st"""
    return np.einsum('mnst,imn,jst->ij', E4, B1, B2)


def urbantke(B3):
    """g_{mu nu} ~ eps^{ijk} eps^{abcd} B^i_{mu a} B^j_{bc} B^k_{d nu} for a triple of two-forms"""
    g = np.einsum('ijk,abcd,ima,jbc,kdn->mn', E3, E4, B3, B3, B3)
    return 0.5 * (g + g.T)


def Wof(B):
    return np.einsum('mnst,imn->ist', E4, B)       # [I, sig, tau]


def kin(B, T, k):
    W = Wof(B)
    d = T[0].shape[0]
    return np.einsum('ist,iab,t->sab', W, np.array(T), k).reshape(4 * d, d)


def literal(B3, t3):
    """CDJM constraint for a triple (B^i, t_i) with t_i t_j = -delta/4 + eps t_k /2:
       (1 - P_half) Y = 0,  (P_half Y)^i = -(4/3) Y^j t_j t_i  (row action).  Matrix (3*4*d) x (4*d)."""
    W = Wof(B3)
    t = np.array(t3)
    d = t.shape[1]
    A = np.einsum('jst,jab,ibc->itcsa', W, t, t)
    C = np.einsum('ist,ac->itcsa', W, np.eye(d)) + (4.0 / 3.0) * A
    return C.reshape(3 * 4 * d, 4 * d)


def svals(C):
    return np.linalg.svd(C, compute_uv=False)


def kernel(C, n):
    u, s, vh = np.linalg.svd(C)
    return vh[-n:].conj().T, s


def cone_ratio(B, T, N, gmet, rng, ntry=5):
    """|det K_N(k)| / (g^{-1}(k,k))^(n/2) for random k; returns relative spread and rank"""
    gi = np.linalg.inv(gmet)
    out = []
    n = N.shape[1]
    d = T[0].shape[0]
    for _ in range(ntry):
        k = rng.normal(size=4)
        K = N.T @ kin(B, T, k)                     # (n, d)
        s = np.linalg.svd(K, compute_uv=False)
        out.append(np.prod(s[:min(n, d)]) / abs(k @ gi @ k) ** (min(n, d) / 2.0))
    out = np.array(out)
    return np.ptp(out) / np.mean(out)


def expm_ah(A):
    """exp of an anti-Hermitian matrix"""
    w, U = np.linalg.eigh(1j * A)
    return (U * np.exp(-1j * w)) @ U.conj().T


def expm_sym(A):
    w, U = np.linalg.eigh(A)
    return (U * np.exp(w)) @ U.T


def psd_invsqrt(X):
    w, U = np.linalg.eigh(X)
    return (U / np.sqrt(w)) @ U.T
