"""Scoping MSC (30 Nov 2026): shared pieces. Level-1 modular forms E4, E6 and the weight-(-k, 0, k) family texture.

Assignment: F_i and F^c_i (i = 1, 2, 3) trivial singlets of modular weights (-k, 0, +k) (the same for F and F^c: the
construction's parity P maps one to the other); Phi, Sigma, Delta_R weight 0. A Dirac entry (i, j) carries the
holomorphic forms of weight k_i + k_j (none if negative; the constant if zero):
      [ 0        0          a            ]
  M = [ 0        b          g A(tau)     ]      k = 6: A = E6, (B, C) = (E4^3, E6^2);  k = 4: A = E4, B = E4^2, C absent.
      [ a'       g' A(tau)  d B + e C    ]
P (tau -> -tau*, M(tau) = M(-tau*)^dag): a' = conj(a), g' = conj(g), b, d, e real.  CP as well: a, g real.
Majorana (F^c F^c Delta_R): the same entries, complex symmetric (a' = a, g' = g).
The forms are normalised to 1 at the cusp. Canonical normalisation of the kinetic terms multiplies entry (i, j) by
(2 Im tau)^((k_i + k_j)/2); every entry holds forms of one weight, so this is absorbed in the couplings.
"""
import math
import numpy as np

NQ = 80


def _sigma(p, n):
    s = np.zeros(n + 1)
    for d in range(1, n + 1):
        s[d::d] += float(d) ** p
    return s


SIG3, SIG5 = _sigma(3, NQ), _sigma(5, NQ)
NN = np.arange(NQ + 1)


def E4(tau):
    q = np.exp(2j * np.pi * complex(tau))
    return 1.0 + 240.0 * np.sum(SIG3[1:] * q ** NN[1:])


def E6(tau):
    q = np.exp(2j * np.pi * complex(tau))
    return 1.0 - 504.0 * np.sum(SIG5[1:] * q ** NN[1:])


def forms(tau, k=6):
    """(A, B, C): the weight-k form and the weight-2k forms."""
    e4, e6 = E4(tau), E6(tau)
    if k == 6:
        return e6, e4 ** 3, e6 ** 2
    if k == 4:
        return e4, e4 ** 2, 0.0
    raise ValueError(k)


def tex(c, tau, k=6, majorana=False):
    """c = (a, b, g, d, e); a, g may be complex (P only). Dirac: Hermitian couplings; Majorana: symmetric."""
    a, b, g, d, e = c
    A, B, C = forms(tau, k)
    M = np.zeros((3, 3), complex)
    M[0, 2] = a
    M[1, 1] = b
    M[1, 2] = g * A
    M[2, 2] = d * B + e * C
    if majorana:
        M[2, 0], M[2, 1] = a, g * A
    else:
        M[2, 0], M[2, 1] = np.conj(a), np.conj(g) * A
    return M


KQ = 1.0 / math.sqrt(12.0)
H_B = np.array([0.87130, 0.000535, 0.013644, -0.490564])        # H_b's light doublet (MF4 protocol sec. 0.2)
H_K1 = np.array([0.8705, 0.0005, 0.0136, -0.4920])              # K1's (Scoping TB sec. 3.1)


def quark_masses(Yp, Ys, h):
    """M_u / v, M_d / v, M_e / v in the benchmark's Yukawa form (Phi and Sigma only), h possibly complex
    (Scoping TB sec. 3.1: M_u = conj(h0) Y + kq conj(h1) S, M_d = h2 Y + kq h3 S)."""
    h0, h1, h2, h3 = h
    Mu = np.conj(h0) * Yp + KQ * np.conj(h1) * Ys
    Md = h2 * Yp + KQ * h3 * Ys
    Me = h2 * Yp - 3 * KQ * h3 * Ys
    return Mu, Md, Me


def theta_bar(Yp, Ys, h):
    Mu, Md, _ = quark_masses(Yp, Ys, h)
    return float(np.angle(np.linalg.det(Mu)) + np.angle(np.linalg.det(Md)))


def wrap(x):
    return (x + math.pi) % (2 * math.pi) - math.pi


def jarlskog_inv(Mu, Md):
    """Im det [Mu Mu^dag, Md Md^dag]: zero iff no CP violation in the charged current (non-degenerate masses)."""
    Hu, Hd = Mu @ Mu.conj().T, Md @ Md.conj().T
    Cm = Hu @ Hd - Hd @ Hu
    sc = (np.linalg.norm(Hu) * np.linalg.norm(Hd)) ** 3
    return float(np.imag(np.linalg.det(Cm)) / sc)


def ckm(Mu, Md):
    """Masses (ascending) and the CKM observables (s12, s23, s13, J) from M = U_L^* ... convention-free: left
    rotations diagonalise M M^dag."""
    wu, Uu = np.linalg.eigh(Mu @ Mu.conj().T)
    wd, Ud = np.linalg.eigh(Md @ Md.conj().T)
    V = Uu.conj().T @ Ud
    s13 = abs(V[0, 2])
    c13 = math.sqrt(max(1 - s13 ** 2, 1e-300))
    s12, s23 = abs(V[0, 1]) / c13, abs(V[1, 2]) / c13
    J = float(np.imag(V[0, 1] * V[1, 2] * np.conj(V[0, 2]) * np.conj(V[1, 1])))
    return np.sqrt(np.abs(wu)), np.sqrt(np.abs(wd)), s12, s23, s13, J
