"""Referee (GL-S), item 1: independent count of PS-invariant real quartics by the Weyl integration formula, evaluated
as an exact quadrature on a uniform grid of the maximal torus of SU(4) x SU(2)_L x SU(2)_R x U(1)_X x U(1)_PQ
(a different method from GL-S's Racah-Speiser / weight-multiplicity formula).

dim (Sym^4 V)^G = (1/|W|) int_T chi_{Sym^4 V}(t) |Delta(t)|^2 dt,  V = W + Wbar (real field space, complexified),
chi_{Sym^4} = (p1^4 + 6 p1^2 p2 + 3 p2^2 + 8 p1 p3 + 6 p4)/24, p_k(t) = chi_V(t^k).
The integrand is a trigonometric polynomial; the grid sizes exceed its largest frequency in every angle
(SU(4): 8 + 6 = 14 -> 16 points; SU(2): 8 + 2 = 10 -> 12; U(1)_X: 4 -> 6; U(1)_PQ: 8 -> 10), so the mean over the grid
is exact up to rounding.
Charges: X: Delta_R 1, Delta_L 1, Phi 0, Sigma 0; PQ: Delta_R 0, Delta_L 2, Phi 1, Sigma 1 (GL-S protocol s.2).
Delta_L is taken in the SAME SU(4) representation as Delta_R (W1 fields.py: H_L -> W_L H W_L^T); as a check the count
is also given with Delta_L in the conjugate representation (10bar).
Usage: python ref_count.py"""
import sys, itertools, time
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')

N4, N2, NX, NQ = 16, 12, 6, 10
th = 2 * np.pi * np.arange(N4) / N4
ph = 2 * np.pi * np.arange(N2) / N2
al = 2 * np.pi * np.arange(NX) / NX
be = 2 * np.pi * np.arange(NQ) / NQ

# SU(4) torus grid (theta1..3; theta4 = -(sum))
T1, T2, T3 = np.meshgrid(th, th, th, indexing='ij')
T1 = T1.ravel(); T2 = T2.ravel(); T3 = T3.ravel(); T4 = -(T1 + T2 + T3)
TH = np.stack([T1, T2, T3, T4])                                  # 4 x n4
vdm4 = np.ones(TH.shape[1])
for i in range(4):
    for j in range(i + 1, 4):
        vdm4 *= np.abs(np.exp(1j * TH[i]) - np.exp(1j * TH[j])) ** 2
w4 = vdm4 / 24.0                                                  # |W(SU(4))| = 24
w2 = 4 * np.sin(ph) ** 2 / 2.0                                    # |W(SU(2))| = 2

def chi4(k):   # fundamental at t^k
    return np.exp(1j * k * TH).sum(0)
def chi10(k):
    return (chi4(k) ** 2 + chi4(2 * k)) / 2
def chi10b(k):
    return np.conj(chi10(k))
def chi15(k):
    return np.abs(chi4(k)) ** 2 - 1
def chi2(k):
    return 2 * np.cos(k * ph)
def chi3(k):
    return 1 + 2 * np.cos(2 * k * ph)

def count(content, use_pq=True, use_x=True, L_conj=False):
    total = 0.0
    # loop over the SU(2)_L x SU(2)_R x U(1) x U(1) grid in vectorised blocks; SU(4) dimension vectorised
    PL, PR, AX, BQ = np.meshgrid(np.arange(N2), np.arange(N2), np.arange(NX if use_x else 1), np.arange(NQ if use_pq else 1),
                                 indexing='ij')
    PL = PL.ravel(); PR = PR.ravel(); AX = AX.ravel(); BQ = BQ.ravel()
    cache4 = {k: dict(c10=chi10(k), c10b=chi10b(k), c15=chi15(k)) for k in (1, 2, 3, 4)}
    nb = len(PL)
    for start in range(0, nb, 64):
        idx = slice(start, start + 64)
        pl = PL[idx]; pr = PR[idx]; ax = AX[idx]; bq = BQ[idx]
        p = {}
        for k in (1, 2, 3, 4):
            c = cache4[k]
            x = np.exp(1j * k * al[ax]) if use_x else np.ones(len(ax))
            q = np.exp(1j * k * be[bq]) if use_pq else np.ones(len(bq))
            c2l = 2 * np.cos(k * ph[pl]); c2r = 2 * np.cos(k * ph[pr])
            c3l = 1 + 2 * np.cos(2 * k * ph[pl]); c3r = 1 + 2 * np.cos(2 * k * ph[pr])
            chiW = np.zeros((len(pl), TH.shape[1]), complex)
            if 'R' in content:
                chiW += np.outer(c3r * x, c['c10'])
            if 'L' in content:
                chiW += np.outer(c3l * x * q ** 2, c['c10b'] if L_conj else c['c10'])
            if 'P' in content:
                chiW += np.outer(c2l * c2r * q, np.ones(TH.shape[1]))
            if 'S' in content:
                chiW += np.outer(c2l * c2r * q, c['c15'])
            p[k] = 2 * chiW.real                                    # chi_V = chi_W + conj(chi_W)
        s4 = (p[1] ** 4 + 6 * p[1] ** 2 * p[2] + 3 * p[2] ** 2 + 8 * p[1] * p[3] + 6 * p[4]) / 24
        wts = (w2[pl] * w2[pr])[:, None] * w4[None, :]
        total += np.sum(s4 * wts)
    ngrid = TH.shape[1] * N2 * N2 * (NX if use_x else 1) * (NQ if use_pq else 1)
    return total / ngrid

if __name__ == '__main__':
    t0 = time.time()
    for content in (['R'], ['P'], ['R', 'L'], ['R', 'L', 'P'], ['S'], ['P', 'S'], ['R', 'L', 'P', 'S']):
        a = count(content, use_pq=False)
        b = count(content, use_pq=True)
        print(f'{"+".join(content):8s}: X-neutral {a:12.6f}  X- and PQ-neutral {b:12.6f}   ({time.time() - t0:.0f} s)', flush=True)
    a = count(['R', 'L', 'P', 'S'], use_pq=False, L_conj=True); b = count(['R', 'L', 'P', 'S'], use_pq=True, L_conj=True)
    print(f'check, Delta_L in the 10bar of SU(4) (not GL-S content): X-neutral {a:.6f}, X- and PQ-neutral {b:.6f}')
    a = count(['R', 'L', 'P', 'S'], use_pq=False, use_x=False); b = count(['R', 'L', 'P', 'S'], use_pq=True, use_x=False)
    print(f'without U(1)_X: all {a:.6f}; PQ-neutral {b:.6f}')
    print(f'done in {time.time() - t0:.0f} s')
