"""quotient_threshold.py -- exploratory (27 Sep 2026, KK repair, lens: free quotients).

Is the tree relation g3 = g~ (U(1)_{B-L}, SU(4)-normalised) on N3 = N/<W_B> UV-protected?  Method of images: on a free
quotient the SU(4)-breaking part of any weighted heat trace comes only from the twisted (gamma != 1) images, which are
exponentially small as t -> 0 (W_B moves every point of S^5(a) by the geodesic distance 2 pi a/3). Then zeta_D(0) = 0
(no log running, no power-law terms) and the non-universal threshold is finite: zeta_D'(0) = int_0^inf K_D(t) dt/t.

Toy tower: a real scalar field on S^5(a=1) x S^3(b = a/rho), Z3-untwisted, of either antipodal parity; weights
T3 - T~ summed over the surviving (triality-0) components of each harmonic (l,0,0) x (k/2,k/2).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.integrate import quad

out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)

def su3_dim(p, q): return (p + 1) * (q + 1) * (p + q + 2) / 2
def su3_C2(p, q): return (p * p + q * q + p * q + 3 * p + 3 * q) / 3.0
def weights(l):
    """(sum over triality-0 comps of T3 - T~, full-irrep T3 - T~, full-irrep T3) for the S^5 harmonic (l,0,0) = SU(4) [0,l,0].
    partition (l,l,0,0); mu = (l, m, 0), SU(3) (l-m, m), B-L = (l+m)/3 - (l-m) (average zero by the m <-> l-m symmetry)."""
    d0 = dfull = t3full = 0.0
    bls = []
    for m in range(l + 1):
        p, q = l - m, m
        dim = su3_dim(p, q)
        bl = (l + m) / 3.0 - (l - m)
        bls.append((dim, bl))
    avg = sum(d * b for d, b in bls) / sum(d for d, b in bls)
    for m in range(l + 1):
        p, q = l - m, m
        dim = su3_dim(p, q)
        bl = (l + m) / 3.0 - (l - m) - avg
        t3 = dim * su3_C2(p, q) / 8.0
        tt = dim * 3.0 / 8.0 * bl * bl
        dfull += t3 - tt; t3full += t3
        if (l + m) % 3 == 0:
            d0 += t3 - tt
    return d0, dfull, t3full

LMAX = 1500
W = [weights(l) for l in range(LMAX + 1)]
say('SU(4) check: max |sum_full (T3 - T~)| / T3 over l <= 60 =', max(abs(W[l][1]) / max(W[l][2], 1) for l in range(1, 61)))
say('first projected weights d_l (l = 0..12):', [round(W[l][0], 4) for l in range(13)])
say('ratio d_l / T3_full(l) for l = 50, 51, 52:', [round(W[l][0] / W[l][2], 6) for l in (50, 51, 52)])

def KD(t, parity, rho, kmax=400):
    """K_D(t) = sum_{l,k} d_l (k+1)^2 exp(-t [l(l+4) + rho^2 k(k+2)]) with (-1)^(l+k) = parity (parity 0: all)."""
    ls = np.arange(LMAX + 1); d = np.array([w[0] for w in W])
    el = np.exp(-t * ls * (ls + 4.0)) * d
    ks = np.arange(kmax + 1); ek = (ks + 1.0) ** 2 * np.exp(-t * rho * rho * ks * (ks + 2.0))
    if parity == 0:
        tot = el.sum() * ek.sum()
    else:
        le, lo = el[0::2].sum(), el[1::2].sum(); ke, ko = ek[0::2].sum(), ek[1::2].sum()
        tot = (le * ke + lo * ko) if parity == 1 else (le * ko + lo * ke)
    return tot
def KT3(t, parity, rho, kmax=400):
    ls = np.arange(LMAX + 1); d = np.array([w[2] for w in W]) / 3.0
    el = np.exp(-t * ls * (ls + 4.0)) * d
    ks = np.arange(kmax + 1); ek = (ks + 1.0) ** 2 * np.exp(-t * rho * rho * ks * (ks + 2.0))
    return el.sum() * ek.sum()

rho = 1.29
say('\nsmall-t behaviour (rho = %.2f, all parities): K_D(t) against the untwisted T3 trace /3 and exp(-(2pi/3)^2/(4t))' % rho)
for t in (0.02, 0.05, 0.1, 0.2, 0.5, 1.0):
    say('  t = %.2f: K_D = %+.4e   K_T3/3 = %.4e   ratio = %+.2e   exp(-d^2/4t) = %.2e'
        % (t, KD(t, 0, rho), KT3(t, 0, rho), KD(t, 0, rho) / KT3(t, 0, rho), math.exp(-(2 * math.pi / 3) ** 2 / (4 * t))))

say('\nzeta_D\'(0) = int_0^inf K_D dt/t  (zeta_D(0) = 0 on a free quotient); delta(alpha3^-1 - alpha~^-1) = beta zeta_D\'(0)/(4 pi), beta = 1/6 per real scalar')
for parity, name in ((-1, 'odd'), (1, 'even'), (0, 'both')):
    for rho in (1.0, 1.29, 1.41):
        # the l = k = 0 mode has d = 0; K_D decays like exp(-5 t) (lowest mode with d != 0) at large t
        f = lambda t: KD(t, parity, rho) / t
        val = quad(f, 1e-3, 2.0, limit=400)[0] + quad(f, 2.0, 60.0, limit=200)[0]
        tail0 = KD(1e-3, parity, rho)
        say('  parity %-4s rho %.2f: zeta_D\'(0) = %+.5f  -> delta alpha^-1 per real scalar tower = %+.5f  (K_D(1e-3) = %.1e)'
            % (name, rho, val, val / 6.0 / (4 * math.pi), tail0))

open(str(_REPO / "code/studies/kk_repair_2026-09-27/working/quotient_threshold_output.txt"),
     'w', encoding='utf-8').write('\n'.join(out) + '\n')
