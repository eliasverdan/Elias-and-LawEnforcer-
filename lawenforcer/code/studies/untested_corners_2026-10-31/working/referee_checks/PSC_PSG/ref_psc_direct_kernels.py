"""ref_psc_direct_kernels.py -- referee check of PSC REPORT 3.0's level-pair kernels by a different method.

Method (mine): the second-order term of Tr g(D), g(x) = f(x^2), for delta D = O e^{ipx} + h.c. is the
Daleckii-Krein sum  S2 = int d^4k/(2pi)^4 sum_{s,s'=+-} (g')^[1](s E_i(k+p), s' E_j(k)) T_ss'(k, k+p),
with the spinor traces done ANALYTICALLY (P_s(k, mu) = (1 + s (gamma.k + gamma_5 mu)/E)/2):
   vector, transverse unit eps:  T = 1 + s s' (2 (eps.k)^2 - k.k' - mu_i mu_j)/(E_i E_j),  (eps.k)^2 -> k^2 sin^2/3
   scalar gamma_5:               T = 1 + s s' (mu_i mu_j - k.k')/(E_i E_j).
2D Gauss-Legendre in (|k|, theta) on two grids.  f, f', f'' analytic.  No Feynman parameters, no proper time,
no eigenvector numerics, nothing from psc_common.py.  Compared with the closed forms of REPORT 3.0 / psc_common.py
docstring (evaluated here with my own scipy quadrature of J_n):
   VT = [16 q (J1-J2) + 4 (mu_i-mu_j)^2 J0 + 4 (b-a)(2 J1 - J0)]/16pi^2,  SS = 4[(q + (mu_i+mu_j)^2) J0 - f1(a) - f1(b)]/16pi^2,
   E(xi) = xi(1-xi) q + (1-xi) a + xi b,  a = mu_i^2, b = mu_j^2.
Cutoffs: sign-changing members of the registered sub-families (R1 two exponentials, R2 damped cosine, R3 C^2 bump
dip -- non-analytic, never checked by the test's C3, which used e^-u only).  Level pairs (0,0), (+,0), (+,-).
Writes ref_psc_direct_kernels_output.txt.
"""
import os
import numpy as np
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
PI16 = 16 * np.pi ** 2


def log(s=''):
    print(s, flush=True)
    OUT.append(s)


class Cut:
    def __init__(self, kind, **p):
        self.kind, self.p = kind, p

    def f(self, u):
        p = self.p
        if self.kind == 'R1':
            return np.exp(-u) - p['a'] * np.exp(-p['b'] * u)
        if self.kind == 'R2':
            return np.exp(-u) * np.cos(p['om'] * u)
        x = (u - p['u0']) / p['w']
        return np.exp(-u) - p['a'] * np.where(np.abs(x) < 1, (1 - x * x) ** 3, 0.0)

    def fp(self, u):
        p = self.p
        if self.kind == 'R1':
            return -np.exp(-u) + p['a'] * p['b'] * np.exp(-p['b'] * u)
        if self.kind == 'R2':
            om = p['om']
            return -np.exp(-u) * (np.cos(om * u) + om * np.sin(om * u))
        x = (u - p['u0']) / p['w']
        Bp = np.where(np.abs(x) < 1, -6 * x * (1 - x * x) ** 2, 0.0) / p['w']
        return -np.exp(-u) - p['a'] * Bp

    def fpp(self, u):
        p = self.p
        if self.kind == 'R1':
            return np.exp(-u) - p['a'] * p['b'] ** 2 * np.exp(-p['b'] * u)
        if self.kind == 'R2':
            om = p['om']
            return np.exp(-u) * ((1 - om * om) * np.cos(om * u) + 2 * om * np.sin(om * u))
        x = (u - p['u0']) / p['w']
        Bpp = np.where(np.abs(x) < 1, -6 * (1 - x * x) ** 2 + 24 * x * x * (1 - x * x), 0.0) / p['w'] ** 2
        return np.exp(-u) - p['a'] * Bpp

    def breaks(self):
        if self.kind == 'R3':
            return [self.p['u0'] - self.p['w'], self.p['u0'], self.p['u0'] + self.p['w']]
        return []

    def f1(self, E):                       # int_E^inf f
        bp = [b for b in self.breaks() if b > E]
        val = 0.0
        pts = [E] + bp + [E + 60.0]
        for lo, hi in zip(pts[:-1], pts[1:]):
            val += quad(self.f, lo, hi, limit=400, epsabs=1e-15, epsrel=1e-13)[0]
        return val


def Jn(cut, q, a, b):
    """J_n = int_0^1 xi^n f(E(xi)) dxi, n = 0,1,2 (scipy quad, split where E crosses a breakpoint)."""
    E = lambda x: x * (1 - x) * q + (1 - x) * a + x * b
    pts = [0.0, 1.0]
    for c in cut.breaks():
        # roots of -q x^2 + (q + b - a) x + a - c = 0
        A_, B_, C_ = -q, q + b - a, a - c
        if abs(A_) > 1e-300:
            disc = B_ * B_ - 4 * A_ * C_
            if disc >= 0:
                for r in ((-B_ + np.sqrt(disc)) / (2 * A_), (-B_ - np.sqrt(disc)) / (2 * A_)):
                    if 0 < r < 1:
                        pts.append(r)
    pts = sorted(set(pts))
    out = []
    for n in range(3):
        v = 0.0
        for lo, hi in zip(pts[:-1], pts[1:]):
            v += quad(lambda x: x ** n * cut.f(E(x)), lo, hi, limit=400, epsabs=1e-15, epsrel=1e-13)[0]
        out.append(v)
    return out


def closed(cut, q, mi, mj):
    a, b = mi * mi, mj * mj
    J0, J1, J2 = Jn(cut, q, a, b)
    VT = (16 * q * (J1 - J2) + 4 * (mi - mj) ** 2 * J0 + 4 * (b - a) * (2 * J1 - J0)) / PI16
    SS = 4 * ((q + (mi + mj) ** 2) * J0 - cut.f1(a) - cut.f1(b)) / PI16
    return VT, SS


def gprime(cut, x):
    return 2 * x * cut.fp(x * x)


def gsecond(cut, x):
    return 2 * cut.fp(x * x) + 4 * x * x * cut.fpp(x * x)


_tx, _tw = np.polynomial.legendre.leggauss(12)
_tx = 0.5 * (_tx + 1)
_tw = 0.5 * _tw


def ddiff(cut, x, y):
    """(g')^[1](x, y): explicit quotient when well separated, else int_0^1 g''(y + t (x - y)) dt by GL12."""
    d = x - y
    sep = np.abs(d) > 1e-3 * (1 + np.abs(x) + np.abs(y))
    out = np.empty_like(x)
    xs, ys = x[sep], y[sep]
    out[sep] = (gprime(cut, xs) - gprime(cut, ys)) / (xs - ys)
    xc, yc = x[~sep], y[~sep]
    if xc.size:
        pts = yc[:, None] + _tx[None, :] * (xc - yc)[:, None]
        out[~sep] = gsecond(cut, pts) @ _tw
    return out


def direct(cut, q, mi, mj, nk, nth, kmax):
    p = np.sqrt(q)
    # composite GL on [0, kmax] with panel breaks at the bump breakpoints in k = sqrt(u - m^2)
    kb = [0.0, kmax]
    for c in cut.breaks():
        for m2 in (mi * mi, mj * mj):
            if c > m2:
                kb.append(np.sqrt(c - m2))
    kb = np.array(sorted(set([x for x in kb if 0 <= x <= kmax])))
    gx, gw = np.polynomial.legendre.leggauss(32)
    npan = max(1, nk // 32)
    ks, kw = [], []
    for lo, hi in zip(kb[:-1], kb[1:]):
        edges = np.linspace(lo, hi, max(2, int(np.ceil(npan * (hi - lo) / kmax)) + 1))
        for e0, e1 in zip(edges[:-1], edges[1:]):
            ks.append(0.5 * (e1 - e0) * gx + 0.5 * (e1 + e0))
            kw.append(0.5 * (e1 - e0) * gw)
    k = np.concatenate(ks)
    wk = np.concatenate(kw)
    if cut.breaks():
        # non-analytic cutoff: split the theta integral, for every k, where |k+p|^2 + mi^2 crosses a breakpoint
        # (the integrand has kinks along those curves); GL on each piece
        nsub = max(8, nth // 4)
        gx2, gw2 = np.polynomial.legendre.leggauss(nsub)
        KK, TT, WW = [], [], []
        for kv, wv in zip(k, wk):
            edges = [0.0, np.pi]
            for c in cut.breaks():
                cc = (c - mi * mi - kv * kv - q) / (2 * kv * p) if kv * p > 0 else 2.0
                if -1 < cc < 1:
                    edges.append(np.arccos(cc))
            edges = np.array(sorted(set(edges)))
            # also split each piece in 4 for resolution
            fine = np.concatenate([np.linspace(a_, b_, 5)[:-1] for a_, b_ in zip(edges[:-1], edges[1:])] + [[np.pi]])
            for a_, b_ in zip(fine[:-1], fine[1:]):
                TT.append(0.5 * (b_ - a_) * gx2 + 0.5 * (b_ + a_))
                WW.append(0.5 * (b_ - a_) * gw2 * wv * kv ** 3)
                KK.append(np.full(nsub, kv))
        K = np.concatenate(KK)
        TH = np.concatenate(TT)
        W = np.concatenate(WW) * np.sin(TH) ** 2 / (4 * np.pi ** 3)
    else:
        tx, tw = np.polynomial.legendre.leggauss(nth)
        th = 0.5 * np.pi * (tx + 1)
        wth = 0.5 * np.pi * tw
        K, TH = np.meshgrid(k, th, indexing='ij')
        W = (wk[:, None] * K ** 3) * (wth[None, :] * np.sin(TH) ** 2) / (4 * np.pi ** 3)
    kp2 = K * K + q + 2 * K * p * np.cos(TH)
    kdotkp = K * K + K * p * np.cos(TH)
    Ej = np.sqrt(K * K + mj * mj)
    Ei = np.sqrt(np.maximum(kp2, 0) + mi * mi)
    ek2 = K * K * np.sin(TH) ** 2 / 3.0
    SV, SSc = 0.0, 0.0
    for s in (1, -1):
        for sp in (1, -1):
            dd = ddiff(cut, (s * Ei).ravel(), (sp * Ej).ravel()).reshape(np.shape(K))
            TV = 1 + s * sp * (2 * ek2 - kdotkp - mi * mj) / (Ei * Ej)
            TS = 1 + s * sp * (mi * mj - kdotkp) / (Ei * Ej)
            SV += np.sum(W * dd * TV)
            SSc += np.sum(W * dd * TS)
    return SV, SSc


M = 0.3
s = np.sqrt(M)
cuts = [('R1 a=1.25, b=5 (f(0)<0)', Cut('R1', a=1.25 * 1.7423198, b=5.0)),
        ('R2 omega M = 4.8', Cut('R2', om=4.8 / M)),
        ('R3 bump u0=M/2, w=M/8, a=9', Cut('R3', a=9.0, u0=M / 2, w=M / 8))]
pairs = [('(0,0)', 0.0, 0.0), ('(+,0)', s, 0.0), ('(0,-)', 0.0, -s), ('(+,-)', s, -s)]
log(f'M = {M}, D5 levels +-sqrt(M), 0.  Direct (Daleckii-Krein, analytic spinor traces) vs closed form (Feynman parameter).')
log('columns: pair, q, VT closed, VT direct, rel dev [grid A | grid B], SS closed (raw), SS direct, rel dev [A | B]')
worst = 0.0
for nm, cut in cuts:
    kmax = 7.0
    log(f'-- {nm}')
    for pr, mi, mj in pairs:
        for q in (0.05, 0.6, 2.4):
            VTc, SSc = closed(cut, q, mi, mj)
            VA, SA = direct(cut, q, mi, mj, nk=3200, nth=96, kmax=kmax)
            VB, SB = direct(cut, q, mi, mj, nk=4800, nth=128, kmax=kmax + 1)
            rv = (abs(VA - VTc) / abs(VTc), abs(VB - VTc) / abs(VTc))
            rs = (abs(SA - SSc) / abs(SSc), abs(SB - SSc) / abs(SSc))
            worst = max(worst, rv[1], rs[1])
            log(f'   {pr:6s} q={q:4.2f}  VT {VTc:+.10e} {VB:+.10e} [{rv[0]:.1e}|{rv[1]:.1e}]   '
                f'SS {SSc:+.10e} {SB:+.10e} [{rs[0]:.1e}|{rs[1]:.1e}]')
log(f'[{"PASS" if worst < 1e-6 else "CHECK"}] worst relative deviation on the finer grid: {worst:.1e}')
with open(os.path.join(HERE, 'ref_psc_direct_kernels_output.txt'), 'w') as fh:
    fh.write('\n'.join(OUT) + '\n')
