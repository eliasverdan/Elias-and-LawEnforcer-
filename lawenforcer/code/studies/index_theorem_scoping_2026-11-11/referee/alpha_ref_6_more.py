"""Referee: three follow-ups.
M1  ISO family: is there, for alpha > -1 too, an eigenvalue of G_red^{-1} Q near C (1+lam)/(1+2lam)?  (the bad
    eigenvalue below -1 follows mu = -C (1+lam)/|1+2lam| with C about 1.6: a pole at alpha = -1, not a zero)
M2  unequal spaces (na, nphi): alpha below which neg(G_red) - neg(Q|E0) > 0, as both grow
M3  robustness of the second extra direction found with bolt-concentrated S near alpha = -2 (tied and untied)
"""
import sys
import numpy as np
import scipy.linalg as sl
import alpha_ref_lib as L
from alpha_ref_5_lms import build, Kf, RICH   # runs nothing: alpha_ref_5_lms guards on __name__ below

mode = sys.argv[1] if len(sys.argv) > 1 else 'all'


def forms(geo, W, Sa, Sp, tied=False):
    E0, th = build(geo, Sa, Sp)
    Qee = geo.Qform(E0, E0, Kf); Qee = (Qee + Qee.T) / 2
    red = L.Reducer(geo, E0, W)
    Nt = None
    if tied:
        u, sv, vt = np.linalg.svd(th[None, :]); Nt = vt[1:].T
        Qee = Nt.T @ Qee @ Nt

    def G(al):
        Gr, _ = red.red(al / 2); Gr = (Gr + Gr.T) / 2
        return Nt.T @ Gr @ Nt if tied else Gr
    return Qee, G


if mode in ('all', 'M1'):
    print('=== M1 eigenvalue of G_red^{-1} Q closest to C (1+lam)/(1+2lam), C fitted at alpha = -1.5; ISO n = 20')
    for g in [(0, 1.0, 1.2), (1, 1.0, 4.0), (1, 0.3, 1.0)]:
        geo = L.Geo(*g, nq=1200, power=10)
        W = L.orthonormalise(geo, geo.gauges(**RICH))
        S = geo.orthS(geo.S(20))
        Qee, G = forms(geo, W, S, S)
        mu = sl.eig(Qee, G(-1.5), right=False)
        re = mu[np.abs(mu.imag) < 1e-8].real
        C = re.min() * (1 - 1.5) / (1 - 0.75)       # mu = C (1+lam)/(1+2lam) at lam = -0.75
        out = []
        for al in (-0.55, -0.7, -0.9, -0.97, -1.03, -1.1, -1.3, -1.7, -1.95):
            lam = al / 2
            pred = C * (1 + lam) / (1 + 2 * lam)
            mu = sl.eig(Qee, G(al), right=False)
            j = np.argmin(np.abs(mu - pred))
            out.append('%.2f: predicted %.4g, nearest eigenvalue %.4g%+.1ej' % (al, pred, mu[j].real, mu[j].imag))
        print('  %s: C = %.4f, P kappa = %.4f;  %s' % (L.tag(g), C, geo.P * geo.kappa, '   '.join(out)))
        sys.stdout.flush()

if mode in ('all', 'M2'):
    print('=== M2 unequal spaces: mismatch = neg(G_red) - neg(Q|E0) on a grid; first alpha (from above) with mismatch > 0, and mismatch values on (-1, -0.51), (-1.3, -1.02), (-1.99, -1.9)')
    grid = -np.round(np.concatenate([np.arange(0.51, 1.0, 0.03), np.arange(1.0, 1.1, 0.005), np.arange(1.1, 1.995, 0.02)]), 4)
    for g in [(0, 1.0, 1.2), (1, 1.0, 4.0)]:
        geo = L.Geo(*g, nq=1200, power=10)
        W = L.orthonormalise(geo, geo.gauges(**RICH))
        for (na, nph) in ((12, 12), (12, 13), (12, 15), (20, 23), (30, 33), (10, 20), (15, 30), (20, 40), (13, 12), (15, 12), (23, 20), (33, 30)):
            Qee, G = forms(geo, W, geo.orthS(geo.S(na)), geo.orthS(geo.S(nph)))
            nq_ = L.inertia(Qee)[0]
            mm = np.array([L.inertia(G(al))[0] - nq_ for al in grid])
            pos = grid[mm > 0]
            print('  %s na=%d nphi=%d: neg(Q) - dim S_a = %+d; first mismatch > 0 at %s; values on (-1,-0.51): %s, on (-1.3,-1.02): %s, on (-1.99,-1.9): %s' % (
                L.tag(g), na, nph, nq_ - (na + 1), ('%.3f' % pos.max()) if len(pos) else 'none',
                sorted(set(mm[grid > -1.0].tolist())), sorted(set(mm[(grid < -1.02) & (grid > -1.3)].tolist())), sorted(set(mm[grid < -1.9].tolist()))))
            sys.stdout.flush()

if mode in ('all', 'M3'):
    print('=== M3 S = (r-R) P_k (k <= 6) + (r-R) exp(-x/(eps L)), eps = 1/100, 1/1000; excess = neg(G_red) - dim S; relative size of the eigenvalue of G_red nearest zero')
    g = (0, 1.0, 1.2)
    for (nq, power) in ((1200, 10), (1600, 20)):
        geo = L.Geo(*g, nq=nq, power=power)
        S = geo.orthS(geo.S(6, (1 / 100, 1 / 1000)))
        for nm, kw in (('poly 60', dict(M=60)), ('poly 60 + ln^1..4', dict(M=60, logs=[(1, 10), (2, 10), (3, 8), (4, 6)])), ('rich', RICH)):
            for cut in (1e-9, 1e-11, 1e-13):
                W = L.orthonormalise(geo, geo.gauges(**kw), cut=cut)
                out = []
                for tied in (False, True):
                    Qee, G = forms(geo, W, S, S, tied=tied)
                    for al in (-1.5, -1.8, -1.9, -1.97):
                        ne, nz, npos, w = L.inertia(G(al))
                        out.append('%s %.2f: %+d (%.0e)' % ('tied' if tied else 'free', al, ne - len(S), np.abs(w).min() / np.abs(w).max()))
                print('  nq=%d p=%d %s cut=%.0e rank %d: %s' % (nq, power, nm, cut, len(W), '  '.join(out)))
                sys.stdout.flush()
