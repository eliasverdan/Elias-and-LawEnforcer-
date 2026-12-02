"""Diagnostic for the C2 source interpolation (not decisive; written after c2_higher S_c run 1 reported an off-node
interpolation error of 12.6 %). Proxy source: the O(128) two-loop pure-scalar term on the one-loop pole solution,
S(t) = b_2 lambda(t)^3 c_N with lambda(t) = 1/(a (t_b - t)), added to W1's one-loop flow below t_1 for the S_c point.
Compares M_WR with the exact proxy, with the 10-node Chebyshev interpolant (as in c2_higher run 1), with 10 nodes
applied to S (t_b - t)^3 (weighted), and with 20 plain nodes; and the interpolation errors of each.
Usage: python interp_diag.py > interp_diag_run<N>_output.txt"""
import sys, math, json
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
import glc_common as G

H = G.assert_frozen()
m = G.Model(npts=44, verbose=False)
w = m.w
d = json.load(open(G.HERE / 'c2_out' / 'S_c.json'))
Lb = d['Lb']; t1 = d['t1']; tb = math.log(Lb); tR = math.log(G.MR)
a = 2 * 136 / G.K16; b2 = -12 * (3 * 128 + 14) / G.K16 ** 2
su = m.run_up(G.fam0_of(0.5681, 'S'), 2.435e18, loops=2)
c_start = m.run_down_1L(su, 1e4 * w.cN, Lb, t1).y[:, -1]
lam = lambda t: 1 / (a * (tb - t))
S_exact = lambda t: b2 * lam(t) ** 3 * w.cN


def cheb(aa, bb, N):
    k = np.arange(N); x = np.cos(np.pi * (2 * k + 1) / (2 * N))
    return 0.5 * (aa + bb) + 0.5 * (bb - aa) * x, (-1.0) ** k * np.sin((2 * k + 1) * np.pi / (2 * N))


def interp(tn, wts, vals):
    def f(t):
        dd = t - tn
        j = np.where(np.abs(dd) < 1e-14)[0]
        if len(j):
            return vals[j[0]]
        q = wts / dd
        return (q @ vals) / q.sum()
    return f


def run(src):
    sd = m.run_down_src(su, c_start, t1, tR, src)
    r = m.gw_method1(sd, su)
    return r['MWR']


M_ex = run(S_exact)
M_0 = run(None)
print(f'S_c: proxy effect (exact proxy source): M_WR {M_ex:.6e} vs no source {M_0:.6e} ({M_ex / M_0 - 1:+.4%})')
tt = np.linspace(tR, t1, 400)
for N, weighted in ((10, False), (10, True), (16, False), (20, False), (16, True)):
    tn, wts = cheb(tR, t1, N)
    if weighted:
        g = interp(tn, wts, np.array([S_exact(t) * (tb - t) ** 3 for t in tn]))
        f = lambda t, g=g: g(t) / (tb - t) ** 3
    else:
        f = interp(tn, wts, np.array([S_exact(t) for t in tn]))
    err = max(np.abs(f(t) - S_exact(t)).max() / np.abs(S_exact(t)).max() for t in tt)
    errg = max(np.abs(f(t) - S_exact(t)).max() for t in tt) / max(np.abs(S_exact(t)).max() for t in tt)
    M = run(f)
    print(f'N = {N:2d} {"weighted (t_b - t)^3" if weighted else "plain               "}: max pointwise rel. error {err:.2e} '
          f'(relative to the global max {errg:.2e}); M_WR {M:.6e}, error of the proxy effect {(M - M_ex) / (M_ex - M_0):+.3%} of the effect, '
          f'{M / M_ex - 1:+.2e} of M_WR')
