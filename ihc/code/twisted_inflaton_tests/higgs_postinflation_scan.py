"""Scan of xi_H for post-inflation Higgs safety (same model as higgs_postinflation_test.py).
n_safe: largest n for which an n-sigma Higgs fluctuation from inflation is never driven over by the SM
quartic in the first 300 oscillations. Safety for our whole universe needs n_safe >~ 17."""
import io, contextlib, numpy as np
src = open('higgs_postinflation_test.py').read().split('print("=== Results')[0]
with contextlib.redirect_stdout(io.StringIO()):
    exec(src)
print("xi_H   1+6xi   T_max[GeV]  sigma_end/H_end  <m^2>/H^2(1-10)  IRgrowth  occ_max   n_safe: lam=-0.01  -0.005  -0.002")
for xi in [-0.1, -0.2, -0.25, -0.3, -0.35, -0.4, -0.5, -0.6, -0.7, -0.8, -1.0]:
    sol, t_end, H_e, a_e, sig2, ks, nIR = background_and_modes(xi, n_osc=300)
    p, pd, la, rr = sol.y[:4]
    H = np.sqrt((0.5 * pd ** 2 + U(p) + rr) / 3)
    T = np.array([T_of(r) for r in rr])
    M2 = np.array([meff2(a, b, xi) for a, b in zip(p, pd)])
    avg = np.array([M2[max(0, i - 15): i + 16].mean() for i in range(len(M2))])
    A = np.max([sol.y[4 + 4 * i] ** 2 for i in range(nIR)], axis=0)
    sig = np.sqrt(sig2 * A)
    nmax = 0.0
    for i in range(nIR, len(ks)):
        k = ks[i]; hr, hrd, hi, hid = sol.y[4 + 4 * i: 8 + 4 * i]; a = np.exp(la)
        w2 = k ** 2 / a ** 2 + M2 + cT * T ** 2; ok = w2 > 0; w = np.sqrt(np.where(ok, w2, 1))
        n = a ** 3 * ((hrd ** 2 + hid ** 2) + w2 * (hr ** 2 + hi ** 2)) / (2 * w) - 0.5
        nmax = max(nmax, np.max(np.where(ok, n, 0)))
    ns = [n_safe(sig, H, T, avg, l) for l in [-0.01, -0.005, -0.002]]
    print("%+.2f  %+.2f   %.2e    %.3f            %+.2f            x%.2f     %-8.2g  %5.1f        %5.1f   %5.1f"
          % (xi, 1 + 6 * xi, T.max() * MPg, np.sqrt(sig2) / H_e, np.median((avg / H ** 2)[30:300]), A.max(), nmax, *ns))
