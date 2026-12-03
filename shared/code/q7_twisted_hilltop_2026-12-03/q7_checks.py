"""Checks after the run (see DEVIATIONS.txt): D1 corrected K1 condition; analytic control for the quartic hilltop."""
import numpy as np
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parent))
import q7_scan as q
np.seterr(all="ignore")
print("protocol sha256", q.h)
print("\n-- control: pure quartic hilltop (s = 0, xi = 0), small mu: n_s vs 1 - 3/N*")
for mu in (0.02, 0.05, 0.1, 0.2):
    r = q.analyse(0.0, mu, 0.0)
    print(f"  mu = {mu:5.2f}: N* = {r['Nstar']:.2f}, n_s = {r['ns']:.4f}, 1-3/N* = {1-3/r['Nstar']:.4f}, H* = {r['H_gev']:.2e} GeV")
print("\n-- D1: K1 needs m_phi = 1.35e10 GeV exactly (A_s fixes H* for each shape); scan mu finely, s fixed")
for xi in (0.0, 1/6):
    best = None
    for s in np.concatenate([np.linspace(-0.95, -0.05, 19), [0.0]]):
        mus = np.geomspace(0.003, 2.44 if xi else 3.0, 400)
        vals = []
        for mu in mus:
            try: r = q.analyse(float(s), float(mu), xi)
            except Exception: r = None
            if r and r.get("fail") is None:
                vals.append((mu, r["ratio"] * r["H_gev"], r))
        for (m1, a, r1), (m2, b, r2) in zip(vals, vals[1:]):
            if (a - 1.35e10) * (b - 1.35e10) <= 0:
                rr = r1 if abs(a - 1.35e10) < abs(b - 1.35e10) else r2
                row = (s, m1, rr["H_gev"], rr["ns"], rr["Nstar"], rr["c3"], rr["c4"])
                if best is None or row[3] > best[3]: best = row
                print(f"  xi={xi:.3f} s={s:+.2f}: m_phi = 1.35e10 at mu ~ {m1:.4f}: H* = {rr['H_gev']:.2e} GeV, "
                      f"n_s = {rr['ns']:.4f}, N* = {rr['Nstar']:.1f}, C3 {rr['c3']}, C4 {rr['c4']}")
    print(f"  => case xi={xi:.3f}: highest n_s on the m_phi = 1.35e10 GeV line: {best[3]:.4f} (H* = {best[2]:.2e} GeV)" if best else "  => none")
