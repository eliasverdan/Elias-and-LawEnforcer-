"""Second referee, rc6b: claims 2, 3 and 8 -- the indicator's normalisations, the per-orbit table, the Sec. 4.1
"margin" numbers, the sign of the effective quartic at m_R, and the tuning arithmetic.

Indicator (NOTE Sec. 4.1, hg_checks K11), per |chi|^4, unit-norm configurations:
    I = x g^2 V_D - (L/64 pi^2) g^4 [3 Tr m_V^4 - 2 n_f (f/g)^4 cos^4(th) S_F + s x^2 Tr m_S^4]
Supertrace weights: massive vector 3, real scalar 1, Majorana (two-component) fermion -2 [standard CW:
V_1 = (1/64 pi^2) STr M^4 (ln M^2/mu^2 - c); with couplings fixed at mu0 = M_s, at field values ~ m_R,
ln(M^2/mu0^2) ~ -L, so V_1 ~ -(L/64 pi^2) STr M^4].
"""
import numpy as np
import rc6_common as C

np.set_printoptions(precision=5, suppress=True)
Ms, mR = 5e17, 4.43e13
L = 2 * np.log(Ms / mR)
print(f"rc6b  L = ln(M_s^2/m_R^2) = {L:.4f} for M_s = {Ms:.0e}, m_R = {mR:.3e} GeV  (note: 18.66)")
for Ms_ in (1e17, 2e17, 5e17, 1e18):
    print(f"      M_s = {Ms_:.0e}: L = {2 * np.log(Ms_ / mR):.3f}")
c = L / (64 * np.pi ** 2)
print(f"      L/64pi^2 = {c:.5f}")

T = {n: C.table(p) for n, p in C.ORB.items()}
print("\nrc6b  per-orbit table (unit |chi|, unit coupling; Tr m_S^2 = Tr m_V^2 = 13 on every orbit):")
print("      orbit         V_D     TrV4     S_F     TrS2     TrS4")
for n, t in T.items():
    print(f"      {n:12s} {t['VD']:.4f}  {t['TV']:7.3f}  {t['SF']:.4f}  {t['TrS2']:7.3f}  {t['TS']:8.3f}")
note = {"D5": (1.25, 33, 1, 13, 149), "CB": (0.75, 23, 0.5, 13, 77), "KB": (0.5, 15, 0.25, 13, 77),
        "KB-real": (0.0, 17, 0.125, 13, 17), "rank-2": (0.75, 21, 0.5, 13, 101)}
dev = max(abs(T[n][k] - v) for n, vals in note.items() for k, v in zip(("VD", "TV", "SF", "TrS2", "TS"), vals))
print(f"      max deviation from the run-4 table (l. 153-157): {dev:.1e}")

# ---- margins at g^2 = 0.5, f = g, n_f = 3, x = 1
g2, fg, nf, x = 0.5, 1.0, 3, 1.0
g4 = g2 ** 2
C4 = C.cos4(x)
tree = {n: x * g2 * t["VD"] for n, t in T.items()}
gauge = {n: -c * g4 * 3 * t["TV"] for n, t in T.items()}
maj = {n: +c * g4 * 2 * nf * fg ** 4 * C4 * t["SF"] for n, t in T.items()}
scal = {n: -c * g4 * x ** 2 * t["TS"] for n, t in T.items()}
print("\nrc6b  Sec. 4.1 margins at g^2 = 0.5, f = g, n_f = 3, x = 1 (D5 minus KB-real; positive = penalty on D5):")
print(f"      tree D-term penalty   {tree['D5'] - tree['KB-real']:+.4f}   (note 0.63)")
print(f"      gauge-box offset      {gauge['D5'] - gauge['KB-real']:+.4f}   (note: offsets 0.35)")
print(f"      scalar-loop offset    {scal['D5'] - scal['KB-real']:+.4f}   (note: offsets 0.98)")
print(f"      Majorana term         {maj['D5'] - maj['KB-real']:+.4f}   (note: adds 0.04 to the penalty)")
for s in (0, 1):
    I = {n: tree[n] + gauge[n] + maj[n] + s * scal[n] for n in T}
    print(f"      s = {s}: I = " + ", ".join(f"{n} {v:+.4f}" for n, v in I.items())
          + f"   all negative: {all(v < 0 for v in I.values())}")
    print(f"             one-loop part at D5 {I['D5'] - tree['D5']:+.4f} against tree {tree['D5']:+.4f} "
          f"(ratio {abs(I['D5'] - tree['D5']) / tree['D5']:.2f})")

# ---- how fragile is I(D5) < 0 at s = 0, x = 1?
print("\nrc6b  sign of I(D5) at x = 1, s = 0 under the parameter ranges of claim 5:")
for g2_ in (0.3, 0.5, 0.7):
    for L_ in (2 * np.log(1e17 / mR), L, 2 * np.log(1e18 / mR), L - 2 * np.log(1 / 0.14)):
        c_ = L_ / (64 * np.pi ** 2)
        I_d5 = g2_ * 1.25 - c_ * g2_ ** 2 * (3 * 33 - 6 * 1.0)
        print(f"      g^2 {g2_:.1f}, L {L_:6.2f}: I(D5) = {I_d5:+.4f}")
print("      (the last L of each group runs only below M_H = 0.14 M_s; see rc6d)")

# ---- the Gildener-Weinberg reading: crossing logs t*(n) = lambda0(n)/b(n), b = (g^4/64pi^2)[...]
print("\nrc6b  GW reading: log of mu^2 below M_s at which each orbit's quartic crosses zero, t* = lambda0/b")
for s in (0, 1):
    for x_ in (1.0, 0.5, 0.3, 0.1):
        out = []
        for n, t in T.items():
            lam0 = x_ * g2 * t["VD"]
            b = g4 / (64 * np.pi ** 2) * (3 * t["TV"] - 2 * nf * fg ** 4 * C.cos4(x_) * t["SF"] + s * x_ ** 2 * t["TS"])
            out.append(f"{n} {lam0 / b:6.2f}")
        print(f"      s = {s}, x = {x_:.1f}: " + ", ".join(out) + f"   (L = {L:.2f})")
print("      -> KB-real (and every zero-moment-map direction) crosses at t* = 0, i.e. at M_s itself; D5 last of all.")

# ---- tuning arithmetic
print("\nrc6b  tuning (C4): |dm^2| <~ eps mbar^2, dm^2 ~ (n f^2/8pi^2) M_s^2, mbar ~ m_R:")
for nfam, f2 in ((1, 1.0), (3, 1.0), (3, 0.5), (1, 0.5 * 8)):
    print(f"      n = {nfam}, f^2 = {f2:.1f}: (8 pi^2/(n f^2)) (m_R/M_s)^2 = {8 * np.pi ** 2 / (nfam * f2) * (mR / Ms) ** 2:.2e}")
print(f"      note: (8 pi^2/f^2)(m_R/M_s)^2 = {8 * np.pi ** 2 * (mR / Ms) ** 2:.3e} for f = 1 (n = 1)")
print("\nrc6b DONE")
