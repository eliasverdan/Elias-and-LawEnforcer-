"""How much does the Higgs window depend on how fast the plasma thermalises?  (follow-up to
higgs_window_refined.py)

The refined window assumed that the inflaton's decay products form a thermal bath at once, so the Higgs gets
the thermal mass 0.11 T^2 as soon as radiation appears (T_max ~ 2e12 GeV within the first oscillation).
In practice the decay products are hard (E ~ m_phi/2 ~ 1.6e13 GeV) and thermalise through splitting; the bath
forms later and is cooler early on (Harigaya and Mukaida 2014). The thermal mass is the main thing protecting
field values below T after inflation, so this is the softest assumption.

Parametrised here, keeping everything else as in higgs_window_refined.py (computed mode variance; two-loop
running lambda calibrated to Buttazzo et al.; n_safe needs ~17):
  thermal mass  c_T (f T)^2  for t > t_th, acting only for field values h < f T,
  f = 1, 0.5, 0.25 (cooler bath),  t_th = 0, 10, 30, 100 oscillations (late bath),  and no thermal mass at all.
Modes are evolved once through inflation (the plasma is absent then) and continued after inflation for
each variant.
"""
import io, contextlib, numpy as np
from scipy.integrate import solve_ivp

src = open('higgs_window_refined.py').read().split('print("=== Check of the running')[0]
with contextlib.redirect_stdout(io.StringIO()):
    exec(src)
src2 = open('higgs_window_refined.py').read().split('# ---------------------------------------------------------------- (1) background and modes')[1].split('def mode_variance')[0]
with contextlib.redirect_stdout(io.StringIO()):
    exec(src2)
lamf = {"172.57": run_lambda(172.57), "172.0": run_lambda(172.0)}

variants = [("instant, f = 1 (refined baseline)", 1.0, 0), ("f = 0.5", 0.5, 0), ("f = 0.25", 0.25, 0),
            ("delay 10 osc", 1.0, 10), ("delay 30 osc", 1.0, 30), ("delay 100 osc", 1.0, 100),
            ("f = 0.5 and delay 10 osc", 0.5, 10), ("no thermal mass", 0.0, 0)]

def run_xi(xi, n_osc=300):
    s, t_end, t_max, a_end, H_end = history(xi, n_osc)
    period = 2 * np.pi / mphi
    tg = np.concatenate((np.linspace(0, t_end, 40000, endpoint=False), np.linspace(t_end, t_max, 120 * n_osc)))
    Y = s.sol(tg)
    P_, PD_, A_, RR_ = Y[0], Y[1], np.exp(Y[2]), Y[3]
    H_ = np.sqrt((0.5 * PD_ ** 2 + U(P_) + RR_) / 3)
    T_ = np.array([T_of(r) for r in RR_])
    M2_ = meff2(P_, PD_, xi)
    def I(arr, t): return np.interp(t, tg, arr)
    xs = np.linspace(0, 9, 13)
    ks = a_end * H_end * np.exp(-xs)
    aH = A_[:40000] * H_[:40000]
    # inflation part, common to all variants
    yend = []
    for k in ks:
        j = np.argmax(aH * 30 > k)
        ts = tg[max(j - 1, 0)] if aH[0] * 30 < k else 0.0
        a0, H0 = I(A_, ts), I(H_, ts)
        h0 = 1 / (a0 * np.sqrt(2 * k))
        def rhs(t, y, k=k):
            w2 = k ** 2 / I(A_, t) ** 2 + I(M2_, t)
            H = I(H_, t)
            return [y[2], y[3], -3 * H * y[2] - w2 * y[0], -3 * H * y[3] - w2 * y[1]]
        sol = solve_ivp(rhs, (ts, t_end), [h0, 0.0, -H0 * h0, -(k / a0) * h0], rtol=1e-8, atol=1e-30,
                        method='DOP853')
        yend.append(sol.y[:, -1])
    t_out = np.linspace(t_end, t_max, 900)
    Hs, Ts, M2s = I(H_, t_out), I(T_, t_out), I(M2_, t_out)
    w = int(len(t_out) / n_osc)
    avg = np.array([M2s[max(0, i - w // 2): i + w // 2 + 1].mean() for i in range(len(M2s))])
    out = {}
    for lab, f, dly in variants:
        t_th = t_end + dly * period
        P = []
        for k, y0 in zip(ks, yend):
            def rhs(t, y, k=k):
                th = cT * (f * I(T_, t)) ** 2 if t >= t_th else 0.0
                w2 = k ** 2 / I(A_, t) ** 2 + I(M2_, t) + th
                H = I(H_, t)
                return [y[2], y[3], -3 * H * y[2] - w2 * y[0], -3 * H * y[3] - w2 * y[1]]
            sol = solve_ivp(rhs, (t_end, t_max), y0, t_eval=t_out, rtol=1e-8, atol=1e-30, method='DOP853')
            P.append(k ** 3 * (sol.y[0] ** 2 + sol.y[1] ** 2) / (2 * np.pi ** 2))
        P = np.array(P)
        sig = np.sqrt(np.abs(getattr(np, "trapezoid", getattr(np, "trapz", None))(P[::-1], -xs[::-1], axis=0)))
        Teff = f * Ts * (t_out >= t_th)
        res = []
        for key in ["172.57", "172.0"]:
            best = 0.0
            for n in np.linspace(0.2, 40, 400):
                h = n * sig
                l = lamf[key](np.maximum(h * MPg, 200.0))
                mst = avg + np.where(h < Teff, cT * Teff ** 2, 0.0)
                bad = (l < 0) & (3 * np.abs(l) * h ** 2 - np.maximum(mst, 0) > (1.5 * Hs) ** 2)
                if np.any(bad):
                    break
                best = n
            res.append(best)
        out[lab] = (res, sig.max() * MPg)
    return out

import sys
xis = [float(a) for a in sys.argv[1:]] or [-0.3, -0.4]
print("n_safe (17 needed) for the Higgs window, against how the plasma thermalises")
for xi in xis:
    out = run_xi(xi)
    print("\nxi_H = %+.2f" % xi)
    print("  %-34s %-14s %-14s %s" % ("thermal mass", "m_t = 172.57", "m_t = 172.0", "max sigma [GeV]"))
    for lab, f, dly in variants:
        (a, b), smax = out[lab]
        print("  %-34s %-14.1f %-14.1f %.2e" % (lab, a, b, smax))
