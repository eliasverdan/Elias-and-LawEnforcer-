"""Referee PIX, check 6: does the oscillating Ricci scalar after a plateau inflation give tachyonic growth of the light
Higgs for xi ~ 0.15-0.17? Own background (units M_P = 1, V0 = 1) for the E- and T-model alpha-attractors with PIX's alpha
values; R = (4V - phidot^2) (sign: R = 12 H^2 in de Sitter). Linear modes h_k'' (cosmic time) + 3H h_k' + (k^2/a^2 + xi R) h_k
= 0 from the end of inflation (eps = 1) with h' = -h H (the near-conformal attractor), for k/(a_end H_end) = 0, 0.5, 1, 2,
compared with the same modes in the averaged background R -> <R> (running average over one inflaton period, which is
3 H^2 in matter domination); also the ratio to R_avg = 3H^2 exactly (PIX's averaged model uses H = H_end e^{-1.5N}, R = 3H^2).
Output: ref_osc_output.txt
"""
import math, sys, json, pathlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).resolve().parent
OUT = []


def log(m):
    print(m, flush=True); OUT.append(m)


def model(kind, alpha):
    if kind == 'E':
        c = math.sqrt(2 / (3 * alpha))
        V = lambda p: (1 - np.exp(-c * p)) ** 2
        dV = lambda p: 2 * c * np.exp(-c * p) * (1 - np.exp(-c * p))
    else:
        b = 1 / math.sqrt(6 * alpha)
        V = lambda p: np.tanh(b * p) ** 2
        dV = lambda p: 2 * b * np.tanh(b * p) / np.cosh(b * p) ** 2
    return V, dV


def bg(kind, alpha, N_after=4.0):
    V, dV = model(kind, alpha)
    p0 = 12.0 if kind == 'E' else 12.0
    p0 = 3.0 * math.sqrt(alpha) + 6.0

    def rhs(t, y):
        p, pd, lna = y
        H = math.sqrt((0.5 * pd * pd + V(p)) / 3)
        return [pd, -3 * H * pd - dV(p), H]
    H0 = math.sqrt(V(p0) / 3)
    y0 = [p0, -dV(p0) / (3 * H0), 0.0]

    def ev(t, y):
        p, pd, _ = y
        return 0.5 * pd * pd / ((0.5 * pd * pd + V(p)) / 3) - 1.0
    ev.terminal = True; ev.direction = 1
    s1 = solve_ivp(rhs, (0, 1e6), y0, method='DOP853', rtol=1e-11, atol=1e-13, events=ev)
    ye = s1.y_events[0][0].copy(); ye[2] = 0.0; te = s1.t_events[0][0]
    He = math.sqrt((0.5 * ye[1] ** 2 + V(ye[0])) / 3)
    m2 = (2 * 2 / (3 * alpha)) if kind == 'E' else 2 / (6 * alpha)
    mphi = math.sqrt(m2)
    return V, dV, rhs, ye, te, He, mphi


def run(kind, alpha, xi, N_after=3.0):
    V, dV, rhs, ye, te, He, mphi = bg(kind, alpha)
    out = {}
    for kx in (0.0, 1.0):
        k = kx * He * math.exp(ye[2])

        def full(t, y, mode):
            p, pd, lna, h, hd, Rbar = y
            H = math.sqrt((0.5 * pd * pd + V(p)) / 3)
            R = 4 * V(p) - pd * pd
            if mode == 'exact':
                Rm = R
            elif mode == 'avg':
                Rm = Rbar
            else:
                Rm = 3 * H * H
            a = math.exp(lna)
            # Rbar: relaxation average with time constant ~ one period
            return [pd, -3 * H * pd - dV(p), H, hd, -3 * H * hd - (k * k / (a * a) + xi * Rm) * h,
                    (R - Rbar) * mphi / 2.0]

        def ev(t, y, *args):
            return y[2] - ye[2] - N_after
        ev.terminal = True
        res = {}
        for mode in ('exact', 'avg', 'mat'):
            y0 = list(ye) + [1.0, -He, 3 * He * He]
            s = solve_ivp(full, (te, te + 1e5), y0, args=(mode,), method='DOP853', rtol=1e-10, atol=1e-14, events=ev,
                          max_step=0.05 / mphi)
            N = s.y[2] - ye[2]; h = s.y[3]
            Hs = np.sqrt((0.5 * s.y[1] ** 2 + V(s.y[0])) / 3)
            E = np.sqrt(h * h + (s.y[4] / np.maximum(Hs, 1e-30)) ** 2 / 1.0)   # crude envelope
            res[mode] = dict(N=N, h=h, env=E, Rmin=float(np.min(4 * V(s.y[0]) - s.y[1] ** 2) / He ** 2))
        # compare envelopes at N = 1, 2, 3, 4 (max |h| over the last 0.25 e-fold before each)
        row = {}
        for Nn in (1.0, 2.0, 3.0, N_after - 1e-3):
            vals = {}
            for mode, r in res.items():
                sel = (r['N'] > Nn - 0.25) & (r['N'] <= Nn)
                vals[mode] = float(np.max(np.abs(r['h'][sel])))
            row[f'{Nn:.0f}'] = dict(exact_over_avg=vals['exact'] / vals['avg'], exact_over_mat=vals['exact'] / vals['mat'],
                                     exact=vals['exact'])
        out[kx] = row
        log(f'{kind} alpha {alpha} xi {xi}: m_phi/H_end {mphi / He:.3f}; min R/H_end^2 {res["exact"]["Rmin"]:+.2f}; k/aH {kx}: '
            + '; '.join(f'N {n}: max|h| exact {v["exact"]:.3e}, exact/avg {v["exact_over_avg"]:.3f}, exact/(R=3H^2) {v["exact_over_mat"]:.3f}'
                        for n, v in row.items()))
    return out


allres = {}
for kind, alphas in (('E', (1.019, 1.865)), ('T', (0.933, 1.627))):
    for al in alphas:
        for xi in (0.146, 0.165):
            allres[f'{kind}_{al}_{xi}'] = run(kind, al, xi)
(HERE / 'ref_osc_output.txt').write_text('\n'.join(OUT) + '\n', encoding='utf-8')
