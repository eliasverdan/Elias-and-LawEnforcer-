"""Referee check c2: Part C of Test SPS-0 reproduced from the closed-form one-loop system obtained in c1
(independent CW route; agrees with the engine to 1e-12), plus IR flows from the fixed points.

Units alpha_g* = 1 (all couplings divided by alpha_g*; t in units of 1/alpha_g*):
  b_y  = 2 a  (5/2 a + N/2 (a + b) - 45/4)          a = alpha_y,  b = alpha_yt
  b_yt = 2 b  (5/2 b + N/2 (a + b) - 45/4)
  b_u  = 56 U^2 + 40 U V + 6 V^2 + (2N(a+b) - 54) U + 21/2
  b_v  = 26 V^2 + 24 U V          + (2N(a+b) - 54) V + 12 - N (a^2 + b^2)
"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

U, V, A, B = sp.symbols('U V A B', real=True)
def system(N):
    by = 2 * A * (sp.Rational(5, 2) * A + sp.Rational(N, 2) * (A + B) - sp.Rational(45, 4))
    byt = 2 * B * (sp.Rational(5, 2) * B + sp.Rational(N, 2) * (A + B) - sp.Rational(45, 4))
    bu = 56 * U**2 + 40 * U * V + 6 * V**2 + (2 * N * (A + B) - 54) * U + sp.Rational(21, 2)
    bv = 26 * V**2 + 24 * U * V + (2 * N * (A + B) - 54) * V + 12 - N * (A**2 + B**2)
    return by, byt, bu, bv

print('=== fixed points (independent closed form) ===')
FPS = {}
for N in list(range(1, 11)) + [15, 21, 30, 60]:
    by, byt, bu, bv = system(N)
    ry = sp.Rational(45, 4) / (sp.Rational(5, 2) + sp.Rational(N, 2))
    rb = sp.Rational(45, 4) / (sp.Rational(5, 2) + N)
    for br, (a0, b0) in (('y only', (ry, 0)), ('both', (rb, rb))):
        sols = sp.solve([bu.subs({A: a0, B: b0}), bv.subs({A: a0, B: b0})], [U, V], dict=True)
        out = []
        J = sp.Matrix([by, byt, bu, bv]).jacobian([A, B, U, V])
        for s in sols:
            u_, v_ = complex(sp.N(s[U])), complex(sp.N(s[V]))
            if abs(u_.imag) > 1e-12 or abs(v_.imag) > 1e-12:
                continue
            u_, v_ = u_.real, v_.real
            Jn = np.array(J.subs({A: a0, B: b0, U: u_, V: v_}).evalf(), dtype=float)
            w, vec = np.linalg.eig(Jn[2:, 2:])
            wy = np.linalg.eigvals(Jn[:2, :2])
            bnd = (u_ + v_ > 0) and (u_ + v_ / 4 > 0)
            out.append((u_, v_, bnd, sorted(wy.real), [(w[k].real, vec[:, k].real) for k in np.argsort(w.real)]))
            FPS[(N, br)] = FPS.get((N, br), []) + [(u_, v_, float(a0), float(b0))]
        print('N_S=%2d %-6s a=%.4f b=%.4f  beta_v(V=0) = %+.4f  ' % (N, br, float(a0), float(b0), float(12 - N * (a0**2 + b0**2))) +
              (' | '.join('U %.4f V %.4f %s yuk %s quart %s' % (o[0], o[1], 'bnd' if o[2] else 'UNB', np.round(o[3], 3),
                          [(round(t, 3), np.round(e, 3).tolist()) for t, e in o[4]]) for o in out) if out else 'no real FP'))
        # discriminant: real FPs?  eliminate U from the system numerically: count real roots of resultant
        if not out:
            res = sp.resultant(bu.subs({A: a0, B: b0}), bv.subs({A: a0, B: b0}), U)
            rr = sp.Poly(res, V).nroots()
            print('        resultant in V roots:', [complex(round(complex(r).real, 4), round(complex(r).imag, 4)) for r in rr])

# ---------------- IR flows at fixed alpha_g (= 1) -------------------
def rhs_factory(N, yuk_dynamic):
    def rhs(s, X):            # s = -t (towards the IR); dX/ds = -beta
        a, b, u, v = X
        if yuk_dynamic:
            ba = 2 * a * (2.5 * a + N / 2 * (a + b) - 45 / 4)
            bb = 2 * b * (2.5 * b + N / 2 * (a + b) - 45 / 4)
        else:
            ba = bb = 0.0
        bu = 56 * u * u + 40 * u * v + 6 * v * v + (2 * N * (a + b) - 54) * u + 10.5
        bv = 26 * v * v + 24 * u * v + (2 * N * (a + b) - 54) * v + 12 - N * (a * a + b * b)
        return [-ba, -bb, -bu, -bv]
    return rhs

def ev_rank1(s, X): return X[2] + X[3]           # u + v = 0 : rank-one direction destabilised
ev_rank1.terminal = True; ev_rank1.direction = -1
def ev_spread(s, X): return X[2] + X[3] / 4      # u + v/4 = 0 : spread direction destabilised
ev_spread.terminal = True; ev_spread.direction = -1
def ev_big(s, X): return 1e3 - max(abs(X[2]), abs(X[3]))
ev_big.terminal = True

def fate(N, X0, yuk_dynamic=False, smax=50.0):
    sol = solve_ivp(rhs_factory(N, yuk_dynamic), (0, smax), X0, events=(ev_rank1, ev_spread, ev_big), rtol=1e-10, atol=1e-13, method='LSODA')
    if sol.t_events[0].size:
        return 'rank-one (u+v<0, v=%.3f) at s=%.3f' % (sol.y_events[0][0][3], sol.t_events[0][0])
    if sol.t_events[1].size:
        return 'SPREAD (u+v/4<0, v=%.3f) at s=%.3f' % (sol.y_events[1][0][3], sol.t_events[1][0])
    if sol.t_events[2].size:
        return 'blow-up at s=%.3f (u,v)=(%.3g,%.3g)' % (sol.t_events[2][0], *sol.y_events[2][0][2:])
    return 'no crossing by s=%.0f, end (u,v)=(%.4f,%.4f) v-sign %s' % (smax, sol.y[2, -1], sol.y[3, -1], '+' if sol.y[3, -1] > 0 else '-')

print('\n=== IR flows (gauge and Yukawas frozen at the FP), leaving each bounded FP ===')
for N in (1, 2, 3):
    fps = FPS[(N, 'y only')]
    for (u0, v0, a0, b0) in fps:
        print('N_S=%d FP (U,V)=(%.4f,%.4f):' % (N, u0, v0))
        tally = {}
        for ang in np.linspace(0, 2 * np.pi, 24, endpoint=False):
            d = 1e-3 * np.array([np.cos(ang), np.sin(ang)])
            f = fate(N, [a0, b0, u0 + d[0], v0 + d[1]])
            key = f.split(' ')[0]
            tally[key] = tally.get(key, 0) + 1
            print('   dir %5.1f deg (dU,dV)=(%+.3f,%+.3f): %s' % (np.degrees(ang), np.cos(ang), np.sin(ang), f))
        print('   tally:', tally)

print('\n=== IR flows with the relevant yt direction switched on (Yukawas dynamic), N_S = 2, 3 ===')
for N in (2, 3):
    for (u0, v0, a0, b0) in FPS[(N, 'y only')]:
        tally = {}
        for ang in np.linspace(0, 2 * np.pi, 12, endpoint=False):
            for bt in (1e-4, 1e-2):
                d = 1e-3 * np.array([np.cos(ang), np.sin(ang)])
                f = fate(N, [a0, bt, u0 + d[0], v0 + d[1]], yuk_dynamic=True, smax=80)
                key = f.split(' ')[0]; tally[key] = tally.get(key, 0) + 1
        print('N_S=%d FP (%.4f,%.4f) with yt seeded: tally %s' % (N, u0, v0, tally))
