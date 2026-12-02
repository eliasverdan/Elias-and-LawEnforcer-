"""ref_a1.py -- REFEREE, Test L3F: independent A1 controls.
 (0) quadrature self-tests: Ft and pi_f against 40-digit mpmath for exponential / damped / bump cutoffs;
 (1) thm:lock identity at one family (8 Takagi values): V(M,0^7) - V(m') three ways (Ft sums, kernel int f K,
     lock integral int mu pi_f(4s)), mu >= 0, and the Abel representation K(u) = int mu k_4s(u) ds at sample u;
     plus one 50-digit evaluation from the exact F (not Ft) as a cancellation test;
 (2) audit S4 controls: non-rank-one tops (Abel weight negative; ghost-free reversal by K bump - bump);
 (3) audit S6-type control: product configurations S (x) wF (same slot shape S in each family) vs D5,
     per-family identity and ghosts of preferred cases.
Output: ref_a1_output.txt"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, math, time
sys.dont_write_bytecode = True
sys.path.append(str(_REPO / "code/scripts/_deps"))
import numpy as np
import mpmath as mpm
import ref_lib as R

out = []
def P(s=""):
    print(s); out.append(s)

t0 = time.time()
mpm.mp.dps = 40
P("ref_a1.py -- referee A1 controls (Test L3F), %s" % time.strftime("%Y-%m-%d %H:%M"))
P("=" * 110)
P("(0) quadrature self-tests against mpmath (40 digits)")
tests = [
    (R.Cut([R.Exp(1, 1)], "e^-u"), lambda u: mpm.exp(-u)),
    (R.Cut([R.Exp(1, complex(1, -3))], "e^-u cos3u"), lambda u: mpm.exp(-u) * mpm.cos(3 * u)),
    (R.Cut([R.Exp(1, complex(1, -30))], "e^-u cos30u"), lambda u: mpm.exp(-u) * mpm.cos(30 * u)),
    (R.Cut([R.Pow(1, 1, 3)], "(1+u)^-3"), lambda u: (1 + u) ** -3),
    (R.Cut([R.Bump(20, 0.10, 0.14), R.Bump(-1, 0.425, 0.17)], "20bump(.1,.14)-bump(.425,.17)"),
     lambda u: (20 * (1 - ((u - mpm.mpf('0.10')) / mpm.mpf('0.14')) ** 2) ** 3 if abs(u - mpm.mpf('0.10')) < mpm.mpf('0.14') else 0)
     - ((1 - ((u - mpm.mpf('0.425')) / mpm.mpf('0.17')) ** 2) ** 3 if abs(u - mpm.mpf('0.425')) < mpm.mpf('0.17') else 0)),
    (R.Cut([R.Step3(1, 1.5), R.Bump(-0.6, 0.9, 0.3)], "(1-u/1.5)^3_+ - .6bump(.9,.3)"),
     lambda u: ((1 - u / mpm.mpf('1.5')) ** 3 if u < mpm.mpf('1.5') else 0)
     - mpm.mpf('0.6') * ((1 - ((u - mpm.mpf('0.9')) / mpm.mpf('0.3')) ** 2) ** 3 if abs(u - mpm.mpf('0.9')) < mpm.mpf('0.3') else 0)),
]
worst_Ft = 0.0
worst_pi = 0.0
for C, fm in tests:
    bps = [mpm.mpf(b) for b in C._bp]
    for m in [1e-8, 1e-4, 0.01, 0.3, 1.0, 2.5]:
        mm = mpm.mpf(m)
        pts = [mpm.mpf(0)] + [b for b in bps if 0 < b < mm] + [mm]
        ex = mpm.quad(lambda v: (mm - v) * fm(v), pts, maxdegree=10)
        got = C.Ft(m)
        rel = abs(got - float(ex)) / max(abs(float(ex)), 1e-300)
        worst_Ft = max(worst_Ft, rel if abs(float(ex)) > 1e-30 else 0)
    for q in [0.0, 0.5, 2.0, 4.0, 9.8]:
        qq = mpm.mpf(q)
        if q == 0:
            ex = mpm.mpf(2) / 3 * fm(mpm.mpf(0))
        else:
            xb = sorted([(1 - mpm.sqrt(1 - 4 * b / qq)) / 2 for b in bps if b < qq / 4])
            ex = 8 * mpm.quad(lambda x: x * (1 - x) * fm(x * (1 - x) * qq), [mpm.mpf(0)] + xb + [mpm.mpf('0.5')], maxdegree=10)
        got = C.pi(q)
        worst_pi = max(worst_pi, abs(got - float(ex)) / max(1.0, abs(float(ex))))
    P("   %-34s ok" % C.name)
P("   worst relative error of Ft (m = 1e-8 .. 2.5): %.2e ; worst error of pi_f (q = 0 .. 9.8, rel. to max(1,|pi|)): %.2e"
  % (worst_Ft, worst_pi))

# ------------------------------------------------------------------------------------------------------- (1)
P("")
P("=" * 110)
P("(1) thm:lock identity, one family (8 values): D = V(M,0^7) - V(m') by Ft sums | kernel int f K | int mu pi_f(4s)")
cuts = [R.Cut([R.Exp(1, complex(1, -3))], "e^-u cos3u"),
        R.Cut([R.Pow(1, 1, 3)], "(1+u)^-3"),
        R.Cut([R.Exp(2, 2), R.Exp(-1, 1)], "2e^-2u - e^-u"),
        R.Cut([R.Bump(20, 0.10, 0.14), R.Bump(-1, 0.425, 0.17)], "20bump(.1,.14)-bump(.425,.17)")]
rng = np.random.default_rng(20261114)
worst_k = 0.0
worst_l = 0.0
minmu = np.inf
npref = 0
npref_ghost = 0
rows = []
for C in cuts:
    for M in [1e-2, 0.3, 1.0, 2.0]:
        sp = [("uniform/8", np.full(8, M / 8)),
              ("(.5,.3,.2)", np.r_[0.5, 0.3, 0.2, np.zeros(5)] * M),
              ("Dirichlet", np.sort(rng.dirichlet(np.ones(8) * 0.7))[::-1] * M)]
        for lab, mp in sp:
            mp = mp * (M / mp.sum())
            top = np.r_[M, np.zeros(7)]
            d_ft = R.dV(C, top, mp)
            d_k = R.dV_kernel(C, top, mp)
            d_l = R.lock_integral(C, top, mp)
            sc = max(abs(d_ft), 1e-14)
            worst_k = max(worst_k, abs(d_k - d_ft) / sc)
            worst_l = max(worst_l, abs(d_l - d_ft) / sc)
            ss = np.linspace(0, M, 402)[1:-1]
            mu = R.abel_mu(ss, top, mp)
            minmu = min(minmu, mu.min() / M)
            pm, qm = C.min_pi(4 * M)
            if d_ft < 0:
                npref += 1
                npref_ghost += (pm < 0)
            rows.append((C.name, M, lab, d_ft, d_k, d_l, mu.min() / M, pm))
P("   %-30s %5s %-11s %14s %14s %14s %11s %11s" % ("cutoff", "M", "m'", "D (Ft)", "D (kernel)", "D (lock int)", "min mu/M", "min pi_f"))
for r in rows:
    P("   %-30s %5g %-11s %+14.7e %+14.7e %+14.7e %11.3e %+11.4e" % r)
P("   worst rel. dev.: kernel %.2e ; lock integral %.2e ; min mu/M over 48 cases %.3e (>= 0 required)" % (worst_k, worst_l, minmu))
P("   rank one preferred (D < 0): %d cases, of which with a ghost on [0,4M]: %d" % (npref, npref_ghost))
# Abel representation of K at sample points
top = np.r_[1.0, np.zeros(7)]
mp = np.r_[0.5, 0.3, 0.2, np.zeros(5)]
devK = max(abs(R.K_from_mu(u, top, mp) - float(R.kernel_K([u], top, mp)[0])) for u in [0.05, 0.15, 0.25, 0.4, 0.6, 0.9])
P("   Abel representation K(u) = int_u mu(s) k_4s(u) ds at u = .05..0.9 (top (1,0^7), m' = (.5,.3,.2)): max |dev| = %.2e" % devK)
# 50-digit cancellation test from the exact F (not Ft)
mpm.mp.dps = 50
z = mpm.mpc(1, -3)
Fex = lambda m: mpm.re(mpm.exp(-z * m) / z ** 2)          # F(m) = int_m^inf (v-m) e^{-v} cos 3v dv
M = mpm.mpf('0.3')
mpv = [M / 8] * 8
D50 = (Fex(M) + 7 * Fex(0)) - sum(Fex(x) for x in mpv)
C = cuts[0]
D = R.dV(C, np.r_[0.3, np.zeros(7)], np.full(8, 0.3 / 8))
P("   50-digit D from the exact F (e^-u cos3u, M = .3, uniform): %s ; Ft-quadrature %.12e ; rel. dev %.1e"
  % (mpm.nstr(D50, 15), D, abs(D - float(D50)) / abs(float(D50))))
mpm.mp.dps = 40

# ------------------------------------------------------------------------------------------------------- (2)
P("")
P("=" * 110)
P("(2) audit S4 controls (non-rank-one tops; the check must be able to fail)")
for a, b, lab in [(np.r_[0.5, 0.5, np.zeros(6)], np.r_[0.7, 0.1, 0.1, 0.1, np.zeros(4)], "(1/2,1/2) vs (.7,.1,.1,.1)"),
                  (np.r_[0.6, 0.25, 0.15, np.zeros(5)], np.r_[0.45, 0.4, 0.15, np.zeros(5)], "(.6,.25,.15) vs (.45,.4,.15)")]:
    ss = np.linspace(0, max(a.max(), b.max()), 2001)[1:-1]
    mu = R.abel_mu(ss, a, b)
    P("   top %-28s majorises: %-5s tail-dominates: %-5s  min mu = %+.5e" % (lab, R.majorises(a, b), R.tail_dominated(b, a), mu.min()))
a = np.r_[0.5, 0.5, np.zeros(6)]
b = np.r_[0.7, 0.1, 0.1, 0.1, np.zeros(4)]
best = (np.inf, None)
for u0 in np.linspace(0.05, 0.69, 65):
    Cb = R.Cut([R.Exp(1e-3, 1), R.Bump(1, u0, 0.04)], "b")
    d = R.dV(Cb, a, b)
    if d < best[0]:
        best = (d, u0)
P("   positive cutoff 1e-3 e^-u + bump(u0,.04): best u0 = %.3f, V(a)-V(b) = %+.5e (positive cutoff prefers the non-majorising top)" % (best[1], best[0]))
a = np.r_[0.6, 0.25, 0.15, np.zeros(5)]
b = np.r_[0.45, 0.4, 0.15, np.zeros(5)]
for K in [5, 10, 20, 40, 80]:
    Cg = R.Cut([R.Bump(K, 0.10, 0.14), R.Bump(-1, 0.425, 0.17)], "g")
    d = R.dV(Cg, a, b)
    pm, qm = Cg.min_pi(2.4)
    P("   %3d bump(.10,.14) - bump(.425,.17): V(a)-V(b) = %+.5e ; min pi_f on [0,2.4] = %+.5e at q = %.3f -> %s"
      % (K, d, pm, qm, "ghost-free reversal" if (d < 0 and pm >= 0) else ("ghost" if pm < 0 else "no reversal")))
P("   wrong kernel control: int mu pi_f(2s) for e^-u cos3u, M = 1, m' = (.5,.3,.2):")
C = cuts[0]
top = np.r_[1.0, np.zeros(7)]
mp = np.r_[0.5, 0.3, 0.2, np.zeros(5)]
class Half:
    pass
x, w = R.gl(24)
tot = 0.0
for lo, hi in [(0, 0.2), (0.2, 0.3), (0.3, 0.5), (0.5, 1.0)]:
    e = lo + (hi - lo) * (0.5 - 0.5 * np.cos(np.linspace(0, math.pi, 7)))
    for aa, bb in zip(e[:-1], e[1:]):
        h = 0.5 * (bb - aa)
        s = h * x + 0.5 * (aa + bb)
        tot += h * np.dot(w, R.abel_mu(s, top, mp) * C.pi(2.0 * s))
P("   D = %+.8e ; int mu pi_f(4s) = %+.8e ; int mu pi_f(2s) = %+.8e (must differ)" % (R.dV(C, top, mp), R.lock_integral(C, top, mp), tot))

# ------------------------------------------------------------------------------------------------------- (3)
P("")
P("=" * 110)
P("(3) S6-type control: three families on product lines H = S (x) w F (S symmetric 8x8, ||S|| = 1) vs D5 = zz^T (x) wF")
rng = np.random.default_rng(31415)
cuts6 = [R.Cut([R.Exp(1, complex(1, -3))], "e^-u cos3u"), R.Cut([R.Exp(1, complex(1, -6))], "e^-u cos6u"),
         R.Cut([R.Exp(2, 2), R.Exp(-1, 1)], "2e^-2u-e^-u"), R.Cut([R.Exp(1, 1)], "e^-u"),
         R.Cut([R.Bump(20, 0.10, 0.14), R.Bump(-1, 0.425, 0.17)], "20b-b")]
n_cases = 0
n_pref = 0
n_pref_gf = 0
worst = 0.0
minmu = np.inf
for k in range(12):
    Fm = [R.SEESAW, R.QDEG][k % 2]
    if k >= 6:
        U = R.haar(rng, 3)
        Fm = U @ Fm @ U.T
    rk = rng.integers(2, 9)
    A = rng.standard_normal((8, rk)) + 1j * rng.standard_normal((8, rk))
    S = A @ np.diag(rng.random(rk)) @ A.T
    S = S / np.linalg.norm(S)
    M1 = [0.1, 0.5, 1.0, 2.0][k % 4]
    w = math.sqrt(M1) / R.takagi(Fm)[0]
    mt = R.m_vec_from_H(R.H_D5(Fm, w))
    ms = R.m_vec_from_H(R.H_spread(Fm, S, w))
    Ms = mt[:3]
    for C in cuts6:
        n_cases += 1
        d = R.dV(C, mt, ms)
        # per family: the spread of family i is M_i * (Takagi(S)^2)
        sS = R.takagi(S) ** 2
        dfam = [R.dV(C, np.r_[Mi, np.zeros(7)], Mi * sS) for Mi in Ms]
        worst = max(worst, abs(sum(dfam) - d) / max(abs(d), 1e-14))
        for Mi in Ms:
            ssg = np.linspace(0, Mi, 202)[1:-1]
            minmu = min(minmu, (R.abel_mu(ssg, np.r_[Mi, np.zeros(7)], Mi * sS) / Mi).min())
        pm, qm = C.min_pi(4 * Ms[0])
        if d < 0:
            n_pref += 1
            n_pref_gf += (pm >= 0)
P("   %d cases (12 product lines x 5 cutoffs; seesaw / quasi-degenerate F, 6 Haar-rotated): sum of family terms = total"
  " to %.1e ; min mu_i/M_i = %.2e" % (n_cases, worst, minmu))
P("   D5 preferred over the product spread: %d ; preferred and ghost-free on [0,4M_1]: %d (must be 0)" % (n_pref, n_pref_gf))
P("")
P("runtime %.1f s" % (time.time() - t0))
open(__file__.replace(".py", "_output.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
