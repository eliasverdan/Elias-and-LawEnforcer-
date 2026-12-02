"""a1_controls.py -- Test L3F, Agent A, item A1.
 A1.1 thm:lock's identity at one family (kernel identity, Abel weight mu >= 0, lock integral) for four cutoffs
      (two required), against an mpmath (50-digit) direct evaluation of V from the exact F.
 A1.2 the audit's S4 controls (L_lock_check.py l.317-357), re-implemented: (c1) pi_f(2s) in place of pi_f(4s);
      (c2) non-rank-one tops: Abel weight negative; positive and ghost-free sign-changing cutoffs that prefer them.
 A1.3 the audit's S6 control (l.432-456), re-implemented with my own draws: three families on one product line
      H = h (x) Y; per-family identity, mu >= 0, every preferred case has a ghost.  Plus a matrix check that the
      Takagi values of h (x) Y are the products of those of h and Y.
Output: a1_controls_output.txt, a1_controls.json."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, json, math, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.append(str(_REPO / "code/scripts/_deps"))
import numpy as np
import mpmath as mp
import l3f_lib as L

mp.mp.dps = 50
t0 = time.time()
out_lines = []
res = {}


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s); out_lines.append(s)


def dV_mp(C, top, mpv):
    """direct V(top) - V(mp) from the exact F at 50 digits (F includes F(0): genuine cancellation test)."""
    s = mp.mpf(0)
    for x in top:
        s += C.F_mp(mp.mpf(float(x)), mp)
    for x in mpv:
        s -= C.F_mp(mp.mpf(float(x)), mp)
    return float(s)


# ============================================================================ A1.1
P("=" * 110)
P("A1.1  thm:lock identity at one family: V(M,0^7) - V(m') three ways, mu >= 0, Abel residual")
P("=" * 110)
cuts = [L.Cutoff([L.DampOsc(1.0, 1.0, 3.0)], "e^-u cos3u"),
        L.Cutoff([L.Power(1.0, 1.0, 3.0)], "(1+u)^-3"),
        L.Cutoff([L.Exp(2.0, 2.0), L.Exp(-1.0, 1.0)], "2e^-2u - e^-u"),
        L.Cutoff([L.Bump(20.0, 0.10, 0.14), L.Bump(-1.0, 0.425, 0.17)], "20 bump(.10,.14) - bump(.425,.17)")]
rng = np.random.default_rng(14111)
rows = []
worst = dict(kern=0.0, ft=0.0, lock=0.0, abel=0.0)
mumin = np.inf
for C in cuts:
    for M in [1e-4, 1e-2, 0.3, 1.0, 2.0]:
        spreads = []
        r = 0.5; x2 = 1 / (1 + r * r); y2 = r * r / (1 + r * r)
        spreads.append(("cone y/x=.5", np.array([x2 * x2, y2 * y2, x2 * y2, x2 * y2, 0, 0, 0, 0]) * M))
        spreads.append(("uniform/8", np.full(8, M / 8)))
        wv = rng.dirichlet(np.ones(5) * 0.7); spreads.append(("dirichlet5", np.r_[wv, np.zeros(3)] * M))
        top = np.r_[M, np.zeros(7)]
        for lab, mpv in spreads:
            d_mp = dV_mp(C, top, mpv)
            d_k = L.dV_kernel(C, top, mpv, n=160)
            d_ft = L.dV_direct(C, top, mpv)
            d_l = L.dV_lock(C, top, mpv, n=48)
            sc = max(abs(d_mp), 1e-300)
            worst["kern"] = max(worst["kern"], abs(d_k - d_mp) / sc)
            worst["ft"] = max(worst["ft"], abs(d_ft - d_mp) / sc)
            worst["lock"] = max(worst["lock"], abs(d_l - d_mp) / sc)
            sg = np.linspace(0, M, 2001)[1:-1]
            mu = L.abel_mu(sg, top, mpv)
            mumin = min(mumin, float(mu.min() / M))
            ar = L.abel_residual(top, mpv, rng.uniform(0.03, 0.97, 4) * M)
            worst["abel"] = max(worst["abel"], ar)
            pmin, qmin = C.min_pi(4 * M)
            rows.append(dict(cut=C.label, M=M, spread=lab, dV_mp=d_mp, dV_kernel=d_k, dV_Ft=d_ft, dV_lock=d_l,
                             min_mu_over_M=float(mu.min() / M), abel_res=ar, min_pi=pmin))
P("%-34s %7s %-12s %14s %10s %10s %10s %10s" % ("cutoff", "M", "m'", "V(r1)-V(m')", "kern dev", "Ft dev", "lock dev", "min pi_f"))
for r in rows:
    sc = max(abs(r["dV_mp"]), 1e-300)
    P("%-34s %7.0e %-12s %+14.6e %10.1e %10.1e %10.1e %+10.3e" % (r["cut"], r["M"], r["spread"], r["dV_mp"],
      abs(r["dV_kernel"] - r["dV_mp"]) / sc, abs(r["dV_Ft"] - r["dV_mp"]) / sc, abs(r["dV_lock"] - r["dV_mp"]) / sc, r["min_pi"]))
n_pref = sum(1 for r in rows if r["dV_mp"] < 0)
n_pref_ng = sum(1 for r in rows if r["dV_mp"] < 0 and r["min_pi"] >= 0)
P("worst rel. dev vs 50-digit direct: kernel %.1e, Ft %.1e, lock %.1e ; Abel identity residual %.1e ; min mu/M = %.3e"
  % (worst["kern"], worst["ft"], worst["lock"], worst["abel"], mumin))
P("rank-one preferred (V(r1) < V(m')): %d of %d ; of these without a ghost on [0,4M]: %d" % (n_pref, len(rows), n_pref_ng))
res["A1.1"] = dict(rows=rows, worst=worst, min_mu_over_M=mumin, n_pref=n_pref, n_pref_noghost=n_pref_ng)

# ============================================================================ A1.2 S4
P("")
P("=" * 110)
P("A1.2  the audit's S4 controls, my code (audit values in brackets, L_lock_check_output.txt l.32-46)")
P("=" * 110)
C = L.Cutoff([L.Exp(1.0, 1.0), L.DampOsc(0.7, 0.5, 9.0, 0.3)], "ctrl")
M = 0.8; top = np.r_[M, np.zeros(7)]; mpv = np.array([0.4, 0.2, 0.1, 0.1, 0, 0, 0, 0])
d_mp = dV_mp(C, top, mpv)
l4 = L.dV_lock(C, top, mpv, 4.0, n=64); l2 = L.dV_lock(C, top, mpv, 2.0, n=64)
P("(c1) D direct (50 digits) = %.10e [1.2143040148e-01]; lock pi_f(4s) = %.10e [1.2143040192e-01]; pi_f(2s) = %.10e [1.5461782978e-01]"
  % (d_mp, l4, l2))
c1_ok = abs(l4 - d_mp) < 1e-8 and abs(l2 - d_mp) > 1e-2
s4 = dict(c1=dict(D=d_mp, lock4=l4, lock2=l2, control_fails_as_it_should=bool(c1_ok)))
c2 = []
for top2, mp2, lab, aud in [(np.r_[0.5, 0.5, np.zeros(6)], np.r_[0.7, 0.1, 0.1, 0.1, np.zeros(4)], "top (1/2,1/2) vs (0.7,0.1,0.1,0.1)", -4.5263e-01),
                            (np.r_[0.6, 0.25, 0.15, np.zeros(5)], np.r_[0.45, 0.4, 0.15, np.zeros(5)], "top (0.6,0.25,0.15) vs (0.45,0.4,0.15)", -1.2109e-01)]:
    sg = np.linspace(0, max(top2.max(), mp2.max()), 400)[1:-1]
    mu = L.abel_mu(sg, top2, mp2)
    sgf = np.linspace(0, max(top2.max(), mp2.max()), 20001)[1:-1]
    muf = L.abel_mu(sgf, top2, mp2)
    P("(c2) %s: majorises %s, tail-dominated %s; Abel weight min (audit grid) = %.4e [%.4e]; fine grid min = %.4e"
      % (lab, L.majorises(top2, mp2), L.tail_dominated(mp2, top2), mu.min(), aud, muf.min()))
    c2.append(dict(case=lab, maj=L.majorises(top2, mp2), tail=L.tail_dominated(mp2, top2), mu_min=float(mu.min()), mu_min_fine=float(muf.min())))
s4["c2"] = c2
top2 = np.r_[0.5, 0.5, np.zeros(6)]; mp2 = np.r_[0.7, 0.1, 0.1, 0.1, np.zeros(4)]
best = None
for u0 in np.linspace(0.05, 0.69, 65):
    Cb = L.Cutoff([L.Exp(1e-3, 1.0), L.Bump(1.0, u0, 0.04)], "b")
    d = L.dV_direct(Cb, top2, mp2)
    if best is None or d < best[0]:
        best = (d, u0)
P("     positive cutoff 1e-3 e^-u + bump(u0, 0.04): best u0 = %.3f [0.500], V(a)-V(b) = %.4e [-6.9123e-03]" % (best[1], best[0]))
s4["positive_bump"] = dict(u0=best[1], dV=best[0])
a3 = np.r_[0.6, 0.25, 0.15, np.zeros(5)]; b3 = np.r_[0.45, 0.4, 0.15, np.zeros(5)]
aud = {5: -2.5904e-01, 10: -9.8437e-02, 20: 1.9686e-01, 40: 6.1635e-01, 80: 1.4157e+00}
found = None; gl_rows = []
for big in [5, 10, 20, 40, 80]:
    Cg = L.Cutoff([L.Bump(big, 0.10, 0.14), L.Bump(-1.0, 0.425, 0.17)], "g")
    d = L.dV_direct(Cg, a3, b3)
    dk = L.dV_kernel(Cg, a3, b3)
    pmin, _ = Cg.min_pi(4 * 0.6)
    P("     %2d bump(.10,.14) - bump(.425,.17): V(a)-V(b) = %+.4e [-1.9357e-02] (kernel %+.4e), min pi_f on [0,2.4] = %+.4e [%+.4e]"
      % (big, d, dk, pmin, aud[big]))
    gl_rows.append(dict(weight=big, dV=d, dV_kernel=dk, min_pi=pmin))
    if d < 0 and pmin >= 0 and found is None:
        found = big
P("     ghost-free sign-changing cutoff preferring a majorising NON-rank-one top: %s [YES (weight 20)]" % ("YES (weight %d)" % found if found else "no"))
s4["ghostfree_rank3_top"] = dict(rows=gl_rows, found_weight=found)
res["A1.2_S4"] = s4


# ============================================================================ A1.3 S6
def random_cutoff(rng, kind):
    if kind == "cm-positive":
        atoms = [L.Exp(abs(rng.normal()) + 0.05, 10 ** rng.uniform(-0.7, 1.3)) for _ in range(rng.integers(1, 4))]
        if rng.random() < 0.5:
            atoms.append(L.Power(abs(rng.normal()) + 0.05, 10 ** rng.uniform(-0.5, 0.5), rng.uniform(2.5, 5)))
    elif kind == "nonmono-positive":
        atoms = [L.Exp(0.05 + 0.2 * rng.random(), 1.0)]
        for _ in range(rng.integers(1, 4)):
            atoms.append(L.Bump(abs(rng.normal()) + 0.1, rng.uniform(0.0, 2.0), 10 ** rng.uniform(-1.5, -0.2)))
    elif kind == "exp-signchg":
        atoms = [L.Exp(rng.normal(), 10 ** rng.uniform(-0.7, 1.5)) for _ in range(rng.integers(2, 5))]
    elif kind == "damped-osc":
        atoms = [L.DampOsc(1.0, 10 ** rng.uniform(-0.6, 0.7), rng.uniform(0, 40), rng.uniform(0, 2 * np.pi))]
        if rng.random() < 0.5:
            atoms.append(L.Exp(rng.normal(), 10 ** rng.uniform(-0.5, 1)))
    else:  # bump-signchg
        atoms = [L.Bump(rng.normal(), rng.uniform(0.0, 1.5), 10 ** rng.uniform(-1.5, -0.2)) for _ in range(rng.integers(2, 5))]
        atoms.append(L.Exp(rng.normal() * 0.3, 1.0))
    return L.Cutoff(atoms, kind, kind)


P("")
P("=" * 110)
P("A1.3  the audit's S6 control, my draws (seed 31114): three families on one product line H = h (x) Y")
P("=" * 110)
# matrix check: Takagi(h (x) Y) = products
rng = np.random.default_rng(31114)
X = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))


def H_of_X(X):
    H = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    H[2 * I + a, 2 * J + b] = X[J, a] * X[I, b]
    return H


h = H_of_X(X); Y = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Y = Y + Y.T
tk = L.takagi_vals(np.kron(h, Y))
pred = np.sort(np.outer(L.takagi_vals(h), L.takagi_vals(Y)).ravel())[::-1]
sx = np.linalg.svd(X, compute_uv=False)
cone = np.sort([sx[0] ** 2, sx[1] ** 2, sx[0] * sx[1], sx[0] * sx[1], 0, 0, 0, 0])[::-1]
P("matrix check: Takagi(h (x) Y) vs products: max rel dev %.1e ; cone Takagi (x^2,y^2,xy,xy) dev %.1e"
  % (np.max(np.abs(tk - pred)) / tk[0], np.max(np.abs(L.takagi_vals(h) - cone)) / cone[0]))
kinds = ["cm-positive", "nonmono-positive", "exp-signchg", "damped-osc", "bump-signchg"]
worst_id = 0.0; mu_min = np.inf; n_pref = 0; n_pref_ng = 0; ncase = 0; s6rows = []
for icase in range(60):
    C = random_cutoff(rng, kinds[icase % 5])
    Y = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Y = Y + Y.T
    psi = L.takagi_vals(Y); psi = psi / psi.max() * math.sqrt(10 ** rng.uniform(-2, 0.2))
    r = rng.uniform(0.05, 1); x2 = 1 / (1 + r * r); y2 = r * r / (1 + r * r)
    tau = np.array([x2 * x2, y2 * y2, x2 * y2, x2 * y2, 0, 0, 0, 0])
    D = sum(L.dV_kernel(C, np.r_[p * p, np.zeros(7)], p * p * tau) for p in psi)
    Dd = sum(L.dV_direct(C, np.r_[p * p, np.zeros(7)], p * p * tau) for p in psi)
    Dl = sum(L.dV_lock(C, np.r_[p * p, np.zeros(7)], p * p * tau, n=32) for p in psi)
    worst_id = max(worst_id, abs(D - Dl) / max(abs(D), 1e-300), abs(D - Dd) / max(abs(D), 1e-300))
    for p in psi:
        sg = np.linspace(0, p * p, 400)[1:-1]
        mu_min = min(mu_min, float(L.abel_mu(sg, np.r_[p * p, np.zeros(7)], p * p * tau).min()))
    ncase += 1
    pmin, _ = C.min_pi(4 * psi.max() ** 2)
    if D < 0:
        n_pref += 1
        if pmin >= 0:
            n_pref_ng += 1
    s6rows.append(dict(kind=C.kind, D=D, D_lock=Dl, min_pi=pmin, Mmax=float(psi.max() ** 2)))
P("cases %d; per-family lock identity worst rel dev %.1e; min mu %.2e; SM preferred %d; preferred & no ghost %d   [audit: 60; 7.4e-06; 6.7e-07; 11; 0]"
  % (ncase, worst_id, mu_min, n_pref, n_pref_ng))
res["A1.3_S6"] = dict(rows=s6rows, worst_id=worst_id, mu_min=mu_min, n_pref=n_pref, n_pref_noghost=n_pref_ng)
P("")
P("runtime %.1f s" % (time.time() - t0))
(HERE / "a1_controls_output.txt").write_text("\n".join(out_lines) + "\n", encoding="utf-8")
(HERE / "a1_controls.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
