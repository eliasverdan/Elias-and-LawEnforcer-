"""ref_a3c.py -- REFEREE, Test L3F: independent A3c at the seesaw family matrix F = diag(0.01, 0.1, 1).
Global minimum of V over the 24 Takagi values
  (B) at fixed per-family norms (block reading: three one-family problems, 8 values each, sums M_i), and
  (T) at fixed total norm (24 values, sum M_tot),
for the 14 named referee cutoffs x 5 scales.
Method 1: exact dynamic programming on a uniform grid (own min-plus implementation, binary splitting), with the
          minimum over configurations of at most 3 nonzero values (W_3) kept separately; continuous pairwise polish.
Method 2 (cross-check, subset): multistart local search (random Dirichlet starts + structured starts), pairwise
          exchange with grid + golden-section line search on an interpolated Ft, final polish with exact Ft.
Ghost windows: W1 = [0, 4 M_1] (D5's window), W2 = [0, 4 a_1] (the minimiser's own heaviest value).
Output: ref_a3c_output.txt"""
import sys, math, time
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R
import ref_cutoffs as RC

out = []
def P(s=""):
    print(s, flush=True); out.append(s)

t0 = time.time()
P("ref_a3c.py -- referee A3c (Test L3F), seesaw F; %s" % time.strftime("%Y-%m-%d %H:%M"))
F = R.SEESAW
scales = [1e-3, 1e-2, 0.1, 0.3, 1.0]
cuts = RC.named()


def rank_of(m, S, rel=1e-6):
    return int(np.sum(np.asarray(m) > rel * S))


def exact_sum(C, m):
    return float(np.sum(C.Ft(np.asarray(m, float))))


def dp_case(C, S, n, N):
    xs, G = C.Ft_grid(S, N)
    val, idx = R.dp_min(G, n)
    m = xs[np.array(idx)]
    return val, m, xs, G


_INTERP = {}


def polish_exact(C, m, iters=4):
    """pairwise polish at fixed sum, line searches on an interpolated Ft (20000-cell grid on [0, sum m]),
    value re-evaluated with the exact quadrature Ft by the caller."""
    m = np.array(m, float)
    S = float(m.sum())
    if S <= 0:
        return m
    key = (id(C), round(S, 15))
    if key not in _INTERP:
        _INTERP[key] = C.Ft_grid(S, 20000)
    xs, G = _INTERP[key]
    Fi = lambda x: np.interp(x, xs, G)
    n = len(m)
    for _ in range(iters):
        improved = False
        for i in range(n):
            for j in range(i + 1, n):
                s = m[i] + m[j]
                if s <= 0:
                    continue
                g = lambda a: Fi(a) + Fi(s - a)
                cur = g(m[i])
                v, a = line_min(g, s, ngrid=24)
                if v < cur - 1e-16 * max(1.0, abs(cur)):
                    m[i], m[j] = a, s - a
                    improved = True
        if not improved:
            break
    return m


def line_min(g, s, ngrid=64):
    """global-ish minimum of g(a) on [0, s]: grid + golden refinement around the best grid point."""
    a = np.linspace(0, s, ngrid + 1)
    v = np.array([g(x) for x in a])
    k = int(np.argmin(v))
    lo, hi = a[max(k - 1, 0)], a[min(k + 1, ngrid)]
    gr = (math.sqrt(5) - 1) / 2
    c, d = hi - gr * (hi - lo), lo + gr * (hi - lo)
    fc, fd = g(c), g(d)
    for _ in range(30):
        if fc < fd:
            hi, d, fd = d, c, fc
            c = hi - gr * (hi - lo)
            fc = g(c)
        else:
            lo, c, fc = c, d, fd
            d = lo + gr * (hi - lo)
            fd = g(d)
    cands = [(v[k], a[k]), (fc, c), (fd, d)]
    return min(cands)


def multistart(C, S, n, rng, nstart=16):
    xs, G = C.Ft_grid(S, 20000)
    Fi = lambda x: np.interp(x, xs, G)
    starts = [np.full(n, S / n), np.r_[S, np.zeros(n - 1)], np.r_[np.full(3, S / 3), np.zeros(n - 3)]]
    for k in range(nstart):
        conc = [0.1, 0.3, 1.0, 3.0][k % 4]
        starts.append(rng.dirichlet(np.ones(n) * conc) * S)
    best = (np.inf, None)
    for m in starts:
        m = np.array(m, float)
        for sweep in range(6):
            improved = False
            for i in range(n):
                for j in range(i + 1, n):
                    s = m[i] + m[j]
                    if s <= 0:
                        continue
                    g = lambda a: Fi(a) + Fi(s - a)
                    cur = g(m[i])
                    v, a = line_min(g, s, ngrid=24)
                    if v < cur - 1e-15:
                        m[i], m[j] = a, s - a
                        improved = True
            if not improved:
                break
        val = exact_sum(C, m)
        if val < best[0]:
            best = (val, m.copy())
    return best


rows_B = []
rows_T = []
P("")
P("=" * 120)
P("(B) fixed per-family norms: min over 8 values per family (DP N = 1200 + polish) vs rank one Ft(M_i)")
P("   %-48s %6s %3s %13s %13s %5s %10s %6s" % ("cutoff", "M_1", "fam", "Ft(M_i)-min", "min (polish)", "rank", "minpi W1", "W1"))
for C in cuts:
    for M1 in scales:
        Ms = R.mSM(F, M1)
        pm1 = C.min_pi(4 * Ms[0])[0]
        pi0 = C.pi(0.0)
        gf1 = pm1 >= -1e-12 * abs(pi0)
        for i, M in enumerate(Ms):
            val, m, xs, G = dp_case(C, M, 8, 1200)
            mp = polish_exact(C, m)
            vp = exact_sum(C, mp)
            vbest = min(val, vp)
            mbest = mp if vp <= val else m
            gap = float(C.Ft(M)) - vbest
            rk = rank_of(mbest, M)
            rows_B.append((C.name, M1, i + 1, gap, vbest, rk, pm1, gf1))
            P("   %-48s %6g %3d %+13.5e %+13.5e %5d %+10.3e %6s" % (C.name[:48], M1, i + 1, gap, vbest, rk, pm1, "free" if gf1 else "ghost"))
nB_gf = sum(1 for r in rows_B if r[7])
nB_gf_r1 = sum(1 for r in rows_B if r[7] and (r[5] <= 1 or r[3] <= 1e-12 * max(1e-300, abs(r[4]))))
nB_gh_r1 = sum(1 for r in rows_B if (not r[7]) and r[5] <= 1)
P("   family problems ghost-free on W1: %d ; of these with a rank-one (or tied) minimum: %d (must be 0)" % (nB_gf, nB_gf_r1))
P("   control: family problems with a ghost on W1 whose minimum IS rank one: %d (the check can fail)" % nB_gh_r1)
mSM_min_gf = 0
for C in cuts:
    for M1 in scales:
        rr = [r for r in rows_B if r[0] == C.name and r[1] == M1]
        if rr[0][7] and all(r[5] <= 1 for r in rr):
            mSM_min_gf += 1
P("   cases (cutoff x scale) ghost-free on W1 in which m_SM is the per-family minimum: %d (must be 0)" % mSM_min_gf)

P("")
P("=" * 120)
P("(T) fixed total norm: DP over 24 values (N = 2000) ; W_3 = min over <= 3 nonzero values ; polish")
P("   %-48s %6s %13s %13s %13s %5s %9s %10s %10s %6s %6s"
  % ("cutoff", "M_1", "V(mSM)-min", "W3-min", "min", "rank", "a_1", "minpi W1", "minpi W2", "W1", "W2"))
for C in cuts:
    for M1 in scales:
        Ms = R.mSM(F, M1)
        S = Ms.sum()
        xs, G = C.Ft_grid(S, 2000)
        v24, idx24 = R.dp_min(G, 24)
        v3, idx3 = R.dp_min(G, 3)
        m24 = xs[np.array(idx24)]
        m3 = xs[np.array(idx3)]
        m24p = polish_exact(C, m24, iters=3)
        v24p = exact_sum(C, m24p)
        if v24p <= v24:
            v24, m24 = v24p, m24p
        # rank<=3 polish: only among the 3 entries
        m3p = polish_exact(C, m3, iters=6)
        v3 = min(v3, exact_sum(C, m3p))
        vSM = exact_sum(C, R.pad(Ms))
        a1 = float(np.max(m24))
        rk = rank_of(m24, S)
        pi0 = C.pi(0.0)
        pW1 = C.min_pi(4 * Ms[0])[0]
        pW2 = C.min_pi(4 * a1)[0]
        g1 = pW1 >= -1e-12 * abs(pi0)
        g2 = pW2 >= -1e-12 * abs(pi0)
        rows_T.append((C.name, M1, vSM - v24, v3 - v24, v24, rk, a1, pW1, pW2, g1, g2))
        P("   %-48s %6g %+13.5e %+13.5e %+13.5e %5d %9.4f %+10.3e %+10.3e %6s %6s"
          % (C.name[:48], M1, vSM - v24, v3 - v24, v24, rk, a1, pW1, pW2, "free" if g1 else "ghost", "free" if g2 else "ghost"))
P("   minimum equal to m_SM (V(mSM) - min <= 1e-12 |min|): %d of %d"
  % (sum(1 for r in rows_T if r[2] <= 1e-12 * max(abs(r[4]), 1e-300)), len(rows_T)))
P("   W1-ghost-free cases: %d ; of these with a minimum of rank <= 3: %d ; W2-ghost-free: %d ; of these rank <= 3: %d"
  % (sum(r[9] for r in rows_T), sum(1 for r in rows_T if r[9] and r[5] <= 3),
     sum(r[10] for r in rows_T), sum(1 for r in rows_T if r[10] and r[5] <= 3)))
P("   control: cases with a ghost on W2 whose minimum has rank <= 3: %d" % sum(1 for r in rows_T if (not r[10]) and r[5] <= 3))

P("")
P("=" * 120)
P("(M) cross-check of the (T) minima by multistart local search (independent of the DP), sign-changing cutoffs")
rng = np.random.default_rng(5)
worst = 0.0
for C in [c for c in cuts if c.name[:3] in ("C04", "C07", "C08", "C09", "C12", "C13", "C14", "C05")]:
    for M1 in (0.3, 1.0):
        Ms = R.mSM(F, M1)
        S = Ms.sum()
        vb, mb = multistart(C, S, 24, rng, nstart=12)
        r = [x for x in rows_T if x[0] == C.name and x[1] == M1][0]
        diff = vb - r[4]
        worst = min(worst, diff)
        P("   %-48s M_1 = %-4g multistart min %+13.6e (rank %2d) ; DP+polish %+13.6e ; diff %+.2e"
          % (C.name[:48], M1, vb, rank_of(mb, S), r[4], diff))
P("   most negative (multistart - DP): %+.2e (a clearly negative value would mean the DP missed the minimum)" % worst)
P("")
P("runtime %.1f s" % (time.time() - t0))
open(__file__.replace(".py", "_output.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
