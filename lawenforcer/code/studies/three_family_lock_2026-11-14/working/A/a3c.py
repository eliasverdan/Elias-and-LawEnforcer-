"""a3c.py -- Test L3F, Agent A, item A3(c): global minimum of V over the 24 Takagi values
  (T) at fixed total norm M_tot = M_1 + M_2 + M_3 (24 coordinates), and
  (B) at fixed per-family norms (three blocks of 8, block sums M_i; the minimum decouples into three one-family
      minima over R_+^8 at norm M_i),
for the brief's three F, M_1 in a3_common.SCALES, and a selection of the a3_common cutoffs: every named cutoff, every
random cutoff of the sign-changing classes, and every 3rd random positive one.  Method: exact dynamic programming
(min-plus convolution, doubling) on a uniform grid of the norm (N-1 = 1680 steps for (T), 840 for (B); both divisible
by 8 and by 24), then a continuous local polish (pairwise exchange).  Ghost windows: W1 = [0, 4 M_1] (D5's), W2 =
[0, 4 a_1] with a_1 the minimiser's own largest value (DV2).  Self-test of the DP against brute force first.
Output: a3c_output.txt, a3c.json (checkpointed)."""
import sys, json, math, time, itertools, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import l3f_lib as L
import a3_common as A

t0 = time.time()
out_lines = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out_lines.append(s)


_J = {}


def minplus(G, H):
    N = len(G)
    if N not in _J:
        idx = np.arange(N)
        J = idx[None, :] - idx[:, None]
        _J[N] = (np.clip(J, 0, None), J < 0, idx)
    Jc, neg, idx = _J[N]
    M = G[:, None] + H[Jc]
    M[neg] = np.inf
    arg = np.argmin(M, axis=0)
    return M[arg, idx], arg


def dp_min(C, Mtot, ncoord, N):
    """exact min over grid configurations {k h}, h = Mtot/(N-1), of sum Ft(m_i), sum m_i = Mtot."""
    h = Mtot / (N - 1)
    grid = np.arange(N) * h
    G = {1: C.Ft(grid)}
    tab = {}
    k = 1
    while 2 * k <= ncoord:
        G[2 * k], tab[2 * k] = minplus(G[k], G[k]); k *= 2
    parts = []; rem = ncoord; p = k
    while rem > 0:
        if p <= rem:
            parts.append(p); rem -= p
        p //= 2
    Gc = G[parts[0]]; combos = []
    for p in parts[1:]:
        val, arg = minplus(Gc, G[p]); combos.append((p, arg)); Gc = val

    def rpow(k, j):
        if k == 1:
            return [j]
        i = tab[k][j]
        return rpow(k // 2, i) + rpow(k // 2, j - i)

    jj = N - 1; cfg = []
    for p, arg in reversed(combos):
        i = arg[jj]; cfg += rpow(p, jj - i); jj = i
    cfg += rpow(parts[0], jj)
    cfg = np.sort(np.array(cfg) * h)[::-1]
    return float(Gc[-1]), cfg


def polish(C, m, iters=150):
    m = np.array(m, float); M = m.sum()
    for it in range(iters):
        g = C.I1(m)
        act = np.where(m > 1e-14 * M)[0]
        ir = int(np.argmin(g)); idn = int(act[np.argmax(g[act])])
        if idn == ir or g[idn] - g[ir] <= 1e-13 * (np.abs(g).max() + 1e-300):
            break
        md, mr = m[idn], m[ir]
        ds = np.linspace(0.0, md, 81)
        ph = C.Ft(md - ds) + C.Ft(mr + ds)
        j = int(np.argmin(ph))
        lo, hi = ds[max(j - 1, 0)], ds[min(j + 1, 80)]
        ds2 = np.linspace(lo, hi, 81); ph2 = C.Ft(md - ds2) + C.Ft(mr + ds2)
        j2 = int(np.argmin(ph2))
        if ph2[j2] >= ph[0] - 1e-15 * (abs(ph[0]) + 1e-300):
            break
        d = ds2[j2]
        m[idn] -= d; m[ir] += d
        m[m < 1e-14 * M] = 0.0
    return m


def self_test():
    """DP vs brute force on 3 coordinates (grid enumeration) for a few sign-changing cutoffs."""
    worst = 0.0
    cuts = [L.Cutoff([L.DampOsc(1, 1, 6)], "d"), L.Cutoff([L.Exp(2, 2), L.Exp(-1, 1)], "e"),
            L.Cutoff([L.Bump(20, .1, .14), L.Bump(-1, .425, .17)], "b")]
    for C in cuts:
        for M in (0.5, 2.0):
            N = 121; h = M / (N - 1); g = np.arange(N) * h; Fg = C.Ft(g)
            best = np.inf
            for i in range(N):
                for j in range(N - i):
                    best = min(best, Fg[i] + Fg[j] + Fg[N - 1 - i - j])
            v, cfg = dp_min(C, M, 3, N)
            worst = max(worst, abs(v - best) / max(abs(best), 1e-300))
            worst = max(worst, abs(L.V_t(C, cfg) - v) / max(abs(v), 1e-300))
    return worst


P("DP self-test (3 coords vs brute force, and reconstruction): worst rel dev %.1e" % self_test())

cutoffs = A.all_cutoffs()
sel = []
for ic, C in enumerate(cutoffs):
    if C.label.startswith("N"):
        sel.append(ic)
    elif C.kind in ("exp-sc", "damped", "c2-sc", "c2-step-sc"):
        sel.append(ic)
    elif ic % 3 == 0:
        sel.append(ic)
Fmats = L.F_matrices()[:3]
P("A3(c): %d cutoffs selected x %d matrices x %d scales" % (len(sel), len(Fmats), len(A.SCALES)))
qmax_all = 4.0 * max(A.family_norms(F, 1.0).sum() for _, F in Fmats) * max(A.SCALES)
rows = []
for iF, (fname, F) in enumerate(Fmats):
    for M1 in A.SCALES:
        Ms = A.family_norms(F, M1); Mt = float(Ms.sum())
        mSM = np.r_[Ms, np.zeros(21)]
        for ic in sel:
            C = cutoffs[ic]
            qs, ps = A.pi_grid(C, 4 * Mt)
            pi0 = float(ps[0])
            pmin1, _ = A.min_on(qs, ps, 4 * Ms[0], C)
            st1, marg1 = A.ghost_status(pmin1, pi0)
            # (T) total norm
            vT, cT = dp_min(C, Mt, 24, 1681)
            cTp = polish(C, cT)
            if L.V_t(C, cTp) > vT:
                cTp = cT
            VT = L.V_t(C, cTp)
            rT = L.rank_of(cTp)
            a1 = float(cTp.max())
            pminW2, _ = A.min_on(qs, ps, 4 * a1, C)
            st2, _ = A.ghost_status(pminW2, pi0)
            VSM = L.V_t(C, mSM)
            # strictness for rank <= 3 minimisers: per-block uniform spread of the minimiser
            spread_gap = None
            if rT <= 3:
                nz = cTp[cTp > 1e-9 * Mt]
                spread = np.concatenate([np.full(8, x / 8) for x in nz] + [np.zeros(24 - 8 * len(nz))])
                spread_gap = float(L.V_t(C, spread) - VT)      # >= 0 means the minimiser is at least as low as its spread
            # (B) per-family norms: three one-family minima over R_+^8
            blk = []
            for M in Ms:
                vB, cB = dp_min(C, float(M), 8, 841)
                cBp = polish(C, cB)
                if L.V_t(C, cBp) > vB:
                    cBp = cB
                rB = L.rank_of(cBp)
                gapB = float(L.V_t(C, np.full(8, M / 8)) - L.V_t(C, cBp))
                r1gap = float(L.V_t(C, np.r_[M, np.zeros(7)]) - L.V_t(C, cBp))   # >= 0; == 0 iff rank-one is a minimiser
                blk.append(dict(M=float(M), rank=rB, cfg=np.round(cBp / M, 6).tolist() if rB <= 8 else None,
                                gap_uniform=gapB, gap_rank1=r1gap,
                                rank1_is_min=bool(r1gap <= 1e-10 * (abs(L.V_t(C, np.r_[M, np.zeros(7)])) + 1e-300))))
            rows.append(dict(F=fname, M1=M1, Ms=Ms.tolist(), cut=C.label, kind=C.kind, positive=C.is_positive(),
                             statusW1=st1, marginalW1=marg1, pminW1=pmin1, pi0=pi0,
                             T_rank=rT, T_cfg=np.round(cTp[cTp > 1e-9 * Mt] / Mt, 6).tolist()[:24], T_a1=a1,
                             T_V_minus_VSM=float(VT - VSM), statusW2=st2, pminW2=pminW2, T_spread_gap=spread_gap,
                             B=blk))
        P("  %s M1=%.0e done (%d rows, %.1f s)" % (fname, M1, len(rows), time.time() - t0))
        json.dump(rows, open(HERE / "a3c_checkpoint.json", "w"), default=float)

# ------------------------------------------------------------------------------------------------ report
P("")
P("=" * 120)
P("A3(c)  global minima. (T) fixed total norm, 24 Takagi values; (B) fixed per-family norms (block reading)")
P("=" * 120)
n = len(rows)
gfW1 = [r for r in rows if r["statusW1"] == "ghost-free"]
P("cases %d ; ghost-free on W1 = [0,4M_1]: %d (positive cutoffs %d, sign-changing %d)" % (n, len(gfW1), sum(r["positive"] for r in gfW1), sum(not r["positive"] for r in gfW1)))
# (B)
bad_B = [r for r in gfW1 if any(b["rank1_is_min"] for b in r["B"])]
P("(B) ghost-free cases where some family's minimum is rank-one (V_1(M_i,0^7) = min): %d" % len(bad_B))
for r in bad_B[:20]:
    P("    %-34s %-6s M1=%.0e blocks: %s" % (r["cut"][:34], r["F"][:6], r["M1"], [(b["rank"], "%.1e" % b["gap_rank1"]) for b in r["B"]]))
allr1 = [r for r in gfW1 if all(b["rank1_is_min"] for b in r["B"])]
P("(B) ghost-free cases where m_SM (rank one in EVERY family) is the per-family-norm minimum: %d" % len(allr1))
ctrlB = [r for r in rows if r["statusW1"] == "ghost" and all(b["rank1_is_min"] for b in r["B"])]
ctrlB1 = [r for r in rows if r["statusW1"] == "ghost" and any(b["rank1_is_min"] for b in r["B"])]
P("    control (cutoffs with a ghost on W1): m_SM the per-family minimum in %d cases; some family rank-one in %d cases" % (len(ctrlB), len(ctrlB1)))
rk = {}
for r in gfW1:
    for b in r["B"]:
        rk[b["rank"]] = rk.get(b["rank"], 0) + 1
P("    ranks of the per-family minimisers, ghost-free cases: %s" % dict(sorted(rk.items())))
# (T)
lowT = [r for r in rows if r["T_rank"] <= 3]
P("(T) total-norm minimisers with rank <= 3 (rank one within every family after assignment): %d of %d" % (len(lowT), n))
P("    of these: ghost-free on W1 %d ; ghost-free on W2 (own window [0,4a_1]) %d" %
  (sum(r["statusW1"] == "ghost-free" for r in lowT), sum(r["statusW2"] == "ghost-free" for r in lowT)))
P("%-34s %-6s %7s %4s %-28s %9s %11s %11s %11s %s" % ("cutoff", "F", "M_1", "rank", "minimiser/M_tot", "a_1/M_1", "minpi W1", "minpi W2", "V(spr)-Vmin", "status W1/W2"))
for r in lowT:
    P("%-34s %-6s %7.0e %4d %-28s %9.3f %+11.3e %+11.3e %+11.3e %s/%s" % (r["cut"][:34], r["F"][:6], r["M1"], r["T_rank"],
      str(np.round(r["T_cfg"], 4).tolist())[:28], r["T_a1"] / r["Ms"][0], r["pminW1"], r["pminW2"], r["T_spread_gap"] if r["T_spread_gap"] is not None else float("nan"),
      r["statusW1"], r["statusW2"]))
isSM = [r for r in rows if r["T_rank"] == 3 and np.allclose(sorted(r["T_cfg"], reverse=True), np.array(r["Ms"]) / sum(r["Ms"]), rtol=1e-3, atol=1e-6)]
P("(T) total-norm minimiser equal to m_SM: %d cases" % len(isSM))
rkT = {}
for r in gfW1:
    rkT[r["T_rank"]] = rkT.get(r["T_rank"], 0) + 1
P("    ranks of the total-norm minimisers, W1-ghost-free cases: %s" % dict(sorted(rkT.items())))
P("    max over W1-ghost-free cases of V(min) - V(m_SM) (must be <= 0): %+.3e ; min over them of V(m_SM)-V(min): %+.3e"
  % (max(r["T_V_minus_VSM"] for r in gfW1), min(-r["T_V_minus_VSM"] for r in gfW1)))
res = dict(rows=rows, n=n, n_gfW1=len(gfW1), n_bad_B=len(bad_B), n_allr1=len(allr1), n_lowT=len(lowT),
           n_lowT_gfW1=sum(r["statusW1"] == "ghost-free" for r in lowT), n_lowT_gfW2=sum(r["statusW2"] == "ghost-free" for r in lowT),
           n_isSM=len(isSM), ctrlB=len(ctrlB), ctrlB1=len(ctrlB1))
json.dump(res, open(HERE / "a3c.json", "w"), default=float, indent=0)
P("")
P("runtime %.1f s" % (time.time() - t0))
(HERE / "a3c_output.txt").write_text("\n".join(out_lines) + "\n", encoding="utf-8")
