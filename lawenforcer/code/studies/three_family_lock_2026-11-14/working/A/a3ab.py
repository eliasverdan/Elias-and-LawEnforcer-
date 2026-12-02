"""a3ab.py -- Test L3F, Agent A, items A3(a) and A3(b).
For the brief's three Majorana family matrices, M_1 in a3_common.SCALES, and the 136 cutoffs of a3_common:
 (a) D_fact = V(m_SM) - V(m'_fact) = sum_i [V_1(M_i,0^7) - V_1((M_i/8)^8)] (kernel quadrature; cross-checked by the
     cancellation-free direct sum of Ft, and by the lock integral sum_i int mu_i pi_f(4s) on all D<0 cases and every
     15th case); min pi_f on [0, 4 M_1] and on [0, 4 M_i]; every case with D_fact < 0 tabulated with its ghost status.
 (b) for every case that is ghost-free on [0, 4 M_1]: a battery of m' of the same total norm (categories C1-C7 below);
     every m' with V(m_SM) < V(m') (m_SM preferred) is classified: same per-family (block) norms?  tail-dominated by
     m_SM?  rank, majorisation.
Output: a3ab_output.txt, a3ab.json (checkpointed per matrix)."""
import sys, json, math, time, pathlib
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


def blocks_vec(blocks):
    """3 lists (one per family) -> 24-vector, each block padded to 8."""
    v = []
    for b in blocks:
        b = list(b); v += b + [0.0] * (8 - len(b))
    return np.array(v, float)


def battery(Ms, rng):
    M1, M2, M3 = Ms; Mt = M1 + M2 + M3
    out = []
    out.append(("C1 concentrated", blocks_vec([[Mt], [], []])))
    out.append(("C2 merge 1+2", blocks_vec([[M1 + M2], [M3], []])))
    out.append(("C2 merge 1+3", blocks_vec([[M1 + M3], [M2], []])))
    out.append(("C2 merge 2+3", blocks_vec([[M1], [M2 + M3], []])))
    d = 0.3 * M2; out.append(("C3 r1 hier 2->1", blocks_vec([[M1 + d], [M2 - d], [M3]])))
    d = 0.3 * M3; out.append(("C3 r1 hier 3->2", blocks_vec([[M1], [M2 + d], [M3 - d]])))
    d = 0.3 * M3; out.append(("C3 r1 hier 3->1", blocks_vec([[M1 + d], [M2], [M3 - d]])))
    d = 0.15 * (M1 - M2); out.append(("C3 r1 democ 1->2", blocks_vec([[M1 - d], [M2 + d], [M3]])))
    d = 0.15 * (M2 - M3); out.append(("C3 r1 democ 2->3", blocks_vec([[M1], [M2 - d], [M3 + d]])))
    d = 0.15 * (M1 - M3); out.append(("C3 r1 democ 1->3", blocks_vec([[M1 - d], [M2], [M3 + d]])))
    for k in range(3):
        N = Mt * rng.dirichlet(np.ones(3)); out.append(("C3 r1 random N", blocks_vec([[N[0]], [N[1]], [N[2]]])))
    for k in range(2):
        N = Mt * rng.dirichlet(0.3 * np.ones(3)); out.append(("C3 r1 random N", blocks_vec([[N[0]], [N[1]], [N[2]]])))
    # C4: same per-family norms, spread within families
    out.append(("C4 same-norms uniform (fact)", blocks_vec([[M1 / 8] * 8, [M2 / 8] * 8, [M3 / 8] * 8])))
    for j in range(3):
        bl = [[M1], [M2], [M3]]; bl[j] = [Ms[j] / 8] * 8
        out.append(("C4 same-norms spread fam %d only" % (j + 1), blocks_vec(bl)))
    for al in (0.3, 1.0, 3.0):
        bl = [list(Ms[i] * rng.dirichlet(al * np.ones(8))) for i in range(3)]
        out.append(("C4 same-norms random shapes", blocks_vec(bl)))
    for k in range(2):
        r = rng.uniform(0.05, 1); x2 = 1 / (1 + r * r); y2 = r * r / (1 + r * r)
        tau = [x2 * x2, y2 * y2, x2 * y2, x2 * y2]
        out.append(("C4 same-norms cone", blocks_vec([[Ms[i] * t for t in tau] for i in range(3)])))
    # C5: tail-dominated, per-family norms changed (constructed) and uniform over 24
    for frac in (0.1, 0.4):
        eta = frac * min(M1 - M2, M2) if M1 > M2 else frac * M2
        out.append(("C5 tail-dom 1->2 with spill", blocks_vec([[M1 - eta], [M2 + eta / 2], [M3, eta / 2]])))
    out.append(("C5 uniform over 24", np.full(24, Mt / 24)))
    # C6: mixed (random per-family norms and random shapes)
    for k in range(5):
        N = Mt * rng.dirichlet(np.ones(3))
        bl = [list(N[i] * rng.dirichlet(rng.uniform(0.2, 3) * np.ones(8))) for i in range(3)]
        out.append(("C6 mixed", blocks_vec(bl)))
    # C7: random 24-vectors
    for al in (0.05, 0.2, 1.0):
        for k in range(2):
            out.append(("C7 random24", Mt * rng.dirichlet(al * np.ones(24))))
    return out


def same_block_norms(v, Ms, rtol=1e-9):
    bs = np.sort([v[8 * i:8 * i + 8].sum() for i in range(3)])[::-1]
    return bool(np.all(np.abs(bs - np.sort(Ms)[::-1]) <= rtol * sum(Ms)))


cutoffs = A.all_cutoffs()
Fmats = L.F_matrices()[:3]
P("A3(a)+(b): %d cutoffs x %d matrices x %d scales" % (len(cutoffs), len(Fmats), len(A.SCALES)))
# pi grids per cutoff (q up to 4 * max M_tot)
qmax_all = 4.0 * max(A.family_norms(F, 1.0).sum() for _, F in Fmats) * max(A.SCALES)
grids = {}
for ic, C in enumerate(cutoffs):
    grids[ic] = A.pi_grid(C, qmax_all)
P("pi grids done (%.1f s)" % (time.time() - t0))

rows = []
bat_stats = {}
bat_examples = []
tol_rel = 1e-11
for iF, (fname, F) in enumerate(Fmats):
    for M1 in A.SCALES:
        Ms = A.family_norms(F, M1); Mt = Ms.sum()
        mSM = blocks_vec([[Ms[0]], [Ms[1]], [Ms[2]]])
        for ic, C in enumerate(cutoffs):
            qs, ps = grids[ic]
            pi0 = float(ps[0])
            Di = [L.dV_kernel(C, np.r_[M, np.zeros(7)], np.full(8, M / 8)) for M in Ms]
            Dd = [L.dV_direct(C, np.r_[M, np.zeros(7)], np.full(8, M / 8)) for M in Ms]
            D = float(sum(Di))
            pmin1, q1 = A.min_on(qs, ps, 4 * Ms[0], C)
            pmin_i = [A.min_on(qs, ps, 4 * M, C)[0] for M in Ms]
            st, marg = A.ghost_status(pmin1, pi0)
            degenerate = bool(np.max(np.abs(ps[qs <= 4 * Ms[0]])) == 0.0)
            row = dict(F=fname, M1=M1, Ms=Ms.tolist(), cut=C.label, kind=C.kind, positive=C.is_positive(),
                       D=D, Di=Di, D_direct=float(sum(Dd)), pmin=pmin1, qmin=q1, pmin_i=pmin_i, status=st,
                       marginal=marg, degenerate=degenerate, pi0=pi0)
            if D < 0 or (len(rows) % 15 == 0):
                row["D_lock"] = float(sum(L.dV_lock(C, np.r_[M, np.zeros(7)], np.full(8, M / 8), n=40) for M in Ms))
            # (b) battery for ghost-free cases
            if st == "ghost-free":
                rng = np.random.default_rng(1000003 * iF + 1009 * A.SCALES.index(M1) + ic)
                VSM = L.V_t(C, mSM)
                for cat, v in battery(Ms, rng):
                    Vv = L.V_t(C, v)
                    d = VSM - Vv
                    scale = abs(VSM) + abs(Vv) + 1e-300
                    pref = d < -tol_rel * scale
                    key = cat.split(" ")[0] + " " + " ".join(cat.split(" ")[1:])
                    s = bat_stats.setdefault(cat, dict(n=0, pref=0, pref_tail=0, pref_same=0, pref_pos_cut=0,
                                                       tail=0, same=0, maj=0, pref_maj=0, pref_majd=0))
                    td = L.tail_dominated(v, mSM); sm = same_block_norms(v, Ms)
                    mj = L.majorises(v, mSM); mjd = L.majorises(mSM, v)
                    s["n"] += 1; s["tail"] += td; s["same"] += sm; s["maj"] += mj
                    if pref:
                        # confirm by kernel quadrature (independent of Ft)
                        dk = L.dV_kernel(C, mSM, v)
                        if dk < 0:
                            s["pref"] += 1; s["pref_tail"] += td; s["pref_same"] += sm
                            s["pref_pos_cut"] += C.is_positive(); s["pref_maj"] += mj; s["pref_majd"] += mjd
                            if (mjd and not mj) or len(bat_examples) < 1500:
                                bat_examples.append(dict(F=fname, M1=M1, cut=C.label, cat=cat, d=float(d), d_kernel=float(dk),
                                                         tail=td, same=sm, maj=mj, majd=mjd, rank=L.rank_of(v),
                                                         block_norms=[float(v[8 * i:8 * i + 8].sum()) for i in range(3)]))
            rows.append(row)
        P("  %s M1=%.0e done (%d rows, %.1f s)" % (fname, M1, len(rows), time.time() - t0))
    json.dump(dict(rows=rows, bat_stats=bat_stats), open(HERE / "a3ab_checkpoint.json", "w"), default=float)

# ------------------------------------------------------------------------------------------------ report (a)
P("")
P("=" * 120)
P("A3(a)  V(m_SM) - V(m'_fact), m'_fact = each family block spread uniformly at its own norm")
P("=" * 120)
n = len(rows)
dev_d = max(abs(r["D_direct"] - r["D"]) / max(abs(r["D"]), 1e-300) for r in rows)
lock_rows = [r for r in rows if "D_lock" in r]
dev_l = max(abs(r["D_lock"] - r["D"]) / max(abs(r["D"]), 1e-300) for r in lock_rows)
P("cases %d; kernel vs direct(Ft) worst rel dev %.1e; kernel vs lock integral worst rel dev %.1e (%d cases)" % (n, dev_d, dev_l, len(lock_rows)))
neg = [r for r in rows if r["D"] < 0]
P("cases with V(m_SM) < V(m'_fact): %d ; ghost-free among them: %d ; marginal among them: %d"
  % (len(neg), sum(1 for r in neg if r["status"] == "ghost-free"), sum(1 for r in neg if r["marginal"])))
# per-family consistency: every negative family term has a ghost on [0, 4 M_i]
bad_i = 0; nneg_i = 0
for r in rows:
    for Dii, pm in zip(r["Di"], r["pmin_i"]):
        if Dii < 0:
            nneg_i += 1
            if pm >= -A.GHOST_TOL * abs(r["pi0"] if r["pi0"] else 1.0):
                bad_i += 1
P("negative one-family terms D_i: %d ; of these with pi_f >= 0 on [0, 4 M_i] (would contradict thm:lock): %d" % (nneg_i, bad_i))
P("")
P("%-34s %-6s %7s %13s %11s %11s %11s %11s %8s %s" % ("cutoff", "F", "M_1", "D_fact", "D_1", "D_2", "D_3", "min pi[0,4M1]", "q_min", "ghost<2m_R,max"))
for r in neg:
    P("%-34s %-6s %7.0e %+13.4e %+11.3e %+11.3e %+11.3e %+11.3e %8.3f %s%s" % (r["cut"][:34], r["F"][:6], r["M1"], r["D"],
      r["Di"][0], r["Di"][1], r["Di"][2], r["pmin"], r["qmin"], "YES" if r["status"] == "ghost" else "NO",
      " (marginal)" if r["marginal"] else ""))
by_kind = {}
for r in rows:
    k = by_kind.setdefault(r["kind"], dict(n=0, neg=0, neg_ng=0, gf=0))
    k["n"] += 1; k["neg"] += r["D"] < 0; k["neg_ng"] += (r["D"] < 0 and r["status"] == "ghost-free"); k["gf"] += r["status"] == "ghost-free"
P("")
P("by cutoff class: %s" % "; ".join("%s: %d cases, %d ghost-free, %d with D<0, %d D<0 & ghost-free" % (k, v["n"], v["gf"], v["neg"], v["neg_ng"]) for k, v in by_kind.items()))
degen = [r for r in rows if r["degenerate"]]
P("degenerate cases (pi_f = 0 identically on [0,4M_1], f = 0 on [0,M_1]): %d, D_fact values %s" % (len(degen), sorted(set("%.1e" % r["D"] for r in degen))))

# ------------------------------------------------------------------------------------------------ report (b)
P("")
P("=" * 120)
P("A3(b)  weak form at fixed total norm, ghost-free cutoffs (pi_f >= 0 on [0,4M_1]): which m' lose to m_SM?")
P("=" * 120)
gf = [r for r in rows if r["status"] == "ghost-free"]
P("ghost-free cases: %d (of which positive cutoffs %d, sign-changing %d)" % (len(gf), sum(r["positive"] for r in gf), sum(not r["positive"] for r in gf)))
P("%-34s %7s %7s %10s %10s %10s %10s %10s %10s %10s" % ("m' category", "tested", "tail-dom", "same-norms", "m_SM pref", "pref&tail", "pref&same", "pref&pos.f", "pref&m'>SM", "pref&m'<SM"))
for cat, s in bat_stats.items():
    P("%-34s %7d %7d %10d %10d %10d %10d %10d %10d %10d" % (cat, s["n"], s["tail"], s["same"], s["pref"], s["pref_tail"], s["pref_same"], s["pref_pos_cut"], s["pref_maj"], s["pref_majd"]))
P("(m'>SM: m' majorises m_SM, i.e. more concentrated; m'<SM: m' is majorised by m_SM, i.e. more spread)")
tot_pref = sum(s["pref"] for s in bat_stats.values())
tot_pref_tail = sum(s["pref_tail"] for s in bat_stats.values())
tot_pref_same = sum(s["pref_same"] for s in bat_stats.values())
P("TOTAL m_SM-preferred pairs %d ; of these tail-dominated %d ; with the same per-family norms %d" % (tot_pref, tot_pref_tail, tot_pref_same))
# sign-changing ghost-free cutoffs preferring m_SM over a m' that is majorised by m_SM (more spread), S4-type
s4type = [e for e in bat_examples if e["majd"] and not e["maj"]]
P("m_SM-preferred pairs, m' neither majorising nor majorised by m_SM: %d" % sum(s["pref"] - s["pref_maj"] - s["pref_majd"] for s in bat_stats.values()))
P("m_SM-preferred pairs where m' is majorised by m_SM (more spread than m_SM, so no positive cutoff can do it): %d" % len(s4type))
for e in s4type[:40]:
    P("   %-34s %-6s M1=%.0e %-30s V(m_SM)-V(m')=%+.3e block norms of m' %s tail-dom %s" % (e["cut"][:34], e["F"][:6], e["M1"], e["cat"], e["d"],
      np.round(e["block_norms"], 6).tolist(), e["tail"]))
res = dict(rows=rows, bat_stats=bat_stats, bat_examples=bat_examples[:600], s4type=s4type, dev_direct=dev_d, dev_lock=dev_l,
           n_neg=len(neg), n_neg_ghostfree=sum(1 for r in neg if r["status"] == "ghost-free"), by_kind=by_kind,
           tot_pref=tot_pref, tot_pref_tail=tot_pref_tail, tot_pref_same=tot_pref_same, n_s4type=len(s4type))
json.dump(res, open(HERE / "a3ab.json", "w"), default=float, indent=0)
P("")
P("runtime %.1f s" % (time.time() - t0))
(HERE / "a3ab_output.txt").write_text("\n".join(out_lines) + "\n", encoding="utf-8")
