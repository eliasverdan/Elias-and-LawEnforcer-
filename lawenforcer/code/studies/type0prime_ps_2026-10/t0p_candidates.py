"""Stage 2 for the type 0' Pati-Salam kill test (NOTE.md in this folder; 12 Oct 2026): exact re-verification and
characterisation of the candidates found by t0p_search.py (reported only; it does not change the verdict).

For each selected candidate:
  V1  exact: tadpoles, families (I_ab' = 3, I_ac' = -3), no U(4) symmetric fermions, doublet parity, and
      BKL eq. (28) for every stack (visible and hidden): tadpoles should guarantee it.
  V2  chiral fermion spectrum with Pati-Salam labels, U(1) charges, c = (-1)^{Q_a}, h = exp(i pi (-Q_a+Q_b+Q_c+sum Q_d)/2),
      and the K2 / K2' status of each state class; SM-vector-likeness of the exotics.
  V3  bosonic intersections: for every same-type pair, intersecting (I_xy != 0) or parallel (separable); the a-c
      ((4bar,1,2), h = -1) and b-c (bidoublet) sectors.
  V4  the most stable point: maximise min E0 over all constrained pairs with u inside the closed windows
      (log-u coordinate search started from the grid point), margins to the windows, E0 of the Higgs sectors there,
      and the smallest E0(a,c) reachable while every other constrained sector stays >= 0.
  V6  gauge couplings at the string scale: g_x^-2 is proportional to Vol(Pi_x) = prod_I R2 sqrt(n^2 u_I^2 + mbar^2),
      so g_4^2/g_L^2 = Vol_b/Vol_a depends only on u. Reported at u*, and the range of Vol_a/Vol_b over points where
      every constrained sector has E0 >= 0 (is g_4 = g_L = g_R at the string scale attainable?).
  V5  U(1) anomalies: mixed U(1)_x - SU(N_y)^2 coefficients (N_y >= 2) and U(1)_x - gravity^2; the anomaly-free
      combinations; whether Q_tot = sum Q_x (whose exp(i pi Q_tot/2) is (-1)^F) is anomaly-free.
Usage: python t0p_candidates.py --run 1 [--mode closed] [--max 12]
"""
import argparse
import itertools
import json
import math
import os
import sys
from fractions import Fraction as Fr

import numpy as np

import t0p_common as T

sys.stdout.reconfigure(newline="\n")
HERE = os.path.dirname(os.path.abspath(__file__))


def tup(c):
    return tuple(tuple(t) for t in c)


def stacks_of(cand):
    st = [(4, tup(cand["a"])), (2, tup(cand["b"])), (2, tup(cand["c"]))]
    for N, d in cand["hidden"]:
        st.append((int(N), tup(d)))
    return st


def label(i):
    return ["a", "b", "c"][i] if i < 3 else f"d{i - 2}"


def ps_name(i, conj):
    if i == 0:
        return "4b" if conj else "4"
    return None


def V1(st, b2s):
    out = []
    tot = T.total_tadpole(st)
    out.append(("tadpoles", tot == T.TARGET, str(tot)))
    a, b, c = st[0][1], st[1][1], st[2][1]
    out.append(("I_ab' = 3", T.I_xyp(a, b) == 3, T.I_xyp(a, b)))
    out.append(("I_ac' = -3", T.I_xyp(a, c) == -3, T.I_xyp(a, c)))
    out.append(("no U(4) Sym (I_aa' = I^R_aa')", T.I_xxp(a) == T.IR_xxp(a), (T.I_xxp(a), T.IR_xxp(a))))
    res = T.anomaly_residuals(st)
    out.append(("BKL eq. (28) all stacks", all(r == 0 for r in res), res))
    ok_cop = True
    for N, cyc in st:
        for (n, M), b2 in zip(cyc, b2s):
            if (M - b2 * n) % 2 or T.gcd(abs(n), abs((M - b2 * n) // 2)) != 1:
                ok_cop = False
    out.append(("valid wrapping (integer m, coprime)", ok_cop, ""))
    return out


def charges_of(kind, i, j, mult, K):
    """U(1) charge vector of a chiral fermion class (as left-handed, conjugated if mult < 0)."""
    q = [0] * K
    s = 1 if mult > 0 else -1
    if kind == "bif":
        q[i] += s
        q[j] += s
    else:  # A or AS of U(N_i): two fundamental indices
        q[i] += 2 * s
    return q


def V2(st):
    K = len(st)
    rows = []
    for kind, i, j, m in T.chiral_spectrum(st):
        q = charges_of(kind, i, j, m, K)
        c = (-1) ** (q[0] % 2)
        hexp = -q[0] + sum(q[1:])
        h = 1 if hexp % 4 == 0 else (-1 if hexp % 4 == 2 else None)
        rows.append(dict(kind=kind, i=i, j=j, mult=abs(m), conj=m < 0, q=q, c=c, h=h,
                         K2strict=(c == -1), K2prime=(c * (h if h is not None else 0) == -1)))
    return rows


def describe(row, st):
    i, j = row["i"], row["j"]
    Ni, Nj = st[i][0], st[j][0]
    bar = "b" if row["conj"] else ""
    if row["kind"] == "bif":
        return f"({Ni}{bar}_{label(i)}, {Nj}{bar}_{label(j)})"
    return f"{'A' if row['kind'] == 'A' else 'A+S'}_{label(i)}{bar}"


def V3(st, u):
    out = []
    for i in range(len(st)):
        for j in range(i + 1, len(st)):
            x, y = st[i][1], st[j][1]
            I = T.I_xy(x, y)
            par = T.parallel_tori(x, y)
            if I:
                e, th = T.E0_pair(x, y, u)
                out.append((label(i), label(j), I, par, round(e, 4)))
            else:
                out.append((label(i), label(j), 0, par, None))
    return out


def min_E0(st, u, skip=()):
    m = 9.0
    for i in range(len(st)):
        for j in range(i + 1, len(st)):
            if (i, j) in skip:
                continue
            x, y = st[i][1], st[j][1]
            if x == y or T.I_xy(x, y) == 0:
                continue
            e, _ = T.E0_pair(x, y, u)
            m = min(m, e)
    return m


def window_margin(u, b2s):
    out = []
    for uI, b2 in zip(u, b2s):
        if b2 == 0:
            out.append(math.log(uI / T.U_RECT_LO))
        else:
            out.append(max(math.log(T.U_TILT_LO / uI), math.log(uI / T.U_TILT_HI)))
    return out


def inside(u, b2s, closed=True):
    if not closed:
        return all(1 / 60 <= x <= 60 for x in u)
    return T.closed_window_ok(u, b2s) and all(1 / 60 <= x <= 60 for x in u)


def coordinate_max(f, u0, b2s, closed, iters=60):
    """Maximise f(u) by a shrinking coordinate search in log u, staying inside the windows."""
    u = list(u0)
    best = f(u)
    step = 0.3
    for _ in range(iters):
        improved = False
        for I in range(3):
            for s in (+1, -1):
                v = list(u)
                v[I] = u[I] * math.exp(s * step)
                if inside(v, b2s, closed):
                    fv = f(v)
                    if fv > best + 1e-12:
                        u, best, improved = v, fv, True
        if not improved:
            step *= 0.5
            if step < 1e-4:
                break
    return u, best


def V4(st, u0, b2s, closed):
    u_star, m_star = coordinate_max(lambda u: min_E0(st, u), u0, b2s, closed)
    # smallest E0(a,c) reachable with all other constrained sectors >= 0
    ac_ok = T.I_xy(st[0][1], st[2][1]) != 0
    res = dict(u_star=u_star, minE0_star=m_star, margins=window_margin(u_star, b2s) if closed else None)
    if ac_ok:
        def g(u):
            others = min_E0(st, u, skip={(0, 2)})
            eac, _ = T.E0_pair(st[0][1], st[2][1], u)
            return -eac if others >= 0 else -9.0
        u_ac, neg = coordinate_max(g, u_star, b2s, closed)
        res["E0_ac_min_reachable"] = -neg
        res["u_ac"] = u_ac
        res["E0_ac_at_star"] = T.E0_pair(st[0][1], st[2][1], u_star)[0]
    else:
        res["E0_ac_min_reachable"] = "a || c on tori %s: tunable by separation" % [p + 1 for p in
                                                                                   T.parallel_tori(st[0][1], st[2][1])]
    if T.I_xy(st[1][1], st[2][1]) != 0:
        res["E0_bc_at_star"] = T.E0_pair(st[1][1], st[2][1], u_star)[0]
    else:
        res["E0_bc_at_star"] = "b || c on tori %s: tunable by separation" % [p + 1 for p in
                                                                             T.parallel_tori(st[1][1], st[2][1])]
    return res


def V5(st, rows):
    """Mixed U(1)_x - SU(N_y)^2 (N_y >= 2) and U(1)_x - gravity^2 anomaly coefficients; anomaly-free combinations."""
    K = len(st)
    cols = []
    names = []
    # SU(N_y)^2: for each fermion class, contributes mult * q_x * (index of SU(N_y) rep) * (dimension of other factors)
    for y in range(K):
        if st[y][0] < 2:
            continue
        col = [Fr(0)] * K
        for r in rows:
            Ni, Nj = st[r["i"]][0], st[r["j"]][0]
            if r["kind"] == "bif":
                if y == r["i"]:
                    T2, other = Fr(1, 2), Nj
                elif y == r["j"]:
                    T2, other = Fr(1, 2), Ni
                else:
                    continue
                w = r["mult"] * T2 * other
            else:
                if y != r["i"]:
                    continue
                N = st[y][0]
                # A: T = (N-2)/2 ; A+S: (N-2)/2 + (N+2)/2 = N
                w = r["mult"] * (Fr(N - 2, 2) if r["kind"] == "A" else Fr(N))
            for x in range(K):
                col[x] += w * r["q"][x]
        cols.append(col)
        names.append(f"SU({st[y][0]})_{label(y)}^2")
    # gravity^2: sum over fermions of dim * q_x
    col = [Fr(0)] * K
    for r in rows:
        Ni, Nj = st[r["i"]][0], st[r["j"]][0]
        if r["kind"] == "bif":
            dim = Ni * Nj
        else:
            N = Ni
            dim = N * (N - 1) // 2 if r["kind"] == "A" else N * N
        for x in range(K):
            col[x] += r["mult"] * dim * r["q"][x]
    cols.append(col)
    names.append("grav^2")
    A = np.array([[float(v) for v in c] for c in cols])  # (n_anom, K)
    # null space of A (combinations sum_x c_x Q_x with zero anomalies)
    u_, s_, vt = np.linalg.svd(A)
    rank = int((s_ > 1e-9).sum())
    null = vt[rank:]
    qtot = np.ones(K)
    qtot_anom = A @ qtot
    return dict(anomaly_matrix=[[str(v) for v in c] for c in cols], names=names, rank=rank,
                n_free=K - rank, null_basis=[[round(float(v), 4) for v in row] for row in null],
                Qtot_anomalies=[round(float(v), 4) for v in qtot_anom])


def vol_ratio(a, b, u):
    r = 1.0
    for (na, Ma), (nb, Mb), uI in zip(a, b, u):
        r *= math.sqrt((na * uI) ** 2 + (Ma / 2) ** 2) / math.sqrt((nb * uI) ** 2 + (Mb / 2) ** 2)
    return r


def V6(st, u_star, b2s, closed):
    a, b = st[0][1], st[1][1]
    r_star = vol_ratio(a, b, u_star)
    lo, _ = coordinate_max(lambda u: -vol_ratio(a, b, u) if min_E0(st, u) >= 0 else -1e9, u_star, b2s, closed)
    hi, _ = coordinate_max(lambda u: vol_ratio(a, b, u) if min_E0(st, u) >= 0 else -1e9, u_star, b2s, closed)
    return dict(ratio_star=r_star, ratio_min=vol_ratio(a, b, lo), ratio_max=vol_ratio(a, b, hi))


def exotic_load(st, rows):
    """Post-hoc realism metric: number of chiral exotic fermion components charged under SU(4) x SU(2)_L x SU(2)_R
    (dimension x multiplicity), excluding the three families."""
    load = 0
    for r in rows:
        i, j = r["i"], r["j"]
        if r["kind"] == "bif" and {i, j} in ({0, 1}, {0, 2}):
            continue
        if r["kind"] == "bif":
            vis = [x for x in (i, j) if x < 3]
            if not vis:
                continue
            dim = 1
            for x in (i, j):
                dim *= st[x][0]
        else:
            if i >= 3:
                continue
            N = st[i][0]
            dim = N * (N - 1) // 2 if r["kind"] == "A" else N * N
        load += r["mult"] * dim
    return load


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", type=int, required=True)
    ap.add_argument("--mode", default="closed")
    ap.add_argument("--max", type=int, default=12)
    args = ap.parse_args()
    with open(os.path.join(HERE, f"t0p_search_run{args.run}.json"), encoding="utf-8") as f:
        outs = json.load(f)
    print(f"t0p_candidates.py -- run {args.run}, mode {args.mode}")
    for o in outs:
        b2s = tuple(o["b2s"])
        res = o["results"][args.mode]
        cands = []
        for tier in ("1", "2"):
            r = res.get(tier) or res.get(int(tier))
            if r and r.get("candidates"):
                cands += [(tier, c) for c in r["candidates"]]
        print("=" * 110)
        print(f"lattice class 2b = {b2s}: {len(cands)} candidates in run JSON ({args.mode})")
        if not cands:
            continue
        # post-hoc realism ranking: smallest visible exotic load first, then largest feasible region
        loads = [exotic_load(stacks_of(c), V2(stacks_of(c))) for _, c in cands]
        print(f"   post-hoc exotic load (visible-charged exotic fermion components): min {min(loads)}, "
              f"median {sorted(loads)[len(loads) // 2]}, max {max(loads)}")
        order = sorted(range(len(cands)), key=lambda k: (loads[k], -cands[k][1]["n_feasible"]))
        pick = order[:args.max]
        for k in pick[:args.max]:
            tier, cand = cands[k]
            st = stacks_of(cand)
            print("-" * 110)
            print(f"candidate #{k} (tier {tier}); exotic load {loads[k]}; grid feasible points {cand['n_feasible']}; "
                  f"grid u {cand['u_example']}")
            for N, cyc in st:
                print(f"   N = {N}: (n, mbar) = {[(n, M / 2) for n, M in cyc]}")
            for name, ok, info in V1(st, b2s):
                print(f"   V1 {name}: {'PASS' if ok else 'FAIL'} {info}")
            rows = V2(st)
            print("   V2 chiral fermions (left-handed): class, multiplicity, U(1) charges, c, h, K2 strict, K2'")
            for r in rows:
                print(f"      {describe(r, st):22s} x{r['mult']:<3d} q {r['q']}  c {r['c']:+d}  h {r['h']}  "
                      f"K2 {'ok' if r['K2strict'] else 'VIOLATED'}  K2' {'ok' if r['K2prime'] else 'VIOLATED'}")
            closed = args.mode == "closed"
            v4 = V4(st, cand["u_example"], b2s, closed)
            print(f"   V4 most stable point u* = {[round(x, 4) for x in v4['u_star']]}, min E0 = {v4['minE0_star']:.4f}, "
                  f"log-margins to closed windows {None if v4['margins'] is None else [round(x, 3) for x in v4['margins']]}")
            print(f"      E0(a,c) at u*: {v4.get('E0_ac_at_star')}; smallest reachable: {v4['E0_ac_min_reachable']}")
            print(f"      E0(b,c) at u*: {v4['E0_bc_at_star']}")
            print("   V3 same-type sectors at u*: (x, y, I_xy, parallel tori, E0)")
            for row in V3(st, v4["u_star"]):
                print(f"      {row}")
            v6 = V6(st, v4["u_star"], b2s, closed)
            print(f"   V6 Vol_a/Vol_b (= g_L^2/g_4^2 at the string scale): at u* {v6['ratio_star']:.4f}; "
                  f"range over the tachyon-free region found by local search [{v6['ratio_min']:.4f}, {v6['ratio_max']:.4f}] "
                  f"-> g_4 = g_L attainable: {v6['ratio_min'] <= 1 <= v6['ratio_max']}")
            v5 = V5(st, rows)
            print(f"   V5 anomalies: {v5['names']}; rank {v5['rank']} of {len(st)} U(1)s -> {v5['n_free']} anomaly-free; "
                  f"basis {v5['null_basis']}")
            print(f"      Q_tot = sum Q_x anomalies: {v5['Qtot_anomalies']} "
                  f"({'anomaly-free' if all(abs(v) < 1e-9 for v in v5['Qtot_anomalies']) else 'anomalous'})")


if __name__ == "__main__":
    main()
