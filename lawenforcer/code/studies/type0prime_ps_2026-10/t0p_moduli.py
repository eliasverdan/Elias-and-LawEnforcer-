"""Section 3 of the type 0' note (12 Oct 2026): disc-level moduli stabilisation (BKL eq. 37) for candidate #460,
the control M0 (BKL's own minimum) and the secondary scan S1 over the run-2 candidates (closed-window mode).

V(phi4, u) = T6 e^{-phi4} sum_x 2 N_x prod_I sqrt(n^2 u_I + mbar^2 / u_I),  u_I = U_2^I = R1/R2.
log V is convex in t = log u (each factor is log-convex), so a minimum, when it exists, is unique; it is found by a
damped Newton iteration on log V with analytic gradient and Hessian, cross-checked by a coarse grid.
At u_min: P4 (E0 >= 0 for every same-type pair intersecting on all three tori), P5 (closed windows), the a-c and
b-c sectors, Vol_a/Vol_b and the Hessian of log V. Labels (NOTE.md section 3.0): CLEAN / OPEN-ONLY / BREAKING /
TACHYONIC; a tachyonic set inside {a-c, b-c} counts as BREAKING (the sectors meant to condense).
Usage: python t0p_moduli.py
"""
import json
import math
import os
import sys

import numpy as np

import t0p_common as T

sys.stdout.reconfigure(newline="\n")
HERE = os.path.dirname(os.path.abspath(__file__))
RUN = int(os.environ.get("T0P_MODULI_RUN", "2"))

CAND_460 = [
    (4, ((1, -2), (1, 0), (3, -2))),
    (2, ((1, 0), (1, -2), (3, 4))),
    (2, ((1, 0), (1, 2), (3, 4))),
    (4, ((1, 2), (1, 0), (3, -2))),
    (4, ((1, 0), (1, 0), (-1, 0))),
]
B2_460 = (0, 0, 0)
BKL = [
    (3, ((2, 0), (1, -1), (4, 2))),
    (2, ((1, 1), (1, 3), (1, 1))),
    (2, ((1, -1), (1, 3), (1, 1))),
    (1, ((2, 0), (1, 7), (1, -1))),
    (1, ((2, 0), (1, -1), (1, -7))),
]
BKL_MIN = (0.086, 1.045, 0.486)


def terms(stacks, t):
    """Per stack: weight w = 2N, g'_I and g''_I of g = log sqrt(n^2 e^t + mbar^2 e^-t), and the value V_x."""
    out = []
    for N, cyc in stacks:
        logv = math.log(2 * N)
        g1 = np.zeros(3)
        g2 = np.zeros(3)
        for I, (n, M) in enumerate(cyc):
            A = n * n * math.exp(t[I])
            B = (M / 2.0) ** 2 * math.exp(-t[I])
            logv += 0.5 * math.log(A + B)
            g1[I] = (A - B) / (2 * (A + B))
            g2[I] = 2 * A * B / (A + B) ** 2
        out.append((logv, g1, g2))
    return out


def logV_grad_hess(stacks, t):
    tr = terms(stacks, t)
    lv = np.array([x[0] for x in tr])
    m = lv.max()
    w = np.exp(lv - m)
    V = w.sum()
    G = sum(wi * x[1] for wi, x in zip(w, tr))
    Hm = sum(wi * (np.outer(x[1], x[1]) + np.diag(x[2])) for wi, x in zip(w, tr))
    grad = G / V
    hess = Hm / V - np.outer(grad, grad)
    return m + math.log(V), grad, hess


def runaway_direction(stacks):
    """Exact test for a direction s != 0 in t = log u along which V does not grow.
    Along t = r s (r -> inf) a stack's factor on torus I grows like exp(r c |s_I| / 2) with
      c = +1 if n != 0 and mbar != 0;  c = sign(s_I) if mbar = 0;  c = -sign(s_I) if n = 0.
    V stays bounded along s iff every stack has sum_I c_xI |s_I| <= 0. Within each sign orthant this is a linear
    feasibility problem on the simplex a_I = |s_I| >= 0, sum a = 1; its polygon's vertices are among the simplex
    vertices, the constraint-edge intersections and the pairwise constraint intersections (exact Fractions).
    Returns (signs, a, max_growth) for a feasible direction, preferring max_growth < 0 (V -> 0), else None."""
    from fractions import Fraction as Fr
    from itertools import product
    best = None
    for sig in product((1, -1), repeat=3):
        rows = []
        for N, cyc in stacks:
            row = []
            for I, (n, M) in enumerate(cyc):
                if n != 0 and M != 0:
                    row.append(1)
                elif M == 0:
                    row.append(sig[I])
                else:
                    row.append(-sig[I])
            rows.append(tuple(row))
        rows = sorted(set(rows))
        E = [(Fr(1), Fr(0), Fr(0)), (Fr(0), Fr(1), Fr(0)), (Fr(0), Fr(0), Fr(1))]
        cands = list(E)
        for c in rows:
            for i in range(3):
                for j in range(i + 1, 3):
                    if c[i] != c[j]:
                        lam = Fr(c[j], c[j] - c[i])
                        if 0 <= lam <= 1:
                            a = [Fr(0)] * 3
                            a[i], a[j] = lam, 1 - lam
                            cands.append(tuple(a))
        for c1 in rows:
            for c2 in rows:
                if c1 >= c2:
                    continue
                Mx = [[Fr(c1[k]) for k in range(3)], [Fr(c2[k]) for k in range(3)], [Fr(1)] * 3]
                rhs = [Fr(0), Fr(0), Fr(1)]
                det = (Mx[0][0] * (Mx[1][1] * Mx[2][2] - Mx[1][2] * Mx[2][1])
                       - Mx[0][1] * (Mx[1][0] * Mx[2][2] - Mx[1][2] * Mx[2][0])
                       + Mx[0][2] * (Mx[1][0] * Mx[2][1] - Mx[1][1] * Mx[2][0]))
                if det == 0:
                    continue
                sol = []
                for col in range(3):
                    Mc = [row[:] for row in Mx]
                    for r in range(3):
                        Mc[r][col] = rhs[r]
                    dc = (Mc[0][0] * (Mc[1][1] * Mc[2][2] - Mc[1][2] * Mc[2][1])
                          - Mc[0][1] * (Mc[1][0] * Mc[2][2] - Mc[1][2] * Mc[2][0])
                          + Mc[0][2] * (Mc[1][0] * Mc[2][1] - Mc[1][1] * Mc[2][0]))
                    sol.append(dc / det)
                if all(x >= 0 for x in sol):
                    cands.append(tuple(sol))
        for a in cands:
            growth = max(sum(c[k] * a[k] for k in range(3)) for c in rows)
            if growth <= 0:
                if best is None or growth < best[2]:
                    best = (sig, a, growth)
    return best


def has_minimum(stacks):
    for I in range(3):
        if not any(cyc[I][0] != 0 for _, cyc in stacks):
            return False
        if not any(cyc[I][1] != 0 for _, cyc in stacks):
            return False
    return True


def minimise(stacks, t0=None):
    t = np.zeros(3) if t0 is None else np.array(t0, float)
    f, g, H = logV_grad_hess(stacks, t)
    for it in range(200):
        try:
            step = -np.linalg.solve(H + 1e-12 * np.eye(3), g)
        except np.linalg.LinAlgError:
            step = -g
        lam = 1.0
        while lam > 1e-8:
            tn = t + lam * step
            fn, gn, Hn = logV_grad_hess(stacks, tn)
            if fn <= f + 1e-4 * lam * g @ step:
                break
            lam *= 0.5
        t, f, g, H = tn, fn, gn, Hn
        if np.linalg.norm(g) < 1e-12:
            break
    return t, f, g, H, it


def grid_check(stacks, n=41):
    ts = np.linspace(math.log(1 / 100), math.log(100), n)
    best = (1e300, None)
    for a in ts:
        for b in ts:
            for c in ts:
                f = logV_grad_hess(stacks, np.array([a, b, c]))[0]
                if f < best[0]:
                    best = (f, (a, b, c))
    return np.exp(best[1])


def analyse(stacks, b2s, name, verbose=True):
    rd = runaway_direction(stacks)
    if rd is not None:
        sig, a, growth = rd
        direction = [float(si * ai) for si, ai in zip(sig, a)]
        kind = "V -> 0" if growth < 0 else "V -> constant (infimum at infinity)"
        if verbose:
            print(f"  {name}: RUNAWAY along t = log u direction {[round(x, 4) for x in direction]} "
                  f"(max growth {float(growth):+.4f}: {kind}); no disc-level minimum")
        return dict(label="RUNAWAY", direction=direction, growth=float(growth), kind=kind)
    t, f, g, H, it = minimise(stacks)
    u = np.exp(t)
    eig = np.linalg.eigvalsh(H)
    pairs = []
    for i in range(len(stacks)):
        for j in range(i + 1, len(stacks)):
            x, y = stacks[i][1], stacks[j][1]
            if x == y:
                continue
            if T.I_xy(x, y) != 0:
                e, th = T.E0_pair(x, y, list(u))
                pairs.append((i, j, e))
    tach = [(i, j) for i, j, e in pairs if e < -1e-9]
    p5 = T.closed_window_ok(list(u), b2s)
    if not tach:
        label = "CLEAN" if p5 else "OPEN-ONLY"
    elif set(tach) <= {(0, 2), (1, 2)}:
        label = "BREAKING"
    else:
        label = "TACHYONIC"
    a, b = stacks[0][1], stacks[1][1]
    volr = 1.0
    for (na, Ma), (nb, Mb), uI in zip(a, b, u):
        volr *= math.sqrt(na * na * uI + (Ma / 2) ** 2 / uI) / math.sqrt(nb * nb * uI + (Mb / 2) ** 2 / uI)
    res = dict(label=label, u=[float(x) for x in u], newton_iters=it, grad_norm=float(np.linalg.norm(g)),
               hess_eigs=[float(x) for x in eig], p5=p5, tach=tach,
               pairs=[(i, j, float(e)) for i, j, e in pairs], vol_a_over_b=volr)
    if verbose:
        print(f"  {name}: u_min = {[round(x, 4) for x in u]}  (Newton {it} its, |grad| {np.linalg.norm(g):.1e}); "
              f"Hessian eigenvalues of log V {[round(x, 4) for x in eig]}")
        print(f"     P5 closed windows at u_min: {p5}")
        for i, j, e in pairs:
            tag = {(0, 2): " <- a-c ((4b,1,2), h = -1)", (1, 2): " <- b-c (bidoublet)"}.get((i, j), "")
            print(f"     E0({i},{j}) = {e:+.4f}{tag}")
        par = {(i, j): T.parallel_tori(stacks[i][1], stacks[j][1]) for i in range(len(stacks))
               for j in range(i + 1, len(stacks)) if T.I_xy(stacks[i][1], stacks[j][1]) == 0}
        print(f"     parallel (separable) pairs and their parallel tori: "
              f"{ {k: [p + 1 for p in v] for k, v in par.items()} }")
        print(f"     Vol_a/Vol_b = g_L^2/g_4^2 at the string scale: {volr:.4f}")
        print(f"     label: STABILISED-{label}")
    return res


def main():
    print("t0p_moduli.py -- type 0' note section 3 (12 Oct 2026)")
    print("M0  control: BKL's model, their eq. (40) minimum (0.086, 1.045, 0.486)")
    rb = analyse(BKL, (1, 1, 1), "BKL")
    ok = all(abs(a - b) <= 0.005 for a, b in zip(rb["u"], BKL_MIN))
    ug = grid_check(BKL)
    print(f"     grid cross-check u = {[round(x, 3) for x in ug]}; M0 {'PASS' if ok else 'FAIL'}")
    print("=" * 100)
    print("#460  (class (0,0,0); stacks a, b, c, d1 = 4 x mirror U(4)', d2 = 4 fillers)")
    r = analyse(CAND_460, B2_460, "#460")
    ug = grid_check(CAND_460)
    print(f"     grid cross-check u = {[round(x, 3) for x in ug]}")
    print("=" * 100)
    print("S1  all run-2 candidates (closed-window mode)")
    with open(os.path.join(HERE, "t0p_search_run2.json"), encoding="utf-8") as f:
        outs = json.load(f)
    summary = {}
    examples = []
    for o in outs:
        b2s = tuple(o["b2s"])
        res = o["results"]["closed"]
        cands = []
        for tier in ("1", "2"):
            rr = res.get(tier)
            if rr and rr.get("candidates"):
                cands += rr["candidates"]
        counts = {}
        for cnd in cands:
            st = [(4, tuple(map(tuple, cnd["a"]))), (2, tuple(map(tuple, cnd["b"]))), (2, tuple(map(tuple, cnd["c"])))]
            st += [(int(N), tuple(map(tuple, d))) for N, d in cnd["hidden"]]
            rr = analyse(st, b2s, "", verbose=False)
            lab = rr["label"]
            if lab == "BREAKING":
                lab += "+P5" if rr["p5"] else "-noP5"
            counts[lab] = counts.get(lab, 0) + 1
            if lab in ("CLEAN", "BREAKING+P5") and len(examples) < 6:
                examples.append((b2s, st, rr))
        summary[str(b2s)] = counts
        print(f"  class {b2s}: {len(cands)} candidates -> {counts}")
    print("  examples (CLEAN or BREAKING with P5):")
    for b2s, st, rr in examples:
        print(f"    class {b2s}: stacks {[(N, [(n, M / 2) for n, M in c]) for N, c in st]}")
        print(f"      u_min {[round(x, 4) for x in rr['u']]} label {rr['label']} P5 {rr['p5']} tachyonic {rr['tach']} "
              f"min E0 {min([e for _, _, e in rr['pairs']], default=None)} Vol_a/Vol_b {rr['vol_a_over_b']:.3f}")
    with open(os.path.join(HERE, f"t0p_moduli_run{RUN}.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(dict(M0=rb, c460=r, S1=summary), f, indent=1, default=str)
    print("(run 2 adds the exact runaway test; run 1 lacked it)")
    print(f"written: t0p_moduli_run{RUN}.json")


if __name__ == "__main__":
    main()
