"""Search for the type 0' Pati-Salam kill test (NOTE.md in this folder, sections 0-1; 12 Oct 2026).

Stage A   visible stacks (exact): a = U(4) with no symmetric fermions (I_aa' = I^R_aa'); b = U(2)_L with I_ab' = 3;
          c = U(2)_R with I_ac' = -3 and |n_c| = |n_b|, |mbar_c| = |mbar_b| on every torus (P3: Vol_b = Vol_c).
Stage A'  visible open-string tachyons on the u-grid (P4 restricted to a-b, a-c, b-c), primary grid inside the
          closed-string windows (P5) and variant grid V-noP5. A necessary condition for stage C on the same grid.
Stage B   hidden stacks (exact): remainder = sum_d N_d v_d with <= 2 general stacks (N_d <= 8) and <= 1 filler
          (mbar = 0 on all tori, N_f <= 32); up to HIDDEN_CAP solutions per triple, simplest first; P1b parity.
Stage C   full P4 on the grid with every same-type pair (visible, hidden, filler); P2 for the a-c sector.
Usage: python t0p_search.py --run 1
"""
import argparse
import itertools
import json
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

import t0p_common as T

sys.stdout.reconfigure(newline="\n")
HERE = os.path.dirname(os.path.abspath(__file__))

CLASSES = [(0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)]
G = 48
HIDDEN_CAP = 50
TIER2_SAMPLE = 1000
NMAX_HIDDEN = 8
NMAX_FILLER = 32
TOL = -1e-12
NOBB = False  # set by --noBB (post-hoc variant V-noBB)


def anti(cyc):
    """The anti-brane of a 3-cycle: orientation reversed on one torus."""
    (a, b, (n3, M3)) = cyc
    return T.canonical((a, b, (-n3, -M3)))


def ugrid(b2, closed):
    if not closed:
        return np.geomspace(1 / 60, 60.0, G)
    if b2 == 0:
        return np.geomspace(T.U_RECT_LO, 60.0, G)
    return np.concatenate([np.geomspace(1 / 60, T.U_TILT_LO, G // 2), np.geomspace(T.U_TILT_HI, 60.0, G // 2)])


class Grid:
    def __init__(self, b2s, closed):
        self.u = [ugrid(b2, closed) for b2 in b2s]
        self.cache = {}

    def ang(self, cyc):
        if cyc not in self.cache:
            out = np.empty((3, G))
            for I, (n, M) in enumerate(cyc):
                out[I] = np.arctan2(M / 2.0, n * self.u[I]) / math.pi
            self.cache[cyc] = out
        return self.cache[cyc]

    def E0(self, x, y):
        return T.E0_grid(self.ang(x), self.ang(y))


def stage_A(b2s):
    cyc = T.all_cycles(b2s)
    n, M = T.cycles_array(cyc)
    IR = np.prod(M, axis=1)
    Ixx = np.prod(n * M, axis=1)
    noSym = IR == Ixx
    key = [tuple((abs(t[0]), abs(t[1])) for t in c) for c in cyc]
    triples = []
    for ia in np.nonzero(noSym)[0]:
        v = T.Ixyp_vec(cyc[ia], n, M)
        B = np.nonzero(v == 3)[0]
        C = np.nonzero(v == -3)[0]
        if len(B) == 0 or len(C) == 0:
            continue
        cbykey = {}
        for ic in C:
            cbykey.setdefault(key[ic], []).append(int(ic))
        for ib in B:
            if NOBB and cyc[ib] == anti(cyc[ia]):
                continue
            for ic in cbykey.get(key[ib], []):
                if NOBB and (cyc[ic] == anti(cyc[ib]) or cyc[ic] == anti(cyc[ia])):
                    continue
                triples.append((int(ia), int(ib), ic))
    return cyc, triples, int(noSym.sum())


def visible_mask(grid, a, b, c):
    """P4 on the visible pairs; parallel pairs (I_xy = 0) are separable and unconstrained."""
    mask = np.ones((G, G, G), dtype=bool)
    eac = None
    for (x, y, tag) in [(a, b, "ab"), (a, c, "ac"), (b, c, "bc")]:
        if T.I_xy(x, y) != 0:
            e = grid.E0(x, y)
            mask &= e >= TOL
            if tag == "ac":
                eac = e
    return mask, eac


def doublet_parity_ok(a, b, c, hidden):
    """P1b: even numbers of SU(2)_L and SU(2)_R doublets (fermions)."""
    nL = 12 + 2 * abs(T.I_xyp(b, c))
    nR = 12 + 2 * abs(T.I_xyp(b, c))
    for N, d in hidden:
        nL += N * abs(T.I_xyp(b, d))
        nR += N * abs(T.I_xyp(c, d))
    return nL % 2 == 0 and nR % 2 == 0, nL, nR


def full_mask(grid, vmask, a, b, c, hidden):
    mask = vmask.copy()
    stacks = [a, b, c] + [d for _, d in hidden]
    for i in range(len(stacks)):
        for j in range(max(i + 1, 3), len(stacks)):
            x, y = stacks[i], stacks[j]
            if x == y:
                continue
            if T.I_xy(x, y) != 0:
                mask &= grid.E0(x, y) >= TOL
                if not mask.any():
                    return mask
    return mask


def torus_perms(b2s):
    return [p for p in itertools.permutations(range(3)) if all(b2s[p[i]] == b2s[i] for i in range(3))]


def permute(cyc, p):
    return T.canonical(tuple(cyc[p[i]] for i in range(3)))


def stage_Aprime(b2s, cyc, triples, closed, log):
    """Visible P4 on the grid; per-a caching of packed pair masks."""
    grid = Grid(b2s, closed)
    full = np.packbits(np.ones(G ** 3, dtype=bool))
    by_a = {}
    for t in triples:
        by_a.setdefault(t[0], []).append(t)
    surv = []
    t0 = time.time()
    for k, (ia, lst) in enumerate(by_a.items()):
        a = cyc[ia]
        mab, mac = {}, {}
        for _, ib, ic in lst:
            if ib not in mab:
                b = cyc[ib]
                mab[ib] = np.packbits((grid.E0(a, b) >= TOL).ravel()) if T.I_xy(a, b) else full
            if ic not in mac:
                c = cyc[ic]
                mac[ic] = np.packbits((grid.E0(a, c) >= TOL).ravel()) if T.I_xy(a, c) else full
        for _, ib, ic in lst:
            m = mab[ib] & mac[ic]
            if not m.any():
                continue
            b, c = cyc[ib], cyc[ic]
            if T.I_xy(b, c):
                m = m & np.packbits((grid.E0(b, c) >= TOL).ravel())
                if not m.any():
                    continue
            surv.append((ia, ib, ic))
        if (k + 1) % 200 == 0:
            log(f"    [{tuple(b2s)} {'closed' if closed else 'noP5'}] a {k + 1}/{len(by_a)}, survivors {len(surv)}, "
                f"{time.time() - t0:.0f} s")
    return surv, grid


def hidden_tier1(R, singles, fillers_by_val, cap):
    """Tier 1: no hidden stack, one general stack, one filler, or one general stack + one filler."""
    sols = []
    zero = (0,) * 8
    R = tuple(R)
    if R == zero:
        sols.append([])
    for s in singles.get(R, [])[:cap]:
        sols.append([s])
    if R[1:] == zero[1:] and R[0] in fillers_by_val:
        for f in fillers_by_val[R[0]][:3]:
            sols.append([f])
    for F, flist in fillers_by_val.items():
        if len(sols) >= cap:
            break
        R2 = (R[0] - F,) + R[1:]
        lst = singles.get(R2)
        if lst:
            for s in lst[:2]:
                for f in flist[:3]:
                    sols.append([s, f])
    return sols[:cap]


class SinglesIndex:
    """Vectorised membership for tadpole vectors: a 58-bit hash of five components, then exact verification."""

    def __init__(self, singles):
        self.keys = list(singles.keys())
        self.vals = [singles[k] for k in self.keys]
        self.K = np.array(self.keys, dtype=np.int64)
        self.H = self._hash(self.K)
        self.order = np.argsort(self.H, kind="stable")
        self.Hs = self.H[self.order]

    @staticmethod
    def _hash(A):
        # components 0,1,2,5,6 with offsets; ranges |c0|<=216 (9 b), |c1|<=1728 (12 b), |c2|<=432 (10 b), |c5|,|c6|<=864 (11 b)
        o = [512, 4096, 1024, 2048, 2048]
        b = [10, 13, 11, 12, 12]
        cols = [0, 1, 2, 5, 6]
        h = np.zeros(A.shape[0], dtype=np.int64)
        shift = 0
        ok = np.ones(A.shape[0], dtype=bool)
        for c, off, bits in zip(cols, o, b):
            v = A[:, c] + off
            ok &= (v >= 0) & (v < (1 << bits))
            h |= (np.clip(v, 0, (1 << bits) - 1).astype(np.int64) << shift)
            shift += bits
        h[~ok] = -1
        return h

    def pairs(self, R):
        """All (i, j) with K[i] + K[j] == R (i <= j by key order not enforced)."""
        D = np.asarray(R, dtype=np.int64)[None, :] - self.K
        hq = self._hash(D)
        pos = np.searchsorted(self.Hs, hq)
        pos = np.clip(pos, 0, len(self.Hs) - 1)
        hit = (self.Hs[pos] == hq) & (hq >= 0)
        out = []
        for i in np.nonzero(hit)[0]:
            # walk all equal hashes and verify exactly
            p0 = pos[i]
            while p0 < len(self.Hs) and self.Hs[p0] == hq[i]:
                j = self.order[p0]
                if np.array_equal(self.K[j], D[i]):
                    out.append((int(i), int(j)))
                p0 += 1
        return out


def hidden_tier2(R, sidx, fillers_by_val, cap):
    """Tier 2: two general stacks, with or without one filler (vectorised)."""
    sols = []
    R = tuple(R)
    for (i, j) in sidx.pairs(R):
        s1, s2 = sidx.vals[i][0], sidx.vals[j][0]
        if s1[1] <= s2[1]:
            sols.append([s1, s2])
            if len(sols) >= cap:
                return sols
    for F, flist in fillers_by_val.items():
        R0 = (R[0] - F,) + R[1:]
        for (i, j) in sidx.pairs(R0):
            s1, s2 = sidx.vals[i][0], sidx.vals[j][0]
            if s1[1] <= s2[1]:
                sols.append([s1, s2, flist[0]])
                if len(sols) >= cap:
                    return sols
    return sols


def evaluate(grid, a, b, c, sols, stats):
    """P1b, full P4 and P2 for each hidden option; return the first passing candidate (or None)."""
    vmask, eac = visible_mask(grid, a, b, c)
    for hidden in sols:
        if NOBB:
            allst = [a, b, c] + [d for _, d in hidden]
            if any(allst[j] == anti(allst[i]) for i in range(len(allst)) for j in range(len(allst)) if i != j):
                stats["excluded_BB"] = stats.get("excluded_BB", 0) + 1
                continue
        pok, nL, nR = doublet_parity_ok(a, b, c, hidden)
        if not pok:
            continue
        stats["parity_ok"] += 1
        mask = full_mask(grid, vmask, a, b, c, hidden)
        if not mask.any():
            continue
        stats["full_P4"] += 1
        par_ac = T.parallel_tori(a, c)
        if par_ac:
            p2, eac_min = True, None
        else:
            eac_min = float(eac[mask].min())
            p2 = eac_min <= 0.01
        if p2:
            stats["P2_ok"] += 1
            idx = np.argwhere(mask)
            return dict(a=a, b=b, c=c, hidden=hidden, n_feasible=int(mask.sum()), par_ac=par_ac,
                        eac_min=eac_min, u_example=[float(grid.u[I][idx[0][I]]) for I in range(3)], nL=nL, nR=nR)
    return None


def run_class(args):
    global NOBB
    b2s, run, NOBB = args
    logpath = os.path.join(HERE, f"t0p_search_run{run}_class{''.join(map(str, b2s))}.log")
    logf = open(logpath, "w", encoding="utf-8", newline="\n")

    def log(msg):
        logf.write(msg + "\n")
        logf.flush()

    t0 = time.time()
    out = dict(b2s=list(b2s))
    cyc, triples, n_a = stage_A(b2s)
    out["n_cycles"] = len(cyc)
    out["n_a_noSym"] = n_a
    out["n_triples_A"] = len(triples)
    perms = torus_perms(b2s)
    keep_a = set()
    for ia in {t[0] for t in triples}:
        a = cyc[ia]
        if all(a <= permute(a, p) for p in perms):
            keep_a.add(ia)
    triples = [t for t in triples if t[0] in keep_a]
    out["n_triples_A_symreduced"] = len(triples)
    out["torus_perms"] = len(perms)
    log(f"class {tuple(b2s)}: triples {out['n_triples_A']} -> symmetry-reduced {len(triples)}")
    survA, grids = {}, {}
    for closed in (True, False):
        survA[closed], grids[closed] = stage_Aprime(b2s, cyc, triples, closed, log)
    out["n_triples_Aprime_closed"] = len(survA[True])
    out["n_triples_Aprime_noP5"] = len(survA[False])
    log(f"stage A' survivors: closed {len(survA[True])}, noP5 {len(survA[False])} ({time.time() - t0:.0f} s)")
    tad = {cy: T.tadpole_vec(cy) for cy in cyc}
    singles = {}
    for cy in cyc:
        v = tad[cy]
        for N in range(1, NMAX_HIDDEN + 1):
            singles.setdefault(tuple(N * x for x in v), []).append((N, cy))
    fillers = [cy for cy in cyc if all(t[1] == 0 for t in cy)]
    fillers_by_val = {}
    for cy in fillers:
        for N in range(1, NMAX_FILLER + 1):
            fillers_by_val.setdefault(N * tad[cy][0], []).append((N, cy))
    out["n_fillers"] = len(fillers)
    sidx = SinglesIndex(singles)
    results = {}
    rng = np.random.default_rng(20261012)
    for closed in (True, False):
        mode = "closed" if closed else "noP5"
        grid = grids[closed]
        res = {}
        for tier in (1, 2):
            stats = dict(triples=0, with_hidden=0, hidden_solutions=0, parity_ok=0, full_P4=0, P2_ok=0)
            cands = []
            pool = survA[closed]
            if tier == 2:
                if res[1]["stats"]["P2_ok"] > 0:
                    res[2] = dict(stats=dict(skipped="tier 1 found candidates"), candidates=[])
                    continue
                if len(pool) > TIER2_SAMPLE:
                    pick = rng.choice(len(pool), size=TIER2_SAMPLE, replace=False)
                    pool = [pool[i] for i in sorted(pick)]
            stats["triples"] = len(pool)
            tb = time.time()
            for k, (ia, ib, ic) in enumerate(pool):
                a, b, c = cyc[ia], cyc[ib], cyc[ic]
                V = T.total_tadpole([(4, a), (2, b), (2, c)])
                R = tuple(t - v for t, v in zip(T.TARGET, V))
                if tier == 1:
                    sols = hidden_tier1(R, singles, fillers_by_val, HIDDEN_CAP)
                else:
                    sols = hidden_tier2(R, sidx, fillers_by_val, HIDDEN_CAP)
                if (k + 1) % 2000 == 0:
                    log(f"    [{tuple(b2s)} {mode} tier {tier}] {k + 1}/{len(pool)}, with hidden {stats['with_hidden']}, "
                        f"full P4 {stats['full_P4']}, P2 {stats['P2_ok']}, {time.time() - tb:.0f} s")
                if not sols:
                    continue
                stats["with_hidden"] += 1
                stats["hidden_solutions"] += len(sols)
                cand = evaluate(grid, a, b, c, sols, stats)
                if cand is not None:
                    cands.append(cand)
                    if len(cands) >= 500:
                        break
            res[tier] = dict(stats=stats, candidates=cands)
            log(f"stage B/C [{mode} tier {tier}]: {stats} ({time.time() - tb:.0f} s)")
        results[mode] = res
    out["results"] = results
    out["seconds"] = round(time.time() - t0, 1)
    logf.close()
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", type=int, required=True)
    ap.add_argument("--stageA-only", action="store_true")
    ap.add_argument("--noBB", action="store_true", help="post-hoc variant V-noBB: no anti-parallel same-type stacks")
    args = ap.parse_args()
    global NOBB
    NOBB = args.noBB
    print(f"variant V-noBB: {NOBB}")
    print(f"t0p_search.py -- run {args.run} -- {time.strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"python {sys.version.split()[0]}, numpy {np.__version__} ({np.__file__})")
    print(f"grid G = {G}, HIDDEN_CAP = {HIDDEN_CAP}, NMAX_HIDDEN = {NMAX_HIDDEN}, NMAX_FILLER = {NMAX_FILLER}")
    if args.stageA_only:
        for b2s in CLASSES:
            t0 = time.time()
            cyc, triples, n_a = stage_A(b2s)
            print(f"class 2b = {b2s}: cycles {len(cyc)}, a without Sym {n_a}, visible triples {len(triples)} "
                  f"({time.time() - t0:.1f} s)")
        return
    with Pool(len(CLASSES)) as pool:
        outs = pool.map(run_class, [(b2s, args.run, NOBB) for b2s in CLASSES])
    for o in outs:
        print("=" * 110)
        print(f"lattice class 2b = {tuple(o['b2s'])}: cycles {o['n_cycles']}, a without Sym {o['n_a_noSym']}, "
              f"fillers {o['n_fillers']}, {o['seconds']} s")
        print(f"  stage A  visible triples (P1 families + P3 mirror): {o['n_triples_A']} "
              f"(torus-permutation reduced: {o['n_triples_A_symreduced']}, group order {o['torus_perms']})")
        print(f"  stage A' visible P4 on grid: closed windows {o['n_triples_Aprime_closed']}, "
              f"V-noP5 {o['n_triples_Aprime_noP5']}")
        for mode in ("closed", "noP5"):
            for tier in (1, 2):
                r = o["results"][mode][tier]
                s_ = r["stats"]
                if "skipped" in s_:
                    print(f"  [{mode} tier {tier}] skipped: {s_['skipped']}")
                    continue
                print(f"  [{mode} tier {tier}] triples {s_['triples']} -> with hidden tadpole solution "
                      f"{s_['with_hidden']} (options {s_['hidden_solutions']}) -> P1b parity {s_['parity_ok']} -> "
                      f"full P4 {s_['full_P4']} -> P2 {s_['P2_ok']}")
                for cnd in r["candidates"][:3]:
                    print(f"     candidate: a {cnd['a']} b {cnd['b']} c {cnd['c']} hidden {cnd['hidden']} "
                          f"feasible grid points {cnd['n_feasible']} a||c on tori {cnd['par_ac']} "
                          f"E0(ac) min {cnd['eac_min']} u e.g. {[round(x, 3) for x in cnd['u_example']]}")
    path = os.path.join(HERE, f"t0p_search_run{args.run}.json")
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(outs, f, indent=1, default=str)
    print(f"written: {path}")


if __name__ == "__main__":
    main()
