# c_sensitivity.py - how the best combinations move under three counting conventions (Agent C, 14 Nov 2026).
# Imports c_search (which re-runs and rewrites c_search_output.txt identically), then re-scores BASE pairs and triples
# with: (A) no (v-a)/B3 swap; (B) the mass-independent reading counted as native (not declared); (C) the cone counted
# as the ledger's open arena (not declared); and (B+C) together. Writes c_sensitivity_output.txt.
import os, sys, itertools, collections, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
with contextlib.redirect_stdout(io.StringIO()):
    import c_search as S
import c_model as CM
out = []
def run(label):
    best = []
    for n in (1, 2, 3):
        for combo in itertools.combinations(S.CAND, n):
            if S.combo_conflicts(list(combo), "BASE"): continue
            sc = S.score(list(combo), "BASE")
            if not sc["removed"]: continue
            best.append((sc["delta"], -len(sc["removed"]), n, sc))
    best.sort(key=lambda t: t[:3])
    dist = collections.Counter(t[0] for t in best)
    out.append("== %s: min delta %d; combinations at delta <= 0: %d; distribution (<=2): %s" % (
        label, best[0][0], sum(v for k, v in dist.items() if k <= 0), {k: v for k, v in sorted(dist.items()) if k <= 2}))
    seen = set()
    for t in best:
        key = tuple(sorted(t[3]["removed"])) + tuple(sorted(t[3]["items"]))
        if key in seen: continue
        seen.add(key)
        if t[0] > 0 and len(seen) > 12: break
        out.append("   " + S.fmt(t[3]))
        if len(seen) >= 16: break
base_va = set(CM.VA_RELOC); base_bl = set(CM.BASELINE)
run("as in C_COMBINATIONS (swap on; reading and cone declared)")
CM.VA_RELOC.clear(); run("(A) no swap: B3 counted beside (v-a)"); CM.VA_RELOC.update(base_va)
CM.BASELINE.add("reading-mass-independent"); run("(B) mass-independent reading native"); CM.BASELINE.discard("reading-mass-independent")
CM.BASELINE.add("arena-cone"); run("(C) cone = the ledger's open arena"); CM.BASELINE.discard("arena-cone")
CM.BASELINE.update({"reading-mass-independent", "arena-cone"}); run("(B+C) both"); CM.BASELINE.clear(); CM.BASELINE.update(base_bl)
open(os.path.join(HERE, "c_sensitivity_output.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
print("\n".join(out))
