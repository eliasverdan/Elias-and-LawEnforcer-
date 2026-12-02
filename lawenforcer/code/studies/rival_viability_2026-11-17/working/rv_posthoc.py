"""Test RV, POST-HOC (not in the frozen protocol; written after run 1 was read).

(1) The weight bound of the hand proof: at null k, Pi(k) raises the boost weight by 2, so
    rank Pi(k) <= sum_a min(dim T_a, dim T_{a+2}). Computed for every rank-10 module and compared with run 1.
(2) The reducible loophole: for solutions of generic rank 4 whose rank drops at null k, take the LIMIT plane
    lim_{k' -> k} im Pi(k') as the gauge plane and ask whether some compatible B makes it null with a positive
    quotient. This drops (F4).
Run: py -3.11 rv_posthoc.py > rv_posthoc_output.txt
"""
import pathlib, sys, io, contextlib
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
src = (HERE / 'rv_check.py').read_text(encoding='utf-8')
cut = src.index("# ------------------------------------------------------------------------------------------------ controls")
g = {'__file__': str(HERE / 'rv_check.py')}
exec(compile(src[:cut], 'rv_defs', 'exec'), g)
for n in ['IRREPS', 'dsum', 'inv_forms', 'signature', 'null_abs', 'orth', 'k0', 'solve', 'make_Pi', 'ranks', 'b_space',
          'random_k', 'random_null_k', 'rng', 'ETA']:
    globals()[n] = g[n]

DIMS = {n: IRREPS[n][0].shape[0] for n in IRREPS}
parts = ['W', 'Y', 'S3', 'L2', 'V', 'M', '1']
modules = []
def rec(rem, start, cur):
    if rem == 0:
        modules.append(tuple(cur)); return
    for i in range(start, len(parts)):
        if DIMS[parts[i]] <= rem:
            rec(rem - DIMS[parts[i]], i, cur + [parts[i]])
rec(10, 0, [])
modules = [m for m in modules if set(m) != {'1'}]

print("=== (1) Weight bound: rank Pi(k) at null k <= sum_a min(dim T_a, dim T_{a+2})")
run1_max = {'W': None, 'Y+1': 4, 'L2+V': 3, 'L2+1+1+1+1': 2, 'V+V+1+1': 2, 'V+1+1+1+1+1+1': 1, 'M+M+1+1': 0}
for mod in modules:
    G, _ = dsum(mod)
    w = np.round(np.linalg.eigvals(G[5]).real * 2) / 2          # boost weights (H = X3, H k0 = k0)
    vals = sorted(set(w))
    mult = {a: int((w == a).sum()) for a in vals}
    bound = sum(min(mult[a], mult.get(a + 2, 0)) for a in vals)
    name = '+'.join(mod)
    print(f"  {name:16s} weights {mult}  bound {bound}"
          + (f"   run 1 largest null rank: {run1_max[name]}" if name in run1_max else ""))

print("\n=== (2) Reducible loophole: limit planes of the rank-dropping solutions")
def limit_plane(Pi, kn):
    planes = []
    for _ in range(3):
        t = rng.normal(size=4)
        for eps in (1e-4,):
            M = Pi(kn + eps * t)
            U, s, Vt = np.linalg.svd(M)
            r = int((s > 1e-7 * s[0]).sum())
            planes.append(U[:, :r])
    r0 = planes[0].shape[1]
    stable = all(p.shape[1] == r0 for p in planes) and all(
        np.linalg.matrix_rank(np.hstack([planes[0], p]), tol=1e-3) == r0 for p in planes[1:])
    return planes[0], stable

def f5_limit(G, Pi, Bs, tries=300):
    if not Bs:
        return None, 'no compatible invariant form'
    cands = list(Bs) + [sum(c * b for c, b in zip(rng.normal(size=len(Bs)), Bs)) for _ in range(tries)]
    seen = set()
    for B in cands:
        for sgn in (1, -1):
            Bc = sgn * B
            if signature(Bc)[2]:
                seen.add('degenerate B'); continue
            # scale-invariant test (run 1 passed nearly degenerate forms on an absolute tolerance): normalise B so
            # that its smallest |eigenvalue| is 1; a form whose smallest eigenvalue is < 1e-6 of its largest is degenerate
            ev = np.abs(np.linalg.eigvalsh((Bc + Bc.T) / 2))
            if ev.min() < 1e-6 * ev.max():
                seen.add('degenerate B'); continue
            Bc = Bc / ev.min()
            good = True
            for kn in [k0, random_null_k()]:
                P, stable = limit_plane(Pi, kn)
                if not stable:
                    seen.add('limit depends on direction'); good = False; break
                if P.shape[1] != 4:
                    seen.add(f'limit dim {P.shape[1]}'); good = False; break
                if np.abs(P.T @ Bc @ P).max() > 1e-3:
                    seen.add('limit plane not null'); good = False; break
                Pperp = null_abs(P.T @ Bc, tol=1e-6); C = null_abs(P.T @ Pperp, tol=1e-6); comp = Pperp @ C
                if comp.shape[1] != 2 or signature(comp.T @ Bc @ comp, tol=1e-5)[:2] != (2, 0):
                    seen.add('quotient not positive'); good = False; break
            if good:
                return Bc, 'OK'
    return None, '; '.join(sorted(seen))

for name in ['L2+V', 'L2+1+1+1+1', 'V+V+1+1', 'V+1+1+1+1+1+1', 'M+M+1+1']:
    mod = tuple(name.split('+'))
    G, _ = dsum(mod)
    with contextlib.redirect_stdout(io.StringIO()):
        basis, sols = solve(G, 4, 150, name)
    out = {}
    for x in sols[:60]:
        Pi = make_Pi(basis, x)
        rg, rn = ranks(Pi)
        B, why = f5_limit(G, Pi, b_space(G, Pi), tries=120)
        key = (rn, 'PASSES with limit plane' if B is not None else why)
        out[key] = out.get(key, 0) + 1
    print(f"  {name}: {len(sols)} solutions found, 60 examined")
    for key, n in sorted(out.items(), key=lambda kv: -kv[1]):
        print(f"      null rank {key[0]}: {n} x  {key[1]}")
