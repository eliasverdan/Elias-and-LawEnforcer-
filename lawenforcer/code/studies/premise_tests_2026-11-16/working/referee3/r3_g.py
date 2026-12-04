"""Referee 3: coverage of the stage-A enumeration, from the fresh replicate r3_c_fresh.jsonl."""
import r3_common as C
import numpy as np, json, collections, math
P, R, A, T = C.P, C.R, C.A, C.T
pol = json.load(open(C.HERE / 'r3_b_polished.json'))
SA = C.jl('pta3_stageA.jsonl')
fresh = [json.loads(l) for l in open(C.HERE / 'r3_c_fresh.jsonl')]
xk = np.asarray(pol['xk']); vk = C.canon(xk, 1)
for sig in (0, 1):
    stored = [C.canon(x, sig) for x in pol[f'pol{sig}']]
    scl = C.cluster(stored, 1e-2)
    kept_all = [C.canon(q['x'], sig) for q in SA if q['sig'] == sig and not q.get('summary')]
    fr = [q for q in fresh if q['sig'] == sig]
    print(f'== signature {sig}: fresh starts {len(fr)}')
    for inf in (True, False):
        qs = [q for q in fr if q['informed'] == inf]
        ok = [q for q in qs if q['adm'] and q['chi2c'] <= 9]; ex = [q for q in ok if q['chi2c'] <= 1e-3]
        print(f'   {"informed" if inf else "log-uniform"}: {len(qs)} starts; admissible chi2c<=9: {len(ok)}; exact (<=1e-3): {len(ex)}')
    ex = [q for q in fr if q['adm'] and q['chi2c'] <= 1e-6]
    V = [C.canon(q['x'], sig) for q in ex]
    d = np.array([min(np.abs(v - s).max() for s in stored) for v in V])
    for tol in (0.01, 0.03):
        print(f'   fresh exact end points (chi2c <= 1e-6): {len(ex)}; already in the stored exact set (mod symmetry, tol {tol}): {(d < tol).sum()} = {(d < tol).mean():.2f}')
    fcl = C.cluster(V, 1e-2)
    new = [rep for rep, mem in fcl if d[rep] >= 0.03]
    print(f'   fresh distinct solutions (mod symmetry, tol 0.01): {len(fcl)}; of these NOT in the stored set (tol 0.03): {len(new)}; stored distinct: {len(scl)}')
    print(f'   distances of the new ones to the nearest stored: {np.round(sorted(d[new]), 3).tolist()}')
    # which stored clusters were re-found, by stored multiplicity
    mult = {rep: len(mem) for rep, mem in scl}
    refound = collections.Counter()
    for rep, mem in scl:
        hit = any(np.abs(v - stored[rep]).max() < 0.03 for v in V)
        refound[(min(mult[rep], 4), hit)] += 1
    print('   stored clusters by kept multiplicity (1,2,3,4+) x re-found by the fresh 2000:', sorted(refound.items()))
    # informed share among fresh exact
    print(f'   fresh exact: informed {sum(q["informed"] for q in ex)}, log-uniform {sum(not q["informed"] for q in ex)}')
    if sig == 1:
        dk = np.array([np.abs(v - vk).max() for v in V])
        print(f'   fresh end points on the known charged solution (dist < 0.01): {(dk < 0.01).sum()} (informed {sum(1 for q, x in zip(ex, dk) if x < 0.01 and q["informed"])}); on its 0.021 twin: {((dk > 0.01) & (dk < 0.03)).sum()}; of 2000 starts')
        # in the frozen run: kept members by position; cannot tell start type
    # Good-Turing / Chao on the stored kept list (lower bounds: raw repeats were removed by the rounding key)
    n1 = sum(1 for _, m in scl if len(m) == 1); n2 = sum(1 for _, m in scl if len(m) == 2); N = sum(len(m) for _, m in scl)
    print(f'   stored: S_obs {len(scl)}, singletons {n1}, doubletons {n2}, N {N}: Chao1 {len(scl) + n1 * n1 / (2 * max(n2, 1)):.0f}; Good-Turing unseen start-mass {n1 / N:.2f}')
sf3 = lambda x: math.erfc(math.sqrt(x / 2)) + math.sqrt(2 * x / math.pi) * math.exp(-x / 2)
print('p(chi2, 3 dof):', {c: round(sf3(c), 3) for c in (5.928, 6.417, 6.668, 7.381, 7.17, 7.78)})
print('\n== where the stored exact solutions sit relative to the start box (G\' in [1e-5, 0.1], |t| in [0.1, 100], |s| in [0.05, 20])')
for sig in (0, 1):
    X = np.array(pol[f'pol{sig}'])
    g = np.abs(T.F0 * np.sinh(X[:, C.IG])); tu = np.abs(T.S0 * np.sinh(X[:, C.ITU])); te = np.abs(T.S0 * np.sinh(X[:, C.ITE])); s = np.abs(T.S0 * np.sinh(X[:, C.IS]))
    print(f'   sig {sig}: n {len(X)}; max|G\'| > 0.1: {(g.max(1) > 0.1).sum()}; min|G\'| < 1e-5: {(g.min(1) < 1e-5).sum()}; |t_u| outside: {((tu < 0.1) | (tu > 100)).sum()}; |t_e| outside: {((te < 0.1) | (te > 100)).sum()}; |s| outside: {((s < 0.05) | (s > 20)).sum()}')
    print(f'      quantiles max|G\'| {np.round(np.quantile(g.max(1), [0, .25, .5, .75, 1]), 4)}; |t_e| {np.round(np.quantile(te, [0, .25, .5, .75, 1]), 2)}; |t_u| {np.round(np.quantile(tu, [0, .25, .5, .75, 1]), 3)}')
