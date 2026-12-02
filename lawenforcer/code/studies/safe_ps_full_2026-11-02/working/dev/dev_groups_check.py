# development check of spsf_groups (structure building only; no test-set computation)
import numpy as np, time
import spsf_groups as G
t0 = time.time()
# generator sanity
for name in ('4', '4b', '10', '10b', '15'):
    g = G.rep4(name)
    cas = sum(t @ t for t in g)
    print(name, 'dim', g[0].shape[0], 'casimir', np.round(cas[0, 0].real, 6), 'prop. identity', np.allclose(cas, cas[0, 0] * np.eye(g[0].shape[0])))
    # algebra closure: [T^A,T^B] = i f^{ABC} T^C with the fundamental f
for j2 in (0, 1, 2):
    s = G.spin(j2); cas = sum(t @ t for t in s); print('spin', j2 / 2, 'casimir', np.round(cas[0, 0].real, 6))
c = G.Content('B0', {})
print(c.label, c.keys, c.N, 'b0', {a: str(v) for a, v in c.b0.items()}, 'NAF', c.NAF)
pairs = G.rule_pairs(c)
for m, lst in zip(c.mults, pairs):
    print(m.name, [(G.FType(r).name, G.FType(s).name, cc) for r, s, cc in lst])
print('link', G.link_sets(c, pairs))
for mi, lst in enumerate(pairs):
    for rk, sk, cc in lst:
        fin, dims, gaps = G.clebsch(c, mi, rk, sk)
        res = [G.check_invariance(c, mi, rk, sk, C) for _, _, C in fin]
        print(c.mults[mi].name, rk, sk, 'rule', cc, 'null dims', dims, 'kept', [(k, s) for k, s, _ in fin], 'invariance', ['%.1e' % x for x in res], 'gaps', ['(%.1e,%.1e)' % g for g in gaps])
print('time', round(time.time() - t0, 1))
