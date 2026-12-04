import r3_common as C
import numpy as np, json, math, collections
P, R, A, T = C.P, C.R, C.A, C.T
np.set_printoptions(linewidth=200, precision=4, suppress=False)
data, dch = C.datas()
print('== 5. charged data NO vs IO identical:', np.array_equal(data['NO']['vals'][:13], data['IO']['vals'][:13]),
      np.array_equal(data['NO']['sig'][:13], data['IO']['sig'][:13]))
print('   nu vals NO', data['NO']['vals'][13:], '\n   nu vals IO', data['IO']['vals'][13:])
SA = C.jl('pta3_stageA.jsonl'); SB = C.jl('pta3_stageB.jsonl'); SC = C.jl('pta3_stageC.jsonl')
sols = {s: [q for q in SA if q['sig'] == s and not q.get('summary')] for s in (0, 1)}
for s in (0, 1):
    c = np.array([q['chi2c'] for q in sols[s]])
    print(f'== stage A sig {s}: kept {len(c)}; chi2c<=1e-3 {int((c<=1e-3).sum())}; <=1e-6 {int((c<=1e-6).sum())}; '
          f'1e-3..1 {int(((c>1e-3)&(c<=1)).sum())}; 1..9 {int((c>1).sum())}')
    # re-evaluate stored chi2c for a few, check signature & nonzero non-model coords
    model = R.mk(s)
    X = np.array([q['x'] for q in sols[s]])
    r = T.residuals_batch(model, X, dch)
    c2 = (r[:, :18] ** 2).sum(1)
    print('   max |chi2c stored - recomputed|', np.abs(c2 - c).max(), '; charged-only part vs total: max nu part',
          (r[:, 13:18] ** 2).sum(1).max(), '; max viol', (r[:, 18] / 1000).max())
    # canonical clustering of exact solutions
    ex = [q for q in sols[s] if q['chi2c'] <= 1e-3]
    V = [C.canon(q['x'], s) for q in ex]
    for tol in (0.02, 0.05, 0.1, 0.3):
        cl = C.cluster(V, tol)
        mult = collections.Counter(len(m) for _, m in cl)
        print(f'   exact (<=1e-3) kept {len(ex)} -> canonical clusters at tol {tol}: {len(cl)}; multiplicity histogram {sorted(mult.items())}')
    # also raw-key multiplicity cannot be known (file keeps distinct only)
# stage B counts
print('== stage B stored records per class/ordering and chi2 <= 9 / <= 30')
for ci in range(4):
    for o in ('NO', 'IO'):
        qs = [q for q in SB if not q.get('summary') and q['cls'] == ci and q['ordering'] == o]
        c = np.array([q['chi2'] for q in qs])
        print(f'   {R.cname(ci)} {o}: stored {len(c)}; <=9 {int((c<=9).sum())}; <=30 {int((c<=30).sum())}; head {np.round(c[:12],3).tolist()}; 400th {c[-1]:.1f}')
