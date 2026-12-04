"""Referee 3: where did the stage-B hits come from, and what is the stage-B conversion rate from the right charged
solution? Regenerates the frozen stage-B starts exactly (same rng stream) and refits only those from the charged
solutions near (mod symmetry) the known one. Then fresh stage-B starts (seed 777000+ci) from those solutions."""
import r3_common as C
import numpy as np, json
P, R, A, T = C.P, C.R, C.A, C.T
def main():
    data, dch = C.datas()
    pool = T.make_pool(3)
    SA = C.jl('pta3_stageA.jsonl'); SB = C.jl('pta3_stageB.jsonl')
    sols = [q for q in SA if q['sig'] == 1 and not q.get('summary')]
    xk = np.asarray(json.load(open(C.HERE / 'r3_b_polished.json'))['xk'])
    vk = C.canon(xk, 1)
    dc = np.array([np.abs(C.canon(q['x'], 1) - vk).max() for q in sols])
    near = [i for i in range(len(sols)) if dc[i] < 0.1]
    print('kept stage-A solutions within 0.1 (mod symmetry) of the known charged solution:', [(i, round(float(dc[i]), 4), f"{sols[i]['chi2c']:.1e}") for i in near])
    for ci in (1, 3):
        model = R.mk(ci)
        rng = np.random.default_rng(31000 + 10 * ci + 0)
        x0s = [(k, y) for k, q in enumerate(sols) for y in P.starts_B(q['x'], rng)]
        assert len(x0s) == 9108
        sel = [(k, y) for k, y in x0s if k in near]
        res = A.fit_many(pool, model, data['NO'], [y for _, y in sel], None, 600, chunk=4)
        stored = [q for q in SB if not q.get('summary') and q['cls'] == ci and q['ordering'] == 'NO' and q['chi2'] <= 30]
        print(f'== {R.cname(ci)} NO: stored end points <= 30: {[round(q["chi2"], 3) for q in stored]}')
        for k in near:
            cs = sorted([r['chi2'] for (kk, _), r in zip(sel, res) if kk == k and T.admissible(r)])
            print(f'   origin {k} (dist {dc[k]:.4f}): {len(cs)} admissible; chi2 sorted {[round(c, 2) if c < 1e4 else float(f"{c:.1e}") for c in cs]}')
        allc = [r for r in res if T.admissible(r)]
        hits = [r for r in allc if r['chi2'] <= 30]
        rep = 0
        for q in stored:
            if any(np.allclose(r['x'], q['x'], atol=1e-6) for r in hits):
                rep += 1
        print(f'   of the {len(stored)} stored end points <= 30, reproduced from these origins: {rep}; my hits <=9: {sum(r["chi2"] <= 9 for r in allc)}, <=6.5: {sum(r["chi2"] <= 6.5 for r in allc)} of {len(sel)} starts')
        # fresh starts from the same origins
        rng = np.random.default_rng(777000 + ci)
        fresh = [y for rep_ in range(4) for k in near for y in P.starts_B(sols[k]['x'], rng)]
        res = [r for r in A.fit_many(pool, model, data['NO'], fresh, None, 600, chunk=4) if T.admissible(r)]
        c = np.array([r['chi2'] for r in res])
        best = 5.9284 if ci == 1 else 6.668
        print(f'   FRESH (post hoc): {len(fresh)} starts from the {len(near)} origins: admissible {len(c)}; <=9: {(c <= 9).sum()}; within 0.01 of the best ({best}): {(np.abs(c - best) < 0.01).sum()}; <=30: {(c <= 30).sum()}; distribution of <=30: {np.round(np.sort(c[c <= 30]), 2).tolist()}')
    pool.shutdown()
if __name__ == '__main__':
    main()
