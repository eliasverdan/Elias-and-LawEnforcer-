"""Referee 3: are the exact charged solutions isolated? Polish, Jacobians, canonical clustering, the known point."""
import r3_common as C
import numpy as np, json, collections
P, R, A, T = C.P, C.R, C.A, C.T
np.set_printoptions(linewidth=220, precision=3)
def main():
    data, dch = C.datas()
    pool = T.make_pool(3)
    SA = C.jl('pta3_stageA.jsonl')
    known = np.asarray(json.loads(open(C.W / 'pta2_posthoc.jsonl').readline())['x'], float)
    store = {}
    for sig in (0, 1):
        model = R.mk(sig)
        ex = [q for q in SA if q['sig'] == sig and not q.get('summary') and q['chi2c'] <= 1e-3]
        pol = A.fit_many(pool, model, dch, [np.asarray(q['x']) for q in ex], None, 3000, chunk=8)
        c = np.array([r['chi2'] for r in pol])
        mv = np.array([np.abs(np.asarray(r['x'])[C.C13] - np.asarray(q['x'])[C.C13]).max() for r, q in zip(pol, ex)])
        print(f'== sig {sig}: polished {len(pol)} exact kept solutions (3000 evals): chi2c max {c.max():.2e}, median {np.median(c):.2e}; '
              f'<=1e-12: {(c<=1e-12).sum()}; coordinate move in polish: median {np.median(mv):.2e}, max {mv.max():.2e}, >0.05: {(mv>0.05).sum()}')
        V = [C.canon(r['x'], sig) for r in pol]
        for tol in (1e-3, 1e-2, 0.05, 0.3):
            cl = C.cluster(V, tol)
            print(f'   canonical clusters at tol {tol}: {len(cl)}; multiplicities {sorted(collections.Counter(len(m) for _, m in cl).items())}')
        cl = C.cluster(V, 1e-2)
        # Jacobians at reps
        rows = []
        for rep, mem in cl:
            x = np.asarray(pol[rep]['x'])
            J13, J = C.jac13(model, x, dch)
            sv = np.linalg.svd(J13, compute_uv=False)
            other = [i for i in range(33) if i not in C.C13]
            leak = np.abs(J[:13][:, other]).max()            # charged pulls wrt non-charged coords
            pen = np.abs(J[18]).max()
            rows.append((sv[-1], sv[-2], sv[0], len(mem), leak, pen, rep, pol[rep]['chi2']))
        rows.sort()
        print('   Jacobian d(13 charged pulls)/d(13 charged coords) at each cluster rep (sorted by smallest s.v.):')
        print('   smallest sv | 2nd smallest | largest | cond | members | max|d charged/d other 20 coords| | max|d penalty| | chi2c')
        for r in rows:
            print(f'   {r[0]:10.3e} {r[1]:10.3e} {r[2]:10.3e} {r[2]/r[0]:9.2e} {r[3]:4d} {r[4]:9.2e} {r[5]:9.2e} {r[7]:.1e}')
        svmin = np.array([r[0] for r in rows])
        print(f'   clusters {len(rows)}; rank 13 (rel 1e-8) at all: {all(r[0] > 1e-8 * r[2] for r in rows)}; smallest sv: min {svmin.min():.3e}, median {np.median(svmin):.3e}')
        store[sig] = (pol, V, cl)
    # the known point
    sig = 1; model = R.mk(1)
    r = T.residuals_batch(model, known[None], data['NO'])[0]
    print('== known point: chi2 total', (r[:18] ** 2).sum(), '; charged part', (r[:13] ** 2).sum(), '; nu part', (r[13:18] ** 2).sum())
    kc = A.fit_many(None, model, dch, [known], None, 3000)[0]
    xk = np.asarray(kc['x'])
    print('   charged refit from known point: chi2c', kc['chi2'], '; move in 13 charged coords (max abs)', np.abs(xk[C.C13] - known[C.C13]).max())
    print('   coordinate moves:', dict(zip(['h0','h1','h2','f0','f1','f2','g01','g02','g12','r','s','tu','te'], np.round(xk[C.C13] - known[C.C13], 3))))
    J13, J = C.jac13(model, xk, dch)
    sv = np.linalg.svd(J13, compute_uv=False)
    print('   Jacobian at the known charged solution: singular values', sv)
    U, S, Vt = np.linalg.svd(J13)
    print('   softest direction (coords h0 h1 h2 f0 f1 f2 g01 g02 g12 r s tu te):', np.round(Vt[-1], 3))
    pol, V, cl = store[1]
    vk = C.canon(xk, 1); vk0 = C.canon(known, 1)
    d = np.array([np.abs(v - vk).max() for v in V]); d0 = np.array([np.abs(v - vk0).max() for v in V])
    i = int(np.argmin(d))
    print(f'   nearest polished exact stage-A solution MODULO SYMMETRY to the known charged solution: {d[i]:.2e} (to the known full-fit point itself: {d0.min():.3f})')
    for rep, mem in cl:
        if i in mem:
            print(f'   it lies in a canonical cluster with {len(mem)} kept stage-A members (symmetry copies / repeats)')
    # author's metric (no symmetry, known full-fit point, all kept incl. inexact)
    ks = [q for q in SA if q['sig'] == 1 and not q.get('summary')]
    da = [np.abs(np.concatenate([np.asarray(q['x'])[P.KEYC] - known[P.KEYC], [abs(q['x'][P.ITE]) - abs(known[P.ITE])]])).max() for q in ks]
    j = int(np.argmin(da)); print('   author metric reproduced:', min(da), 'chi2c', ks[j]['chi2c'])
    dd = np.concatenate([np.asarray(ks[j]['x'])[P.KEYC] - known[P.KEYC], [abs(ks[j]['x'][P.ITE]) - abs(known[P.ITE])]])
    print('   its coordinate differences (h3 f3 g3 r s tu |te|):', np.round(dd, 3))
    dc = [np.abs(C.canon(q['x'], 1) - vk).max() for q in ks]
    srt = np.argsort(dc)[:8]
    print('   kept stage-A solutions nearest (mod symmetry) to known charged solution: ', [(round(float(dc[k]), 4), f"{ks[k]['chi2c']:.1e}") for k in srt])
    raw = [np.abs(np.asarray(q['x'])[C.C13] - xk[C.C13]).max() for q in ks]
    print('   same without symmetry (raw coords incl. signed te):', np.round(np.sort(raw)[:5], 3))
    json.dump(dict(xk=xk.tolist(), pol0=[np.asarray(r['x']).tolist() for r in store[0][0]], pol1=[np.asarray(r['x']).tolist() for r in store[1][0]]),
              open(C.HERE / 'r3_b_polished.json', 'w'))
    pool.shutdown()
if __name__ == '__main__':
    main()
