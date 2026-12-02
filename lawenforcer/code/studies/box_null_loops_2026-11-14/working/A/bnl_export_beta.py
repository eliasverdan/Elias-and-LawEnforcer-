"""bnl_export_beta.py -- A's leading-log coefficient on N0 for the A/B cross-check (BRIEF sec. 4 "Cross-check").
For every F case: beta = (1/2) d_a d_b STr M^4 (the ln mu^2 coefficient, pieces scal/vec/ferm) + legs, restricted to
the colour-singlet N0 (s_max units, per unit 16 pi^2 d/dt, i.e. the induced N0 mass at t_R is (t_R/16pi^2) beta):
 - in the basis of the tree eigen-doublets (lowest first): 4-dof averaged diagonal entries and the doublet-doublet
   block norms (sqrt of the 4x4 block's Frobenius norm^2 / 4), per piece;
 - eigen-doublets of beta_total on N0 (largest beta = lowest after running down) with their couplings;
 - the same for the octet and (3,2)_{7/6} sectors (largest beta eigenvalue = lowest after running).
Output: bnl_beta_N0_F.json."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import bnl_lib as L
import bnl_common as C

g = C.Dt.G_R
OUT = {}
t0 = time.time()
for Fname, F in C.majorana_matrices():
    for tname, Ynu in C.textures():
        Yu, Yd, Ye = C.base_yukawas()
        KB = L.orthoK(L.arena_F_mats(Yu, Yd, Ynu, Ye))
        sec = C.sectors(KB)
        mod = L.Model(KB, F, 3, g, math.sqrt(2) * g, math.sqrt(8) * g, phi_w=1.0)
        cs, oc, lq = sec['singlet'], sec['octet'], sec['lq76']
        evs, Zs = np.linalg.eigh(cs @ mod.B @ cs.T)
        smax = float(evs.max()); rel = evs / smax
        sel = rel <= rel.min() + 1e-3
        N0s = (cs.T @ Zs[:, sel]).T
        tree = C.levels(mod.B / smax, KB, N0s, tol=1e-12)
        beta = mod.beta_LL()
        beta['total'] = beta['scal'] + beta['vec'] + beta['ferm'] + beta['legs']
        res = dict(smax=smax, tree_doublets=[dict(level=x['level'], ytt=round(x['ytt'], 4), ybb=round(x['ybb'], 5), ytautau=round(x['ytautau'], 5)) for x in tree])
        blocks = {}
        for k_ in ('scal', 'vec', 'ferm', 'legs', 'total'):
            P = beta[k_] / smax
            M = np.zeros((len(tree), len(tree)))
            for i, xi in enumerate(tree):
                for j, xj in enumerate(tree):
                    blk = xi['vecs'] @ P @ xj['vecs'].T
                    M[i, j] = float(np.trace(blk) / len(blk)) if i == j else float(np.linalg.norm(blk) / 2)
            blocks[k_] = np.round(M, 6).tolist()
        res['beta_blocks_tree_doublet_basis (diag: avg; offdiag: |block|/2)'] = blocks
        lvb = C.levels(-beta['total'] / smax, KB, N0s, tol=1e-12, rtol=1e-9)      # lowest after running = largest beta
        res['beta_total_eigendoublets (beta/smax, lowest-after-running first)'] = [dict(beta=round(-x['level'], 6), mult=x['mult'], ytt=round(x['ytt'], 4), ybb=round(x['ybb'], 4), ytautau=round(x['ytautau'], 4)) for x in lvb]
        for nm, cc in (('octet', oc), ('lq76', lq)):
            e = np.linalg.eigvalsh(cc @ beta['total'] @ cc.T) / smax
            res['beta_total_' + nm + ' (max, min)'] = [round(float(e.max()), 6), round(float(e.min()), 6)]
        res['LL_top_lowest_any_tR<0'] = bool(lvb[0]['ytt'] >= 0.5 * C.YT)
        OUT['F|%s|%s' % (tname, Fname)] = res
        print(tname, Fname, json.dumps(res['beta_total_eigendoublets (beta/smax, lowest-after-running first)']), '%.0f s' % (time.time() - t0), flush=True)
(HERE / 'bnl_beta_N0_F.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
print('DONE %.0f s' % (time.time() - t0))
