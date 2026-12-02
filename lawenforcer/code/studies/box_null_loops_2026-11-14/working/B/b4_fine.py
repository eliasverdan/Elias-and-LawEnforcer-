"""b4_fine.py -- Test BNL, Agent B: B4 fine scan. The coarse grid of b3_analyse.py (4 points per decade) can only
exclude windows wider than a factor 1.78. Here, on B3's N0 matrix (N0 mode, the brief's "from B3's matrix"), the
(iv) mass delta is scanned finely (20000 log-spaced points on [1e-5, 1] s_max, plus 0) to measure the exact extent of any
window: top-coupled lowest singlet AND every octet and (3,2)_{7/6} level above it. Also reports the structural fit
vec = v1 (1 + 4 G15) on the N0 singlets, 2 v1 on octets, 3 v1 on (3,2)_{7/6}.
usage: python -B b4_fine.py [scheme] -> b4_fine_<scheme>.json + stdout"""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import b_engine as BE
import b3_analyse as AN

SCHEME = sys.argv[1] if len(sys.argv) > 1 else 'CCM'
AN.SCHEME = SCHEME
PI16 = 16 * np.pi ** 2
OUT = {}
for arena in ('F', 'V'):
    for t in AN.TEXS:
        for mj in AN.MAJS:
            f = AN.fname(arena, t, mj)
            if not f.exists():
                continue
            D = dict(np.load(f))
            lab = D['labels']; rows = D['rows']; Kb = D['Kb']
            KE = np.tensordot(rows, Kb, axes=1)
            iS = np.where(lab == 'S')[0]; iO = np.where(lab == 'O')[0]; i7 = np.where(lab == 'T7')[0]
            n = len(lab)
            tree, tot, G15, vec = D['tree'], D['total'], D['G15'], D['vec']
            evS, ZS = np.linalg.eigh(tree[np.ix_(iS, iS)])
            smax = float(evS.max())
            sel = evS <= (evS.min() + 1e-3 * smax if arena == 'F' else 1e-10 * smax)
            N0S = np.zeros((n, int(sel.sum()))); N0S[iS, :] = ZS[:, sel]
            # structural fit of vec on N0
            vS = N0S.T @ vec @ N0S / smax; gS = N0S.T @ G15 @ N0S
            # v1 from the G15 = 0 direction: fit vS = v1 (1 + 4 gS) by least squares over the matrix entries
            A = (np.eye(len(vS)) + 4 * gS).ravel(); v1 = float(A @ vS.ravel() / (A @ A))
            fit_res = float(np.max(np.abs(vS - v1 * (np.eye(len(vS)) + 4 * gS))) / v1)
            vO = np.linalg.eigvalsh(vec[np.ix_(iO, iO)] / smax); v7 = np.linalg.eigvalsh(vec[np.ix_(i7, i7)] / smax)
            rec = dict(v1=v1, singlet_fit_maxdev_over_v1=fit_res, octet_over_v1=[float(vO.min() / v1), float(vO.max() / v1)],
                       lq76_over_v1=[float(v7.min() / v1), float(v7.max() / v1)], windows={})
            deltas = np.concatenate([[0.0], np.logspace(-5, 0, 20000)])
            for tR in (-2.0, -4.0, -6.0):
                M = tree + tR * tot / PI16
                MS = N0S.T @ M @ N0S; GS = N0S.T @ G15 @ N0S
                MO = M[np.ix_(iO, iO)]; M7 = M[np.ix_(i7, i7)]
                eO = np.linalg.eigvalsh(MO).min(); e7 = np.linalg.eigvalsh(M7).min()   # octets, lq76 shift by delta exactly
                g15O = float(np.linalg.eigvalsh(G15[np.ix_(iO, iO)]).min()); g15_7 = float(np.linalg.eigvalsh(G15[np.ix_(i7, i7)]).min())
                ok = np.zeros(len(deltas), bool)
                info_best = None
                KN = np.tensordot(N0S.T, KE, axes=1)                     # unit K's of the N0 singlet basis
                Tt = np.array([BE.ycouplings(K, 3, AN.G_READ, AN.Dt.VCKM)[0] for K in KN])   # linear on unit combos
                for k, d in enumerate(deltas):
                    ev, Z = np.linalg.eigh(MS + d * smax * GS)
                    # lowest level (cluster) and its top coupling
                    j = 1
                    while j < len(ev) and ev[j] - ev[0] <= 1e-9 * smax:
                        j += 1
                    vals = Z[:, :j].T @ Tt
                    yt = float(np.linalg.svd(np.vstack([vals.real, vals.imag]), compute_uv=False)[0])
                    col = min(eO + d * smax * g15O, e7 + d * smax * g15_7)
                    ok[k] = (yt >= AN.TOPCUT) and (col > ev[0])
                    if ok[k] and info_best is None:
                        info_best = dict(delta=float(d), lowest=float(ev[0] / smax), next=float(ev[j] / smax) if j < len(ev) else None,
                                         colour=float(col / smax), ytt=float(yt))
                wins = []
                k = 0
                while k < len(deltas):
                    if ok[k]:
                        j2 = k
                        while j2 + 1 < len(deltas) and ok[j2 + 1]:
                            j2 += 1
                        wins.append([float(deltas[k]), float(deltas[j2]), float(deltas[j2] / deltas[k]) if deltas[k] > 0 else float('inf')])
                        k = j2 + 1
                    else:
                        k += 1
                dstar = 4 * v1 * abs(tR) / PI16
                rec['windows'][str(tR)] = dict(windows=wins, first=info_best, predicted_crossing_delta=dstar)
            key = '%s|%s|%s' % (arena, t, mj)
            OUT[key] = rec
            print(key, json.dumps(rec), flush=True)
(HERE / ('b4_fine_%s.json' % SCHEME)).write_text(json.dumps(OUT, indent=1), encoding='utf-8')
print('DONE')
