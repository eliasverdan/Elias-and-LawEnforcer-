"""b5_lq16.py -- Test BNL, Agent B: information outside the frozen N0. For every saved case: the (3,2)_{1/6} states
(not in N0 by the brief's definition) and the box-coupled colour-singlet doublet: tree levels, one-loop betas,
leading-log levels at t_R = -4, against N0's lowest level. Reads b3_cases/*.npz; writes b5_lq16.json + stdout."""
import sys, json, glob, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
import numpy as np
PI16 = 16 * np.pi ** 2
OUT = {}
for f in sorted(glob.glob(str(HERE / 'b3_cases' / '*_M?.npz'))):
    name = pathlib.Path(f).stem
    D = dict(np.load(f))
    lab = D['labels']
    iS = np.where(lab == 'S')[0]; i1 = np.where(lab == 'T1')[0]; iO = np.where(lab == 'O')[0]; i7 = np.where(lab == 'T7')[0]
    tS = D['tree'][np.ix_(iS, iS)]
    evS, ZS = np.linalg.eigh(tS)
    smax = float(evS.max())
    arena = name[0]
    sel = evS <= (evS.min() + 1e-3 * smax if arena == 'F' else 1e-10 * smax)
    N0S = np.zeros((len(lab), int(sel.sum()))); N0S[iS, :] = ZS[:, sel]
    M4 = D['tree'] - 4 * D['total'] / PI16
    n0low = min(np.linalg.eigvalsh(N0S.T @ M4 @ N0S).min(), np.linalg.eigvalsh(M4[np.ix_(iO, iO)]).min(),
                np.linalg.eigvalsh(M4[np.ix_(i7, i7)]).min()) / smax
    ev1, Z1 = np.linalg.eigh(D['tree'][np.ix_(i1, i1)])
    rec = dict(T1_tree_levels=[float('%.4g' % x) for x in sorted(set(np.round(ev1 / smax, 10)))],
               N0_lowest_tm4=float(n0low))
    for lab_, mask in (('T1_low', ev1 < 1e-3 * smax), ('T1_high', ev1 >= 1e-3 * smax)):
        if mask.sum():
            V = np.zeros((len(lab), int(mask.sum()))); V[i1, :] = Z1[:, mask]
            b = np.linalg.eigvalsh(V.T @ D['total'] @ V) / smax
            vv = np.linalg.eigvalsh(V.T @ D['vec'] @ V) / smax
            rec[lab_] = dict(real_dim=int(mask.sum()), tree_range=[float(ev1[mask].min() / smax), float(ev1[mask].max() / smax)],
                             beta_range=[float(b.min()), float(b.max())], vec_range=[float(vv.min()), float(vv.max())],
                             lowest_tm4=float(np.linalg.eigvalsh(V.T @ M4 @ V).min() / smax))
    v = ZS[:, -1]
    rec['heavy_singlet'] = dict(beta=float(v @ D['total'][np.ix_(iS, iS)] @ v / smax),
                                pieces={p: float(v @ D[p][np.ix_(iS, iS)] @ v / smax) for p in ('scal', 'vec', 'ferm', 'legs')},
                                level_tm4=float(np.linalg.eigvalsh(M4[np.ix_(iS, iS)]).min() / smax))
    OUT[name] = rec
    print(name, json.dumps(rec), flush=True)
(HERE / 'b5_lq16.json').write_text(json.dumps(OUT, indent=1), encoding='utf-8')
print('DONE')
