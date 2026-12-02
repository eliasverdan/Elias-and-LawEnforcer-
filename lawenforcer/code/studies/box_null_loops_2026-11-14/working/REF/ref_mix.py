"""ref_mix.py -- size of the leading beyond-N0 effect: the one-loop off-diagonal beta between each N0 singlet doublet
and the box-coupled colour-singlet doublet (tree level s_max), and the second-order level shift it implies,
  dE_i = |V_i|^2 / (E_i - E_box),  V = t_R beta_offdiag / (16 pi^2)  (s_max units),
for (i) the fixed-order leading log (box doublet driven to its LL level) and (ii) the box doublet held at its tree level
(1 s_max; a proxy for an RG-improved flow that keeps it above N0, as P2's one-family flow does). Also the exact
eigenvalues of the full 16-dim singlet block at t_R = -4 against the N0-restricted ones (fixed-order LL)."""
import sys, json, math, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R
L, Dt = R.L, R.Dt
T0 = time.time()
OUT = {}
TEX = dict(Dt.textures())
for tname, fname in (('Ynu=0', 'seesaw'), ('generic#1', 'seesaw'), ('generic#1', 'random')):
    Ks = R.F_basis(TEX[tname])
    m = R.Model(Ks, R.maj_matrix(fname))
    idx = list(range(m.nD))
    P = R.beta_pieces(m, idx)
    C2 = R.casimir_op(m, idx)
    Lg, _, _ = R.legs(m, P['tree'], C2, idx)
    beta = P['S1'] + P['S2'] + P['vec'] + P['ferm'] + Lg
    B = P['tree']
    sec = R.sectors(Ks)
    Cs = sec['sing']
    evs, Zs = np.linalg.eigh(Cs.T @ B @ Cs)
    smax = float(evs.max())
    low = evs <= evs.min() + 1e-3 * smax
    CN = Cs @ Zs[:, low]
    Cb = Cs @ Zs[:, ~low]                       # box-coupled doublet (4 real)
    tR = -4.0
    Mt = (B + tR / R.PI16 * beta) / smax
    # N0 loop eigen-doublets
    lam, Z = np.linalg.eigh(CN.T @ Mt @ CN)
    rows = []
    Eb_LL = float(np.mean(np.linalg.eigvalsh(Cb.T @ Mt @ Cb)))
    Eb_tree = float(np.mean(np.linalg.eigvalsh(Cb.T @ B @ Cb))) / smax
    for j in range(0, len(lam), 4):
        Cj = CN @ Z[:, j:j + 4]
        Kj = np.tensordot(Cj.T, Ks, axes=1)
        yt = R.level_readout(Kj)[0]
        f15 = float(np.trace(R.gram(np.array([R.p15(k) for k in Kj])))) / 4
        Voff = Cj.T @ (tR / R.PI16 * beta / smax) @ Cb          # 4 x 4 real block, s_max units
        V2 = float(np.sum(Voff ** 2)) / 4                      # |V|^2 per doublet direction
        Ej = float(np.mean(lam[j:j + 4]))
        rows.append(dict(level=Ej, ytt=yt, f15=f15, V=math.sqrt(V2), beta_off=math.sqrt(V2) * R.PI16 / abs(tR),
                         dE_fixed_order=V2 / (Ej - Eb_LL), dE_box_at_tree=V2 / (Ej - Eb_tree)))
    # full 16-dim singlet block (fixed-order LL)
    full = np.sort(np.linalg.eigvalsh(Cs.T @ Mt @ Cs))
    OUT['%s|%s' % (tname, fname)] = dict(E_box_LL=Eb_LL, E_box_tree=Eb_tree, N0=rows,
                                         full_block_levels=[float(x) for x in full[::4]])
    print('== %s|%s   box doublet: tree %.4f, LL(t_R=-4) %.4f s_max' % (tname, fname, Eb_tree, Eb_LL))
    for r in rows:
        print('   N0 doublet level %.5f ytt %.4f f15 %.3f | |V| %.5f s_max (beta_off %.4f) | dE fixed-order %+.2e, '
              'box at tree %+.2e' % (r['level'], r['ytt'], r['f15'], r['V'], r['beta_off'], r['dE_fixed_order'],
                                     r['dE_box_at_tree']))
    print('   full-block levels (one per doublet):', ['%.5f' % x for x in full[::4]])
(HERE / 'ref_mix.json').write_text(json.dumps(OUT, indent=1), encoding='utf-8')
print('DONE %.0f s' % (time.time() - T0))
