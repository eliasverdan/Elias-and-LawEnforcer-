"""ref_l2.py -- referee check of the cutoff regulators' Lambda^2 term on F's N0 (the term that sets A's literal regulator
spread): (1/2) d_a d_b STr M^2 = sum_s lam_abss (scalars) + 3 sum_X (1/2) d_a d_b M_V^2_XX (vectors) - Tr_HF D_a D_b
(fermions), evaluated on the three N0 singlet doublets (G15 eigen-doublets) and on the octets / (3,2)_{7/6}.
Lemma to test: scalar and fermion parts universal on N0, vector part = c (3/2 + 4 f15) on colour singlets (Casimir)."""
import sys, json, math, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R
L, Dt = R.L, R.Dt
trp = R.trp
T0 = time.time()
OUT = {}
TEX = dict(Dt.textures())
for tname, fname in (('Ynu=0', 'seesaw'), ('generic#1', 'seesaw'), ('generic#1', 'random')):
    Ks = R.F_basis(TEX[tname])
    m = R.Model(Ks, R.maj_matrix(fname))
    g = m.g
    sec = R.sectors(Ks)
    B = m.hess(m.D0)[:m.nD, :m.nD]
    Cs = sec['sing']
    evs, Zs = np.linalg.eigh(Cs.T @ B @ Cs)
    smax = float(evs.max())
    CN = Cs @ Zs[:, evs <= evs.min() + 1e-3 * smax]
    KN = np.tensordot(CN.T, Ks, axes=1)
    G15N = R.gram(np.array([R.p15(k) for k in KN]))
    e15, Z15 = np.linalg.eigh(G15N)
    dirs, labels = [], []
    for j in range(0, len(e15), 4):
        dirs.append(CN @ Z15[:, j]); labels.append('singlet f15=%.3f' % np.mean(e15[j:j + 4]))
    dirs.append(sec['oct'][:, 0]); labels.append('octet')
    dirs.append(sec['lq76'][:, 0]); labels.append('(3,2)_7/6')
    Dn = np.array([np.tensordot(d, m.Ds[:m.nD], axes=1) for d in dirs])
    # scalars: sum_s lam_abss = (1/2g^2)[2 Re Tr(Da Db sum_s Ds^2) + sum_s Re Tr(Da Ds Db Ds)]
    S2sum = np.einsum('sij,sjk->ik', m.Ds, m.Ds)
    sc = trp(Dn, Dn @ (2 * S2sum)).real
    for s in range(m.nS):
        sc += trp(Dn, m.Ds[s] @ Dn @ m.Ds[s]).real
    sc = np.diag(sc) / (2 * g ** 2)
    # vectors: 3 * (1/2) d_a d_b sum_X M_V^2_XX = 3 * g^2 sum_X |[T_X, D_a]|^2 / n_a
    vec = np.zeros(len(Dn))
    nrm = np.einsum('aij,aji->a', Dn, Dn).real
    for X in range(len(m.T)):
        C = np.einsum('ij,ajk->aik', m.T[X], Dn) - np.einsum('aij,jk->aik', Dn, m.T[X])
        vec += 6 * (-np.einsum('aij,aji->a', C, C).real) * g ** 2 / nrm     # d_a d_b (3 Tr M_V^2) = 6 g^2 C2
    ferm = -2 * nrm                                                          # d_a d_b (-Tr D^2) = -2 Tr D_a^2
    key = '%s|%s' % (tname, fname)
    OUT[key] = {lab: dict(scal=float(sc[i]), vec=float(vec[i]), ferm=float(ferm[i]), C2=float(vec[i]) / (6 * g ** 2))
                for i, lab in enumerate(labels)}
    print('==', key, ' d_a d_b STr M^2 (dimensionless; the cutoff mass shift is Lambda^2/(32 pi^2) times this)')
    for lab, v in OUT[key].items():
        print('   %-18s scal %10.6f  vec %9.6f (C2 = %.4f)  ferm %9.6f' % (lab, v['scal'], v['vec'], v['C2'], v['ferm']))
(HERE / 'ref_l2.json').write_text(json.dumps(OUT, indent=1), encoding='utf-8')
print('DONE %.0f s' % (time.time() - T0))
