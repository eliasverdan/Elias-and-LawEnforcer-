"""ref_probe.py -- referee task (5): WHY is the one-loop scalar piece universal on F's N0, and is anything T3R-odd?
The loop (internal sums) runs over the F arena + Sym^2(C^8) (x) Fhat exactly as in ref_f_main.py; the EXTERNAL legs are
probe directions K (single SM-doublet components, colour-diagonal), inside or outside the arena. The one-loop
coefficients are bilinear forms in the external legs, so this isolates which index structure each piece reads:
  rows (pR: colour x R-weak x family) vs columns (pL: colour x L-weak x family).
Probes: R-up / R-down rows (T3R = +-1/2), quark / lepton colour, family 3 / family 1 / mixed, and the z-row (nu_R).
Also: the same with the Majorana content cut to the (10,1,3) only (drop the (6,1,1)), to show what the U(8)-complete
Sym^2(C^8) content buys."""
import sys, json, math, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R
L, Dt = R.L, R.Dt
trp = R.trp
T0 = time.time()


def pieces_on_dirs(m, Dn):
    """Scalar S1 (H / Dirac s-channel), S2 (t/u), vector, tree for arbitrary external Dirac matrices Dn."""
    g = m.g
    D0 = m.D0
    n = len(Dn)
    MS0 = m.hess(D0)
    out = {}
    D2 = D0 @ D0
    tree = (trp(Dn, Dn @ D2).real + trp(Dn @ D2, Dn).real + trp(Dn @ D0, Dn @ D0).real) / (4 * g ** 2)
    out['tree'] = np.diag(tree).copy()
    for blk, sl in (('S1_H', slice(m.nD, m.nS)), ('S1_D', slice(0, m.nD))):
        M = np.zeros_like(MS0); M[sl, sl] = MS0[sl, sl]
        mu, U = np.linalg.eigh(M)
        E = np.einsum('sk,sij->kij', U, m.Ds)
        Om = 2 * np.einsum('k,kij,kjl->il', mu, E, E)
        val = trp(Dn, Dn @ Om).real
        for k in range(len(mu)):
            if abs(mu[k]) < 1e-14:
                continue
            val += mu[k] * trp(Dn, E[k] @ Dn @ E[k]).real
        out[blk] = np.diag(val) / (2 * g ** 2)
    S2 = []
    for a in range(n):
        dM = m.dhess(Dn[a])
        S2.append(float(np.sum(dM * dM)))
    out['S2'] = np.array(S2)
    MV0 = m.MV2(D0)
    mv, UV = np.linalg.eigh(MV0)
    Tt = np.einsum('xk,xij->kij', UV, m.T)
    nrm = np.einsum('aij,aji->a', Dn, Dn).real
    vec = np.zeros(n)
    for k in range(len(mv)):
        if mv[k] < 1e-12:
            continue
        Ck = np.einsum('ij,ajk->aik', Tt[k], Dn) - np.einsum('aij,jk->aik', Dn, Tt[k])
        vec += 6 * mv[k] * (-np.einsum('aij,aji->a', Ck, Ck).real) * g ** 2 / nrm
    out['vec'] = vec
    return out


def probe_K(rows, cols, colours):
    """K = sum over colours c of E[(f_r, c, a_r), (f_c, c, al_c)], normalised (colour-diagonal, one SM component)."""
    K = np.zeros((24, 24), complex)
    (fr, ar), (fc, alc) = rows, cols
    for c in colours:
        K[L.kidx(fr, c, ar), L.kidx(fc, c, alc)] = 1.0
    return K / np.linalg.norm(K)


Q, LEP = (0, 1, 2), (3,)
probes = [
    ('R-up quark rows,  L-up quark cols,  fam (3,3)  [top-like]', ((2, 0), (2, 0)), Q),
    ('R-down quark rows, L-down quark cols, fam (3,3) [b-like]', ((2, 1), (2, 1)), Q),
    ('R-down lepton row, L-down lepton col, fam (3,3) [tau-like]', ((2, 1), (2, 1)), LEP),
    ('R-up lepton row (z-row, nu_R), L-up lepton col, fam (3,3)', ((2, 0), (2, 0)), LEP),
    ('R-up quark rows,  L-up quark cols,  fam (1,1)', ((0, 0), (0, 0)), Q),
    ('R-down quark rows, L-down quark cols, fam (1,1)', ((0, 1), (0, 1)), Q),
    ('R-down lepton row, L-down lepton col, fam (1,1)', ((0, 1), (0, 1)), LEP),
    ('R-up quark rows,  L-up quark cols,  fam (3,1)', ((2, 0), (0, 0)), Q),
    ('R-down quark rows, L-down quark cols, fam (3,1)', ((2, 1), (0, 1)), Q),
    ('R-down lepton row, L-down lepton col, fam (3,1)', ((2, 1), (0, 1)), LEP),
    ('R-up quark rows,  L-up quark cols,  fam (1,3)', ((0, 0), (2, 0)), Q),
    ('R-down lepton row, L-down lepton col, fam (1,3)', ((0, 1), (2, 1)), LEP),
]
OUT = {}
Yu, Yd, Ye = Dt.base_yukawas()
TEX = dict(Dt.textures())
for tname, fname, maj_content in (('Ynu=0', 'seesaw', 'full72'), ('generic#1', 'seesaw', 'full72'),
                                  ('Ynu=0', 'random', 'full72'), ('Ynu=0', 'seesaw', 'only(10,1,3)')):
    Ks = R.F_basis(TEX[tname])
    m = R.Model(Ks, R.maj_matrix(fname))
    if maj_content == 'only(10,1,3)':
        # keep the Majorana directions whose colour-weak matrix is symmetric under colour exchange (10 x 3), drop the 6
        keep = []
        Hs = []
        for k, H in enumerate(m.Hb):
            Hm = H.reshape(4, 2, 4, 2)
            anti = (Hm - Hm.transpose(2, 1, 0, 3)) / 2       # colour-antisymmetric part = (6,1,1)
            Hs.append((Hm - anti).reshape(8, 8))
        # orthonormal basis of the (10,1,3) part
        V = np.array([R.L.rv(h) for h in Hs])
        Uu, s, Vt = np.linalg.svd(V, full_matrices=False)
        r = int(np.sum(s > 1e-9 * s[0]))
        H10 = [(Vt[i, :64] + 1j * Vt[i, 64:]).reshape(8, 8) for i in range(r)]
        H10 = [h / np.linalg.norm(h) / math.sqrt(2) for h in H10]      # |H|^2 = 1/2 as P2's
        Dh = [L.operator(MR=math.sqrt(8) * m.g * np.kron(m.Fhat, h)) for h in H10]
        m.Ds = np.concatenate([m.Ds[:m.nD], np.array(Dh)])
        m.nH = len(Dh); m.nS = len(m.Ds)
        m.nrm = np.einsum('sij,sji->s', m.Ds, m.Ds).real
        m.DsD0 = m.Ds @ m.D0
        # D0 must lie in the kept span (E66 is colour-symmetric): check
        cf = np.einsum('sij,ji->s', m.Ds[m.nD:], m.D0).real / m.nrm[m.nD:]
        rec = np.tensordot(cf, m.Ds[m.nD:], axes=1)
        print('(10,1,3)-only: kept', r, 'real directions; D0 in span residual', float(np.max(np.abs(rec - m.D0))))
    # N0 singlet doublets of this case (tree band 1e-3 s_max), split by G15 into f15 ~ 1, 1/4, 0 eigen-doublets,
    # and their exact SU(2)_R images (R = i sigma_2 on the R-weak row index): same colour, family, f15; T3R flipped.
    sec = R.sectors(Ks)
    Bx = m.hess(m.D0)[:m.nD, :m.nD]
    Cs = sec['sing']
    evs, Zs = np.linalg.eigh(Cs.T @ Bx @ Cs)
    smx = float(evs.max())
    CN = Cs @ Zs[:, evs <= evs.min() + 1e-3 * smx]
    KN = np.tensordot(CN.T, Ks, axes=1)
    G15N = R.gram(np.array([R.p15(k) for k in KN]))
    e15, Z15 = np.linalg.eigh(G15N)
    named = []
    for j in range(0, len(e15), 4):
        Kd = np.tensordot(Z15[:, j:j + 4].T, KN, axes=1)
        named.append((float(np.mean(e15[j:j + 4])), Kd[0]))
    Rw = np.zeros((24, 24), complex)
    for f in range(3):
        for c in range(4):
            Rw[L.kidx(f, c, 0), L.kidx(f, c, 1)] = 1.0
            Rw[L.kidx(f, c, 1), L.kidx(f, c, 0)] = -1.0
    img = []
    for f15v, Kd in named:
        img.append(('N0 doublet f15=%.3f' % f15v, Kd))
        img.append(('  its SU(2)_R image', Rw @ Kd))
    probes_all = [(p[0], probe_K(p[1][0], p[1][1], p[2])) for p in probes] + img
    Dn = np.array([L.operator(K=math.sqrt(2) * m.g * K) for _, K in probes_all])
    P = pieces_on_dirs(m, Dn)
    MS0 = m.hess(m.D0)
    ev = np.linalg.eigvalsh(MS0[:m.nD, :m.nD])
    smax_all = float(ev.max())
    key = '%s|%s|%s' % (tname, fname, maj_content)
    OUT[key] = {}
    print('\n== %s   (units: largest Dirac box eigenvalue %.5f)' % (key, smax_all))
    print('%-62s %10s %9s %9s %9s %9s %9s' % ('probe', 'tree', 'S1_H', 'S1_D', 'S2', 'scal', 'vec'))
    for i, p in enumerate(probes_all):
        row = {k: float(P[k][i]) / smax_all for k in ('tree', 'S1_H', 'S1_D', 'S2', 'vec')}
        row['scal'] = row['S1_H'] + row['S1_D'] + row['S2']
        OUT[key][p[0] + ('' if p[0] not in OUT[key] else ' #%d' % i)] = row
        print('%-62s %10.3e %9.5f %9.5f %9.5f %9.5f %9.5f' % (p[0], row['tree'], row['S1_H'], row['S1_D'], row['S2'],
                                                           row['scal'], row['vec']))
    (HERE / 'ref_probe.json').write_text(json.dumps(OUT, indent=1), encoding='utf-8')
print('DONE %.0f s' % (time.time() - T0))
