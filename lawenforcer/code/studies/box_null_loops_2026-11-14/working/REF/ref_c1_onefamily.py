"""ref_c1_onefamily.py -- referee task (1): P2's one-family loop table with the referee's own engine (ref_lib.py).
P2's arena embedded in H_F: family 1 only (Fhat = E_11, the other two families are spectators with D = 0 there);
fields: H in Sym^2(C^8) (72 real) + complex colour-singlet bidoublet I4 (x) w (8 real); g^2 = 0.28; vacuum
N = sqrt8 g e e^T (phi_w = sqrt2 on P2's Hb_w = E66/sqrt2).  Dirac normalisation: P2's (Tr_HF D_a^2 = 4 g^2,
dirac_scale = g) and CCM (8 g^2, dirac_scale = sqrt2 g).  Output: 16 pi^2 d/dt of the induced mass on the up
(R-index 0) and down (R-index 1) columns, by piece."""
import sys, json, math, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R

t0 = time.time()
OUT = {}
g = math.sqrt(0.28)
E11 = np.zeros((3, 3), complex); E11[0, 0] = 1
Ks, lab = [], []
for a in range(2):
    for b in range(2):
        for ph in (1, 1j):
            w = np.zeros((2, 2), complex); w[a, b] = ph
            Ks.append(R.L.K_general(np.eye(4) / 2, np.kron(w, E11)))
            lab.append(a)
Ks = np.array(Ks)
up = [i for i, a in enumerate(lab) if a == 0]
dn = [i for i, a in enumerate(lab) if a == 1]

for norm_name, dsc in (('P2', g), ('CCM', math.sqrt(2) * g)):
    m = R.Model(Ks, E11, phi_w=math.sqrt(2), g=g, dirac_scale=dsc)
    res, th = m.closure()
    idx = list(range(m.nD))
    P = R.beta_pieces(m, idx)
    C2 = R.casimir_op(m, idx)
    Lg, gw, Cw = R.legs(m, P['tree'], C2, idx)
    pieces = dict(tree=P['tree'], scal=P['S1'] + P['S2'], S1=P['S1'], S2=P['S2'], vec=P['vec'], ferm=P['ferm'], legs=Lg)
    pieces['total'] = pieces['scal'] + pieces['vec'] + pieces['ferm'] + pieces['legs']
    tab = {}
    for k, M in pieces.items():
        tab[k] = dict(up=[round(float(x), 6) for x in np.linalg.eigvalsh(M[np.ix_(up, up)])],
                      down=[round(float(x), 6) for x in np.linalg.eigvalsh(M[np.ix_(dn, dn)])],
                      cross=float(np.max(np.abs(M[np.ix_(up, dn)]))))
    # S1 split (s-channel through H masses vs Dirac masses)
    for k in ('S1_H_om', 'S1_H_cross', 'S1_D_om', 'S1_D_cross'):
        M = P[k]
        tab[k] = dict(up=round(float(np.mean(np.diag(M)[up])), 6), down=round(float(np.mean(np.diag(M)[dn])), 6))
    OUT[norm_name] = dict(closure_residual=res, Tr_D2_dirac=float(m.nrm[0]), Tr_D2_H=float(m.nrm[m.nD]),
                          MV0_eigs=[round(float(x), 6) for x in P['MV0_eigs'] if x > 1e-10],
                          C2_bidoublet=[round(float(x), 6) for x in np.linalg.eigvalsh(C2)], C2_w=Cw,
                          dM_DD_max=P['dM_DD_max'], dM_HH_max=P['dM_HH_max'], dMV_max=P['dMV_max'],
                          MS0_offblock_max=P['MS0_offblock_max'], table=tab)
    print(norm_name, 'closure', res, 'Tr D^2 dirac/H', m.nrm[0], m.nrm[m.nD], flush=True)
    print('  MV0 eigs', OUT[norm_name]['MV0_eigs'], ' C2 bidoublet', set(np.round(np.linalg.eigvalsh(C2), 6)), 'C2_w', round(Cw, 6))
    print('  checks: dM_DD %.1e dM_HH %.1e dMV %.1e MS0 off-block %.1e' % (P['dM_DD_max'], P['dM_HH_max'], P['dMV_max'], P['MS0_offblock_max']))
    for k in ('tree', 'scal', 'S1', 'S2', 'vec', 'ferm', 'legs', 'total'):
        t = tab[k]
        print('  %-6s up %s  down %s  cross %.1e' % (k, sorted(set(t['up'])), sorted(set(t['down'])), t['cross']))
    for k in ('S1_H_om', 'S1_H_cross', 'S1_D_om', 'S1_D_cross'):
        print('  %-10s up %.6f down %.6f' % (k, tab[k]['up'], tab[k]['down']))
print('P2 record (P2_qft.md l.247-253): tree 0.56/0; scal 37.16/10.51; vec 0.47/0.47; ferm -1.25/0; legs -5.64/0; '
      'total 30.73/10.98')
(HERE / 'ref_c1_onefamily.json').write_text(json.dumps(OUT, indent=1), encoding='utf-8')
print('DONE %.1f s' % (time.time() - t0))
