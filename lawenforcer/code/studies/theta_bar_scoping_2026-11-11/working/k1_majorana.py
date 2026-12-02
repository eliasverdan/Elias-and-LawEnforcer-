"""Scoping TB: read-out of K1's (and K2's) complex Majorana coupling matrix, from the stored fit
(J2/gljn2/out/S1_candidates_run1.json) with GL-JN2's own read-out recipe (gljn2_nu.dirac_basis), which stores only
absolute values. Nothing outside this folder is written; GL-JN2's, GL-JN's, GL-NT's and the record's modules are
imported read-only. Run under python 3.11 WITHOUT SR/scripts/_deps (their loaders assert this):
  py -3.11 -B k1_majorana.py  -> k1_majorana_output.json (refuses to overwrite)

Conventions (record: SR/scripts/bau_common.py): flavour basis = charged leptons diagonal; m_D = V^dag diag(D) V with
V = V_CKM . diag(e^{i rhoL}, 1, e^{i sigmaL}) (Hermitian, as parity requires); M_R = w G; G_dirac = V^* G V^dag is the
Majorana matrix in the basis where m_D is diagonal; f = sqrt2 G (engine normalisation, as gljn2_nu)."""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'k1_majorana_output.json'
assert not OUT.exists(), 'output exists; never overwrite'
J2 = HERE.parents[1] / 'gl_joint_nt2_2026-11-11' / 'gljn2'
sys.path.insert(0, str(J2))
import gljn2_nu as N2                     # noqa: E402 (read-only; defines functions, runs nothing)
JN, B, L, np, C2 = N2.JN, N2.B, N2.L, N2.np, N2.C2
SQ2 = math.sqrt(2.0)

S = json.load(open(C2.OUT / 'S1_candidates_run1.json'))
fa = S['frame_engine']
res = dict(source=str(C2.OUT / 'S1_candidates_run1.json'), frame_engine=fa, cands=[])
JN.set_c_scale(JN.read_c_scale())
JN.set_frame_point(fa['MWR'], fa['v'], fa['md'], fa['Lb'])
try:
    for c in S['candidates']:
        card = JN.card_of(c['ang']); cls = {q[0]: q for q in card.classes}[c['cls']]
        pt = card.point(np.atleast_2d(np.asarray(c['u'], float)), cls)
        V = np.array(pt['V'][0], complex)
        Gm, ok, vtu, cm = B.reconstruct_mp(pt['mh'][0], pt['V'][0], card.D, ('fixed', c['vt']), B.IN['w'], cls[2])
        Mx, mDp, Gd = B.heavy_basis_mp(Gm, pt['V'][0], card.D, B.IN['w'])
        Xd = np.einsum('ij,jk,lk->il', np.conj(V), Gd, np.conj(V))
        absX = (SQ2 * np.abs(Xd))
        dev = float(np.abs(absX - np.array(c['f_matrix_dirac_basis_abs'])).max())
        cx = lambda A: [[[float(z.real), float(z.imag)] for z in row] for row in np.asarray(A, complex)]
        res['cands'].append(dict(role=c['role'], ang=c['ang'], cls=c['cls'], u=c['u'], coords=list(card.coords),
                                 D=[float(x) for x in card.D], w=float(B.IN['w']), vt_used=[vtu.real, vtu.imag],
                                 M=[float(x) for x in Mx], f_stored=c['f'], exists=bool(ok),
                                 V=cx(V), G_flavour=cx(Gd), f_dirac=cx(SQ2 * Xd), mDp=cx(mDp),
                                 abs_dev_from_stored=dev,
                                 params={k: float(np.asarray(pt[k]).ravel()[0]) for k in
                                         ('ml', 'rho', 'sigma', 'rhoL', 'sigmaL', 'delta', 's23')}))
        print(c['role'], 'M', Mx, '| stored-abs deviation', dev)
        print(' f (Dirac basis, complex):'); print(np.round(SQ2 * Xd, 9))
        print(' V:'); print(np.round(V, 6)); print(' D:', card.D, ' params', res['cands'][-1]['params'])
finally:
    L.restore()
json.dump(res, open(OUT, 'w'), indent=1)
print('saved', OUT.name)
