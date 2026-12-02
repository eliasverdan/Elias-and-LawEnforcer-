"""Scoping TB, step S2: from quartic couplings to theta-bar at tree level, at the benchmark's light doublet.

(1) The blocks of V_4''(n_D5) in the four neutral doublet components, per unit coefficient of each of the 191
    invariants (W1's Basis.hess at the one point n_D5; conventions of glhe_lib.M4_parts): Mu, Md (Hermitian) and E
    (holomorphic up-down). Which of the 13 parity-even CP-odd directions give imaginary parts, and of which entries.
(2) theta-bar = arg det(M_u) + arg det(M_d) for the light doublet h = lowest eigenvector of the complex Hermitian
    M4c = [[Mu, E^*], [E^T, Md^T]] (basis (z_u0, z_u1, conj z_d0, conj z_d1); z_u = v (h0, h1), z_d = v conj(h2, h3)):
       M_u/v = conj(h0) Y + conj(h2) Yt + kq (conj(h1) S + conj(h3) St)
       M_d/v =      h2  Y +      h0  Yt + kq (     h3  S +      h1  St)        (leptons: kq -> kl = -3 kq)
    with Hermitian family matrices Y (Phi), Yt (Phi~), S (Sigma), St (Sigma~). Three completions of the benchmark's
    third-family fit: N1 (one family, engine's y, s), C2 (three families, PQ-conserving: Y, S only, from M_u diagonal
    and M_d = V_CKM D_d V_CKM^dag), C4 (three families, four matrices, from M_u = M_nuD diagonal, M_d and M_e aligned).
    Finite-difference sensitivities d theta / d Im(entry) for the six imaginary parts of M4c, at A and at K1.
Inputs (read-only): glhe/basis_191.pkl, glhe/out/A.json, J2/gljn2/out/S2_c1_it1.json, s1_Pm_Cm.npz.
Usage: python s2_tree.py -> s2_tree_output.json, s2_hess_blocks.npz (refuses to overwrite)."""
import sys, pathlib, pickle, json, math
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 's2_tree_output.json'
assert not OUT.exists(), 'output exists; never overwrite'
N = HERE.parents[1]
W1 = N / 'gauge_loop_so77_2026-11-05' / 'w1'
GL = N / 'gl_mechanisms_2026-11-06'
J2 = N / 'gl_joint_nt2_2026-11-11'
sys.path.insert(0, str(W1))
from fields import Content                       # noqa: E402
from betacore import Basis                       # noqa: E402
from invariants import EPS                       # noqa: E402

basis = pickle.load(open(GL / 'glhe' / 'basis_191.pkl', 'rb'))
C = Content(with_sigma=True); B = Basis(C, basis, EPS); K = B.K
names = [''.join(f + ('~' if cj else '') for f, cj in b[0]) + ' ' + b[3] for b in basis]

# ------------------------------------------------------------------ (1) Hessian blocks at D5
e30 = np.zeros(8); e30[2 * 3 + 0] = 1.0
nD5 = C.assemble({'R': np.outer(e30, e30).reshape(4, 2, 4, 2)}); nD5 /= np.linalg.norm(nD5)
H = np.array(B.hess(nD5))
o = C.off
xi = list(range(o['P'], o['P'] + 4)) + list(range(o['S'], o['S'] + 60))
yi = list(range(o['P'] + 4, o['P'] + 8)) + list(range(o['S'] + 60, o['S'] + 120))
IU, ID = (0, 60), (3, 63)
MuK = np.zeros((K, 2, 2), complex); MdK = np.zeros((K, 2, 2), complex); EK = np.zeros((K, 2, 2), complex)
other = np.zeros(K)
for k in range(K):
    Vpp = H[k]
    Vxx = Vpp[np.ix_(xi, xi)]; Vyy = Vpp[np.ix_(yi, yi)]; Vxy = Vpp[np.ix_(xi, yi)]; Vyx = Vpp[np.ix_(yi, xi)]
    Mh = 0.5 * (Vxx + Vyy + 1j * (Vyx - Vxy)); Mhol = 0.5 * (Vxx - Vyy - 1j * (Vxy + Vyx))
    MuK[k] = Mh[np.ix_(IU, IU)]; MdK[k] = Mh[np.ix_(ID, ID)]; EK[k] = Mhol[np.ix_(IU, ID)]
    other[k] = max(np.abs(Mh[np.ix_(IU, ID)]).max(), np.abs(Mhol[np.ix_(IU, IU)]).max(), np.abs(Mhol[np.ix_(ID, ID)]).max())
print(f'forbidden blocks (Hermitian up-down, holomorphic up-up / down-down): max {other.max():.1e}')
np.savez(HERE / 's2_hess_blocks.npz', MuK=MuK, MdK=MdK, EK=EK, nD5=nD5)
tol = 1e-12
feedE = [k for k in range(K) if np.abs(EK[k]).max() > tol]
print('invariants with a nonzero E block:', feedE)
for k in feedE:
    print(f'  {k:3d} {names[k]:14s} E = {np.round(EK[k], 6).tolist()}')
imH = [k for k in range(K) if max(np.abs(MuK[k].imag).max(), np.abs(MdK[k].imag).max()) > tol]
print('invariants with an imaginary part in Mu or Md:', imH)
for k in imH:
    print(f'  {k:3d} {names[k]:14s} Im Mu01 = {MuK[k][0, 1].imag:+.6f}  Im Md01 = {MdK[k][0, 1].imag:+.6f}  '
          f'(Im diag {np.abs(np.diag(MuK[k]).imag).max():.0e})')

# the 13 parity-even CP-odd directions (coefficient space: c Pm = c, c Cm = -c)
d = np.load(HERE / 's1_Pm_Cm.npz', allow_pickle=True); Pm, Cm = d['Pm'], d['Cm']
Pi = ((np.eye(K) + Pm) / 2) @ ((np.eye(K) - Cm) / 2)
U_, s_, Vt = np.linalg.svd(Pi)
r13 = int((s_ > 1e-7).sum()); Cdir = Vt[:r13]                     # rows: coefficient vectors spanning the row space
assert np.abs(Cdir @ Pm - Cdir).max() < 1e-9 and np.abs(Cdir @ Cm + Cdir).max() < 1e-9
print(f'parity-even CP-odd coefficient space: dimension {r13}')
def im_entries(c):
    Mu = np.tensordot(c, MuK, axes=1); Md = np.tensordot(c, MdK, axes=1); E = np.tensordot(c, EK, axes=1)
    return np.array([Mu[0, 1].imag, Md[0, 1].imag, E[0, 0].imag, E[0, 1].imag, E[1, 0].imag, E[1, 1].imag]), \
        max(np.abs(Mu.real).max(), np.abs(Md.real).max(), np.abs(E.real).max())
T = np.array([im_entries(c)[0] for c in Cdir]); re_leak = max(im_entries(c)[1] for c in Cdir)
svT = np.linalg.svd(T, compute_uv=False)
print(f'map (13 directions) -> (Im Mu01, Im Md01, Im E00, Im E01, Im E10, Im E11): rank {(svT > 1e-9).sum()}, '
      f'singular values {np.round(svT, 4).tolist()}; real parts produced {re_leak:.1e}')
ENT = ['ImMu01', 'ImMd01', 'ImE00', 'ImE01', 'ImE10', 'ImE11']
# which basis elements carry each entry within the P-even CP-odd space
Tk = np.array([[MuK[k][0, 1].imag, MdK[k][0, 1].imag, EK[k][0, 0].imag, EK[k][0, 1].imag, EK[k][1, 0].imag,
                EK[k][1, 1].imag] for k in range(K)])
proj = Cdir.T @ Cdir                                              # projector onto the P+CP- coefficient space
for j, en in enumerate(ENT):
    ks = [k for k in range(K) if abs(Tk[k, j]) > tol]
    print(f'  {en}: fed by basis elements {[(k, names[k], round(float(Tk[k, j]), 5)) for k in ks]}')
PQn = np.abs(d['pqs'])
for lab, mask in (('PQ 0', PQn == 0), ('|PQ| 2', PQn == 2), ('|PQ| 4', PQn == 4)):
    sub = Cdir * mask[None, :]
    Tm = np.array([im_entries(c)[0] for c in sub])
    print(f'  {lab}: rank of the map restricted to these components {(np.linalg.svd(Tm, compute_uv=False) > 1e-9).sum()}')

# ------------------------------------------------------------------ (2) theta-bar
KQ = 1 / math.sqrt(12.0); KL = -3 / math.sqrt(12.0); VEW = 174.104
def M4c(Mu, Md, E):
    Mu = np.asarray(Mu, complex); Md = np.asarray(Md, complex); E = np.asarray(E, complex)
    return np.block([[Mu, E.conj()], [E.T, Md.T]])
def light(M):
    w, U = np.linalg.eigh(M); return w, U[:, 0]
def masses(h, Ys, k):
    Y, Yt, S, St = Ys
    Mu = np.conj(h[0]) * Y + np.conj(h[2]) * Yt + k * (np.conj(h[1]) * S + np.conj(h[3]) * St)
    Md = h[2] * Y + h[0] * Yt + k * (h[3] * S + h[1] * St)
    return Mu, Md
def theta(h, Ys):
    Mu, Md = masses(h, Ys, KQ)
    return float(np.angle(np.linalg.det(np.atleast_2d(Mu))) + np.angle(np.linalg.det(np.atleast_2d(Md))))
def wrap(x):
    return (x + math.pi) % (2 * math.pi) - math.pi

mu_, mc_, mt_ = 5.34035623e-04, 2.60289804e-01, 7.98231932e+01          # record IN[MD] (K1's card.D)
md_, ms_, mb_ = 1.152690e-03, 2.294566e-02, 1.099884e+00                 # Test Y data vector at m_R
me_, mm_, mtau_ = 4.751287e-04, 1.000930e-01, 1.700188e+00
s12, s23, s13, dl = 2.250410e-01, 4.661964e-02, 4.159359e-03, 1.146958
c12, c23, c13 = (math.sqrt(1 - x * x) for x in (s12, s23, s13)); ed = np.exp(1j * dl)
VCKM = np.array([[c12 * c13, s12 * c13, s13 / ed],
                 [-s12 * c23 - c12 * s23 * s13 * ed, c12 * c23 - s12 * s23 * s13 * ed, s23 * c13],
                 [s12 * s23 - c12 * c23 * s13 * ed, -c12 * s23 - s12 * c23 * s13 * ed, c23 * c13]])

def completions(hr):
    """Yukawa sets at the real benchmark doublet hr (h0, h1, h2, h3)."""
    h0, h1, h2, h3 = hr
    out = {}
    # N1: third family only, from (m_t, m_b, m_tau): engine's (y, s)
    A = np.array([[h0, KQ * h1], [h2, KQ * h3]]); A3 = np.array([[h2, KQ * h3], [h2, KL * h3]])
    ys = np.linalg.solve(A3, np.array([mb_, mtau_]) / VEW)
    out['N1'] = (np.array([[ys[0]]]), np.zeros((1, 1)), np.array([[ys[1]]]), np.zeros((1, 1)))
    out['N1_info'] = dict(y=float(ys[0]), s=float(ys[1]), yt_light=float(h0 * ys[0] + KQ * h1 * ys[1]))
    # C2: PQ-conserving, two matrices, from M_u diagonal and M_d = V D V^dag (leptons not fitted)
    Mu = np.diag([mu_, mc_, mt_]) / VEW; Md = VCKM @ np.diag([md_, ms_, mb_]) @ VCKM.conj().T / VEW
    Ai = np.linalg.inv(A)
    Y = Ai[0, 0] * Mu + Ai[0, 1] * Md; S = Ai[1, 0] * Mu + Ai[1, 1] * Md
    out['C2'] = (Y, np.zeros((3, 3)), S, np.zeros((3, 3)))
    Me2 = h2 * Y + KL * h3 * S
    out['C2_info'] = dict(y33=float(Y[2, 2].real), s33=float(S[2, 2].real),
                          lepton_masses_GeV=sorted(np.abs(np.linalg.eigvalsh(Me2) * VEW).tolist()),
                          absS=np.abs(S).tolist())
    # C4: four matrices from M_u = M_nuD (diagonal), M_d = V D_d V^dag, M_e = V D_e V^dag
    Me = VCKM @ np.diag([me_, mm_, mtau_]) @ VCKM.conj().T / VEW
    A4 = np.array([[h0, h2, KQ * h1, KQ * h3], [h2, h0, KQ * h3, KQ * h1],
                   [h0, h2, KL * h1, KL * h3], [h2, h0, KL * h3, KL * h1]])
    Ai4 = np.linalg.inv(A4); Ms = [Mu, Md, Mu, Me]
    sol = [sum(Ai4[i, j] * Ms[j] for j in range(4)) for i in range(4)]
    out['C4'] = tuple(sol)
    out['C4_info'] = dict(absY33=float(abs(sol[0][2, 2])), absYt=np.abs(sol[1]).tolist(), absS=np.abs(sol[2]).tolist(),
                          absSt_max=float(np.abs(sol[3]).max()))
    return out

res = dict(feedE=feedE, imH=imH, rank13_to_M4=int((svT > 1e-9).sum()), points={})
recs = {}
A = json.load(open(GL / 'glhe' / 'out' / 'A.json'))
recs['A'] = dict(Mu=A['Mu'], Md=A['Md'], E=A['E'], u=A['u'], d=A['d'], tb=A['tb'], J=A.get('J'), JSET=A.get('JSET'),
                 b=A['b_nonzero'])
K1 = json.load(open(J2 / 'gljn2' / 'out' / 'S2_c1_it1.json'))
kb = K1['solved']['base'] if 'base' in K1.get('solved', {}) else K1['strict']['base']
recs['K1'] = dict(Mu=kb['Mu'], Md=kb['Md'], E=kb['E'], u=kb['u'], d=kb['d'], tb=kb['tb'])
print('K1 record used:', 'solved.base' if 'base' in K1.get('solved', {}) else 'strict.base', '; y, s =', kb['y'], kb['s'])

EPSF = 1e-7
for nm, r in recs.items():
    M0 = M4c(r['Mu'], r['Md'], r['E']); w, h = light(M0)
    h = h * np.sign(h[0].real); hr = h.real
    cb = np.linalg.norm(hr[:2]); sb = np.linalg.norm(hr[2:])
    print(f'\n== point {nm}: eig {np.round(w, 6).tolist()}; h = {np.round(hr, 6).tolist()}; tan beta {sb / cb:.5f} '
          f'(record {r["tb"]:.5f}); u {np.round(hr[:2] / cb, 6).tolist()} d {np.round(hr[2:] / sb, 6).tolist()}')
    comp = completions(hr)
    out = dict(eig=w.tolist(), h=hr.tolist(), info={k: v for k, v in comp.items() if k.endswith('_info')}, sens={})
    for cn in ('N1', 'C2', 'C4'):
        Ys = comp[cn]
        th0 = wrap(theta(h, Ys))
        Mu_, Md_ = masses(h, Ys, KQ)
        mu_e = np.sort(np.abs(np.linalg.eigvalsh(Mu_))) * VEW; md_e = np.sort(np.abs(np.linalg.eigvalsh(Md_))) * VEW
        # shares: rho_X = d theta / d(phase of component X)
        shares = []
        for j in range(4):
            hp = h.astype(complex).copy(); hp[j] *= np.exp(1j * EPSF)
            shares.append((wrap(theta(hp, Ys)) - th0) / EPSF)
        sens = {}
        def dth(dM):
            _, hp = light(M0 + EPSF * dM); _, hm = light(M0 - EPSF * dM)
            return (wrap(theta(hp, Ys)) - wrap(theta(hm, Ys))) / (2 * EPSF)
        Z = np.zeros((4, 4), complex)
        dM = Z.copy(); dM[0, 1] = 1j; dM[1, 0] = -1j; sens['ImMu01'] = dth(dM)
        dM = Z.copy(); dM[2, 3] = -1j; dM[3, 2] = 1j; sens['ImMd01'] = dth(dM)           # block Md^T
        for i in range(2):
            for j in range(2):
                dM = Z.copy(); dM[i, 2 + j] = -1j; dM[2 + j, i] = 1j                    # E -> E + i eps: E^* block
                sens[f'ImE{i}{j}'] = dth(dM)
        # common phase chi on E
        def th_chi(chi):
            _, hh = light(M4c(r['Mu'], r['Md'], np.exp(1j * chi) * np.array(r['E']))); return wrap(theta(hh, Ys))
        dchi = (th_chi(1e-6) - th_chi(-1e-6)) / 2e-6
        print(f'  completion {cn}: theta-bar at the real point {th0:+.2e} (0 or pi); quark masses (GeV) up '
              f'{np.array2string(mu_e, precision=4)} down {np.array2string(md_e, precision=4)}')
        print(f'    d theta / d phase(h0, h1, h2, h3) = {np.round(shares, 5).tolist()}  (sum {sum(shares):+.1e})')
        print('    d theta / d Im(entry): ' + '  '.join(f'{k} {v:+.4g}' for k, v in sens.items()))
        print(f'    d theta / d chi (common phase of E): {dchi:+.6f}')
        bound = {k: 1e-10 / abs(v) if abs(v) > 0 else None for k, v in sens.items()}
        print('    |Im(entry)| allowed for |theta-bar| < 1e-10: ' + '  '.join(f'{k} {v:.2e}' for k, v in bound.items()))
        out['sens'][cn] = dict(theta0=th0, shares=shares, dtheta=sens, dchi=dchi, bound=bound,
                               up=mu_e.tolist(), down=md_e.tolist())
    # per unit coefficient of the 13 directions (tree level): d theta / d c along each basis element feeding M4
    if r.get('J') is not None:
        J = np.array(r['J']); out['J_shape'] = list(J.shape)
    res['points'][nm] = out
    # bounds on Im parts of the benchmark's PQ-charged couplings at m_R through E (tree: E = sum_k c_k EK[k])
    for cn in ('N1', 'C2', 'C4'):
        s_ = out['sens'][cn]['dtheta']
        g = np.array([s_['ImMu01'], s_['ImMd01'], s_['ImE00'], s_['ImE01'], s_['ImE10'], s_['ImE11']])
        dth_dc = Cdir @ (Tk @ g)                                   # along the 13 orthonormal P+CP- directions
        nz = np.abs(dth_dc) > 1e-9
        print(f'  [{cn}] |d theta / d c| along the P-even CP-odd directions (orthonormal in coefficient space): '
              f'{np.round(np.sort(np.abs(dth_dc))[::-1][:8], 3).tolist()} ; nonzero {int(nz.sum())} of {r13}; '
              f'rank-1 combination norm {np.linalg.norm(dth_dc):.4g}')
        out['sens'][cn]['dtheta_dc_norm'] = float(np.linalg.norm(dth_dc))
        # per im basis element (as if that element alone were switched on with its P image)
        per = {int(k): float(Tk[k] @ g) for k in range(K) if abs(Tk[k] @ g) > 1e-9}
        out['sens'][cn]['dtheta_per_element'] = per
        if cn != 'N1':
            print('     d theta / d c_k (element k alone, tree level, c at m_R): '
                  + '  '.join(f'{k}:{v:+.4g}' for k, v in per.items()))

json.dump(res, open(OUT, 'w'), indent=1, default=float)
print('\nsaved', OUT.name)
