"""Items 5, 6, 9, 11 at H* (referee's own code):
 (5) A1: the charged block of the linearised one-loop beta at the O(248) point, Gamma[m, l] = sum_k Gm[m, k, l] cN_k
     (and its (k, l)-symmetrised form), eigenvalues; the singlet Gm(cN, cN) / cN.
 (6) the attractor test's linear algebra from out/E3_ATT.json (SVD of the real 8 x 108 response; the overlap minimum
     over the 52-direction set), plus three single responses recomputed with the referee's own down-run.
 (9) (iv) at mu* with E from c_e: lam_col (lowest coloured Sigma state), lam_light (lowest M4 state), the CW parts by
     second derivatives of the full untuned one-loop potential (units mu* = 1, Richardson); lam_col both from the
     Hermitian sector blocks only (GL-HS's iv_at) and from the full real coloured Hessian (holomorphic parts included).
 (11) a0 = c . tau / (16 pi N) at m_R, at mu* and along the down-run (tau of the 83 neutral invariants: glt/glt_tau.npy;
     the 108 charged invariants have tau = 0 by PQ charge, THEOREM).
Usage: python rb7_checks.py -> rb7_checks.json"""
import sys, json, math, pathlib, pickle
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import rb_lib as R
import rb_eval as EV

HERE = pathlib.Path(__file__).resolve().parent
OUT = R.GLMF / 'gleb' / 'out'
H = [json.loads(l) for l in open(OUT / 'E2_P1.jsonl') if json.loads(l)['kind'] == 'H'][-1]
rc = H['rec']
st = dict(fm=0.4, pat='D', mend=R.MR, g0=R.G0)
S = R.build_model(); ix = R.Idx(S.C); be = R.Beta(S)
res = {}
# ---------------- (5) A1
cN = S.cN.copy(); cN[R.NN:] = 0.0
Gm = S.Gm
Gam = np.einsum('mkl,k->ml', Gm, cN)
Gs = 0.5 * (Gam + np.einsum('mlk,k->ml', Gm, cN))
ch = np.arange(R.NN, R.KT); ne = np.arange(R.NN)
for tag, Mx in (('Gamma', Gam), ('Gamma_sym', Gs)):
    w = np.linalg.eigvals(Mx[np.ix_(ch, ch)])
    wr = np.sort(w.real)
    res[f'A1_{tag}'] = dict(eig_min=float(wr.min()), eig_max=float(wr.max()), n_24=int(np.sum(np.abs(wr - 24) < 1e-6)),
                            n_528=int(np.sum(np.abs(wr - 528) < 1e-6)), imag_max=float(np.abs(w.imag).max()),
                            offblock=float(max(np.abs(Mx[np.ix_(ch, ne)]).max(), np.abs(Mx[np.ix_(ne, ch)]).max())))
sing = np.einsum('mkl,k,l->m', Gm, cN, cN)
res['A1_singlet_ratio'] = float((sing @ cN) / (cN @ cN))
res['A1_singlet_resid'] = float(np.linalg.norm(sing - res['A1_singlet_ratio'] * cN) / np.linalg.norm(sing))
print('(5) A1:', res['A1_Gamma'], res['A1_Gamma_sym'], 'Gm(cN,cN) =', res['A1_singlet_ratio'], 'x cN (resid',
      res['A1_singlet_resid'], ') -> 3/64 =', 24 / (res['A1_singlet_ratio'] / 2), '33/32 =', 528 / (res['A1_singlet_ratio'] / 2))
# ---------------- (6) attractor linear algebra
att = json.load(open(OUT / 'E3_ATT.json'))
sing_ = np.array(att['single'])                     # (4, 108, 2)
Jc = sing_[..., 0] + 1j * sing_[..., 1]
Jr = np.concatenate([Jc.real, Jc.imag], axis=0)
sv = np.linalg.svd(Jr, compute_uv=False)
res['att_sv_own'] = sv.tolist(); res['att_sv_record'] = att['J108_sv']
norms = np.linalg.norm(Jc, axis=0)
feed = [i for i in range(108) if norms[i] >= 1e-2 * norms.max()]
pats = []
for nm in att['dirs']:
    p = np.array(att['patterns'][f'{nm}|1e+04']); p = p[..., 0] + 1j * p[..., 1] if p.ndim > 1 else p
    pats.append(np.asarray(p).reshape(-1))
for i in feed:
    pats.append(Jc[:, i])
P = np.array([p / np.linalg.norm(p) for p in pats])
O = np.abs(P.conj() @ P.T)
iu = np.triu_indices(len(P), 1)
res['att_n_set'] = len(P); res['att_overlap_min'] = float(O[iu].min()); res['att_overlap_median'] = float(np.median(O[iu]))
res['att_n_feed_own'] = len(feed)
# the 9 directions alone and the rank of the real 8 x 9 pattern matrix
P9 = P[:9]; O9 = np.abs(P9.conj() @ P9.T)
res['att_overlap_min_9'] = float(O9[np.triu_indices(9, 1)].min())
print(f'(6) attractor: own SVD {np.round(sv, 6).tolist()} vs record {np.round(att["J108_sv"], 6).tolist()}; feeding '
      f'singles {len(feed)}; set {len(P)}; overlap min {res["att_overlap_min"]:.3e} (record {att["overlap_min_1e+04"]:.3e}), '
      f'median {res["att_overlap_median"]:.3f}; 9 directions min {res["att_overlap_min_9"]:.4f}')
# own single responses for three invariants
su = R.up_run(S, st, rc['y'], rc['s'], 1.05 * H['Lb'])
c0 = 1e4 * cN
sd0 = R.down_run(be, su, c0, H['Lb'], R.MR)
E0 = R.light_block(np.tensordot(sd0.sol(math.log(R.MR)), S.H_D5, axes=1), ix)[2].reshape(-1)
res['att_own_single'] = {}
for j in (84, 147, 125):
    c1 = c0.copy(); c1[j] = 1e-3
    sd1 = R.down_run(be, su, c1, H['Lb'], R.MR)
    E1 = R.light_block(np.tensordot(sd1.sol(math.log(R.MR)), S.H_D5, axes=1), ix)[2].reshape(-1)
    Jj = (E1 - E0) / 1e-3
    res['att_own_single'][j] = dict(own=[[float(z.real), float(z.imag)] for z in Jj],
                                    record=[[float(z.real), float(z.imag)] for z in Jc[:, j - R.NN]],
                                    reldiff=float(np.linalg.norm(Jj - Jc[:, j - R.NN]) / np.linalg.norm(Jc[:, j - R.NN])))
    print(f'    single {j}: |dE/db| own {np.linalg.norm(Jj):.6f} record {np.linalg.norm(Jc[:, j - R.NN]):.6f} '
          f'(rel diff {res["att_own_single"][j]["reldiff"]:.2e})')
# ---------------- (9) (iv) at mu*
c0h = c0.copy()
for k, v in rc['b_nonzero'].items():
    c0h[int(k)] = float(v)
sdh = R.down_run(be, su, c0h, H['Lb'], R.MR)
gw = R.gw_point(S, sdh, su, S.vD5)
c_e = gw['c']; g_e, fam_e = gw['g'], gw['fam']; mu_e = gw['mu']; v = gw['v']
Vpe = np.tensordot(c_e, S.H_D5, axes=1)
Mu, Md, E, _ = R.light_block(Vpe, ix)
M4 = np.block([[np.real(Mu), np.real(E)], [np.real(E).T, np.real(Md)]])
w4, U4 = np.linalg.eigh(M4)
lam_light = float(w4[0])
# coloured Sigma states: the 14 non-B-L adjoint components (112 real coordinates)
col = ix.COLB
Vcc = Vpe[np.ix_(col, col)]
wc_full, Uc_full = np.linalg.eigh(Vcc)
lam_col_full = float(wc_full[0])
# the Hermitian-only version (as GL-HS's iv_at): Mh on the 56 coloured complex coordinates
xS, yS = ix.xS, ix.yS
cc = [k for k in range(60) if k not in (56, 57, 58, 59)]
Xi = [xS[k] for k in cc]; Yi = [yS[k] for k in cc]
Mh_c = 0.5 * (Vpe[np.ix_(Xi, Xi)] + Vpe[np.ix_(Yi, Yi)] + 1j * (Vpe[np.ix_(Yi, Xi)] - Vpe[np.ix_(Xi, Yi)]))
Mhol_c = 0.5 * (Vpe[np.ix_(Xi, Xi)] - Vpe[np.ix_(Yi, Yi)] - 1j * (Vpe[np.ix_(Xi, Yi)] + Vpe[np.ix_(Yi, Xi)]))
wh, Uh = np.linalg.eigh(Mh_c)
lam_col_herm = float(wh[0])
res['iv_col_hol_max'] = float(np.abs(Mhol_c).max())
res['iv_col_singlet_offblock'] = float(np.abs(Vpe[np.ix_(col, ix.DOUB)]).max())
# the second derivatives of the full untuned one-loop potential (units mu* = 1)
vr = v / mu_e


def V1_full(phi):
    Hs = np.tensordot(c_e, np.array(S.M.B.hess(phi)), axes=1)
    ms = np.linalg.eigvalsh(Hs)
    mv = np.linalg.eigvalsh(S.C.mass2(phi, R.gdict(g_e)))
    mf = R.fermion_m2(S, fam_e, phi)
    return R.K64 * (R.part_cw(ms, 1.5, 1, 1.0) + R.part_cw(mv, 5 / 6, 3, 1.0) + R.part_cw(mf, 1.5, -2, 1.0))


def d2dir(e, hs=(0.02, 0.01)):
    # V1 along vr n + t e: the scalar Hessian is quadratic in phi -> bilinear expansion (3 basis calls)
    Hn = np.tensordot(c_e, S.H_D5, axes=1); He = np.tensordot(c_e, np.array(S.M.B.hess(e)), axes=1)
    Hne = 0.5 * (np.tensordot(c_e, np.array(S.M.B.hess(S.nD5 + e)), axes=1) - Hn - He)
    mvn = S.C.mass2(S.nD5, R.gdict(g_e)); mve = S.C.mass2(e, R.gdict(g_e))
    mvne = 0.5 * (S.C.mass2(S.nD5 + e, R.gdict(g_e)) - mvn - mve)

    def f(t):
        Hs = vr * vr * Hn + t * t * He + 2 * vr * t * Hne
        ms = np.linalg.eigvalsh(Hs)
        mv = np.linalg.eigvalsh(vr * vr * mvn + t * t * mve + 2 * vr * t * mvne)
        mf = R.fermion_m2(S, fam_e, vr * S.nD5 + t * e)
        return R.K64 * (R.part_cw(ms, 1.5, 1, 1.0) + R.part_cw(mv, 5 / 6, 3, 1.0) + R.part_cw(mf, 1.5, -2, 1.0))
    f0 = f(0.0)
    D = [(f(h * vr) - 2 * f0 + f(-h * vr)) / (h * vr) ** 2 for h in hs]
    return (4 * D[1] - D[0]) / 3, D


def to_real(zc, idx_x, idx_y):
    r = np.zeros(S.C.n)
    for k, z in zip(range(len(idx_x)), zc):
        r[idx_x[k]] = z.real; r[idx_y[k]] = z.imag
    return r / np.linalg.norm(r)


e_col_full = np.zeros(S.C.n); e_col_full[col] = Uc_full[:, 0]
e_col_herm = to_real(Uh[:, 0], Xi, Yi)
h = U4[:, 0]
e_light = R.real_dir(h, ix)
dcol_full, Dcf = d2dir(e_col_full)
dcol_herm, Dch = d2dir(e_col_herm)
dl, Dl = d2dir(e_light)
dcol_full /= vr ** 2; dcol_herm /= vr ** 2; dl /= vr ** 2
res['iv'] = dict(mu_e=mu_e, v=v, lam_col_full=lam_col_full, lam_col_herm=lam_col_herm, lam_light=lam_light,
                 Delta_tree_full=lam_col_full - lam_light, Delta_tree_herm=lam_col_herm - lam_light,
                 dcol_full=dcol_full, dcol_herm=dcol_herm, dlight=dl,
                 Delta_CW_full=(lam_col_full + dcol_full) - (lam_light + dl),
                 Delta_CW_herm=(lam_col_herm + dcol_herm) - (lam_light + dl),
                 steps=dict(col_full=[x / vr ** 2 for x in Dcf], col_herm=[x / vr ** 2 for x in Dch], light=[x / vr ** 2 for x in Dl]),
                 record=rc['iv'])
print(f'(9) (iv) at mu* {mu_e:.4e}: lam_col full {lam_col_full:.6f} / Hermitian-only {lam_col_herm:.6f} (coloured hol. '
      f'block max {res["iv_col_hol_max"]:.2e}); lam_light {lam_light:.6f}; dcol {dcol_full:+.6f} / {dcol_herm:+.6f}; dlight '
      f'{dl:+.6f}; Delta_iv tree {lam_col_full - lam_light:+.6f} / {lam_col_herm - lam_light:+.6f}; CW '
      f'{res["iv"]["Delta_CW_full"]:+.6f} / {res["iv"]["Delta_CW_herm"]:+.6f}  (record tree {rc["iv"]["Delta_iv_tree"]:+.6f}, '
      f'CW {rc["iv"]["Delta_iv_CW"]:+.6f})')
# ---------------- (11) a0
tau = np.load(R.GLMF / 'glt' / 'glt_tau.npy')
b191 = pickle.load(open(R.VEND / 'basis_191.pkl', 'rb'))
b83 = pickle.load(open(R.GLMF / 'gls' / 'basis_sigma_pq.pkl', 'rb'))
res['a0_basis_identical_first83'] = bool(b191[:83] == b83)
a0 = lambda c: float(c[:R.NN] @ tau / (16 * math.pi * 248))
res['a0_cN'] = a0(cN)
c_m = sdh.sol(math.log(R.MR))
res['a0_mR'] = a0(c_m); res['a0_mustar'] = a0(c_e)
ts = np.linspace(math.log(R.MR), math.log(H['Lb']), 9)
res['a0_path'] = [(float(math.exp(t)), a0(sdh.sol(t))) for t in ts]
print(f'(11) a0: basis first 83 identical to GL-S basis: {res["a0_basis_identical_first83"]}; a0(cN) {res["a0_cN"]:.6f} '
      f'(250/(16 pi) = {250 / (16 * math.pi):.6f}); a0(m_R) {res["a0_mR"]:.5f}; a0(mu*) {res["a0_mustar"]:.5f}; along the run '
      + ', '.join(f'{m:.2e}: {a:.4f}' for m, a in res['a0_path']))
R.jdump(res, HERE / 'rb7_checks.json')
