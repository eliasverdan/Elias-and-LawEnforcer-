"""psg2_quartic.py -- Test PSG part PSG-2: quartic order (31 Oct 2026).

(1) Dimension of the PS-invariant real quartics of degree (2,2) in (H, Hbar) on Sym^2(C^8):
    numerically, the rank of the evaluation matrix of the 576 index contractions (sigma, tau) in S_4 x S_4 of
    h h hbar hbar (colour indices permuted by sigma, weak by tau) on 400 random points (seed 31201); these span the
    invariants because SU(4) x SU(2) tensor invariants of this degree are delta contractions (epsilon pairs reduce to
    deltas).  By characters: (1/|W|) int_T |chi_{S^2 V}|^2 |Delta|^2 on an exact Fourier grid.
(2) A real basis: the su(8)-aligned functions of G = H H^dag (t^2, tr G^2, tr G_A^2, tr G_B^2) and 9 more contraction
    real/imaginary parts chosen greedily.  Decomposition of the generator-insertion quartics (sums over the PS
    generators, standard normalisation; su(2)_L drops out at phi = 0), computed on the 16-dim R + Rb block.
(3) Li direction and eta for each, and the global fixed-norm minimum of +Q and -Q (200 starts, analytic gradients).
(4) The D5-selecting bounded cone within the span of the generator-insertion quartics, with and without the fermion
    single trace at its physical sign: cutting-plane LP (constraints Q(H_j) - Q(D5) >= t (3 - q - pA - pB)(H_j),
    Q(D5) = 1) followed by multistart verification of the LP optimum.
Run:  python psg2_quartic.py   (writes psg2_output.txt, psg2_output.json)
"""
import numpy as np, io, os, sys, json, itertools, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import psg_common as pc
from scipy.optimize import minimize, linprog

buf = io.StringIO()
def say(s=''):
    print(s, flush=True); buf.write(s + '\n')
base = os.path.dirname(os.path.abspath(__file__))
OUT = {}

# ---------------- (1a) numeric dimension
perms = list(itertools.permutations(range(4)))
COL, WK = 'abcd', 'efgh'
def pat(sig, tau):
    h1 = COL[0] + WK[0] + COL[1] + WK[1]; h2 = COL[2] + WK[2] + COL[3] + WK[3]
    b1 = COL[sig[0]] + WK[tau[0]] + COL[sig[1]] + WK[tau[1]]
    b2 = COL[sig[2]] + WK[tau[2]] + COL[sig[3]] + WK[tau[3]]
    return h1, h2, b1, b2
PATS = [pat(s, t) for s in perms for t in perms]
rng = np.random.default_rng(31201)
NPT = 400
pts = [pc.rand_H(rng) * rng.uniform(0.6, 1.4) for _ in range(NPT)]
hs = np.array([H.reshape(4, 2, 4, 2) for H in pts])
hbs = hs.conj()
t0 = time.time()
EV = np.empty((NPT, len(PATS)), complex)
for k, (h1, h2, b1, b2) in enumerate(PATS):
    EV[:, k] = np.einsum(f'z{h1},z{h2},z{b1},z{b2}->z', hs, hs, hbs, hbs, optimize=True)
sv = np.linalg.svd(EV, compute_uv=False)
rank_c = int(np.sum(sv > 1e-9 * sv[0]))
RE = np.hstack([EV.real, EV.imag])
svr = np.linalg.svd(RE, compute_uv=False)
rank_r = int(np.sum(svr > 1e-9 * svr[0]))
say(f'(1a) 576 contractions on {NPT} points: complex rank {rank_c}, real rank of (Re, Im) parts {rank_r} '
    f'(gap: s_{rank_r} = {svr[rank_r-1]:.2e}, s_{rank_r+1} = {svr[rank_r]:.2e}) [{time.time()-t0:.0f}s]')

# ---------------- (1b) characters
def char_count(Ngrid=24):
    th = 2 * np.pi * np.arange(Ngrid) / Ngrid
    t1, t2, t3, ph = np.meshgrid(th, th, th, th, indexing='ij')
    t4 = -(t1 + t2 + t3)
    z = [np.exp(1j * t) for t in (t1, t2, t3, t4)]; u = np.exp(1j * ph)
    wts = [zi * us for zi in z for us in (u, 1 / u)]             # weights of C^4 (x) C^2
    chiV = sum(wts[i] * wts[j] for i in range(8) for j in range(i, 8))
    wts2 = [w ** 2 for w in wts]
    chiV2 = sum(wts2[i] * wts2[j] for i in range(8) for j in range(i, 8))   # chi_V(g^2)
    chiS2 = 0.5 * (chiV ** 2 + chiV2)
    Delta2 = np.ones_like(t1)
    for i in range(4):
        for j in range(i + 1, 4):
            Delta2 = Delta2 * np.abs(z[i] - z[j]) ** 2
    Delta2 = Delta2 * np.abs(u - 1 / u) ** 2
    return float(np.real(np.mean(np.abs(chiS2) ** 2 * Delta2)) / (24 * 2))
cc24, cc32 = char_count(24), char_count(32)
say(f'(1b) characters: dim (S^2 V (x) S^2 V*)^PS = {cc24:.6f} (grid 24^4), {cc32:.6f} (grid 32^4); '
    f'hand decomposition S^2[(10,3)+(6,1)] = (35,5)+(35,1)+(20\',5)+2(20\',1)+2(45,3)+(15,3)+(1,1) -> 1+1+1+4+4+1+1 = 13')
OUT['dim'] = dict(rank_complex=rank_c, rank_real=rank_r, characters=[cc24, cc32])

# ---------------- (2) real basis: aligned first, then greedy
def aligned_vals(H):
    G = H @ pc.dag(H); t = np.real(np.trace(G))
    g4 = G.reshape(4, 2, 4, 2); GA = np.einsum('iaja->ij', g4); GB = np.einsum('iaib->ab', g4)
    return np.array([t * t, np.real(np.trace(G @ G)), np.real(np.trace(GA @ GA)), np.real(np.trace(GB @ GB))])
ALV = np.array([aligned_vals(H) for H in pts])
# identify aligned functions among the real contraction columns
def match_col(v):
    for k in range(RE.shape[1]):
        if np.allclose(RE[:, k], v, rtol=1e-10, atol=1e-12): return k
    return None
al_cols = [match_col(ALV[:, i]) for i in range(4)]
chosen = list(al_cols)
cur = RE[:, chosen]
for k in range(RE.shape[1]):
    if len(chosen) == rank_r: break
    trial = np.hstack([cur, RE[:, [k]]])
    s = np.linalg.svd(trial, compute_uv=False)
    if s[-1] > 1e-8 * s[0]:
        chosen.append(k); cur = trial
BASIS = [(k % len(PATS), 'Re' if k < len(PATS) else 'Im') for k in chosen]
BV = RE[:, chosen]
say(f'(2) aligned functions t^2, trG^2, trG_A^2, trG_B^2 are contraction columns {al_cols}; basis of {len(chosen)} real '
    f'functions: 4 aligned + {len(chosen) - 4} non-aligned contractions (cond {np.linalg.cond(BV):.1e})')

# fast evaluation + Wirtinger gradient of the basis functions.  With v = h (x) h (4096 entries, slots
# (i1,a1,i2,a2,i3,a3,i4,a4)), a contraction is P = <Pi v, v>, (Pi v)[X] = v[pi(X)], pi permuting colour slots by
# sigma and weak slots by tau.  Re P = v^dag K v with K = (Pi + Pi^T)/2, Im P with K = (Pi^T - Pi)/(2i); for
# Q = v^dag K v, dQ = 2 Re <K v, dv>, so Z = W hbar + W^T hbar with W = K v as a 64 x 64 matrix.
_ix = np.indices((4, 2, 4, 2, 4, 2, 4, 2)).reshape(8, -1)
def _perm_index(sig, tau):
    cols = [_ix[0], _ix[2], _ix[4], _ix[6]]; wks = [_ix[1], _ix[3], _ix[5], _ix[7]]
    tgt = [cols[sig[0]], wks[tau[0]], cols[sig[1]], wks[tau[1]], cols[sig[2]], wks[tau[2]], cols[sig[3]], wks[tau[3]]]
    idx = np.ravel_multi_index(tgt, (4, 2, 4, 2, 4, 2, 4, 2))
    inv = np.empty_like(idx); inv[idx] = np.arange(idx.size)
    return idx, inv
PERM_SPEC = [(s, t) for s in perms for t in perms]
BIDX = [(_perm_index(*PERM_SPEC[k]), part) for (k, part) in BASIS]
def basis_val_grad(H):
    h = H.reshape(64); v = np.outer(h, h).ravel(); hb = h.conj()
    vals = np.empty(len(BASIS)); Zs = np.empty((len(BASIS), 8, 8), complex)
    for n, ((idx, inv), part) in enumerate(BIDX):
        if part == 'Re': W = 0.5 * (v[idx] + v[inv])
        else: W = (v[inv] - v[idx]) / 2j
        vals[n] = np.real(np.vdot(v, W))
        Wm = W.reshape(64, 64)
        Zs[n] = (Wm @ hb + Wm.T @ hb).reshape(8, 8)
    return vals, Zs
_chk = basis_val_grad(pts[5])[0]
say(f'    gather-based basis evaluation vs einsum columns: max dev {np.max(np.abs(_chk - BV[5])):.1e}')

# ---------------- generator-insertion quartics on the 16-dim R + Rb block
R16 = [np.block([[A, np.zeros((8, 8))], [np.zeros((8, 8)), A.conj()]]) for A in pc.A_ACT]
def D16(H):
    return np.block([[np.zeros((8, 8)), H], [pc.dag(H), np.zeros((8, 8))]])
def gen_quartics(H):
    D = D16(H); D2 = D @ D; D3 = D2 @ D
    out = {}
    out['g1 sum_a Tr(T D^2 T D^2)'] = sum(np.trace(t @ D2 @ t @ D2) for t in R16)
    out['g2 sum_a Tr(T D T D^3)'] = sum(np.trace(t @ D @ t @ D3) for t in R16)
    TT = [[ta @ tb for tb in R16] for ta in R16]
    out['g3 sum_ab Tr(TaTb D TbTa D^2) [as listed]'] = sum(np.trace(TT[a][b] @ D @ TT[b][a] @ D2) for a in range(18) for b in range(18))
    out["g3' sum_ab Tr(TaTb D^2 TbTa D^2)"] = sum(np.trace(TT[a][b] @ D2 @ TT[b][a] @ D2) for a in range(18) for b in range(18))
    out["g3'' sum_ab Tr(TaTb D TbTa D^3)"] = sum(np.trace(TT[a][b] @ D @ TT[b][a] @ D3) for a in range(18) for b in range(18))
    TD = [t @ D for t in R16]
    out['g4 sum_ab Tr(Ta D Tb D Ta D Tb D)'] = sum(np.trace(TD[a] @ TD[b] @ TD[a] @ TD[b]) for a in range(18) for b in range(18))
    MV = pc.MV2(H)
    out['g5 tr M_V^4'] = np.trace(MV @ MV)
    out['g6 (tr M_V^2)^2'] = np.trace(MV) ** 2
    Kab = np.array([[np.trace(ta @ D @ tb @ D) for tb in R16] for ta in R16])
    out["g7' sum_ab (Tr Ta D Tb D)^2 [invariant completion]"] = np.sum(Kab * Kab)
    return out
def g7_listed(H):
    D = D16(H); return np.real(sum(np.trace(t @ D @ t @ D) ** 2 for t in R16))
# the listed sum_a (Tr T_a D T_a D)^2 is quartic in T_a: not basis independent, hence not PS-invariant
from scipy.linalg import expm
_r7 = np.random.default_rng(31207)
_A = sum(_r7.normal() * a for a in pc.A_ACT); _W = expm(0.8 * _A); _H7 = pts[7]
say(f'    listed g7 = sum_a (Tr T_a D T_a D)^2: g7(H) = {g7_listed(_H7):.6f}, g7(W H W^T) = {g7_listed(_W @ _H7 @ _W.T):.6f}'
    f' -> not PS-invariant (a quartic sum over a generator basis is not Ad-invariant); replaced by its invariant completion')
# check the 16-dim reduction against the 32-dim module for one point (Q1 and g1)
Ht = pts[0]
D32 = pc.D_of(Ht)
q1_32 = sum(np.trace(t @ D32 @ t @ D32) for t in pc.RHO_PS); q1_16 = sum(np.trace(t @ D16(Ht) @ t @ D16(Ht)) for t in R16)
g1_32 = sum(np.trace(t @ D32 @ D32 @ t @ D32 @ D32) for t in pc.RHO_PS)
say(f'    16-dim block reduction: Q1 {abs(q1_32 - q1_16):.1e}, g1 {abs(g1_32 - gen_quartics(Ht)["g1 sum_a Tr(T D^2 T D^2)"]):.1e}')
GQ = {}
sub = list(range(0, NPT, 2))[:150]
for i in sub:
    for nm, v in gen_quartics(pts[i]).items():
        GQ.setdefault(nm, []).append(v)
dec = {}
say('(2) decomposition in the basis [t^2, trG^2, trG_A^2, trG_B^2 | 9 non-aligned]; imaginary part; residual; '
    'aligned? (residual of the fit on the 4 aligned functions)')
for nm, vals in GQ.items():
    vals = np.array(vals)
    im = np.max(np.abs(vals.imag)); vr = vals.real
    A = BV[sub]
    coef, *_ = np.linalg.lstsq(A, vr, rcond=None)
    resid = np.max(np.abs(A @ coef - vr)) / max(1e-300, np.max(np.abs(vr)))
    ca, *_ = np.linalg.lstsq(A[:, :4], vr, rcond=None)
    resa = np.max(np.abs(A[:, :4] @ ca - vr)) / max(1e-300, np.max(np.abs(vr)))
    dec[nm] = dict(coef=coef.tolist(), imag=float(im), resid=float(resid), aligned_resid=float(resa),
                   aligned_coef=ca.tolist(), zero=bool(np.max(np.abs(vr)) < 1e-12))
    say(f'  {nm:42s}: max|Im| {im:.1e}; resid {resid:.1e}; aligned-fit resid {resa:.1e}'
        + ('  -> identically 0 (odd in D)' if np.max(np.abs(vr)) < 1e-12 else
           (f'  -> su(8)-aligned: {np.round(ca, 6).tolist()}' if resa < 1e-9 else '  -> not aligned')))
# span of the generator-insertion quartics
names_even = [nm for nm in GQ if not dec[nm]['zero']]
Cmat = np.array([dec[nm]['coef'] for nm in names_even])
sv_span = np.linalg.svd(Cmat, compute_uv=False)
span_dim = int(np.sum(sv_span > 1e-8 * sv_span[0]))
Cal = np.vstack([Cmat, np.eye(13)[:4]])
span_dim_al = int(np.sum(np.linalg.svd(Cal, compute_uv=False) > 1e-8))
say(f'    span of the {len(names_even)} nonzero generator-insertion quartics: dim {span_dim} of 13; with the 4 aligned '
    f'functions: {span_dim_al}')
OUT['decomposition'] = dec; OUT['span_dim'] = span_dim; OUT['span_dim_with_aligned'] = span_dim_al

# ---------------- (3) Li direction, eta, global minima
refs = pc.ref_points()
import scipy.sparse as sps
_ar = np.arange(4096)
def make_K(coef):
    """sparse Hermitian kernel K = sum_k coef_k K_k on v = h (x) h"""
    rows, cols, dat = [], [], []
    for c_k, ((idx, inv), part) in zip(coef, BIDX):
        if c_k == 0: continue
        if part == 'Re':
            rows += [_ar, _ar]; cols += [idx, inv]; dat += [np.full(4096, 0.5 * c_k, complex)] * 2
        else:
            rows += [_ar, _ar]; cols += [inv, idx]; dat += [np.full(4096, c_k / 2j), np.full(4096, -c_k / 2j)]
    return sps.csr_matrix((np.concatenate(dat), (np.concatenate(rows), np.concatenate(cols))), shape=(4096, 4096))
def Qval_grad(H, K):
    h = H.reshape(64); v = np.outer(h, h).ravel(); W = K @ v; hb = h.conj()
    Wm = W.reshape(64, 64)
    return float(np.real(np.vdot(v, W))), (Wm @ hb + Wm.T @ hb).reshape(8, 8)
def obj(y, K):
    ny = np.linalg.norm(y); x = y / ny
    val, Z = Qval_grad(pc.H_of_x(x), K)
    g = pc.grad_x(Z)
    return val, (g - (g @ x) * x) / ny
def classify(Hh):
    t2 = pc.takagi2(Hh); q, pA, pB = pc.purities(Hh)
    return dict(rank=int(np.sum(t2 > 1e-3 * t2[0])), s=pc.sextet_fraction(Hh), q=q, pA=pA, pB=pB)
def global_min(coef, nst, seed):
    r = np.random.default_rng(seed); best = None; vals = []; K = make_K(coef)
    for _ in range(nst):
        res = minimize(obj, pc.x_of_H(pc.rand_H(r)), args=(K,), jac=True, method='L-BFGS-B',
                       options=dict(maxiter=2000, ftol=1e-14, gtol=1e-10))
        vals.append(res.fun)
        if best is None or res.fun < best[0]: best = (res.fun, res.x / np.linalg.norm(res.x))
    vals = np.array(vals)
    return best[0], pc.H_of_x(best[1]), int(np.sum(vals < best[0] + 1e-8 * max(1, abs(best[0]))))
# gradient sanity check
cf = np.random.default_rng(3).normal(size=13); y = pc.x_of_H(pts[1]); Kc = make_K(cf)
v0, g0 = obj(y, Kc); num = np.array([(obj(y + 1e-6 * e, Kc)[0] - obj(y - 1e-6 * e, Kc)[0]) / 2e-6 for e in np.eye(72)])
say(f'(3) kernel check: Q value vs basis sum {abs(v0 - cf @ basis_val_grad(pc.H_of_x(y / np.linalg.norm(y)))[0]):.1e}; '
    f'gradient vs finite differences: max dev {np.max(np.abs(g0 - num)):.1e}')
basis_ref = {nm: basis_val_grad(Hh)[0] for nm, Hh in refs.items()}
LI = {}
say('    values at unit norm (D5, S8, S-inv dec, rank-2 T, E, sextet Pf!=0) and global minima of +Q and -Q (200 starts):')
for nm in names_even:
    coef = np.array(dec[nm]['coef'])
    rv = {k: float(coef @ basis_ref[k]) for k in refs}
    eta = rv['E'] - rv['D5']
    line = (f'  {nm:38s}: D5 {rv["D5"]:+.4f} S8 {rv["S8"]:+.4f} Sdec {rv["S-inv decuplet"]:+.4f} T {rv["rank-2 colour T"]:+.4f}'
            f' E {rv["E"]:+.4f} sext {rv["sextet Pf!=0"]:+.4f}; Li(+Q) vs S8: {"D5 lower" if rv["S8"] > rv["D5"] else "S8 lower"}; '
            f'eta(+Q) {eta:+.4f}')
    say(line)
    rec = dict(ref=rv, eta=eta)
    for sg in (+1, -1):
        t0 = time.time()
        vmin, Hb, nh = global_min(sg * coef, 200, 31401 + names_even.index(nm) * 10 + (sg > 0))
        cl = classify(Hb)
        say(f'      min of {"+" if sg > 0 else "-"}Q: {vmin:+.5f} (D5 gives {sg * rv["D5"]:+.5f}); hits {nh}/200; rank {cl["rank"]}, '
            f's {cl["s"]:.3f}, (q,pA,pB) ({cl["q"]:.3f},{cl["pA"]:.3f},{cl["pB"]:.3f}); '
            f'{"D5 orbit" if abs(vmin - sg * rv["D5"]) < 1e-6 and cl["rank"] == 1 and cl["s"] < 1e-4 else "not D5"} [{time.time()-t0:.0f}s]')
        rec['min' + ('+' if sg > 0 else '-')] = dict(v=vmin, cls=cl, hits=nh)
    LI[nm] = rec
OUT['li_eta'] = LI
json.dump(OUT, open(os.path.join(base, 'psg2_output.json'), 'w'), indent=1, default=str)
open(os.path.join(base, 'psg2_output.txt'), 'w').write(buf.getvalue())

# ---------------- (4) the D5-selecting bounded cone within the span: cutting-plane LP
def dist5(H):
    q, pA, pB = pc.purities(H); return 3 - q - pA - pB
D5 = refs['D5']
b5 = basis_val_grad(D5)[0]
# sample points: references, random, and near-D5 points (transverse perturbations)
rs = np.random.default_rng(31501)
samp = [Hh for k, Hh in refs.items() if k != 'D5'] + [pc.rand_H(rs) for _ in range(600)]
for _ in range(300):
    X = pc.rand_H(rs); eps = 10 ** rs.uniform(-2, -0.3)
    Hn = D5 + eps * X; samp.append(Hn / np.linalg.norm(Hn))
def lp_cone(span_coefs, extra=None, rounds=6, nver=60):
    """maximise t over c (|c_i| <= 1 in the span coordinates): Q_c(H) - Q_c(D5) >= t d(H), Q_c(D5) = 1.
    extra: fixed basis-coordinate vector added to Q_c (the fermion single trace)."""
    S = np.array(span_coefs)                     # (m, 13): rows = span generators in basis coordinates
    ex = np.zeros(13) if extra is None else extra
    pts_ = list(samp); hist = []
    for rd in range(rounds):
        Bv = np.array([basis_val_grad(H)[0] for H in pts_]); dd = np.array([dist5(H) for H in pts_])
        # variables (c_1..c_m, t); maximise t
        m = S.shape[0]
        A_ub = np.hstack([-(Bv - b5) @ S.T, dd[:, None]])          # -(Q(H)-Q(D5)) + t d <= ex-part
        b_ub = (Bv - b5) @ ex
        A_eq = np.hstack([(S @ b5)[None, :], [[0.0]]]); b_eq = [1.0 - ex @ b5]
        res = linprog(np.r_[np.zeros(m), -1.0], A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                      bounds=[(-1, 1)] * m + [(None, 1.0)], method='highs')
        if not res.success:
            hist.append(('infeasible', res.message)); return dict(status='LP infeasible', hist=hist)
        c = res.x[:m]; t = res.x[m]; coef = S.T @ c + ex
        # verify globally
        r = np.random.default_rng(31601 + rd); new = []
        vbest = None; Kv = make_K(coef)
        for _ in range(nver):
            rr = minimize(obj, pc.x_of_H(pc.rand_H(r)), args=(Kv,), jac=True, method='L-BFGS-B',
                          options=dict(maxiter=2000, ftol=1e-14, gtol=1e-10))
            Hh = pc.H_of_x(rr.x / np.linalg.norm(rr.x))
            if rr.fun < 1.0 - 1e-7 and dist5(Hh) > 1e-6: new.append(Hh)
            vbest = rr.fun if vbest is None else min(vbest, rr.fun)
        hist.append(dict(round=rd, t=float(t), c=c.tolist(), verified_min=float(vbest), n_violators=len(new)))
        if t <= 1e-9: return dict(status='EMPTY (t <= 0 on the sampled constraints)', t=float(t), hist=hist)
        if not new: return dict(status='NONEMPTY (verified)', t=float(t), c=c.tolist(), coef=coef.tolist(), hist=hist)
        pts_ += new
    return dict(status='UNDECIDED after rounds', hist=hist)
span_rows = [dec[nm]['coef'] for nm in names_even]
singletrace = np.zeros(13); singletrace[1] = 1.0     # tr G^2 = tr (H H^dag)^2 at weight 1
say('(4) D5-selecting bounded cone (LP with cutting planes, then 60-start verification per round):')
cone = {}
for lab, ex in (('span of the 8 generator-insertion quartics (contains the 4 aligned ones, so adding the fermion '
                 'single trace tr G^2 at either sign does not change the cone)', None),):
    t0 = time.time(); r = lp_cone(span_rows, ex)
    cone[lab] = r
    say(f'  {lab}: {r["status"]}; t = {r.get("t", float("nan")):.3e} [{time.time()-t0:.0f}s]')
    for hh in r.get('hist', []):
        if isinstance(hh, dict):
            say(f'     round {hh["round"]}: t = {hh["t"]:.3e}, verified min {hh["verified_min"]:.6f} (Q(D5) = 1), '
                f'violators {hh["n_violators"]}')
    if 'c' in r:
        say(f'     coefficients on {names_even}: {np.round(r["c"], 4).tolist()}')
OUT['cone'] = cone
# (4b) the principled member at quartic order: the a4 quartic of S_w, Q_w = tr G^2 + 3 w tr M_V^4 (times f(0)/2)
say('(4b) the a4 quartic of S_w: Q_w = tr G^2 + 3 w tr M_V^4 (the fermion single trace at its physical sign + w x the '
    'vector quartic):')
cg5 = np.array(dec['g5 tr M_V^4']['coef'])
ex1 = np.zeros(13); ex1[1] = 1.0
vD5 = {k: float(ex1 @ basis_ref[k]) for k in refs}; v5 = {k: float(cg5 @ basis_ref[k]) for k in refs}
w_li = -(vD5['S8'] - vD5['D5']) / (3 * (v5['S8'] - v5['D5']))
w_bd = -vD5['D5'] / (3 * v5['D5'])
w_eta = None
say(f'     Li vs S8 needs w < {w_li:+.6f}; Q_w(D5) > 0 (bounded at D5) needs w > {w_bd:+.6f}; '
    f'eta = 3 w (tr M_V^4(E) - tr M_V^4(D5)) = 3 w ({v5["E"] - v5["D5"]:+.6f}) > 0 iff w < 0')
fam = {}
for w in (-0.05, -0.1, -0.2, -0.5):
    coef = ex1 + 3 * w * cg5
    vmin, Hb, nh = global_min(coef, 200, 31701 + int(100 * -w))
    cl = classify(Hb); qd5 = float(coef @ basis_ref['D5'])
    fam[str(w)] = dict(vmin=vmin, QD5=qd5, cls=cl, hits=nh)
    say(f'     w = {w:+.2f}: Q_w(D5) = {qd5:+.4f}; global min {vmin:+.5f} ({nh}/200 hits), rank {cl["rank"]}, s {cl["s"]:.3f},'
        f' (q,pA,pB) ({cl["q"]:.3f},{cl["pA"]:.3f},{cl["pB"]:.3f}); '
        f'{"D5 orbit" if abs(vmin - qd5) < 1e-6 and cl["rank"] == 1 and cl["s"] < 1e-4 else "not D5"}; '
        f'{"bounded" if vmin > 0 else "UNBOUNDED (negative quartic on the sphere)"}')
OUT['a4_family'] = dict(w_li=w_li, w_bounded=w_bd, runs=fam)
json.dump(OUT, open(os.path.join(base, 'psg2_output.json'), 'w'), indent=1, default=str)
open(os.path.join(base, 'psg2_output.txt'), 'w').write(buf.getvalue())
say('done')
open(os.path.join(base, 'psg2_output.txt'), 'w').write(buf.getvalue())
