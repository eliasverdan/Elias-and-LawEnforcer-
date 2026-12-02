"""Task A: structural test of the 'protection' claim, by DIRECT evaluation of GL-C's two-loop functional (twoloop.py)
with the analytic norm-only potential V = lam (phi.phi)^2/4 = lam N^2 (N = Tr HR+HR + Tr HL+HL + Tr Phi+Phi).
No basis fit is involved in the evaluation. Pieces by coupling order (each named part of the functional is homogeneous):
  l3: Lbar3 + wf[1/2 Lambda^2]   l2g2: L2S + L2g      l1g4: Alam + Abarlam + wf[g^4]   g6: A6 + AS + Ag
  l2y2: L2Y                      l1y4: Hlam + wf[Y^4] y6: H6     l1g2y2: wf[g^2 Y^2]   g2y4: HSF   g4y2: BY
(wf[..] = (Q phi).grad V with the corresponding piece of the two-loop wave-function matrix Q.)
Usage: py -3.11 taskA.py <label>   label in generic, D0.3, D0.5681, S1e-5 ; writes taskA_<label>.npz and prints tables."""
import sys, math, time, json
import numpy as np
import tl_paths
import glc_common as G
import twoloop as TL
import tl_common as T

sys.stdout.reconfigure(encoding='utf-8')
label = sys.argv[1] if len(sys.argv) > 1 else 'generic'
t0 = time.time()
m = T.model(); w = m.w; C = m.C; gd = m.gd; n = C.n
rng = np.random.default_rng(1124)
LAM = 1.0
if label == 'generic':
    g = {'4': 0.9, 'L': 0.7, 'R': 1.1}
    fam = [{'f': 0.5, 'y': 0.3}, {'f': 0.8, 'y': 0.6}, {'f': 1.2, 'y': 0.9}]
else:
    g = dict(T.G0)
    pat = label[0]; fmax = float(label[1:])
    fam = T.fam0_of(fmax, pat)
gA = m.gA(g)
Yf = m.Yfams(fam)
C2S, C2Sf = TL.scalar_casimir(gd, gA); C2F = TL.fermion_casimir(gd, gA)
inv = TL.yukawa_invariants(Yf, C2F, diag_only=False)

# ---------------------------------------------------------------- wave-function matrix pieces
Lam2 = 2 * (n + 2) * LAM ** 2 * np.eye(n)
zero = np.zeros((n, n))
inv0 = dict(Y2S=zero, H2S=zero, Hb2S=zero, Y2FS=zero, Y2F=[np.zeros((16, 16))] * 3)
gA0 = np.zeros_like(gA)
Q_l = TL.wavefunction_Q(gd, gA0, inv0, Lam2, zero, C2Sf)
Q_g4 = TL.wavefunction_Q(gd, gA, inv0, zero, C2S, C2Sf)
inv_y4 = dict(inv0, H2S=inv['H2S'], Hb2S=inv['Hb2S'])
Q_y4 = TL.wavefunction_Q(gd, gA0, inv_y4, zero, zero, C2Sf)
inv_gy = dict(inv0, Y2FS=inv['Y2FS'])
Q_gy = TL.wavefunction_Q(gd, gA0, inv_gy, zero, zero, C2Sf)
Q_all = TL.wavefunction_Q(gd, gA, inv, Lam2, C2S, C2Sf)
print('wave-function Q split check:', np.abs(Q_l + Q_g4 + Q_y4 + Q_gy - Q_all).max(), '; Q group values (R, L, P):',
      'lam', m.group_values(Q_l), 'g4', m.group_values(Q_g4), 'y4', m.group_values(Q_y4), 'g2y2', m.group_values(Q_gy), flush=True)

def evaluate(X, lam=LAM, gA_=gA, Yf_=Yf, inv_=inv, C2S_=C2S, C2F_=C2F, Qs=None, chunk=8):
    """all pieces at unit directions X (B, n): dict piece -> (B,)"""
    Qs = Qs or dict(l=Q_l, g4=Q_g4, y4=Q_y4, gy=Q_gy)
    B = len(X); out = {}
    I = np.eye(n)
    for i0 in range(0, B, chunk):
        P = X[i0:i0 + chunk]; nb = len(P)
        p2 = np.sum(P * P, axis=1)
        V2 = lam * (p2[:, None, None] * I[None] + 2 * np.einsum('xa,xb->xab', P, P))
        V3 = 2 * lam * (np.einsum('ab,xc->xabc', I, P) + np.einsum('ac,xb->xabc', I, P) + np.einsum('bc,xa->xabc', I, P))
        _, parts = TL.functional_terms(P, V2, V3, gd, gA_, Yf_, inv_, C2S_, C2F_, return_parts=True)
        gradV = lam * p2[:, None] * P
        wfv = {k: np.einsum('xa,ab,xb->x', P, Q, gradV) for k, Q in Qs.items()}
        pc = dict(l3=parts['Lbar3'] + wfv['l'], l2g2=parts['L2S'] + parts['L2g'], l1g4=parts['Alam'] + parts['Abarlam'] + wfv['g4'],
                  g6=parts['A6'] + parts['AS'] + parts['Ag'], l2y2=parts['L2Y'], l1y4=parts.get('Hlam', 0 * p2) + wfv['y4'],
                  y6=parts.get('H6', 0 * p2), l1g2y2=wfv['gy'], g2y4=parts.get('HSF', 0 * p2), g4y2=parts.get('BY', 0 * p2))
        for k in ('A6', 'AS', 'Ag', 'Alam', 'Abarlam'):
            pc['part_' + k] = parts[k]
        for k, v in pc.items():
            out.setdefault(k, np.zeros(B))[i0:i0 + nb] = v
    return out

def shapes(X, gA_=gA, fam_=fam):
    """S_V (physical weights), its split by factor pair, S_F (physical) and unit S_F shapes; one-loop functional."""
    U = np.einsum('aij,bj->bai', gd.t, X); P = np.einsum('bai,bci->bac', U, U)
    g2 = gA_ ** 2; gg = np.outer(g2, g2)
    out = dict(SV=np.einsum('ac,bac->b', gg, P ** 2))
    fac = gd.factor
    for (a, b), nm in (((0, 0), 'S44'), ((0, 2), 'S4R'), ((2, 2), 'SRR'), ((0, 1), 'S4L'), ((1, 1), 'SLL'), ((1, 2), 'SLR')):
        blk = P[:, fac == a][:, :, fac == b]
        out[nm] = np.sum(blk ** 2, axis=(1, 2)) * (2.0 if a != b else 1.0)
    SF = np.zeros(len(X)); SFf = np.zeros(len(X)); SFy = np.zeros(len(X))
    for cp in fam_:
        Y = cp['f'] * m.Yu['f'] + cp['y'] * m.Yu['y']
        M = np.einsum('ba,aij->bij', X, Y); MMd = M @ np.conj(np.transpose(M, (0, 2, 1)))
        SF += np.real(np.einsum('bij,bji->b', MMd, MMd))
    M = np.einsum('ba,aij->bij', X, m.Yu['f']); MMd = M @ np.conj(np.transpose(M, (0, 2, 1)))
    out['SF1'] = np.real(np.einsum('bij,bji->b', MMd, MMd))
    out['SF'] = SF
    HRn = np.sum(X[:, m.gslices['R']] ** 2, axis=1) / 2; HLn = np.sum(X[:, m.gslices['L']] ** 2, axis=1) / 2
    Pn = np.sum(X[:, m.gslices['P']] ** 2, axis=1) / 2
    out['NR'] = HRn; out['NL'] = HLn; out['NP'] = Pn
    return out

def fit(v, cols):
    A = np.array(cols).T
    co, *_ = np.linalg.lstsq(A, v, rcond=None)
    r = v - A @ co
    dd = v - v.mean()
    return co, np.linalg.norm(r) / max(np.linalg.norm(v), 1e-300), np.linalg.norm(r) / max(np.linalg.norm(dd), 1e-300)

# ---------------------------------------------------------------- directions on the unit sphere of Delta_R
lib = T.library(C)
NR = 240
XR = np.zeros((NR, n)); XR[:, :60] = rng.normal(size=(NR, 60)); XR /= np.linalg.norm(XR, axis=1, keepdims=True)
sR = [(k, v) for k, v in lib.items() if k.startswith('R ') or k.startswith('D5 (R')]
ss = [(nm, x) for nm, x in T.structured_starts(C, rng, 4) if T.describe(C, x)['frac'][0] > 1 - 1e-9]
namesR = ['random'] * NR + [k for k, _ in sR] + ['s:' + nm for nm, _ in ss]
XRall = np.vstack([XR, np.array([v for _, v in sR]), np.array([x for _, x in ss])])
print(f'[{label}] Delta_R directions: {NR} random + {len(sR)} library + {len(ss)} structured random = {len(XRall)}; '
      f'couplings g {g}, fam {fam}', flush=True)
pcR = evaluate(XRall); shR = shapes(XRall)
print(f'evaluated in {time.time() - t0:.0f} s', flush=True)
one = np.ones(len(XRall))
PIECES = ['l3', 'l2g2', 'l2y2', 'l1g2y2', 'l1g4', 'l1y4', 'g6', 'g4y2', 'g2y4', 'y6']
rank5 = np.linalg.svd(np.array([one, shR['S44'], shR['S4R'], shR['SRR'], shR['SF1']]).T / np.sqrt(len(one)), compute_uv=False)
print('singular values of {1, S44, S4R, SRR, SF1} on the Delta_R sample:', np.round(rank5, 6).tolist())
VR5 = np.array([w.M.B.val(x)[:5] for x in XRall])
deg = w.deg
print('W1 basis elements 0-4 are the pure-R invariants:', deg[:5].tolist())
allcols = np.array([pcR[p] for p in PIECES]).T
print('rank of the 10 pieces on the sample (singular values, normalised):',
      np.round(np.linalg.svd(allcols / np.linalg.norm(allcols, axis=0, keepdims=True).clip(1e-300), compute_uv=False), 8).tolist())
print()
print('TABLE A2 (Delta_R unit sphere; lam = 1; values are the pieces of the two-loop functional x (16pi^2)^2).')
print(' rel = residual / |piece| ; rdd = residual / |piece - mean(piece)| (direction-dependent part).')
hdr = f"{'piece':8s} {'mean':>12s} {'std/|mean|':>11s} | {'{1}':>9s} | {'{1,SV}':>19s} | {'{1,SF}':>19s} | {'{1,SV,SF}':>19s} | {'{1,S44,S4R,SRR}':>19s} | {'5 R-invariants':>10s}"
print(hdr)
tab = {}
for p in PIECES:
    v = pcR[p]
    if np.abs(v).max() == 0:
        print(f'{p:8s} identically zero'); continue
    r1 = fit(v, [one]); r2 = fit(v, [one, shR['SV']]); r3 = fit(v, [one, shR['SF1']]); r4 = fit(v, [one, shR['SV'], shR['SF1']])
    r5 = fit(v, [one, shR['S44'], shR['S4R'], shR['SRR']])
    co5, *_ = np.linalg.lstsq(VR5, v, rcond=None); r6 = np.linalg.norm(VR5 @ co5 - v) / np.linalg.norm(v)
    tab[p] = dict(mean=v.mean(), blind=v.std() / abs(v.mean()), r1=r1[1], r2=r2[1:], r3=r3[1:], r4=r4[1:], r5=r5[1:], r6=r6,
                  co_SV=r2[0].tolist(), co_SF=r3[0].tolist(), co_SVSF=r4[0].tolist(), co_split=r5[0].tolist(), co_R5=co5.tolist())
    f2 = lambda r: f'{r[1]:.1e}/{r[2]:.1e}'
    print(f'{p:8s} {v.mean():12.5e} {v.std() / abs(v.mean()):11.2e} | {r1[1]:9.1e} | {f2(r2):>19s} | {f2(r3):>19s} | {f2(r4):>19s} | {f2(r5):>19s} | {r6:10.1e}')
print()
for p in ('l1g4', 'l1y4'):
    if p in tab:
        print(f'{p}: fit to {{1, SV}}: const {tab[p]["co_SV"][0]:.6f}, coefficient of SV {tab[p]["co_SV"][1]:.6f}; '
              f'fit to {{1, SF1}}: const {tab[p]["co_SF"][0]:.6f}, coefficient of SF1 {tab[p]["co_SF"][1]:.6f} (sum f^4 = {sum(cp["f"] ** 4 for cp in fam):.6f})')
for p in ('g6',):
    print(f'{p}: fit to {{1, S44, S4R, SRR}}: {np.round(tab[p]["co_split"], 5).tolist()}; sub-parts:')
    for k in ('A6', 'AS', 'Ag'):
        v = pcR['part_' + k]
        r2 = fit(v, [one, shR['SV']]); r5 = fit(v, [one, shR['S44'], shR['S4R'], shR['SRR']])
        print(f'    {k}: {{1,SV}} rdd {r2[2]:.1e}; {{1,S44,S4R,SRR}} rdd {r5[2]:.1e} coefficients {np.round(r5[0], 4).tolist()}')

# ---------------------------------------------------------------- scaling check of the split (3 points)
a_, b_, c_ = 1.7, 0.6, 1.3
gA_s = b_ * gA; Yf_s = [c_ * Y for Y in Yf]
C2S_s, C2Sf_s = TL.scalar_casimir(gd, gA_s); C2F_s = TL.fermion_casimir(gd, gA_s)
inv_s = TL.yukawa_invariants(Yf_s, C2F_s, diag_only=False)
Lam2_s = 2 * (n + 2) * (a_ * LAM) ** 2 * np.eye(n)
Qs_all = TL.wavefunction_Q(gd, gA_s, inv_s, Lam2_s, C2S_s, C2Sf_s)
Xs = XRall[:3]
pcs = evaluate(Xs, lam=a_ * LAM, gA_=gA_s, Yf_=Yf_s, inv_=inv_s, C2S_=C2S_s, C2F_=C2F_s,
               Qs=dict(l=Qs_all, g4=zero, y4=zero, gy=zero))
tot_s = sum(pcs[p] for p in PIECES)
POW = dict(l3=(3, 0, 0), l2g2=(2, 2, 0), l2y2=(2, 0, 2), l1g2y2=(1, 2, 2), l1g4=(1, 4, 0), l1y4=(1, 0, 4), g6=(0, 6, 0), g4y2=(0, 4, 2),
           g2y4=(0, 2, 4), y6=(0, 0, 6))
pred = sum(a_ ** POW[p][0] * b_ ** POW[p][1] * c_ ** POW[p][2] * pcR[p][:3] for p in PIECES)
print(f'\nscaling check (lam x{a_}, g x{b_}, Yukawa x{c_}): total functional vs sum of rescaled pieces, max rel. dev. '
      f'{np.abs(tot_s - pred).max() / np.abs(pred).max():.2e}')

# ---------------------------------------------------------------- full 128-dim space (item 4)
NF = 160
XF = rng.normal(size=(NF, n)); XF /= np.linalg.norm(XF, axis=1, keepdims=True)
# vary the norm fractions more widely than random points do
for i in range(NF):
    wR, wL, wP = rng.dirichlet([1, 1, 1])
    XF[i, :60] *= math.sqrt(wR) / np.linalg.norm(XF[i, :60]); XF[i, 60:120] *= math.sqrt(wL) / np.linalg.norm(XF[i, 60:120])
    XF[i, 120:] *= math.sqrt(wP) / np.linalg.norm(XF[i, 120:])
namesF = ['random'] * NF + list(lib)
XFall = np.vstack([XF, np.array(list(lib.values()))])
pcF = evaluate(XFall); shF = shapes(XFall)
oneF = np.ones(len(XFall))
NRf, NLf, NPf = shF['NR'], shF['NL'], shF['NP']
norms = [NRf ** 2, NLf ** 2, NPf ** 2, NRf * NLf, NRf * NPf, NLf * NPf]
split = [shF[k] for k in ('S44', 'S4R', 'SRR', 'S4L', 'SLL', 'SLR')]
V37 = np.array([w.M.B.val(x) for x in XFall])
print(f'\nTABLE A4 (full 128-dim unit sphere, {len(XFall)} directions incl. library; rel = residual/|piece|, rdd = residual/|piece - mean|)')
print(f"{'piece':8s} | {'{1}':>9s} | {'6 norm quartics':>19s} | {'norms+SV':>19s} | {'norms+SF':>19s} | {'norms+SV+SF':>19s} | {'norms+split SV':>19s} | {'37-basis':>9s}")
tabF = {}
for p in PIECES:
    v = pcF[p]
    if np.abs(v).max() == 0:
        print(f'{p:8s} identically zero'); continue
    r0 = fit(v, [oneF]); r1 = fit(v, norms); r2 = fit(v, norms + [shF['SV']]); r3 = fit(v, norms + [shF['SF']])
    r4 = fit(v, norms + [shF['SV'], shF['SF']]); r5 = fit(v, norms + split)
    co, *_ = np.linalg.lstsq(V37, v, rcond=None); r6 = np.linalg.norm(V37 @ co - v) / np.linalg.norm(v)
    tabF[p] = dict(r0=r0[1], r1=r1[1:], r2=r2[1:], r3=r3[1:], r4=r4[1:], r5=r5[1:], r6=r6, co_norms=r1[0].tolist(), co4=r4[0].tolist())
    f2 = lambda r: f'{r[1]:.1e}/{r[2]:.1e}'
    print(f'{p:8s} | {r0[1]:9.1e} | {f2(r1):>19s} | {f2(r2):>19s} | {f2(r3):>19s} | {f2(r4):>19s} | {f2(r5):>19s} | {r6:9.1e}')
print('coefficients on (N_R^2, N_L^2, N_P^2, N_R N_L, N_R N_P, N_L N_P) for the norm-only pieces (N = N_R + N_L + N_P = 1/2 on the unit sphere):')
for p in ('l3', 'l2g2', 'l2y2', 'l1g2y2'):
    if p in tabF:
        print(f'   {p}: {np.round(tabF[p]["co_norms"], 4).tolist()}')
for p in ('l1g4', 'l1y4'):
    if p in tabF:
        print(f'   {p}: norms + SV + SF fit: norm coefficients {np.round(tabF[p]["co4"][:6], 4).tolist()}, SV {tabF[p]["co4"][6]:.6f}, SF {tabF[p]["co4"][7]:.6f}')

np.savez(tl_paths.HERE / f'taskA_{label}.npz', XR=XRall, namesR=np.array(namesR), XF=XFall, namesF=np.array(namesF),
         **{'R_' + k: v for k, v in pcR.items()}, **{'F_' + k: v for k, v in pcF.items()},
         **{'shR_' + k: v for k, v in shR.items()}, **{'shF_' + k: v for k, v in shF.items()},
         g=np.array([g['4'], g['L'], g['R']]), fam=np.array([[cp['f'], cp['y']] for cp in fam]))
print(f'\nsaved taskA_{label}.npz; done in {time.time() - t0:.0f} s')
