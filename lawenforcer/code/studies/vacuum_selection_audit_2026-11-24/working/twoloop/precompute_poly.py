"""Two-loop quartic beta function of the W1 model as an explicit polynomial on the 13-dimensional PQ-neutral,
parity-even coupling subspace (GL-C deviation D1's subspace), built from GL-C's validated functional (twoloop.py,
read-only). Every named part of the Luo-Wang-Xiao functional is homogeneous in (c, g^2, Yukawa^2):
   Lbar3: c^3 | L2Y: c^2 Y^2 | L2S, L2g: c^2 g^2 | Hlam: c Y^4 | Alam, Abarlam: c g^4 | H6: Y^6 | HSF: g^2 Y^4 |
   BY: g^4 Y^2 | A6, AS, Ag: g^6 | wave-function Q: 1/2 Lambda^2 (c^2), Y^4, g^2 Y^2, g^4 pieces.
All Yukawa-dependent pieces are additive over families. g_L = g_R = g_2 is assumed (parity).
The c-dependence is obtained exactly by linearity: V''' is linear in c, so the functional is evaluated on the basis
tensors V3^(k) of the 13 subspace directions; the coupling dependence by least squares on random coupling settings
onto the exact monomial lists (residuals stored). Output: poly13.npz. Usage: py -3.11 precompute_poly.py > precompute_poly.log"""
import sys, time, math
import numpy as np
import tl_paths
import glc_common as G
import twoloop as TL

sys.stdout.reconfigure(encoding='utf-8')
t0 = time.time()
NP = 28
m = G.Model(npts=NP, seed=606)
w = m.w; C = m.C; gd = m.gd; n = C.n
U = m.sym_basis(); r = U.shape[1]
assert r == 13
Xd = m.Vmat @ U                       # NP x 13
Pinv = np.linalg.pinv(Xd)             # 13 x NP
print('cond(Xd) =', np.linalg.cond(Xd), flush=True)
groups = m.groups; gsl = m.gslices
factors = [0, 1, 2]
rng = np.random.default_rng(2411)

def setting_objs(G4, G2, f, y):
    g = {'4': math.sqrt(G4), 'L': math.sqrt(G2), 'R': math.sqrt(G2)}
    gA = m.gA(g)
    Yf = [f * m.Yu['f'] + y * m.Yu['y']]
    C2S, C2Sf = TL.scalar_casimir(gd, gA); C2F = TL.fermion_casimir(gd, gA)
    inv = TL.yukawa_invariants(Yf, C2F, diag_only=True)
    return gA, Yf, inv, C2S, C2Sf, C2F

def monos(G4, G2, f, y):
    F = f * f; Y = y * y
    return dict(
        g2=np.array([G4 * G4, G4 * G2, G2 * G2]),
        g3=np.array([G4 ** 3, G4 * G4 * G2, G4 * G2 * G2, G2 ** 3]),
        y2=np.array([F * F, F * Y, Y * Y]),
        y3=np.array([F ** 3, F * F * Y, F * Y * Y, Y ** 3]),
        g1y2=np.array([G4 * F * F, G4 * F * Y, G4 * Y * Y, G2 * F * F, G2 * F * Y, G2 * Y * Y]),
        g2y1=np.array([G4 * G4 * F, G4 * G4 * Y, G4 * G2 * F, G4 * G2 * Y, G2 * G2 * F, G2 * G2 * Y]),
        q=np.array([G4 * G4, G4 * G2, G2 * G2, F * F, F * Y, Y * Y, G4 * F, G4 * Y, G2 * F, G2 * Y]))

PART_MONO = dict(Hlam='y2', Alam='g2', Abarlam='g2', H6='y3', HSF='g1y2', BY='g2y1', A6='g3', AS='g3', Ag='g3')
LIN = ['Hlam', 'Alam', 'Abarlam']; CON = ['H6', 'HSF', 'BY', 'A6', 'AS', 'Ag']
NS1, NS2 = 6, 16
S1 = [tuple(rng.uniform(0.5, 1.5, size=4)) for _ in range(NS1)]
S2 = [tuple(rng.uniform(0.5, 1.5, size=4)) for _ in range(NS2)]
O1 = [setting_objs(*s) for s in S1]; O2 = [setting_objs(*s) for s in S2]
M1 = [monos(*s) for s in S1]; M2 = [monos(*s) for s in S2]

# ---- point-independent: Lambda^2 quadratic form, Q monomials, Y2S and C2S group values
def lam2_form(which):
    out_ = np.zeros((3, r, r))
    for ix, X in enumerate(groups):
        e = np.eye(n)[[m.probe[X][which]]]
        lamT = np.array([G.V3Eval(w, U[:, k]).v3(e).reshape(-1) for k in range(r)])    # r x n^3
        out_[ix] = lamT @ lamT.T / 6.0
    return out_
L2a = lam2_form(0); L2b = lam2_form(2)
print('Lambda^2 quadratic form: probe spread', np.abs(L2a - L2b).max() / np.abs(L2a).max(), flush=True)
L2 = 0.5 * (L2a + L2b)                                 # [X, k, l]
Qvals = []; Qmon = []
for s, o, mo in zip(S2, O2, M2):
    gA, Yf, inv, C2S, C2Sf, C2F = o
    Q = TL.wavefunction_Q(gd, gA, inv, np.zeros((n, n)), C2S, C2Sf)
    assert np.abs(Q - np.diag(np.diag(Q))).max() < 1e-10
    Qvals.append(m.group_values(Q)); Qmon.append(mo['q'])
Qvals = np.array(Qvals); Qmon = np.array(Qmon)
Qc, *_ = np.linalg.lstsq(Qmon, Qvals, rcond=None)      # [mono10, X]
print('Q monomial fit residual', np.abs(Qmon @ Qc - Qvals).max() / np.abs(Qvals).max(), flush=True)
gA1 = m.gA({'4': 1.0, 'L': 1.0, 'R': 1.0})
C2F1 = TL.fermion_casimir(gd, gA1)
y2S = np.array([m.group_values(TL.yukawa_invariants([m.Yu[s]], C2F1, diag_only=True)['Y2S']) for s in ('f', 'y')])   # [s, X]
_, C2Sf1 = TL.scalar_casimir(gd, gA1)
c2S = np.array([m.group_values(C2Sf1[f]) for f in factors])                                                    # [factor, X]
print('Y2S group values per unit f, y:', y2S.tolist(), '; C2S per factor:', c2S.tolist(), flush=True)

# ---- per point
T3pt = np.zeros((NP, r, r, r)); S2pt = np.zeros((NP, 3, r, r)); G2pt = np.zeros((NP, 3, r, r))
linpt = {p: np.zeros((NP, NS1, r)) for p in LIN}
conpt = {p: np.zeros((NP, NS2)) for p in CON}
quadchk = 0.0
for ip in range(NP):
    phi = m.pts[ip]
    V3k = np.array([G.V3Eval(w, U[:, k]).v3(phi[None])[0] for k in range(r)])       # r x n x n x n
    V2k = 0.5 * np.einsum('kabc,c->kab', V3k, phi, optimize=True)
    Wk = V3k.reshape(r, n, n * n)
    for l in range(r):
        for mm in range(l, r):
            Glm = Wk[l] @ Wk[mm].T
            v = -0.5 * np.einsum('kef,ef->k', V2k, Glm, optimize=True)
            T3pt[ip, :, l, mm] = v; T3pt[ip, :, mm, l] = v
    del V3k, Wk
    for ix, X in enumerate(groups):
        sl = gsl[X]
        A = V2k[:, sl, :].reshape(r, -1)
        S2pt[ip, ix] = A @ A.T
    for A_ in range(gd.NA):
        XA = np.matmul(gd.t[A_][None], V2k)                         # r x n x n
        XAf = XA.reshape(r, -1); XAT = XA.transpose(0, 2, 1).reshape(r, -1)
        G2pt[ip, int(gd.factor[A_])] += XAf @ XAT.T
    ph = np.repeat(phi[None], r, axis=0)
    for js, (s, o) in enumerate(zip(S1, O1)):
        gA, Yf, inv, C2S, C2Sf, C2F = o
        _, parts = TL.functional_terms(ph, V2k, None, gd, gA, Yf, inv, C2S, C2F, return_parts=True)
        for p in LIN:
            linpt[p][ip, js] = parts[p]
        # check of the direct quadratic forms against the functional's own L2Y, L2S, L2g (diagonal k = l)
        G4, G2_, f, y = s
        y2 = f * f * y2S[0] + y * y * y2S[1]
        c2 = G4 * c2S[0] + G2_ * (c2S[1] + c2S[2])
        d = np.einsum('xkk->xk', S2pt[ip])
        l2y = -2 * TL.KAPPA * (y2 @ d); l2s = c2 @ d
        l2g = -3 * (np.array([G4, G2_, G2_]) @ np.einsum('xkk->xk', G2pt[ip]))
        for a_, b_ in ((l2y, parts['L2Y']), (l2s, parts['L2S']), (l2g, parts['L2g'])):
            quadchk = max(quadchk, np.abs(a_ - b_).max() / np.abs(b_).max())
    z = np.zeros((1, n, n))
    for js, o in enumerate(O2):
        gA, Yf, inv, C2S, C2Sf, C2F = o
        _, parts = TL.functional_terms(phi[None], z, None, gd, gA, Yf, inv, C2S, C2F, return_parts=True)
        for p in CON:
            conpt[p][ip, js] = parts[p][0]
    print(f'point {ip + 1}/{NP}: {time.time() - t0:.0f} s; quadratic-form check {quadchk:.1e}', flush=True)

# ---- monomial fits per point, then projection on the 13-dim coefficient space
out = dict(U=U, L2=L2, Qc=Qc, y2S=y2S, c2S=c2S, deg=w.deg, cN=w.cN)
res = {}
def proj(vals):
    """vals: (NP, ...) -> coefficient tensor (r, ...), relative residual of the 13-dim fit"""
    flat = vals.reshape(NP, -1)
    co = Pinv @ flat
    rr = np.linalg.norm(Xd @ co - flat) / max(np.linalg.norm(flat), 1e-300)
    return co.reshape((r,) + vals.shape[1:]), rr
out['T3'], res['T3'] = proj(T3pt)
out['S2'], res['S2'] = proj(S2pt)
out['G2'], res['G2'] = proj(G2pt)
for p in LIN:
    Mm = np.array([mo[PART_MONO[p]] for mo in M1])                   # NS1 x nmono
    flat = linpt[p].transpose(1, 0, 2).reshape(NS1, -1)
    co, *_ = np.linalg.lstsq(Mm, flat, rcond=None)
    res[p + '_mono'] = np.linalg.norm(Mm @ co - flat) / max(np.linalg.norm(flat), 1e-300)
    co = co.reshape(-1, NP, r).transpose(1, 0, 2)                    # NP x nmono x r
    out[p], res[p] = proj(co)                                        # r x nmono x r(k)
for p in CON:
    Mm = np.array([mo[PART_MONO[p]] for mo in M2])
    flat = conpt[p].T                                                # NS2 x NP
    co, *_ = np.linalg.lstsq(Mm, flat, rcond=None)
    res[p + '_mono'] = np.linalg.norm(Mm @ co - flat) / max(np.linalg.norm(flat), 1e-300)
    out[p], res[p] = proj(co.T)                                      # r x nmono
for k_, v_ in res.items():
    print(f'residual {k_}: {v_:.2e}')
out['quadchk'] = quadchk
out['res_names'] = np.array(list(res)); out['res_vals'] = np.array([res[k_] for k_ in res])
np.savez(tl_paths.HERE / 'poly13.npz', **out)
print(f'saved poly13.npz; done in {time.time() - t0:.0f} s')
