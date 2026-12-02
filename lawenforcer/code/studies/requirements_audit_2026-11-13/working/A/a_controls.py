"""a_controls.py -- Test II-3F controls (BRIEF sec. 3.3 M1 (a)-(c)) and the validation of this test's own machinery.
Own code only (a_lib.py); the record's V1/V2 enter through c_record.npz written by a_c_record.py (the record's engine).
  C1 (= M1(c), part 2): my V1/V2 builder on the record's (P) datum: ranks 40 / 208; principal angles to the record's
     V1/V2; my U_PQ residuals at the record's three phases (record 0.7690, 0.7625, 0.8084).
  C2: the analytic form of V (REPORT_A sec. 2) equals the Dirac part of V2; V2 = V2_Dirac (+) V2_Majorana; the PS
     content of V2_Dirac (two (1,2,2), one (15,2,2)).
  C3 (= M1(a)): RS prop:doublet, one family: c_up - c_down = (Lambda^2/pi^2) int_0^{w^2/Lambda^2} f, exact numerics.
  C4 (= M1(b)): P2 A1, one-family (1+15,2,2) arena, all-left Weyl basis: up-up block eigenvalues {4 x16, 0 x48},
     up-down and down-down blocks 0.
  C5: the closed-form quadratic form (REPORT_A sec. 3) against finite differences of the exact density on random
     three-family directions in V, two cutoffs, w = 0.1, 0.5, 1.
"""
import sys
sys.dont_write_bytecode = True
import pathlib, json, time
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import a_lib as L

OUT = {}
def show(k, v):
    OUT[k] = v
    print(k, '=', v, flush=True)

t0 = time.time()
rng = np.random.default_rng(1311)
print('numpy', np.__version__)

# ------------------------------------------------------------------ C1
R = np.load(HERE / 'c_record.npz')
nf = 3
g3 = L.Geom(nf)
z = np.kron(np.eye(4)[3], np.eye(2)[0])
Krec = (np.kron(L.I4, np.kron(L.E_UP, R['Yu']) + np.kron(L.E_DN, R['Yd']))
        + np.kron(L.T15, np.kron(L.E_UP, R['Y15u']) + np.kron(L.E_DN, R['Y15d'])))
MR = np.kron(np.outer(z, z), R['F'])
D = g3.operator(K=Krec, MR=MR)
show('C1 my D_F equals the record datum D (max |diff|)', float(np.max(np.abs(D - R['D']))))
G1 = g3.v1_generators(D)
X1 = L.odd_coords_hs(g3, G1)
Q1, s1, r1 = L.orth_rows(X1)
show('C1 my rank V1 (cut 1e-10) and gap', [r1, float(s1[r1 - 1] / s1[r1]) if r1 < len(s1) else None])
# operators of an orthonormal V1 basis (rebuild operators from HS-isometric coordinates)
def ops_from_coords(Qcols, geom):
    n8 = geom.n8
    nk = n8 * n8
    out = []
    for col in Qcols.T:
        Kc = (col[:nk] + 1j * col[nk:2 * nk]) / 2.0
        MRc = (col[2 * nk:3 * nk] + 1j * col[3 * nk:4 * nk]) / L.SQ2
        MLc = (col[4 * nk:5 * nk] + 1j * col[5 * nk:6 * nk]) / L.SQ2
        Kc, MRc, MLc = Kc.reshape(n8, n8), MRc.reshape(n8, n8), MLc.reshape(n8, n8)
        X = geom.operator(K=Kc, MR=MRc)
        sl = geom.sl
        X[sl['aL'], sl['pL']] += MLc
        X[sl['pL'], sl['aL']] += MLc.conj().T
        out.append(X)
    return np.array(out)
V1ops = ops_from_coords(Q1, g3)
show('C1 reconstruction of V1 operators from coordinates (max coord residual)',
     float(np.max(np.abs(L.odd_coords_hs(g3, V1ops) - Q1.T))))
S2 = g3.v2_samples(V1ops, 2000, rng)
X2 = np.vstack([X1, L.odd_coords_hs(g3, S2)])
Q2, s2, r2 = L.orth_rows(X2)
S3 = g3.v2_samples(V1ops, 500, rng)
Q2e, s2e, r2e = L.orth_rows(np.vstack([X2, L.odd_coords_hs(g3, S3)]))
show('C1 my rank V2, gap, rank V2 + 500', [r2, float(s2[r2 - 1] / s2[r2]) if r2 < len(s2) else None, r2e])
hs = lambda K, M1, M2: np.concatenate([2.0 * L.rvec(K), L.SQ2 * L.rvec(M1), L.SQ2 * L.rvec(M2)], axis=-1)
Xrec1 = hs(R['K1'], R['MR1'], R['ML1'])
Xrec2 = hs(R['K2'], R['MR2'], R['ML2'])
Qr1, _, rr1 = L.orth_rows(Xrec1)
Qr2, _, rr2 = L.orth_rows(Xrec2)
show('C1 record V1/V2 ranks in my coordinates', [rr1, rr2])
show('C1 principal-angle sine: mine vs record V1 (both ways)', [L.principal_sine(Qr1, Q1), L.principal_sine(Q1, Qr1)])
show('C1 principal-angle sine: mine vs record V2 (both ways)', [L.principal_sine(Qr2, Q2), L.principal_sine(Q2, Qr2)])
# PQ covariance residuals with my own code (record definition: max(vector residual, principal-angle sine))
pq = []
V2ops = ops_from_coords(Q2, g3)
for gph in R['gs']:
    U = g3.U_PQ(gph)
    u = np.diag(U)
    dD = U @ D @ U.conj().T - D
    vres = L.outside(Q2, L.odd_coords_hs(g3, dD))
    UV = u[None, :, None] * V2ops * np.conj(u)[None, None, :]      # U X U^dag for diagonal U
    Qp, _, _ = L.orth_rows(L.odd_coords_hs(g3, UV))
    ang = L.principal_sine(Q2, Qp)
    pq.append([float(gph), max(vres, ang), vres, ang])
show('C1 my U_PQ residuals [g, residual, vector, angle] (record 0.7690, 0.7625, 0.8084)',
     [[round(x, 6) for x in row] for row in pq])

# ------------------------------------------------------------------ C2
tq, tl = L.T15[0, 0], L.T15[3, 3]
Yu, Ynu = R['Yu'] + tq * R['Y15u'], R['Yu'] + tl * R['Y15u']
Yd, Ye = R['Yd'] + tq * R['Y15d'], R['Yd'] + tl * R['Y15d']
show('C2 the datum in quark/lepton form reproduces K (max |diff|)', float(np.max(np.abs(L.K_of(Yu, Yd, Ynu, Ye) - Krec))))
Ka, tags = L.analytic_V(Yu, Yd, Ynu, Ye)
Qa, sa, ra = L.orth_rows(L.rvec(Ka))
nk = g3.n8 * g3.n8 * 2
QD, sD, rD = L.orth_rows(Q2[:nk, :].T)          # Dirac (K) projection of my V2
QM, sM, rM = L.orth_rows(Q2[nk:, :].T)          # Majorana projections
show('C2 rank of the analytic V; rank of the K-projection of V2; rank of the Majorana projection; sum',
     [ra, rD, rM, rD + rM])
show('C2 principal-angle sine analytic V vs K-projection of V2 (both ways)', [L.principal_sine(QD, Qa), L.principal_sine(Qa, QD)])
# V2 contains its K-projection (direct sum): each K-projected basis vector, padded with zero Majorana part, lies in V2
pad = np.vstack([QD, np.zeros((Q2.shape[0] - nk, QD.shape[1]))])
show('C2 V2 contains its Dirac projection (max outside residual)', max(L.outside(Q2, pad[:, i]) for i in range(pad.shape[1])))
# PS content of V: Casimirs of su(4) acting on the colour index by commutation; count by colour type
Ks = np.array([(Qa[:nk // 2, i] + 1j * Qa[nk // 2:, i]).reshape(24, 24) for i in range(ra)])
dims = {}
for nm, fn in (('colour singlet', L.project_colour_singlet), ('octet', L.project_octet), ('leptoquark', L.project_lq)):
    P = np.array([fn(k, nf) for k in Ks])
    Qp, sp, rp = L.orth_rows(L.rvec(P))
    inV = max(L.outside(Qa, Qp[:, i]) for i in range(rp))
    dims[nm] = [rp, inV]
show('C2 colour-type subspaces of V: [real dim, max residual outside V] (expect singlet 24, octet 64, LQ 48)', dims)

# ------------------------------------------------------------------ C3: prop:doublet, one family
g1 = L.Geom(1)
z1 = np.kron(np.eye(4)[3], np.eye(2)[0]).reshape(8, 1)
rows3 = []
for cut in ('heat', 'cm3'):
    f, Fc, Fp, f2 = L.cutoff(cut)
    for w in (0.1, 0.5, 1.0, 2.0):
        MR1 = w * np.kron(z1 @ z1.T, np.eye(1))
        cs = []
        for (a, al) in ((0, 0), (1, 1)):         # (R-up, L-up) entry and (R-dn, L-dn) entry of phi (K convention)
            phi = np.zeros((2, 2)); phi[a, al] = 1.0
            Kp = np.kron(L.I4, phi)
            h = 1e-3
            rho = lambda t: L.density(g1.operator(K=t * Kp, MR=MR1), Fc)
            cs.append((rho(h) + rho(-h) - 2 * rho(0.0)) / (2 * h * h))
        pred = (Fp(w * w) - Fp(0.0)) / L.PI ** 2
        rows3.append(dict(cut=cut, w=w, c_up=cs[0], c_dn=cs[1], diff=cs[0] - cs[1], formula=pred,
                          rel_err=abs(cs[0] - cs[1] - pred) / pred, c_dn_vs_minus_f2_times_4_over_pi2=cs[1] / (-4 * f2 / L.PI ** 2)))
show('C3 prop:doublet one family: c_up - c_dn vs (1/pi^2) int_0^{w^2} f', rows3)

# ------------------------------------------------------------------ C4: P2 A1
def gellmann4():
    out = []
    for i in range(4):
        for j in range(i + 1, 4):
            m = np.zeros((4, 4), complex); m[i, j] = m[j, i] = 1; out.append(m)
            m = np.zeros((4, 4), complex); m[i, j] = -1j; m[j, i] = 1j; out.append(m)
    for k in range(1, 4):
        m = np.zeros((4, 4), complex)
        for i in range(k):
            m[i, i] = 1
        m[k, k] = -k
        out.append(m * np.sqrt(2.0 / (k * (k + 1))))
    return out                                    # tr(lam_a lam_b) = 2 delta
T4 = [l / 2 for l in gellmann4()]
Scol = [np.eye(4) / 2] + [np.sqrt(2) * T for T in T4]
E2 = [np.outer(np.eye(2)[a], np.eye(2)[b]) for a in range(2) for b in range(2)]
basis = []
for k, S in enumerate(Scol):
    for idx, Ek in enumerate(E2):
        al, a = idx // 2, idx % 2
        for ph in (1, 1j):
            basis.append((ph * np.kron(S, Ek), a))
nB = len(basis)
e8 = np.zeros(8); e8[2 * 3 + 0] = 1.0
N0 = np.outer(e8, e8).astype(complex)
def Qform(B, N):
    return float(np.real(2 * np.trace(B.conj().T @ B @ N.conj().T @ N) + 2 * np.trace(B.conj() @ N @ N.conj().T @ B.T)))
Qm = np.zeros((nB, nB))
for i in range(nB):
    for j in range(i, nB):
        Qm[i, j] = Qm[j, i] = (Qform(basis[i][0] + basis[j][0], N0) - Qform(basis[i][0] - basis[j][0], N0)) / 4
up = [i for i, b in enumerate(basis) if b[1] == 0]
dn = [i for i, b in enumerate(basis) if b[1] == 1]
evu = np.linalg.eigvalsh(Qm[np.ix_(up, up)])
show('C4 P2 A1: up-down cross max, down-down max', [float(np.max(np.abs(Qm[np.ix_(up, dn)]))), float(np.max(np.abs(Qm[np.ix_(dn, dn)])))])
show('C4 P2 A1: up-up eigenvalues (value: multiplicity) (record {0: 48, 4: 16})',
     sorted({round(float(v), 8) + 0.0: int(np.sum(np.abs(evu - v) < 1e-8)) for v in evu}.items()))
# exact Tr(M^dag M)^2 quadratic part by finite differences (independent of the analytic Qform)
def V4(B, N):
    M = np.zeros((16, 16), complex); M[:8, 8:] = B; M[8:, :8] = B.T; M[8:, 8:] = N
    A = M.conj().T @ M
    return float(np.real(np.trace(A @ A)))
errs = []
for _ in range(5):
    x = rng.standard_normal(nB)
    Bx = sum(xi * b[0] for xi, b in zip(x, basis))
    eps = 1e-3
    fd = (V4(eps * Bx, N0) + V4(-eps * Bx, N0) - 2 * V4(0 * Bx, N0)) / (2 * eps ** 2)
    errs.append(abs(fd - x @ Qm @ x) / max(1, abs(fd)))
show('C4 analytic quadratic term vs finite differences of Tr(M^dag M)^2 (max rel err)', max(errs))

# ------------------------------------------------------------------ C5: closed form vs exact density, three families
QaK = Ks                                         # orthonormal real basis of V (as K matrices)
Fm = R['F'] / np.linalg.svd(R['F'], compute_uv=False)[0]   # Takagi values scaled to max 1
rows5 = []
for cut in ('heat', 'cm3'):
    f, Fc, Fp, f2 = L.cutoff(cut)
    for w in (0.1, 0.5, 1.0):
        G, B, beta = L.quad_form_closed(QaK, nf, Fm, w, cut, 'exact')
        Qcl = (-f2 * G + B) / L.PI ** 2
        MRw = w * np.kron(np.outer(z, z), Fm)
        rho0 = L.density(g3.operator(K=None, MR=MRw), Fc)
        worst = 0.0
        for _ in range(4):
            x = rng.standard_normal(len(QaK))
            Kx = np.tensordot(x, QaK, axes=1)
            h = 1e-3
            fd = (L.density(g3.operator(K=h * Kx, MR=MRw), Fc) + L.density(g3.operator(K=-h * Kx, MR=MRw), Fc)
                  - 2 * rho0) / (2 * h * h)
            worst = max(worst, abs(fd - x @ Qcl @ x) / abs(x @ Qcl @ x))
        rows5.append(dict(cut=cut, w=w, max_rel_err=worst))
show('C5 closed-form quadratic form vs finite differences of the exact density (random directions in V)', rows5)
show('seconds', round(time.time() - t0, 1))
(HERE / 'a_controls.json').write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')
print('DONE')
