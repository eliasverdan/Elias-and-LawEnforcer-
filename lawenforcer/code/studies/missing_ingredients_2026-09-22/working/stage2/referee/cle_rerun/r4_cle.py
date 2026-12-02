"""P1 stage 2, item 3: is the CLE Sigma ghost a Krein-convention artefact of reading A?
Uses copies of SR/scripts/fst_check*.py (run on import, cwd = this folder) and helpers copied from SR/scripts/cle_action.py.
Nothing is written outside this folder.

Part A: kinetic-sign table of the reading-A CLE field space under the four candidate effective finite trace forms
        beta_eff in {chi_+ (reading A), 1 (Besnard-Brouder: eta_F = chi_F => beta_eff = chi_F eta_F = 1), chi_-, gamma_F};
        which eta_F make the J-real reading-A D_L Krein-self-adjoint.
Part B: Besnard-Brouder-type structure (positive finite trace form, Euclidean finite D_E = chi_- D_L, Hermitian 1-forms):
        Connes-Lott potential on the FULL first-order field space (bidoublet + Sigma, Majorana line dynamical):
        kinetic metric, Hessian at rho = 0, zero modes vs Goldstones, global minimisation, zero set.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[7]  # public repository root
import sys, io, contextlib, json
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
import scipy.optimize as opt
with contextlib.redirect_stdout(io.StringIO()):
    import fst_check3 as F3
    from fst_check3 import (N, chi, chi_p, chi_m, P16, P16b, C, Jconj, pi_CC, opp, basis_AF, piA, D_maj, e4, e2R, g4, g6, I8, I4, chi4, close)
rng = np.random.default_rng(5)  # same seed as cle_action.py
def P(*a): print("##", *a, flush=True)
# ---------- helpers copied from cle_action.py ----------
def vec(M): return np.concatenate([M.real.ravel(), M.imag.ravel()])
def unvec(v): return v[:N*N].reshape(N, N) + 1j * v[N*N:].reshape(N, N)
def real_basis(mats, tol=1e-8):
    if not mats: return []
    A = np.array([vec(m) for m in mats]); u, s, vt = np.linalg.svd(A, full_matrices=False)
    k = int(np.sum(s > tol * max(1.0, s[0]))); return [unvec(b) for b in vt[:k]]
def null_space(M, tol=1e-9):
    # same result as cle_action.null_space; avoids forming the huge left factor for tall matrices
    u, s, vt = np.linalg.svd(M, full_matrices=(M.shape[0] < M.shape[1]))
    r = int(np.sum(s > tol * max(1.0, s[0]))) if s.size else 0
    return vt[r:].T
idx16 = np.where(np.abs(np.diag(P16)) > 0.5)[0]; idx16b = np.where(np.abs(np.diag(P16b)) > 0.5)[0]
def menu_general(Cc, beta, s_krein=+1, s_J=+1):
    Ci = np.linalg.inv(Cc); gens = []
    for i in idx16:
        for j in idx16b:
            for (r, c) in ((i, j), (j, i)):
                E = np.zeros((N, N), complex); E[r, c] = 1.0
                for Y in (E, 1j * E):
                    Z = (Y + s_krein * beta @ Y.conj().T @ beta) / 2; Z = (Z + s_J * Cc @ np.conj(Z) @ Ci) / 2; gens.append(Z)
    return real_basis(gens)
def proj_real(D, W): return sum(np.real(np.vdot(w, D)) * w for w in W) if W else 0 * D
def sub_where(W, cond_maps):
    if not W: return []
    A = np.vstack([np.array([vec(L(w)) for w in W]).T for L in cond_maps])
    ns = null_space(A); return real_basis([sum(c * w for c, w in zip(n, W)) for n in ns.T])
so6_S = [np.kron(0.5 * g6[a] @ g6[b], I4) for a in range(6) for b in range(a + 1, 6)]
# ---------- reading-A finite Lorentzian D_L (as in cle_action.py) ----------
W66 = menu_general(C, chi_m)
bid = sub_where(W66, [lambda w, g=g: g @ w - w @ g for g in so6_S])
# ---- charge generators copied from cle_action.py (same construction), to use the corpus's NEUTRAL input D_F ----
import fst_check3 as F3m
E4m = np.array(e4).T
so6_8 = [0.5 * g6[a] @ g6[b] for a in range(6) for b in range(a + 1, 6)]
def fit(gens, target, block):
    A = np.array([block(g).ravel() for g in gens]).T
    x, *_ = np.linalg.lstsq(np.vstack([A.real, A.imag]), np.concatenate([target.ravel().real, target.ravel().imag]), rcond=None)
    return sum(xc * g for xc, g in zip(x, gens))
T_BL = np.kron(fit(so6_8, 0.5j * np.diag([1/3, 1/3, 1/3, -1.0]), lambda g: E4m.conj().T @ g @ E4m), I4)
eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]
def M4(a, b): return 0.5 * g4[a] @ g4[b] if a < b else -0.5 * g4[b] @ g4[a]
qA = [0.5 * (M4(j, k) + M4(0, i)) for (i, j, k) in eps3]; qB = [0.5 * (M4(j, k) - M4(0, i)) for (i, j, k) in eps3]
chi4L = (np.eye(4) + chi4) / 2
qL, qR = (qA, qB) if np.linalg.norm(chi4L @ qA[0] @ chi4L) > 1e-6 else (qB, qA)
idxL = np.where(np.abs(np.diag(chi4L)) > 0.5)[0]; E2L = np.eye(4)[:, idxL]; E2R = np.array(e2R).T
T3R4 = fit(qR, 0.5j * np.diag([1.0, -1.0]), lambda g: E2R.conj().T @ g @ E2R); T3L4 = fit(qL, 0.5j * np.diag([1.0, -1.0]), lambda g: E2L.conj().T @ g @ E2L)
Q_em = np.kron(I8, T3L4) + np.kron(I8, T3R4) + T_BL
bid_neutral = sub_where(bid, [lambda w: Q_em @ w - w @ Q_em])
D_dir = sum(rng.normal() * w for w in bid_neutral); D_dir *= 1.0 / np.linalg.norm(D_dir)   # corpus seed-5 sequence
P(f"neutral bidoublet dim {len(bid_neutral)}; D_dir commutes with Q_em: {close(Q_em @ D_dir, D_dir @ Q_em)}")
su3_like = None
D_majK = proj_real(D_maj, W66)
D_L = D_dir + D_majK
P(f"reading A: menu dim {len(W66)}, colour-singlet bidoublet dim {len(bid)}; D_dir anti-Hermitian {close(D_dir, -D_dir.conj().T)}; D_maj Hermitian {close(D_majK, D_majK.conj().T)}; J-real {close(Jconj(D_L), D_L)}")
I = np.eye(N)
forms = {"chi_+ (reading A total)": chi_p, "1 (BB: eta_F=chi_F)": I, "chi_-": chi_m, "gamma_F": chi}
# ---------- Part A1: which eta_F make D_L Krein-self-adjoint (eta D^dag eta = D) ----------
for nm, eta in {"1": I, "gamma_F": chi, "chi_+": chi_p, "chi_-": chi_m}.items():
    P(f"A1: eta_F = {nm:8s}: eta D_L^dag eta = +D_L: {close(eta @ D_L.conj().T @ eta, D_L)};  = -D_L: {close(eta @ D_L.conj().T @ eta, -D_L)}")
# J-real anti-Hermitian Majorana block possible?  (needed for a uniform-type D_F)
Wmaj_aH = menu_general(C, I, s_krein=-1)       # anti-Hermitian, J-real elements of the 16<->16bar menu
maj_like = [w for w in Wmaj_aH]
colour_odd = sub_where(Wmaj_aH, [lambda w: chi_p @ w + w @ chi_p]) if Wmaj_aH else []
Wmaj_H = menu_general(C, I, s_krein=+1)
colour_odd_H = sub_where(Wmaj_H, [lambda w: chi_p @ w + w @ chi_p]) if Wmaj_H else []
colour_even_aH = sub_where(Wmaj_aH, [lambda w: chi_p @ w - w @ chi_p]) if Wmaj_aH else []
colour_even_H = sub_where(Wmaj_H, [lambda w: chi_p @ w - w @ chi_p]) if Wmaj_H else []
P(f"A1: J-real odd (16<->16bar) operators: Hermitian: colour-even {len(colour_even_H)}, colour-odd {len(colour_odd_H)}; anti-Hermitian: colour-even {len(colour_even_aH)}, colour-odd {len(colour_odd_aH) if False else len(colour_odd)}")
# ---------- Part A2: kinetic signs of the reading-A CLE field space under each beta_eff ----------
Dcomm = [D_L @ a - a @ D_L for a in piA]
one_forms = [piA[i] @ Dcomm[j] for i in range(40) for j in range(40)]
M1 = np.array([vec(m) for m in one_forms]); u1, s1, vt1 = np.linalg.svd(M1, full_matrices=False)
r1 = int(np.sum(s1 > 1e-8 * s1[0])); Om1 = [unvec(b) for b in vt1[:r1]]
Phys1 = sub_where(Om1, [lambda w: chi_p @ w.conj().T @ chi_p + w])
Pe = sub_where(Phys1, [lambda w: chi_p @ w - w @ chi_p]); Po = sub_where(Phys1, [lambda w: chi_p @ w + w @ chi_p])
P(f"A2: dim pi(Omega^1) = {len(Om1)} (corpus: 48); reading-A field space dim {len(Phys1)} = bidoublet {len(Pe)} + Sigma {len(Po)} (corpus: 24 = 8 + 16)")
table = {}
for nm, b in forms.items():
    for lab, S in (("bidoublet", Pe), ("Sigma", Po)):
        K = 4 * np.array([[np.trace(b @ x.conj().T @ b @ y).real for y in S] for x in S]); ev = np.linalg.eigvalsh((K + K.T) / 2)
        table[(nm, lab)] = (int(np.sum(ev > 1e-9)), int(np.sum(ev < -1e-9)), float(ev.min()), float(ev.max()))
    P(f"A2: beta_eff = {nm:26s}: bidoublet (+{table[(nm,'bidoublet')][0]}, -{table[(nm,'bidoublet')][1]}), Sigma (+{table[(nm,'Sigma')][0]}, -{table[(nm,'Sigma')][1]}); eigenvalue ranges {table[(nm,'bidoublet')][2]:+.2f}..{table[(nm,'bidoublet')][3]:+.2f} / {table[(nm,'Sigma')][2]:+.2f}..{table[(nm,'Sigma')][3]:+.2f}")
# ---------- Part B: Besnard-Brouder-type structure: Euclidean finite D_E = chi_- D_L, Hermitian fluctuations, positive trace ----------
D_E = chi_m @ D_L
P(f"B: D_E = chi_- D_L Hermitian: {close(D_E, D_E.conj().T)}; odd: {close(D_E @ chi + chi @ D_E, 0*D_E)}; J-real: {close(Jconj(D_E), D_E)} ; J-anti: {close(Jconj(D_E), -D_E)}")
def forms_and_junk(D):
    Dc = [D @ a - a @ D for a in piA]
    of = [piA[i] @ Dc[j] for i in range(40) for j in range(40)]
    M1 = np.array([vec(m) for m in of]); u1, s1, vt1 = np.linalg.svd(M1, full_matrices=False)
    r1 = int(np.sum(s1 > 1e-8 * s1[0])); Om1 = [unvec(b) for b in vt1[:r1]]
    K1 = null_space(M1.T); prods = [Dc[i] @ Dc[j] for i in range(40) for j in range(40)]
    Jmat = K1.T @ np.array([vec(m) for m in prods]); uj, sj, vtj = np.linalg.svd(Jmat, full_matrices=False)
    rj = int(np.sum(sj > 1e-8 * max(1.0, sj[0]))); Junk = [unvec(b) for b in vtj[:rj]]
    return M1, Om1, prods, Junk
M1E, Om1E, prodsE, JunkE = forms_and_junk(D_E)
Wr = np.array([vec(w) for w in JunkE]); G = Wr @ Wr.T; PE = np.eye(2*N*N) - Wr.T @ np.linalg.inv((G + G.T)/2) @ Wr
FS = sub_where(Om1E, [lambda w: w - w.conj().T])            # Hermitian 1-forms
Fe = sub_where(FS, [lambda w: chi_p @ w - w @ chi_p]); Fo = sub_where(FS, [lambda w: chi_p @ w + w @ chi_p])
P(f"B: dim pi(Omega^1) {len(Om1E)}, junk {len(JunkE)}; Hermitian field space dim {len(FS)} = colour-even (bidoublet) {len(Fe)} + colour-odd (Sigma) {len(Fo)}")
Bb = Fe + Fo; nb = len(Bb)
Kb = 4 * np.array([[np.trace(x.conj().T @ y).real for y in Bb] for x in Bb])
P(f"B: kinetic metric 4<E,E> (positive trace form): eigenvalues [{np.linalg.eigvalsh(Kb).min():.3f}, {np.linalg.eigvalsh(Kb).max():.3f}] -> no ghost: {np.linalg.eigvalsh(Kb).min() > 0}")
pinv1 = np.linalg.pinv(M1E.T, rcond=1e-8)
dB = [sum(ci * p for ci, p in zip(pinv1 @ vec(E), prodsE)) for E in Bb]
A = np.array([PE @ vec(d) for d in dB])                                        # nb x 2N^2
Bv = np.array([[PE @ vec(Bb[k] @ Bb[l]) for l in range(nb)] for k in range(nb)])  # nb x nb x 2N^2
import itertools as _it
Bflat = Bv.reshape(nb*nb, -1)
T2 = A @ A.T
T3 = (A @ Bflat.T).reshape(nb, nb, nb)
T4 = (Bflat @ Bflat.T).reshape(nb, nb, nb, nb)
T3s = sum(np.transpose(T3, p) for p in _it.permutations(range(3))) / 6
T4s = sum(np.transpose(T4, p) for p in _it.permutations(range(4))) / 24
T2s = (T2 + T2.T) / 2
def V(phi):
    return 4 * float(phi @ T2s @ phi + 2 * np.einsum('klm,k,l,m->', T3s, phi, phi, phi) + np.einsum('klmn,k,l,m,n->', T4s, phi, phi, phi, phi))
def gradV(phi):
    return 4 * (2 * T2s @ phi + 6 * np.einsum('klm,l,m->k', T3s, phi, phi) + 4 * np.einsum('klmn,l,m,n->k', T4s, phi, phi, phi))
def curv(phi):
    return phi @ A + np.einsum('k,l,klv->v', phi, phi, Bv)
_x = rng.normal(size=nb); _c = curv(_x)
P(f"B: CHECK polynomial V vs direct norm: {V(_x):.10e} vs {4*float(_c @ _c):.10e}")
_e = 1e-6; _g = np.array([(V(_x + _e*np.eye(nb)[i]) - V(_x - _e*np.eye(nb)[i]))/(2*_e) for i in range(nb)])
P(f"B: CHECK analytic gradient rel. error {np.linalg.norm(_g - gradV(_x))/np.linalg.norm(_g):.1e}")
H0 = 8 * (T2 + T2.T) / 2
evH, vecH = np.linalg.eigh(np.linalg.solve(np.linalg.cholesky(Kb), np.linalg.solve(np.linalg.cholesky(Kb), H0).T).T)
P(f"B: Hessian at rho=0 (kinetic-normalised) eigenvalues: min {evH.min():+.3e}; zero modes {int(np.sum(np.abs(evH) < 1e-8))}; positive {int(np.sum(evH > 1e-8))}; negative {int(np.sum(evH < -1e-8))}")
# consistency check against corpus E5 (generic row: massive 0.58, 0.83, 0.83, 1.53 in units of 0.25) on the bidoublet block
ne = len(Fe)
m2e = np.sort(np.linalg.eigvals(np.linalg.inv(2 * Kb[:ne, :ne]) @ H0[:ne, :ne]).real)
P(f"B: CHECK bidoublet-block masses sqrt(m^2)/0.25 (Majorana frozen, D_E, Euclidean): {np.round(np.sqrt(np.clip(m2e, 0, None))/0.25, 3)}  [corpus E5 generic: 0,0,0,0,0.58,0.83,0.83,1.53]")
m2all = np.sort(np.linalg.eigvals(np.linalg.inv(2 * Kb) @ H0).real)
P(f"B: full 24-dim masses sqrt(m^2)/0.25 with the Majorana line dynamical: {np.round(np.sqrt(np.clip(m2all, 0, None))/0.25, 3)}")
def cl_bidoublet_masses(D):
    M1x, Om1x, prodsx, Junkx = forms_and_junk(D)
    Wx = np.array([vec(w) for w in Junkx]); Gx = Wx @ Wx.T; PEx = np.eye(2*N*N) - Wx.T @ np.linalg.inv((Gx + Gx.T)/2) @ Wx
    FSx = sub_where(Om1x, [lambda w: w - w.conj().T]); Fex = sub_where(FSx, [lambda w: chi_p @ w - w @ chi_p])
    p1 = np.linalg.pinv(M1x.T, rcond=1e-8)
    Ax = np.array([PEx @ vec(sum(ci * p for ci, p in zip(p1 @ vec(E), prodsx))) for E in Fex])
    Kx = 4 * np.array([[np.trace(x.conj().T @ y).real for y in Fex] for x in Fex]); Hx = 8 * Ax @ Ax.T
    return np.sort(np.sqrt(np.clip(np.linalg.eigvals(np.linalg.inv(2 * Kx) @ Hx).real, 0, None)))
DdE = chi_m @ D_dir
P(f"B: CHECK Dirac-only Euclidean CL (D = chi_- D_dir): masses/|D_dir| = {np.round(cl_bidoublet_masses(DdE)/np.linalg.norm(DdE)*0.25/0.25, 3)}  [corpus E5 'no Majorana line': one mode at 1.41 x 0.25 = sqrt2 |D_dir|]")
P(f"B: same with the Lorentzian D_L's Dirac block and Euclidean projection (corpus E5 setting): {np.round(cl_bidoublet_masses(D_dir)/np.linalg.norm(D_dir), 3)}")
P(f"B: bidoublet-block masses/0.25 for full D_L (corpus E5 setting, Majorana frozen): {np.round(cl_bidoublet_masses(D_L)/0.25, 3)} vs D_E: see above")
# Goldstones: [D_E, X] for X in u(A_F) that lie inside the field space
uA = real_basis([pi_CC(m, q) - pi_CC(m, q).conj().T for (m, q) in basis_AF])
Bmat = np.array([vec(b) for b in Bb]); Q, _ = np.linalg.qr(Bmat.T); Pb = Q @ Q.T
gd = [vec(D_E @ X - X @ D_E) for X in uA]
inside = [g for g in gd if np.linalg.norm(g) > 1e-9 and np.linalg.norm(g - Pb @ g) < 1e-8]
outside = sum(1 for g in gd if np.linalg.norm(g) > 1e-9 and np.linalg.norm(g - Pb @ g) >= 1e-8)
rG = int(np.linalg.matrix_rank(np.array(inside), tol=1e-8)) if inside else 0
rall = int(np.linalg.matrix_rank(np.array(gd), tol=1e-8))
P(f"B: gauge orbit tangent rank {rall}; of which inside the field space {rG}; generators with components outside {outside}")

# ===================== P4 REFEREE ADDITIONS (appended to the unmodified setup of P1's cle_bb3.py) =====================
from fst_check2 import PL, PR
P("P4: ---- referee checks ----")
rs = np.random.default_rng(424242)          # NEW seed for everything below (P1 used the corpus seed-5 stream)
# (R-i) representation independence of the curvature: d(rho) is defined modulo junk -> P_E(d rho) must not depend on the
#       particular solution c of sum c_ij a_i [D,b_j] = rho.  Add random kernel elements of the (a,b) -> a[D,b] map.
KM = null_space(M1E.T)                         # coefficient-space kernel
worst = 0.0
for _ in range(5):
    E0 = sum(rs.normal()*E for E in Bb)
    c0 = pinv1 @ vec(E0); c1 = c0 + KM @ rs.normal(size=KM.shape[1])
    d0 = PE @ vec(sum(ci*p for ci, p in zip(c0, prodsE))); d1 = PE @ vec(sum(ci*p for ci, p in zip(c1, prodsE)))
    worst = max(worst, np.linalg.norm(d0 - d1)/max(1e-12, np.linalg.norm(d0)))
P(f"P4 R-i: curvature independent of the representative (junk correctly quotiented): max rel diff {worst:.2e}")
# (R-ii) gauge invariance: pure-gauge fluctuations u D u^* - D for u in the unitary group of A_F give V = 0 IF they lie in the field space
from scipy.linalg import expm
vals_g = []
for _ in range(4):
    Xg = sum(rs.normal()*X for X in uA)*0.7
    u = expm(Xg); Dg = u @ D_E @ u.conj().T
    rho_g = Dg - D_E
    cg = Bmat @ vec(rho_g); ins = np.linalg.norm(Bmat.T @ cg - vec(rho_g))/np.linalg.norm(rho_g)
    vals_g.append((ins, V(cg)))
P(f"P4 R-ii: pure-gauge points (outside-field-space residual, V): {[(round(a, 6), float(f'{b:.2e}')) for a, b in vals_g]}")
def parts(D):
    Dodd = (D - chi_p @ D @ chi_p) / 2; Dev = (D + chi_p @ D @ chi_p) / 2
    MR = PR @ Dodd @ PR; ML = PL @ Dodd @ PL
    sv = lambda A: np.linalg.svd(A[np.ix_(idx16b, idx16)], compute_uv=False)
    return sv(MR), sv(ML), sv(Dev), MR, Dev
def stab_dim(D):
    Mx = np.array([vec(D @ X - X @ D) for X in uA]).T
    s_ = np.linalg.svd(Mx, compute_uv=False); return int(np.sum(s_ < 1e-7 * max(1.0, s_[0])))
mr0, ml0, dv0, MR0, Dev0 = parts(D_E)
spec0 = np.sort(np.linalg.eigvalsh(D_E @ D_E))
P(f"P4 input: Majorana-R sum s^2 = {np.sum(mr0**2):.6f}; Dirac sum s^2 = {np.sum(dv0**2):.6f}; Tr D^2 = {np.trace(D_E@D_E).real:.6f}; Tr D^4 = {np.trace(np.linalg.matrix_power(D_E,4)).real:.6f}")
# (R-iii) fresh global minimisation, 32 starts, new seed
zs = []
for trial in range(32):
    x0 = rs.normal(size=nb) * rs.choice([0.3, 1.0, 2.0])
    res = opt.minimize(V, x0, jac=gradV, method="BFGS", options=dict(gtol=1e-13, maxiter=20000))
    zs.append((res.fun, res.x))
nz = sum(1 for f, x in zs if f < 1e-12)
P(f"P4 R-iii: new-seed minimisation: {nz} of {len(zs)} starts end at V < 1e-12 (max V found {max(f for f, x in zs):.2e})")
cnt_off = 0; cnt_q = 0; sumrule = []; ratios = []; stabs = []
for f, x in zs:
    if f >= 1e-12: continue
    Dn = D_E + sum(c * E for c, E in zip(x, Bb))
    mr, ml, dv, MR, Dev = parts(Dn)
    same = np.allclose(np.sort(np.linalg.eigvalsh(Dn @ Dn)), spec0, atol=1e-6)
    qn = np.linalg.norm(Q_em @ Dn - Dn @ Q_em) / np.linalg.norm(Dn)
    cnt_off += (not same); cnt_q += (qn > 1e-3)
    sumrule.append((np.sum(mr**2) - np.sum(mr0**2), np.sum(dv**2) - np.sum(dv0**2), np.trace(Dn@Dn).real - np.trace(D_E@D_E).real,
                    np.trace(np.linalg.matrix_power(Dn, 4)).real - np.trace(np.linalg.matrix_power(D_E, 4)).real))
    srt = np.sort(mr)[::-1]; ratios.append(srt[1]/srt[0] if srt[0] > 0 else 0); stabs.append(stab_dim(Dn))
sr = np.array(sumrule)
P(f"P4 R-iii: zeros NOT on the input orbit (D^2 spectrum differs): {cnt_off}/{nz}; charge-breaking (|[Q,D]|/|D| > 1e-3): {cnt_q}/{nz}")
P(f"P4 R-iii: stabiliser dims of the zeros: {sorted(set(stabs))}; Majorana-R s2/s1 range [{min(ratios):.3f}, {max(ratios):.3f}]")
P(f"P4 SUM RULES over the zeros (max |delta|): Majorana-R sum s^2 {np.max(np.abs(sr[:,0])):.2e}; Dirac sum s^2 {np.max(np.abs(sr[:,1])):.2e}; "
  f"Tr D^2 {np.max(np.abs(sr[:,2])):.2e}; Tr D^4 (should VARY if shape changes) {np.min(sr[:,3]):.4f}..{np.max(sr[:,3]):.4f}")
# (R-iv) targeted: minimise V + mu * purity(Majorana-R) to push towards the maximally spread Majorana block inside V = 0
def purity(x):
    Dn = D_E + sum(c * E for c, E in zip(x, Bb)); _, _, _, MR, _ = parts(Dn)
    A = MR.conj().T @ MR; t = np.trace(A).real
    return np.trace(A @ A).real / t**2 if t > 1e-12 else 1.0
best_sp = None
for trial in range(6):
    x0 = rs.normal(size=nb)
    for mu in (1e-2, 1e-3, 0.0):
        obj = (lambda x, mu=mu: V(x) + mu*purity(x))
        res = opt.minimize(obj, x0, method="BFGS", options=dict(gtol=1e-12, maxiter=4000)); x0 = res.x
    Vf, pf = V(res.x), purity(res.x)
    if best_sp is None or (Vf < 1e-10 and pf < best_sp[1]): best_sp = (Vf, pf, res.x)
Vf, pf, xb = best_sp
Dn = D_E + sum(c * E for c, E in zip(xb, Bb)); mr, ml, dv, MR, Dev = parts(Dn)
P(f"P4 R-iv: purity-penalised search: V = {Vf:.2e}, Majorana-R purity tr(A^2)/tr(A)^2 = {pf:.4f} (rank one = 1, two equal s.v. = 0.5); "
  f"s.v. {np.round(np.sort(mr)[::-1][:3], 4)}; |[Q,D]|/|D| = {np.linalg.norm(Q_em @ Dn - Dn @ Q_em)/np.linalg.norm(Dn):.3f}")
P("P4 DONE")
