"""Referee (iteration 4), O13 magnitude for COMBINATIONS of exchange channels (beyond the draft's single-channel run).

Question. At tree level, any number of healthy heavy scalars coupled linearly to H-bilinears adds
    W(H) = - sum_c kappa_c F_c(H)   (single irreducible copies c, kappa_c >= 0),
and for a repeated ph channel with copies k, l the most general form is - tr(K G(H)), K >= 0 (m x m), G_kl = <w_k, w_l>.
With the spectral single trace V = -2 c2 t + 2 c4 q + gamma t^2 + W, D5 is a local minimum (at its ray's stationary
point) only if
    (LMI)   sum_c kappa_c B_c  >=  2 c4 A   on the 62 transverse directions (B_c = -Hess F_c/|H|^4, A = -Hess q/|H|^4),
    (ray)   sum_c kappa_c F_c(D5) < 2 c4 + gamma.
So a local EFT window at gamma = 0 exists iff  min { sum kappa F0 : LMI, kappa >= 0, K >= 0 }  <  2 c4  (set 2 c4 = 1).
Solved by cutting planes (LP relaxations are lower bounds; termination when the LMI and K >= 0 hold).
Coverage: every multiplicity-one pp and ph channel; the repeated ph channels (1,1,1)x2, (15,1,1)x2, (15,1,3)x3 with
general K >= 0 (intertwiners from the natural contraction into End(C^8)); the repeated pp channels (20',1,1)x2 and
(45,1,3)x2 only through their block copies (Sym^2 Delta, Delta S, Sym^2 S) with diagonal K (off-diagonal pp couplings
not covered).
"""
import math
import time
import ref_o13_common as C          # inserts SR/scripts/_deps first (run 1 failed on the import order)
import numpy as np                  # noqa: E402
from scipy.optimize import linprog  # noqa: E402

T0 = time.time()
Nb, rank = C.normal_space()
Aq = -2.0 * (C.quad_form_q(Nb) - 2.0 * np.eye(62))
H0 = C.H0

# ---------------------------------------------------------------- pp block copies
R4, R2 = C.R4, C.R2
I36 = np.eye(36)
lift_pp = lambda R: np.kron(R, I36) + np.kron(I36, R)
C4pp = sum(lift_pp(R) @ lift_pp(R) for R in R4)
C2pp = sum(lift_pp(R) @ lift_pp(R) for R in R2)
swap = np.zeros((1296, 1296))
for j in range(36):
    for k in range(36):
        swap[j * 36 + k, k * 36 + j] = 1
Psym = (np.eye(1296) + swap) / 2
P10 = C.Q10 @ C.Q10.conj().T
P6 = C.Q6 @ C.Q6.conj().T
blocks_pp = {'DD': Psym @ np.kron(P10, P10), 'DS': Psym @ (np.kron(P10, P6) + np.kron(P6, P10)), 'SS': Psym @ np.kron(P6, P6)}
pp_copies = []
for bn, P in blocks_pp.items():
    w, U = np.linalg.eigh((P + P.conj().T) / 2)
    Bb = U[:, w > 0.5]
    c4 = Bb.conj().T @ C4pp @ Bb
    c2 = Bb.conj().T @ C2pp @ Bb
    ww, UU = np.linalg.eigh((c4 + c4.conj().T) / 2 + 0.01 * (c2 + c2.conj().T) / 2)
    for v in np.unique(np.round(ww, 5)):
        sel = np.abs(ww - v) < 1e-4
        sub = Bb @ UU[:, sel]
        cc4 = np.real(np.trace(sub.conj().T @ C4pp @ sub)) / sub.shape[1]
        cc2 = np.real(np.trace(sub.conj().T @ C2pp @ sub)) / sub.shape[1]
        j = (-1 + math.sqrt(1 + 4 * max(cc2, 0))) / 2
        nm = [k for k, c in C.SU4_CAS.items() if abs(c - cc4) < 1e-6][0]
        pp_copies.append((f"pp ({nm},1,{int(round(2 * j + 1))}) {bn}", sub @ sub.conj().T))
print("pp block copies:", [n for n, _ in pp_copies], flush=True)

# ---------------------------------------------------------------- ph copies and families
C4ph, C2ph = C.casimir_ph()
PH = C.ph_blocks(C4ph, C2ph)
names = {}
for (blk, nm4, n2) in PH:
    names.setdefault((nm4, n2), []).append(blk)
singles = []
for (blk, nm4, n2), sub in sorted(PH.items()):
    if len(names[(nm4, n2)]) == 1 or nm4 == '45':
        singles.append((f"ph ({nm4},1,{n2}) {blk}", sub @ sub.conj().T))
fams = {}
for key, blks in sorted(names.items()):
    if len(blks) < 2 or key[0] == '45':
        continue
    Pend = C.end8_projector(*key)
    Ws = []
    for blk in blks:
        X, Y = {'1010': ('10', '10'), '106': ('10', '6'), '610': ('6', '10'), '66': ('6', '6')}[blk]
        Phi = Pend @ C.kappa_matrix(X, Y)
        cc = np.real(np.trace(Phi @ Phi.conj().T)) / np.real(np.trace(Pend))
        Ws.append(Phi / math.sqrt(cc))
    fams[key] = Ws


def herm_basis_m(m):
    out = []
    for k in range(m):
        E = np.zeros((m, m), complex)
        E[k, k] = 1
        out.append(E)
    for k in range(m):
        for l in range(k + 1, m):
            E = np.zeros((m, m), complex)
            E[k, l] = E[l, k] = 1
            out.append(E)
            E = np.zeros((m, m), complex)
            E[k, l] = 1j
            E[l, k] = -1j
            out.append(E)
    return out


# ---------------------------------------------------------------- variables
VARS = []           # (name, kind, B (62x62), F0, extra)
for nm, Pi in pp_copies:
    F2 = C.quad_form_pp(Pi, Nb)
    F0 = C.F_pp(Pi, H0)
    VARS.append((nm, 'pos', -C.hess_normalised(F2, F0), F0, None))
for nm, Pi in singles:
    F2 = C.quad_form_ph(Pi, Nb)
    F0 = C.F_ph(Pi, H0)
    VARS.append((nm, 'pos', -C.hess_normalised(F2, F0), F0, None))
FAMVARS = {}
for key, Ws in fams.items():
    m = len(Ws)
    idx = []
    for E in herm_basis_m(m):
        # Pi_E = sum_kl E_kl W_k^dagger W_l  (F_E(v) = sum_kl E_kl <W_k v, W_l v>)
        Pi = sum(E[k, l] * Ws[k].conj().T @ Ws[l] for k in range(m) for l in range(m))
        Pi = (Pi + Pi.conj().T) / 2
        F2 = C.quad_form_ph(Pi, Nb)
        F0 = C.F_ph(Pi, H0)
        idx.append(len(VARS))
        VARS.append((f"ph ({key[0]},1,{key[1]}) family E", 'free', -C.hess_normalised(F2, F0), F0, E))
    FAMVARS[key] = idx
nv = len(VARS)
print(f"{nv} LP variables ({sum(1 for v in VARS if v[1] == 'pos')} single copies, "
      f"{sum(len(v) for v in FAMVARS.values())} family coordinates)  ({time.time() - T0:.0f} s)", flush=True)

Bs = np.array([v[2] for v in VARS])          # nv x 62 x 62
F0s = np.array([v[3] for v in VARS])


def solve(gamma_free=False):
    cuts = [np.eye(62)[i] for i in range(62)]
    w, U = np.linalg.eigh(Aq)
    cuts += [U[:, i] for i in range(62)]
    pcuts = {key: [np.eye(len(fams[key]))[i].astype(complex) for i in range(len(fams[key]))] for key in fams}
    bounds = [(0, 1e4) if v[1] == 'pos' else (-1e4, 1e4) for v in VARS]
    for it in range(400):
        A_ub, b_ub = [], []
        for z in cuts:
            A_ub.append(-np.einsum('i,cij,j->c', z, Bs, z))
            b_ub.append(-(z @ Aq @ z))
        for key, us in pcuts.items():
            for u in us:
                row = np.zeros(nv)
                for r, vi in enumerate(FAMVARS[key]):
                    row[vi] = -np.real(np.vdot(u, VARS[vi][4] @ u))
                A_ub.append(row)
                b_ub.append(0.0)
        res = linprog(F0s, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method='highs')
        if res.status != 0:
            return None, it, res.message
        x = res.x
        M = np.einsum('c,cij->ij', x, Bs) - Aq
        lm, V = np.linalg.eigh(M)
        bad = False
        if lm[0] < -1e-9:
            for k in range(min(4, 62)):
                if lm[k] < -1e-9:
                    cuts.append(V[:, k])
            bad = True
        for key, ids in FAMVARS.items():
            K = sum(x[vi] * VARS[vi][4] for vi in ids)
            lk, Vk = np.linalg.eigh(K)
            if lk[0] < -1e-9 * max(1, abs(lk).max()):
                pcuts[key].append(Vk[:, 0])
                bad = True
        if not bad:
            return res.fun, it, x
    return res.fun, it, x


val, its, x = solve()
print(f"\nminimum of sum kappa F0 (units 2 c4) over combinations satisfying the local LMI at D5: {val:.6f} "
      f"(cutting planes, {its} iterations)")
if isinstance(x, np.ndarray):
    used = [(VARS[i][0], x[i], VARS[i][3]) for i in range(nv) if abs(x[i]) > 1e-8]
    for nm, xi, f0 in used:
        print(f"   {nm:34s} coefficient {xi:+.5f}  F0 {f0:.5f}")
    for key, ids in FAMVARS.items():
        K = sum(x[vi] * VARS[vi][4] for vi in ids)
        print(f"   family ({key[0]},1,{key[1]}): K eigenvalues {np.round(np.linalg.eigvalsh(K), 6)}")
    M = np.einsum('c,cij->ij', x, Bs) - Aq
    print(f"   lambda_min of the LMI at the solution: {np.linalg.eigvalsh(M)[0]:.2e}")
print("so a local EFT window for tree-level exchange (these channels) exists at gamma = 0 iff this minimum is < 1; "
      "otherwise it needs gamma > 2 c4 (min - 1).")

# the same with the quark-sextet directions removed from the LMI (to locate the obstruction)
EPS2 = np.array([[0, 1], [-1, 0]], complex)
Zq = []
for (c, d) in [(0, 1), (0, 2), (1, 2)]:
    for ph in (1.0, 1j):
        A = np.outer(C.e4(c), C.e4(d)) - np.outer(C.e4(d), C.e4(c))
        z = C.to_vec(ph * np.kron(A, EPS2))
        Zq.append(Nb.T @ C.real(z / np.linalg.norm(z)))
Zq = np.array(Zq).T
Pq = Zq @ np.linalg.pinv(Zq)
Qperp = np.linalg.svd(np.eye(62) - Pq)[0][:, :56]
print("\nquark-sextet directions: a(z) = 4, and every channel built from Delta alone has b(z) = 4 F0 exactly (rho_eff = 1);")
bq = [(VARS[i][0], max(np.linalg.eigvalsh(Zq.T @ VARS[i][2] @ Zq)) / 4.0, min(np.linalg.eigvalsh(Zq.T @ VARS[i][2] @ Zq)) / 4.0,
       VARS[i][3]) for i in range(nv) if VARS[i][1] == 'pos']
for nm, bmax, bmin, f0 in bq:
    if abs(bmax) > 1e-9 or abs(f0) > 1e-9:
        print(f"   {nm:34s} b/4 on the quark sextet in [{bmin:+.4f}, {bmax:+.4f}]  F0 {f0:.4f}")
print(f"\n({time.time() - T0:.0f} s)")
