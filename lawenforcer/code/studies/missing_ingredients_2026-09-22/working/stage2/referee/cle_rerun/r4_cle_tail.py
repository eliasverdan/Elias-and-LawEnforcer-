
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
