"""Scoping XI, task 3: one-loop running of per-multiplet curvature couplings in the H_b engine (Test BS 'bsx', read-only
through the rider INF's inf_rc).

Formula (real canonical scalars, V = (1/24) lam_abcd phi^4, two-component fermions with M(phi) = Y^a phi_a):
  16 pi^2 d(xi_ab - delta_ab/6)/dt = lam_abef (xi - 1/6)_ef + [(xi - 1/6) gamma + gamma (xi - 1/6)]_ab
  with 16 pi^2 gamma_ab = (1/2) tr(Y^a+ Y^b + h.c.) - 3 g^2 C2(a) delta_ab,
i.e. (xi - 1/6) R runs exactly as a mass matrix m^2_ab. SM check: (xi - 1/6)(12 lam + 6 y_t^2 - 9/2 g^2 - 3/2 g'^2).
Per PS multiplet i (blocks R, L, P, S, X) with delta_i = xi_i - 1/6:
  16 pi^2 d delta_i / dt = sum_j Ahat_ij delta_j + (2 Y2_i - 6 sum_G g_G^2 C2_G(i)) delta_i,
  Ahat_ij = (1/n_i) sum_{a in i, e in j} lam_aaee,  lam_aaee = 2 [Hess V(e_a)]_ee,
  Y2_i = (1/n_i) sum_{a in i} sum_fam Re tr(Y^a+ Y^a).
Controls: (C1) the norm term R.A2 = (|p_A|^2)^2/4 must give Ahat_ij = 2 (n_j + 2 delta_ij) on A = R, L, X;
(C2) isotropy of sum_e lam_abee inside each block (random directions); (C3) parity: rows R and L mirror.
Output: out/xi_run.json, out/xi_T.npz (cache of the per-invariant tensors)."""
import os, sys, json, math, pathlib, time
sys.dont_write_bytecode = True
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
INFW = NOTES / 'benchmark_sextet_riders_2026-11-26' / 'working' / 'inflation'
os.environ['INF_POINT'] = 'H_b'
sys.path.insert(0, str(INFW))
t0 = time.time()
import inf_rc as RC   # noqa: E402 (rider INF, read-only)
import numpy as np    # noqa: E402
from scipy.integrate import solve_ivp   # noqa: E402

OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
C = RC.C; S = RC.S; R = RC.R; B = S.M.B
N = C.n; K = S.K
BL = [nm for nm, _ in C.fields]
MASK = {nm: np.asarray(C.mask(nm), bool) for nm in BL}
NI = {nm: int(MASK[nm].sum()) for nm in BL}
IDX = {nm: np.where(MASK[nm])[0] for nm in BL}
C2 = {'R': (4.5, 0.0, 2.0), 'L': (4.5, 2.0, 0.0), 'P': (0.0, 0.75, 0.75), 'S': (4.0, 0.75, 0.75), 'X': (2.5, 0.0, 0.0)}
K16 = 16 * math.pi ** 2


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


out = dict(blocks=BL, n=NI, setup=RC.SETUP_SEC, LB=RC.LB, MR=RC.MR, C2=C2)
log(f'setup {RC.SETUP_SEC} s; blocks {NI}; K {K}')

# ------------------------------------------------------------------ per-invariant tensors T[k, i, j]
cache = OUT / 'xi_T.npz'
if cache.exists():
    z = np.load(cache)
    T = z['T']
    log('T from cache')
else:
    T = np.zeros((K, len(BL), len(BL)))
    tt = time.time()
    for a in range(N):
        e = np.zeros(N); e[a] = 1.0
        Hs = np.array(B.hess(e))            # (K, N, N)
        d = np.einsum('kee->ke', Hs)        # diagonal entries per invariant
        i = [nm for nm in BL if MASK[nm][a]][0]
        ii = BL.index(i)
        for jj, j in enumerate(BL):
            T[:, ii, jj] += 2.0 * d[:, MASK[j]].sum(axis=1) / NI[i]
        if a == 0:
            log(f'  first hess call {time.time() - tt:.2f} s')
    np.savez(cache, T=T)
    log(f'T built ({time.time() - tt:.0f} s)')


def Ahat(c):
    return np.tensordot(np.asarray(c, float), T, axes=1)


# C1: the norm term
A2 = np.asarray(R.A2, float)
Ac = Ahat(A2)
inA = ['R', 'L', 'X']
exp = np.zeros_like(Ac)
for ii, i in enumerate(BL):
    for jj, j in enumerate(BL):
        if i in inA and j in inA:
            exp[ii, jj] = 2 * (NI[j] + 2 * (i == j))
out['C1'] = dict(Ahat_A2=Ac.tolist(), expected=exp.tolist(), maxdiff=float(np.abs(Ac - exp).max()),
                 Aexp_res=R.Aexp_res)
log(f'C1 (norm term): max |Ahat - 2(n_j + 2 delta)| = {out["C1"]["maxdiff"]:.2e} (A-expansion residual {R.Aexp_res})')


# ------------------------------------------------------------------ Yukawa tensors W[i][k, k']
names = list(S.names)
W = {i: np.zeros((len(names), len(names)), complex) for i in BL}
for a in range(N):
    e = np.zeros(N); e[a] = 1.0
    Ys = [np.asarray(S.M.ys[k](e), complex) for k in names]
    i = [nm for nm in BL if MASK[nm][a]][0]
    for p, Yp in enumerate(Ys):
        for q, Yq in enumerate(Ys):
            W[i][p, q] += np.trace(Yp.conj().T @ Yq) / NI[i]
log('Yukawa tensors built; diag ' + str({i: np.real(np.diag(W[i])).round(4).tolist() for i in BL}))


def Y2(fam):
    out_ = {}
    for i in BL:
        s = 0.0
        for cpf in fam:
            v = np.array([complex(cpf[k]) for k in names])
            s += float(np.real(v.conj() @ W[i] @ v))
        out_[i] = s
    return out_


def Mmat(tau):
    c, g, fam = RC.couplings(tau)
    A = Ahat(c)
    y2 = Y2(fam)
    gg = (g['4'] ** 2, g['L'] ** 2, g['R'] ** 2)
    D = np.array([2 * y2[i] - 6 * sum(gq * cq for gq, cq in zip(gg, C2[i])) for i in BL])
    return A + np.diag(D), dict(A=A, D=D, y2=y2, g=g)


# C2: isotropy at Lambda_b and m_R; C3 parity
rng = np.random.default_rng(7)
iso = {}
for tau in (0.0, RC.TAU_MAX):
    c, g, fam = RC.couplings(tau)
    A = Ahat(c)
    row = {}
    for ii, i in enumerate(BL):
        vals = []
        for _ in range(4):
            p = np.zeros(N); p[IDX[i]] = rng.normal(size=NI[i]); p /= np.linalg.norm(p)
            Hp = np.tensordot(np.asarray(c, float), np.array(B.hess(p)), axes=1)
            vals.append([2 * float(np.trace(Hp[np.ix_(MASK[j], MASK[j])])) for j in BL])
        vals = np.array(vals)
        row[i] = dict(random_dirs=vals.tolist(), Ahat_row=A[ii].tolist(),
                      max_rel_dev=float(np.abs(vals - A[ii]).max() / max(1e-12, np.abs(A[ii]).max())))
    iso[f'{tau:.4f}'] = row
    log(f'C2 isotropy tau {tau:.3f}: ' + ', '.join(f'{i} {row[i]["max_rel_dev"]:.2e}' for i in BL))
out['C2_isotropy'] = iso

# ------------------------------------------------------------------ the trajectory
taus = np.linspace(0.0, RC.TAU_MAX, 41)
traj = []
for tau in taus:
    M, parts = Mmat(float(tau))
    w = np.linalg.eigvals(M)
    c, g, fam = RC.couplings(float(tau))
    traj.append(dict(tau=float(tau), mu=float(RC.MR * math.exp(tau)), M=M.tolist(), A=parts['A'].tolist(),
                     D=parts['D'].tolist(), y2=parts['y2'], g=parts['g'], eig=sorted(np.real(w).tolist()),
                     cnorm=float(np.linalg.norm(c))))
out['traj'] = traj
log('M(m_R) =\n' + np.array2string(np.array(traj[0]['M']), precision=3))
log('M(Lambda_b) =\n' + np.array2string(np.array(traj[-1]['M']), precision=3))
log('eig(M) at m_R: ' + str(np.round(traj[0]['eig'], 3)) + '; at Lambda_b: ' + str(np.round(traj[-1]['eig'], 3)))


def propagator(tau_hi, tau_lo, rtol=1e-9):
    """P with delta(tau_lo) = P delta(tau_hi), integrating 16 pi^2 d delta/dtau = M delta downward."""
    def rhs(tau, y):
        M, _ = Mmat(tau)
        P = y.reshape(5, 5)
        return (M @ P / K16).ravel()
    sol = solve_ivp(rhs, (tau_hi, tau_lo), np.eye(5).ravel(), rtol=rtol, atol=1e-12, method='RK45')
    return sol.y[:, -1].reshape(5, 5)


P_full = propagator(RC.TAU_MAX, 0.0)
out['P_Lb_to_mR'] = P_full.tolist()
log('P (Lambda_b -> m_R) =\n' + np.array2string(P_full, precision=4))
# partial ranges: where the scalar sector is perturbative
for tau_hi in (RC.TAU_MAX - 0.5, RC.TAU_MAX - 1.0, RC.TAU_MAX - 2.0):
    Pp = propagator(tau_hi, 0.0)
    out[f'P_from_tau_{tau_hi:.3f}'] = Pp.tolist()
    log(f'P (tau {tau_hi:.3f} = {RC.MR * math.exp(tau_hi):.3e} GeV -> m_R) =\n' + np.array2string(Pp, precision=4))

starts = {'minimal_0': 0.0, 'AS_1e-3': 1e-3, 'conformal': 1 / 6}
res = {}
for lab, x0 in starts.items():
    d0 = np.full(5, x0 - 1 / 6)
    d1 = P_full @ d0
    res[lab] = dict(xi_Lb=x0, xi_mR={i: float(1 / 6 + d1[k]) for k, i in enumerate(BL)})
    log(f'start {lab}: xi(m_R) = ' + ', '.join(f'{i} {1 / 6 + d1[k]:.5f}' for k, i in enumerate(BL)))
out['starts'] = res
# one multiplet at a time at xi = 0 at Lambda_b, others 1/6
single = {}
for k, i in enumerate(BL):
    d0 = np.zeros(5); d0[k] = -1 / 6
    if i in ('R', 'L'):
        d0[BL.index('R')] = d0[BL.index('L')] = -1 / 6
    d1 = P_full @ d0
    single[i] = {j: float(1 / 6 + d1[m]) for m, j in enumerate(BL)}
out['single_block_zero'] = single
out['sec'] = round(time.time() - t0, 1)
(OUT / 'xi_run.json').write_text(json.dumps(out, indent=1, default=str), encoding='utf-8')
log('done')
