"""itl_checks.py -- numerical checks for the indefinite-trace lemma (28 Oct 2026; NOTE.md sec. 5).

Conventions are the record's one-family finite space, copied from scripts/fst_check.py (kr, close, real_structures)
and scripts/fst_check2.py l.11-47 (not imported: fst_check2 runs its order-zero checks at import):
  H_F = C^32 = S(V+) (x) S(V-); Gam = the ten Cl(6,4) generators; chi_+ = colour-block chirality (+1 on "4");
  chi_- = weak-block chirality (+1 on 2_L, -1 on 2_R); gamma_F = chi_+ chi_-; J = C o conj with J^2 = +1.
Sectors: L = (4,2_L) and R = (4,2_R) are the particle slots (the "4" sector, dt_fin.py l.5); Lb, Rb their conjugates.
The Majorana block: D(H) = M + M^dag, M = sum_ab H_ab |J r_a><r_b| (R -> Rb), H complex symmetric 8 x 8 in the
basis r_(I,t) = e4[I] (x) e2R[t]; for H = l l^T this is fst_check3.majorana_on(l).

Checks (C1-C10, as in NOTE.md sec. 5). numpy only. Run from this folder:  python itl_checks.py
"""
import itertools
import numpy as np

rng = np.random.default_rng(20261028)
TOL = 1e-9
I2 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)


def kr(*ms):
    out = ms[0]
    for m in ms[1:]:
        out = np.kron(out, m)
    return out


def close(a, b, tol=TOL):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b)))) < tol


def mx(a):
    return float(np.max(np.abs(a)))


def real_structures(G):
    """fst_check.real_structures, verbatim logic: C = product of a subset of gammas with C conj(G_a) C^-1 = eta G_a."""
    n, dim, found = len(G), G[0].shape[0], {}
    for eta in (+1, -1):
        for r in range(n + 1):
            for T in itertools.combinations(range(n), r):
                C = np.eye(dim, dtype=complex)
                for a in T:
                    C = C @ G[a]
                Ci = np.linalg.inv(C)
                if all(close(C @ np.conj(G[a]) @ Ci, eta * G[a]) for a in range(n)):
                    found[eta] = (T, C)
                    break
            if eta in found:
                break
    return found


def line(tag, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {tag}: {detail}")
    return ok


results = []

# ---------------------------------------------------------------- C1 the record's Cl(6,4) module (fst_check2 l.11-47)
g6 = [kr(s1, I2, I2), kr(s2, I2, I2), kr(s3, s1, I2), kr(s3, s2, I2), kr(s3, s3, s1), kr(s3, s3, s2)]
chi6 = 1j * g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]
g4 = [1j * kr(s1, I2), 1j * kr(s2, I2), 1j * kr(s3, s1), 1j * kr(s3, s2)]
chi4 = g4[0] @ g4[1] @ g4[2] @ g4[3]
I8, I4, N = np.eye(8), np.eye(4), 32
Gam = [np.kron(g, I4) for g in g6] + [np.kron(chi6, g) for g in g4]
eta = [1] * 6 + [-1] * 4
cl_ok = all(close(Gam[a] @ Gam[b] + Gam[b] @ Gam[a], (2 * eta[a] * np.eye(N)) if a == b else np.zeros((N, N)))
            for a in range(10) for b in range(10))
chi_p = np.kron(chi6, I4)
chi_m = np.kron(I8, chi4)
gF = chi_p @ chi_m
T_C, C = real_structures(Gam)[+1]
Ci = np.linalg.inv(C)


def Jop(X):
    return C @ np.conj(X) @ Ci


def Jv(v):
    return C @ np.conj(v)


j_ok = (close(C @ np.conj(C), np.eye(N)) and close(Jop(gF), -gF) and close(Jop(chi_p), -chi_p)
        and close(Jop(chi_m), chi_m) and close(C @ C.conj().T, np.eye(N)))
results.append(line('C1 conventions', cl_ok and j_ok,
                    f'Clifford relations {cl_ok}; J = C o conj, C = Gam{T_C}: J^2 = +1, J gF = -gF J, '
                    f'J chi_+ = -chi_+ J, J chi_- = +chi_- J, C unitary: {j_ok}'))

# PS generators (jl_common.finite_objects l.719-727)
so6 = [np.kron(0.5 * g6[a] @ g6[b], I4) for a in range(6) for b in range(a + 1, 6)]
eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]


def M4(a, b):
    return 0.5 * g4[a] @ g4[b] if a < b else -0.5 * g4[b] @ g4[a]


qA = [0.5 * (M4(j, k) + M4(0, i)) for (i, j, k) in eps3]
qB = [0.5 * (M4(j, k) - M4(0, i)) for (i, j, k) in eps3]
chi4L = (I4 + chi4) / 2
qL, qR = (qA, qB) if np.linalg.norm(chi4L @ qA[0] @ chi4L) > 1e-6 else (qB, qA)
suL = [np.kron(I8, q) for q in qL]
suR = [np.kron(I8, q) for q in qR]
PS = so6 + suL + suR

# sectors
Pp, Pm = (np.eye(N) + chi_p) / 2, (np.eye(N) - chi_p) / 2
PLw, PRw = (np.eye(N) + chi_m) / 2, (np.eye(N) - chi_m) / 2
SECT = {'L': Pp @ PLw, 'R': Pp @ PRw, 'Lb': Pm @ PLw, 'Rb': Pm @ PRw}
sect_ok = (all(close(SECT[s] @ SECT[s], SECT[s]) for s in SECT) and close(sum(SECT.values()), np.eye(N))
           and close(Jop(SECT['R']), SECT['Rb']) and close(Jop(SECT['L']), SECT['Lb'])
           and all(close(G @ SECT[s], SECT[s] @ G) for G in PS for s in SECT))
ranks = {s: int(round(np.trace(SECT[s]).real)) for s in SECT}
gF_on = {s: complex(np.trace(gF @ SECT[s]) / ranks[s]).real for s in SECT}
results.append(line('C1 sectors', sect_ok and set(ranks.values()) == {8},
                    f'ranks {ranks}; PS-invariant, J maps R -> Rb and L -> Lb: {sect_ok}; gamma_F on sectors {gF_on}'))

# ---------------------------------------------------------------- C2 the commutant of PS on H_F is the four sector projectors
rows = [np.kron(np.eye(N), G) - np.kron(G.T, np.eye(N)) for G in PS]          # vec(KG - GK) with column stacking
A = np.vstack(rows)
gram = sum(Rw.conj().T @ Rw for Rw in rows)                                   # A^dag A, 1024 x 1024
evg = np.linalg.eigvalsh(gram)
null_dim = int(np.sum(evg < 1e-9 * evg[-1]))
proj_in = all(mx(A @ SECT[s].reshape(-1, order='F')) < 1e-9 for s in SECT)
results.append(line('C2 commutant', null_dim == 4 and proj_in,
                    f'dim of {{K : [K, G] = 0 for all 21 PS generators}} = {null_dim}; the four sector projectors lie in '
                    f'it: {proj_in}. So every PS-invariant weight is sum_s k_s P_s (Schur)'))

# ---------------------------------------------------------------- C3 the Majorana block
def basis_in(P):
    idx = np.where(np.abs(np.diag(P)) > 0.5)[0]
    assert close(P, np.diag(np.diag(P))), 'projector not diagonal in the standard basis'
    vs = []
    for i in idx:
        v = np.zeros(P.shape[0], complex)
        v[i] = 1.0
        vs.append(v)
    return vs


e4 = [np.asarray(v) for v in basis_in((I8 + chi6) / 2)]                      # the "4" inside S(V+), as in fst_check3
e2R = [np.asarray(v) for v in basis_in((I4 - chi4) / 2)]
rb = [np.kron(e4[I], e2R[t]) for I in range(4) for t in range(2)]             # r_(I,t), index a = 2I + t
Rb_basis_ok = all(close(SECT['R'] @ r, r) for r in rb)


def Dmaj(H):
    M = sum(H[a, b] * np.outer(Jv(rb[a]), rb[b].conj()) for a in range(8) for b in range(8))
    return M + M.conj().T


def rand_sym(scale=1.0):
    X = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    return scale * (X + X.T) / 2


def rand_unitary(n):
    Z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, Rr = np.linalg.qr(Z)
    return Q @ np.diag(np.diag(Rr) / np.abs(np.diag(Rr)))


H0 = rand_sym()
D0 = Dmaj(H0)
sig = np.linalg.svd(H0, compute_uv=False)
ev = np.sort(np.linalg.eigvalsh(D0))
ev_exp = np.sort(np.concatenate([sig, -sig, np.zeros(16)]))
c3 = (Rb_basis_ok and close(D0, D0.conj().T) and close(D0 @ gF + gF @ D0, 0 * D0) and close(Jop(D0), D0)
      and close(ev, ev_exp, 1e-9))
results.append(line('C3 Majorana block', c3,
                    f'D(H) Hermitian, odd (anticommutes with gamma_F), J-real; spec = {{+-sigma_k}} + 16 zeros with '
                    f'sigma_k the Takagi values of H (max dev {mx(ev - ev_exp):.1e})'))

# ---------------------------------------------------------------- helpers: functions of Hermitian operators
def fun_of(Hm, f):
    w, V = np.linalg.eigh(Hm)
    return (V * f(w)) @ V.conj().T


FS = {'heat e^-x': lambda x: np.exp(-x),
      'sign-changing e^-x cos 3x': lambda x: np.exp(-x) * np.cos(3 * x),
      'complex e^-(1+2i)x': lambda x: np.exp(-(1 + 2j) * x),
      'Gaussian e^-x^2': lambda x: np.exp(-x ** 2)}


def rand_weight():
    k = rng.normal(size=4) + 1j * rng.normal(size=4)                  # complex, any sign: no positivity assumed
    return sum(kk * SECT[s] for kk, s in zip(k, SECT)), dict(zip(SECT, k))


# ---------------------------------------------------------------- C4 U(8) invariance of weighted traces, linear and not
worst_lin, worst_nl, ntest = 0.0, 0.0, 0
for trial in range(20):
    H = rand_sym(rng.uniform(0.2, 2.0))
    W = rand_unitary(8)
    H2 = W @ H @ W.T
    D1, D2 = Dmaj(H), Dmaj(H2)
    Q1, Q2 = D1 @ D1, D2 @ D2
    K, _ = rand_weight()
    K2, _ = rand_weight()
    for f in FS.values():
        a1, a2 = np.trace(K @ fun_of(Q1, f)), np.trace(K @ fun_of(Q2, f))
        worst_lin = max(worst_lin, abs(a1 - a2) / max(1.0, abs(a1)))
        ntest += 1
    # non-linear functionals of (D, K): products, nested traces, a weighted determinant
    nl1 = [np.trace(K @ fun_of(Q1, FS['heat e^-x']) @ K2 @ fun_of(Q1, FS['Gaussian e^-x^2'])),
           np.trace(K @ Q1) * np.trace(K2 @ Q1 @ Q1),
           np.linalg.slogdet(np.eye(N) + K @ Q1)[1]]
    nl2 = [np.trace(K @ fun_of(Q2, FS['heat e^-x']) @ K2 @ fun_of(Q2, FS['Gaussian e^-x^2'])),
           np.trace(K @ Q2) * np.trace(K2 @ Q2 @ Q2),
           np.linalg.slogdet(np.eye(N) + K @ Q2)[1]]
    worst_nl = max(worst_nl, max(abs(x - y) / max(1.0, abs(x)) for x, y in zip(nl1, nl2)))
results.append(line('C4 U(8) invariance', worst_lin < 1e-10 and worst_nl < 1e-10,
                    f'H -> W H W^T, W random in U(8), complex PS-invariant weights: weighted traces (4 cutoffs x 20 '
                    f'cases) rel. dev {worst_lin:.1e}; non-linear functionals (nested traces, products, '
                    f'weighted log det) rel. dev {worst_nl:.1e}'))

# ---------------------------------------------------------------- C5 control: a weight outside the commutant breaks it
Hm_ = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
Kbad = SECT['R'] @ (Hm_ + Hm_.conj().T) @ SECT['R']
Kcol = sum(cI * np.kron(np.outer(e4v, e4v.conj()), I4) for cI, e4v in zip((1.0, 1.0, 1.0, 3.0), e4)) @ SECT['R']
#      ^ a colour-non-universal weight on R: lepton slot weighted 3, quarks 1 (breaks SU(4) to SU(3) x U(1))
dev_bad, dev_col = 0.0, 0.0
for trial in range(5):
    H = rand_sym()
    W = rand_unitary(8)
    Q1, Q2 = Dmaj(H) @ Dmaj(H), Dmaj(W @ H @ W.T) @ Dmaj(W @ H @ W.T)
    f = FS['heat e^-x']
    dev_bad = max(dev_bad, abs(np.trace(Kbad @ fun_of(Q1, f)) - np.trace(Kbad @ fun_of(Q2, f))))
    dev_col = max(dev_col, abs(np.trace(Kcol @ fun_of(Q1, f)) - np.trace(Kcol @ fun_of(Q2, f))))
col_breaks_PS = any(not close(G @ Kcol, Kcol @ G) for G in PS)
results.append(line('C5 control', dev_bad > 1e-3 and dev_col > 1e-3 and col_breaks_PS,
                    f'a random Hermitian weight on R: dev {dev_bad:.2e}; a colour-non-universal weight (not '
                    f'PS-invariant: {col_breaks_PS}): dev {dev_col:.2e}. The hypothesis is needed'))

# ---------------------------------------------------------------- C6 the reduction to the Takagi values
worst = 0.0
for trial in range(10):
    H = rand_sym(rng.uniform(0.2, 2.0))
    sg = np.linalg.svd(H, compute_uv=False)
    K, k = rand_weight()
    Q = Dmaj(H) @ Dmaj(H)
    for f in FS.values():
        lhs = np.trace(K @ fun_of(Q, f))
        rhs = 8 * (k['L'] + k['Lb']) * f(np.array(0.0)) + (k['R'] + k['Rb']) * np.sum(f(sg ** 2))
        worst = max(worst, abs(lhs - rhs) / max(1.0, abs(lhs)))
results.append(line('C6 reduction', worst < 1e-10,
                    f'Tr(K f(D^2)) = 8(k_L + k_Lb) f(0) + (k_R + k_Rb) sum_k f(sigma_k^2); rel. dev {worst:.1e}'))

# ---------------------------------------------------------------- C7 odd functionals vanish on the Majorana block
worst_odd, ctrl_odd = 0.0, 0.0
for trial in range(10):
    H = rand_sym()
    D = Dmaj(H)
    K, _ = rand_weight()
    for f in FS.values():
        worst_odd = max(worst_odd, abs(np.trace(K @ D @ fun_of(D @ D, f))))
    Z = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
    ctrl_odd = max(ctrl_odd, abs(np.trace(Z @ D @ fun_of(D @ D, FS['heat e^-x']))))
results.append(line('C7 odd part', worst_odd < 1e-10 and ctrl_odd > 1e-3,
                    f'Tr(K D g(D^2)) for PS-invariant K: max {worst_odd:.1e}; for a generic weight: {ctrl_odd:.2e}'))

# ---------------------------------------------------------------- C8 an extra spectral factor of any sign (base/vertical)
n = 6
worst_red, worst_inv = 0.0, 0.0
for trial in range(8):
    a_spec = rng.uniform(-2.0, 3.0, size=n)                          # indefinite: eigenvalues of both signs
    U6 = rand_unitary(n)
    Aop = U6 @ np.diag(a_spec) @ U6.conj().T
    Ks = {}
    for s in SECT:
        Z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        Ks[s] = Z                                                     # arbitrary (non-Hermitian, indefinite) per sector
    Ktot = sum(np.kron(Ks[s], SECT[s]) for s in SECT)
    H = rand_sym(rng.uniform(0.2, 1.5))
    W = rand_unitary(8)
    sg = np.linalg.svd(H, compute_uv=False)
    for name in ('Gaussian e^-x^2', 'sign-changing e^-x cos 3x', 'complex e^-(1+2i)x'):
        f = FS[name]
        tot = []
        for HH in (H, W @ H @ W.T):
            D = Dmaj(HH)
            Big = np.kron(Aop, np.eye(N)) + np.kron(np.eye(n), D @ D)
            tot.append(np.trace(Ktot @ fun_of(Big, f)))
        c0 = 8 * np.trace((Ks['L'] + Ks['Lb']) @ fun_of(Aop, f))
        red = c0 + sum(np.trace((Ks['R'] + Ks['Rb']) @ fun_of(Aop + x * np.eye(n), f)) for x in sg ** 2)
        worst_red = max(worst_red, abs(tot[0] - red) / max(1.0, abs(red)))
        worst_inv = max(worst_inv, abs(tot[0] - tot[1]) / max(1.0, abs(tot[0])))
results.append(line('C8 extra factor', worst_red < 1e-9 and worst_inv < 1e-9,
                    f'Tr(K f(A (x) 1 + 1 (x) D^2)), A with spectrum of both signs, K = sum_s K_s (x) P_s arbitrary: '
                    f'= c0 + sum_k Tr_X((K_R + K_Rb) f(A + sigma_k^2)) to {worst_red:.1e}; U(8)-invariant to '
                    f'{worst_inv:.1e}'))

# ---------------------------------------------------------------- C9 the lock with an effective cutoff f_rho
ugrid = np.linspace(0.0, 60.0, 240001)


def trap(y, x):
    return float(np.sum((y[1:] + y[:-1]) * np.diff(x)) / 2)


def make_frho(base, atoms):
    return lambda v: sum(r * base(v + w) for r, w in atoms)


def F_of(frho, m):
    return trap(ugrid * frho(ugrid + m), ugrid)                       # F(m) = int_0^inf u f(u+m) du


def V_of(frho, ms):
    return sum(F_of(frho, m) for m in ms)


xi = np.linspace(0.0, 1.0, 4001)


def pi_of(frho, q):
    return 4 * trap(xi * (1 - xi) * frho(xi * (1 - xi) * q), xi)


def kernel_rhs(frho, M, mp):
    u = np.linspace(0.0, M, 20001)
    K = (M - u) - sum(np.maximum(mk - u, 0.0) for mk in mp)
    return trap(frho(u) * K, u)


bases = {'Gaussian': lambda v: np.exp(-v ** 2), 'damped cos': lambda v: np.exp(-v) * np.cos(4 * v)}
id_dev, n_id = 0.0, 0
for trial in range(6):
    atoms = [(rng.uniform(-2, 2), rng.uniform(-1, 2)) for _ in range(3)]
    for bname, base in bases.items():
        fr = make_frho(base, atoms)
        M = rng.choice([0.05, 0.5, 2.0])
        mp = rng.dirichlet(np.ones(8)) * M
        lhs = V_of(fr, [M] + [0.0] * 7) - V_of(fr, mp)
        rhs = kernel_rhs(fr, M, mp)
        id_dev = max(id_dev, abs(lhs - rhs) / max(1e-3, abs(lhs)))
        n_id += 1
results.append(line('C9a kernel identity', id_dev < 1e-5,
                    f'V(M,0..0) - V(m\') = int_0^M f_rho(u) K(u) du with K >= 0 (thm:lock, first step) for '
                    f'f_rho = sum_j rho_j f(. + w_j), rho_j of both signs: {n_id} cases, max rel. dev {id_dev:.1e}'))

n_scan, n_pref, n_viol = 0, 0, 0
qgrid_frac = np.linspace(0.0, 1.0, 401)
for trial in range(400):
    natoms = rng.integers(1, 4)
    atoms = [(rng.uniform(-2, 2), rng.uniform(-1, 2)) for _ in range(natoms)]
    base = bases['Gaussian'] if trial % 2 == 0 else bases['damped cos']
    fr = make_frho(base, atoms)
    M = float(rng.choice([0.02, 0.2, 1.0, 3.0]))
    spread = [M / 8] * 8
    two = [M / 2, M / 2] + [0.0] * 6
    rnd = list(rng.dirichlet(np.ones(8)) * M)
    V1 = kernel_rhs(fr, M, spread), kernel_rhs(fr, M, two), kernel_rhs(fr, M, rnd)   # = V(rank one) - V(m')
    n_scan += 1
    if min(V1) < -1e-9:                                                # rank one cheaper than some spectrum of equal norm
        n_pref += 1
        pis = [pi_of(fr, 4 * M * t) for t in qgrid_frac]
        if min(pis) >= 0:
            n_viol += 1
results.append(line('C9b lock scan', n_viol == 0 and n_pref > 0,
                    f'{n_scan} random signed effective cutoffs; {n_pref} prefer rank one at their M; in every one '
                    f'pi_(f_rho) < 0 somewhere on [0, 4M] (violations: {n_viol})'))

# ---------------------------------------------------------------- C10 the record's four Krein forms as weights
forms = {'1': np.eye(N), 'gamma_F': gF, 'chi_+': chi_p, 'chi_-': chi_m}
fac = {'SU(4)': so6, 'SU(2)_L': suL, 'SU(2)_R': suR}
print('\nC10  weights of the record\'s finite Krein forms (prop:lorentzian), used as trace weights')
print(f"{'form':>8} | k_R + k_Rb | induced YM coefficient  -sum_a Tr(beta T_a T_a)  for SU(4), SU(2)_L, SU(2)_R")
tab = {}
for nm, beta in forms.items():
    w_maj = complex(np.trace(beta @ SECT['R']) / 8 + np.trace(beta @ SECT['Rb']) / 8).real
    ym = [float(np.real(-sum(np.trace(beta @ G @ G) for G in fac[g]))) for g in fac]
    tab[nm] = (w_maj, ym)
    print(f"{nm:>8} | {w_maj:+10.3f} | " + ', '.join(f'{y:+8.3f}' for y in ym))

# shape test with the heat-kernel density F(m) = e^{-m} at equal norm: D5, an entangled rank-one line, the spread point
lnu = rb[6]                                                           # e4[3] (x) e2R[0]: the nu_R direction (I=4, up)
lent = (rb[6] + rb[5]) / np.sqrt(2)                                   # e4[3] (x) e2R[0] + e4[2] (x) e2R[1]: Schmidt rank 2


def H_line(l):
    c = np.array([np.vdot(r, l) for r in rb])
    return np.outer(c, c)


t = 1.3
Hs = {'D5 (product line)': t * H_line(lnu), 'entangled rank-one line': t * H_line(lent),
      'spread (H ~ 1)': t * np.eye(8) / np.sqrt(8)}
for nm_, HH in Hs.items():
    assert abs(np.linalg.norm(HH) - t) < 1e-12
print('\n  heat-kernel density sum over spec D^2 of beta-weighted F(mu) = e^{-mu}, at equal norm ||H|| = 1.3:')
dens = {}
for nm, beta in forms.items():
    vals = {}
    for hn, HH in Hs.items():
        D = Dmaj(HH)
        vals[hn] = float(np.real(np.trace(beta @ fun_of(D @ D, lambda x: np.exp(-x)))))
    dens[nm] = vals
    order = sorted(vals, key=vals.get)
    print(f"  {nm:>8}: " + '; '.join(f'{hn} {vals[hn]:+.6f}' for hn in Hs) + f'   -> lowest: {order[0]}')
ok10 = (abs(tab['1'][0] - 2) < 1e-9 and abs(tab['gamma_F'][0]) < 1e-9 and abs(tab['chi_+'][0]) < 1e-9
        and abs(tab['chi_-'][0] + 2) < 1e-9
        and all(y > 0 for y in tab['1'][1]) and all(abs(y) < 1e-9 for y in tab['gamma_F'][1] + tab['chi_+'][1])
        and abs(tab['chi_-'][1][0]) < 1e-9 and tab['chi_-'][1][1] > 0 and tab['chi_-'][1][2] < 0
        and min(dens['1'], key=dens['1'].get).startswith('spread')
        and abs(dens['chi_-']['D5 (product line)'] - dens['chi_-']['entangled rank-one line']) < 1e-12
        and dens['chi_-']['D5 (product line)'] < dens['chi_-']['spread (H ~ 1)']
        and max(dens['gamma_F'].values()) - min(dens['gamma_F'].values()) < 1e-12
        and max(dens['chi_+'].values()) - min(dens['chi_+'].values()) < 1e-12)
results.append(line('C10 Krein forms', ok10,
                    'weights 2, 0, 0, -2 on the Majorana block; 1 induces healthy YM terms and prefers the spread; '
                    'gamma_F and chi_+ are blind to H and induce none; chi_- prefers rank one (D5 and the entangled '
                    'line tie, U(8)), with an SU(2)_R coefficient < 0 and none for SU(4)'))

# ---------------------------------------------------------------- C11 the (7,7) fundamental symmetries on the fibre factor
# Cl(1,3) (x)^ Cl(6,4) on C^4 (x) C^32 (MONO l.15072; convention v^2 = +G(v,v), base signature (+,-,-,-)):
# Gamma^mu = gamma^mu (x) 1, Gamma^a = gamma_5 (x) Gam[a]. Positive directions: base time and the six V+; negative:
# the three base space directions and the four V-.
gm = [np.kron(s1, I2), 1j * np.kron(s2, s1), 1j * np.kron(s2, s2), 1j * np.kron(s2, s3)]   # gamma^0..3, chiral basis
g5 = 1j * gm[0] @ gm[1] @ gm[2] @ gm[3]
etaM = [1, -1, -1, -1]
base_ok = (all(close(gm[a] @ gm[b] + gm[b] @ gm[a], (2 * etaM[a] * np.eye(4)) if a == b else np.zeros((4, 4)))
               for a in range(4) for b in range(4)) and close(g5 @ g5, np.eye(4)))
G14 = [np.kron(g, np.eye(N)) for g in gm] + [np.kron(g5, G) for G in Gam]
eta14 = etaM + eta
cl14 = all(close(G14[a] @ G14[b] + G14[b] @ G14[a],
                 (2 * eta14[a] * np.eye(4 * N)) if a == b else np.zeros((4 * N, 4 * N)))
           for a in range(14) for b in range(14))
pos = [a for a in range(14) if eta14[a] > 0]
neg = [a for a in range(14) if eta14[a] < 0]


def prod(idx):
    P = np.eye(4 * N, dtype=complex)
    for a in idx:
        P = P @ G14[a]
    return P


def phase_match(X, Y):
    """X = c Y for a unit-modulus c? returns (bool, c)."""
    i = np.unravel_index(np.argmax(np.abs(Y)), Y.shape)
    c = X[i] / Y[i]
    return close(X, c * Y) and abs(abs(c) - 1) < 1e-9, c


okp, cp = phase_match(prod(pos), np.kron(gm[0], chi_p))
okn, cn = phase_match(prod(neg), np.kron(gm[1] @ gm[2] @ gm[3], chi_m))
traceless = abs(np.trace(gm[0])) < 1e-12 and abs(np.trace(gm[1] @ gm[2] @ gm[3])) < 1e-12
results.append(line('C11 (7,7) Krein forms', base_ok and cl14 and okp and okn and traceless,
                    f'Cl(7,7) relations {cl14}; product of the 7 positive generators = ({cp:.0f}) gamma^0 (x) chi_+: '
                    f'{okp}; of the 7 negative = ({cn:.0f}) gamma^1 gamma^2 gamma^3 (x) chi_-: {okn}; both base factors '
                    f'traceless: {traceless}'))

# ---------------------------------------------------------------- C12 per-sector reduction with the Dirac blocks on (referee M1)
# D_F = D_dir + D(H). Two Dirac blocks: fst_check3's (l.16-17; colour-diagonal, odd in Cl(V-), a quaternion bidoublet)
# and a colour-universal complex bidoublet phi = diag(1, 0.3) (up != down), J-completed, as NAS c1 T6.
# For ANY finite D_F: Tr K f(A (x) 1 + 1 (x) D_F^2) = sum_s Tr_F[ P_s f_rho_s(D_F^2) ], f_rho_s(v) = Tr_X K_s f(A + v).
e2L = [np.asarray(v) for v in basis_in((I4 + chi4) / 2)]


def dirac_complex(phi):
    Y = np.zeros((N, N), complex)
    for I in range(4):
        for s_ in range(2):
            for t_ in range(2):
                Y += phi[s_, t_] * np.outer(np.kron(e4[I], e2L[s_]), np.kron(e4[I], e2R[t_]).conj())
    Z = Y + Y.conj().T
    return (Z + Jop(Z)) / 2


D_cplx = dirac_complex(np.diag([1.0, 0.3]))
worst12, dev_quat, dev_cplx = 0.0, 0.0, 0.0
for trial in range(6):
    yv = rng.normal(size=4)
    D_dir = sum(1j * yv[b] * np.kron(I8, g4[b]) for b in range(4)) if trial % 2 == 0 else D_cplx
    a_spec = rng.uniform(-2.0, 3.0, size=n)
    U6 = rand_unitary(n)
    Aop = U6 @ np.diag(a_spec) @ U6.conj().T
    Ks = {s: rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)) for s in SECT}
    Ktot = sum(np.kron(Ks[s], SECT[s]) for s in SECT)
    H = rand_sym(rng.uniform(0.2, 1.5))
    DF = D_dir + Dmaj(H)
    lam, vec_ = np.linalg.eigh(DF @ DF)
    for name in ('Gaussian e^-x^2', 'complex e^-(1+2i)x'):
        f = FS[name]
        lhs = np.trace(Ktot @ fun_of(np.kron(Aop, np.eye(N)) + np.kron(np.eye(n), DF @ DF), f))
        rhs = 0.0
        for s in SECT:
            wts = np.real(np.einsum('ij,ik,kj->j', vec_.conj(), SECT[s], vec_))      # <v_i|P_s|v_i>
            frs = np.array([np.trace(Ks[s] @ fun_of(Aop + l_ * np.eye(n), f)) for l_ in lam])
            rhs = rhs + np.sum(wts * frs)
        worst12 = max(worst12, abs(lhs - rhs) / max(1.0, abs(lhs)))
    # does U(8) survive? a quaternion bidoublet: yes (an L-rotation compensates); a complex one with up != down: no
    W = rand_unitary(8)
    K, _ = rand_weight()
    t1 = np.trace(K @ fun_of((D_dir + Dmaj(H)) @ (D_dir + Dmaj(H)), FS['heat e^-x']))
    t2 = np.trace(K @ fun_of((D_dir + Dmaj(W @ H @ W.T)) @ (D_dir + Dmaj(W @ H @ W.T)), FS['heat e^-x']))
    if trial % 2 == 0:
        dev_quat = max(dev_quat, abs(t1 - t2))
    else:
        dev_cplx = max(dev_cplx, abs(t1 - t2))
dir_ok = all(close(Dd, Dd.conj().T) and close(Dd @ gF + gF @ Dd, 0 * Dd) and close(Jop(Dd), Dd)
             for Dd in (D_cplx, sum(1j * np.kron(I8, g4[b]) for b in range(4))))
results.append(line('C12 Dirac blocks on', worst12 < 1e-9 and dev_quat < 1e-10 and dev_cplx > 1e-6 and dir_ok,
                    f'D_F = D_dir + D(H) (Dirac blocks Hermitian, odd, J-real: {dir_ok}): per-sector reduction to '
                    f'{worst12:.1e}, so a horn-2 trace is a 4D sector-weighted spectral action with one effective '
                    f'cutoff per sector. U(8) with a quaternion bidoublet: dev {dev_quat:.1e} (survives); with a '
                    f'complex bidoublet, up != down: dev {dev_cplx:.1e} (broken: a carrier, as NAS c1 T6)'))

print(f'\nSUMMARY: {sum(results)}/{len(results)} checks pass')
