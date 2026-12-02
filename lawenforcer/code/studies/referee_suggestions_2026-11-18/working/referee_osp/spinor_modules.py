# Referee script (18 Nov 2026): are there finite-dimensional modules of osp(3,1|2) (complexified: osp(4|2)) whose even
# part is spinorial and small enough to matter for S8's rival M + M + 2.1 ?
# A real module with spinorial even part of real dimension <= 10 has a complexification W + conj(W), with the even part
# W_0 of complex dimension <= 5 made of Lorentz types (j1 half-integer, j2 integer). For spin 1/2 the candidates are
#   W_0 = m x (1/2,0; sp(2) singlet), m = 1, 2      and      W_0 = (1/2,0; sp(2) doublet).
# The odd generators Q_(mu a) are a (vector, doublet) of so(3,1) + sp(2). For an irreducible even component W_0 the odd
# part reachable from it is a sum of the components c of (vector, doublet) (x) W_0, each with multiplicity one, and
#   Q = sum_c x_c D^c + y_c U^c      (D^c: W_0 -> c,  U^c: c -> W_0, the covariant maps, unique up to scale).
# The relations {Q_a, Q_b} = d_ab^i E_i then read, with z_c = x_c y_c:
#   on W_0:      sum_c z_c (U^c_a D^c_b + U^c_b D^c_a) = d_ab^i rho_0(E_i)
#   on c:        z_c (D^c_a U^c_b + D^c_b U^c_a)       = d_ab^i rho_c(E_i)
#   from c to c' (both present):  D^c'_a U^c_b + D^c'_b U^c_a = 0.
# These are linear conditions on the z_c. With multiplicities (W_0 = C^m (x) irreducible, odd part C^p_c (x) c) the x, y
# become matrices and the same tensors appear, so the scalar problem decides the general one (see REFEREE_OSP.txt).
# Controls: the vector module U (even part = vector) and its parity reverse (even part = doublet of scalars).
# Run: py -3.11 spinor_modules.py > spinor_modules_output.txt
import itertools, numpy as np
np.set_printoptions(linewidth=160, suppress=True, precision=4)
def rk(M, tol=1e-9):
    s = np.linalg.svd(M, compute_uv=False); return int((s > tol * max(1.0, s[0] if len(s) else 1.0)).sum())
def nullsp(A, tol=1e-9):
    u, s, vh = np.linalg.svd(A); r = int((s > tol * max(1.0, s[0])).sum()); return vh[r:].conj().T
eta = np.diag([-1.0, 1, 1, 1]); par = [0, 0, 0, 0, 1, 1]
g = np.zeros((6, 6)); g[:4, :4] = eta; g[4, 5] = 1; g[5, 4] = -1
def X(A, B):
    M = np.zeros((6, 6)); s = (-1) ** (par[A] * par[B])
    for C in range(6):
        M[A, C] += g[B, C]; M[B, C] -= s * g[A, C]
    return M
lor = [(m, n) for m in range(4) for n in range(m + 1, 4)]; spp = [(4, 4), (4, 5), (5, 5)]
Ev = [X(*p) for p in lor] + [X(*p) for p in spp]                     # 9 even generators on U
Qv = [X(m, 4 + a) for m in range(4) for a in range(2)]              # 8 odd generators on U
flatE = np.array([M.ravel() for M in Ev]).T; flatQ = np.array([M.ravel() for M in Qv]).T
f = np.zeros((9, 8, 8)); dd = np.zeros((8, 8, 9))
for i in range(9):
    for a in range(8):
        c, res = np.linalg.lstsq(flatQ, (Ev[i] @ Qv[a] - Qv[a] @ Ev[i]).ravel(), rcond=None)[:2]
        assert np.allclose(flatQ @ c, (Ev[i] @ Qv[a] - Qv[a] @ Ev[i]).ravel()); f[i, a] = c
for a in range(8):
    for b in range(8):
        c = np.linalg.lstsq(flatE, (Qv[a] @ Qv[b] + Qv[b] @ Qv[a]).ravel(), rcond=None)[0]
        assert np.allclose(flatE @ c, (Qv[a] @ Qv[b] + Qv[b] @ Qv[a]).ravel()); dd[a, b] = c
fE = np.zeros((9, 9, 9))
for i in range(9):
    for j in range(9):
        c = np.linalg.lstsq(flatE, (Ev[i] @ Ev[j] - Ev[j] @ Ev[i]).ravel(), rcond=None)[0]; fE[i, j] = c
def is_rep(R):
    return all(np.allclose(R[i] @ R[j] - R[j] @ R[i], sum(fE[i, j, k] * R[k] for k in range(9)), atol=1e-9) for i in range(9) for j in range(9))
# ---- Lorentz representations (6 generators, in the order 'lor')
Lvec = [M[:4, :4] for M in Ev[:6]]
s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
gam = [1j * np.kron(sx, s0), np.kron(sy, sx), np.kron(sy, sy), np.kron(sy, sz)]       # gam_mu gam_nu + gam_nu gam_mu = 2 eta_mu nu
assert all(np.allclose(gam[m] @ gam[n] + gam[n] @ gam[m], 2 * eta[m, n] * np.eye(4)) for m in range(4) for n in range(4))
g5 = gam[0] @ gam[1] @ gam[2] @ gam[3]; g5 = g5 / np.sqrt((g5 @ g5)[0, 0])
def lor_rep_ok(Ls):
    R = list(Ls) + [np.zeros_like(Ls[0])] * 3; return is_rep(R)
for sign in (+1, -1):
    Ldir = [sign * 0.25 * (gam[m] @ gam[n] - gam[n] @ gam[m]) for (m, n) in lor]
    if lor_rep_ok(Ldir): break
assert lor_rep_ok(Ldir), 'no sign works'
w5, v5 = np.linalg.eig(g5)
Wp = np.linalg.qr(v5[:, np.abs(w5 - 1) < 1e-9])[0]; Wm = np.linalg.qr(v5[:, np.abs(w5 + 1) < 1e-9])[0]
def restrict(Ls, Bs):
    out = [Bs.conj().T @ L @ Bs for L in Ls]
    assert all(np.allclose(Bs @ o, L @ Bs, atol=1e-9) for o, L in zip(out, Ls)), 'not invariant'
    return out
Lp, Lm = restrict(Ldir, Wp), restrict(Ldir, Wm)                      # the two Weyl spinors
def tensor(La, Lb): return [np.kron(A, np.eye(Lb[0].shape[0])) + np.kron(np.eye(La[0].shape[0]), B) for A, B in zip(La, Lb)]
def rs(Lw, Bw):
    """gamma-traceless part of vector (x) Weyl spinor (Weyl spinor given by basis Bw inside the Dirac spinor)"""
    Lt = tensor(Lvec, Lw)
    for variant in (0, 1):
        # psi = sum_mu e_mu (x) psi^mu ; contraction sum_mu c_mu gam_mu psi^mu with c = 1 or eta
        Cm = np.hstack([(1 if variant == 0 else eta[m, m]) * gam[m] @ Bw for m in range(4)])       # 4 x (4 * 2)
        K = nullsp(Cm)
        try: return restrict(Lt, K)
        except AssertionError: continue
    raise RuntimeError('no invariant gamma-traceless subspace')
RSp, RSm = rs(Lp, Wp), rs(Lm, Wm)                                    # (1,1/2)-type and (1/2,1)-type, dimension 6 each
Ltriv = [np.zeros((1, 1), dtype=complex)] * 6
# ---- sp(2) representations (3 generators, in the order 'spp')
S2 = [M[4:, 4:].astype(complex) for M in Ev[6:]]
S1 = [np.zeros((1, 1), dtype=complex)] * 3
symb = np.array([[1, 0, 0, 0], [0, 1 / np.sqrt(2), 1 / np.sqrt(2), 0], [0, 0, 0, 1]], dtype=complex).T        # Sym^2 of the doublet
S3 = [symb.conj().T @ (np.kron(A, np.eye(2)) + np.kron(np.eye(2), A)) @ symb for A in S2]
def comp(L, S):
    dl, ds = L[0].shape[0], S[0].shape[0]
    R = [np.kron(A, np.eye(ds)) for A in L] + [np.kron(np.eye(dl), B) for B in S]
    assert is_rep(R); return R
def intertwiners(Rfrom, Rto):
    """all families (T_a)_{a=1..8}, T_a: from -> to, with Rto(E_i) T_a - T_a Rfrom(E_i) = f_ia^b T_b"""
    d0, d1 = Rfrom[0].shape[0], Rto[0].shape[0]; blk = d0 * d1
    rows = []
    for i in range(9):
        op = np.kron(Rto[i], np.eye(d0)) - np.kron(np.eye(d1), Rfrom[i].T)       # acts on vec(T) (row-major)
        for a in range(8):
            row = np.zeros((blk, 8 * blk), dtype=complex)
            row[:, a * blk:(a + 1) * blk] += op
            for b in range(8): row[:, b * blk:(b + 1) * blk] -= f[i, a, b] * np.eye(blk)
            rows.append(row)
    ns = nullsp(np.vstack(rows))
    return [[ns[a * blk:(a + 1) * blk, j].reshape(d1, d0) for a in range(8)] for j in range(ns.shape[1])]
def target(R): return [[sum(dd[a, b, i] * R[i] for i in range(9)) for b in range(8)] for a in range(8)]
def flat(T): return np.concatenate([T[a][b].ravel() for a in range(8) for b in range(8)])
def study(name, R0, comps):
    print(f'=== even component W_0 = {name} (dimension {R0[0].shape[0]})')
    data = {}
    for cname, Rc in comps.items():
        Ds, Us = intertwiners(R0, Rc), intertwiners(Rc, R0)
        if len(Ds) != 1 or len(Us) != 1:
            print(f'    odd component {cname} (dim {Rc[0].shape[0]}): covariant maps down/up: {len(Ds)}/{len(Us)}  -> not reachable' if len(Ds) == 0 else f'    {cname}: multiplicity {len(Ds)}/{len(Us)}')
            continue
        Dm, Um = Ds[0], Us[0]
        T0 = [[Um[a] @ Dm[b] + Um[b] @ Dm[a] for b in range(8)] for a in range(8)]
        T1 = [[Dm[a] @ Um[b] + Dm[b] @ Um[a] for b in range(8)] for a in range(8)]
        t1, tg = flat(T1), flat(target(Rc))
        z = (t1.conj() @ tg) / (t1.conj() @ t1) if np.linalg.norm(t1) > 1e-9 else 0
        res = np.linalg.norm(z * t1 - tg) / max(np.linalg.norm(tg), 1e-12)
        data[cname] = dict(D=Dm, U=Um, T0=flat(T0), z=z, ok=res < 1e-8, Rc=Rc)
        print(f'    odd component {cname} (dim {Rc[0].shape[0]}): relation on the component solvable: {res < 1e-8} (relative residual {res:.2e}); z = {z:.4f}')
    tg0 = flat(target(R0)); names = list(data)
    found = False
    for r in range(1, len(names) + 1):
        for Sset in itertools.combinations(names, r):
            if not all(data[c]['ok'] for c in Sset): continue
            cross = True
            for c in Sset:
                for c2 in Sset:
                    if c == c2: continue
                    X_ = [data[c2]['D'][a] @ data[c]['U'][b] + data[c2]['D'][b] @ data[c]['U'][a] for a in range(8) for b in range(8)]
                    if max(np.abs(x).max() for x in X_) > 1e-8: cross = False
            tot = sum(data[c]['z'] * data[c]['T0'] for c in Sset)
            res0 = np.linalg.norm(tot - tg0) / max(np.linalg.norm(tg0), 1e-12)
            good = cross and res0 < 1e-8
            found = found or good
            print(f'    odd part {Sset}: cross terms vanish: {cross}; relation on W_0: residual {res0:.2e}  -> {"MODULE" if good else "no module"}')
    # also: can the relation on W_0 be solved at all, ignoring the others?
    Tm = np.array([data[c]['T0'] for c in names]).T if names else np.zeros((len(tg0), 0))
    if names:
        zz = np.linalg.lstsq(Tm, tg0, rcond=None)[0]
        print(f'    (relation on W_0 alone, free z_c: residual {np.linalg.norm(Tm @ zz - tg0) / np.linalg.norm(tg0):.2e}, z = {np.round(zz, 4)})')
    print('    RESULT:', 'a module with this even component exists' if found else 'NO module has this even component (multiplicity-free odd part; see the report for multiplicities)')
    return found
print('structure constants extracted from U; spinor sign =', sign, '; Weyl spinors, Rarita-Schwinger parts and sp(2) reps built and verified as representations.')
print('CONTROLS')
study('(vector; singlet)', comp(Lvec, S1), {'(scalar; doublet)': comp(Ltriv, S2), '(vector(x)vector; doublet), restricted below': comp(Ltriv, S2)} if False else {'(scalar; doublet)': comp(Ltriv, S2)})
study('(scalar; doublet)', comp(Ltriv, S2), {'(vector; singlet)': comp(Lvec, S1), '(vector; triplet)': comp(Lvec, S3)})
print('SPINORIAL CANDIDATES')
study('(Weyl+; singlet)', comp(Lp, S1), {'(Weyl-; doublet)': comp(Lm, S2), '(RS; doublet)': comp(RSp, S2)})
study('(Weyl+; doublet)', comp(Lp, S2), {'(Weyl-; singlet)': comp(Lm, S1), '(Weyl-; triplet)': comp(Lm, S3), '(RS; singlet)': comp(RSp, S1), '(RS; triplet)': comp(RSp, S3)})
study('(Weyl-; singlet)', comp(Lm, S1), {'(Weyl+; doublet)': comp(Lp, S2), '(RS\'; doublet)': comp(RSm, S2)})
study('(Weyl-; doublet)', comp(Lm, S2), {'(Weyl+; singlet)': comp(Lp, S1), '(Weyl+; triplet)': comp(Lp, S3), '(RS\'; singlet)': comp(RSm, S1), '(RS\'; triplet)': comp(RSm, S3)})
