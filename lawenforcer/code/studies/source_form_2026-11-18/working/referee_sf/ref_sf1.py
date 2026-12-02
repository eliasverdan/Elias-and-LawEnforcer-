# Referee check of Statement SF1 (source_form_2026-11-18/NOTE.md, section 2). Independent of sf_check.py.
# Run: py -3.11 ref_sf1.py > ref_sf1_output.txt
# Construction differs from the note's script:
#   - Frobenius-orthonormal basis of Sym^2 (pairing matrix = identity), mostly-plus eta AND mostly-minus eta;
#   - helicity sum from the light-cone projector Pi = eta - (k l + l k)/(k.l) with a RANDOM auxiliary null l
#     (the note's script only ever uses the spatial reflection of k), and separately from an explicit
#     light-cone frame (k, l, e_1..e_{n-2}) with explicit transverse traceless polarisations;
#   - exact (mod p) rank of the span of C_k (x) C_k from integer null vectors, C_k = Sym^2(ker k).
import itertools, random
import numpy as np
rng = np.random.default_rng(20261118)
random.seed(20261118)
np.set_printoptions(linewidth=160, suppress=True, precision=5)
P_MOD = 2147483647

def sym_basis(n):
    B = []
    for i in range(n):
        for j in range(i, n):
            M = np.zeros((n, n))
            if i == j: M[i, i] = 1.0
            else: M[i, j] = M[j, i] = 1 / np.sqrt(2)
            B.append(M)
    return B
def coords(M, B): return np.array([np.sum(M * b) for b in B])
def rank(M, tol=1e-9):
    s = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(s > tol * max(1.0, s[0]))) if s.size else 0
def nullspace(A, tol=1e-10):
    u, s, vh = np.linalg.svd(A)
    r = int(np.sum(s > tol * max(1.0, s[0])))
    return vh[r:].T
def random_null(n, eta):
    v = rng.normal(size=n - 1); k = np.concatenate([[np.linalg.norm(v)], v])
    if rng.random() < 0.5: k[0] = -k[0]          # both halves of the cone
    assert abs(k @ eta @ k) < 1e-10
    return k                                       # covector components
def coG(mu, eta, B):
    # form on sources T^{mu nu}: T.T' + mu trT trT', indices lowered with eta (eta^-1 = eta numerically)
    return np.array([[np.trace(eta @ a @ eta @ b) + mu * np.trace(eta @ a) * np.trace(eta @ b) for b in B] for a in B])
def C_of_k(k, B, n):
    A = np.array([[(b @ k)[m] for b in B] for m in range(n)])      # T -> T^{m nu} k_nu
    return nullspace(A)
def residue_projector(k, l, eta, B):
    # standard polarisation sum with auxiliary null covector l, k.l != 0 (indices: lower, acting on upper sources)
    kl = k @ eta @ l
    Pi = eta - (np.outer(k, l) + np.outer(l, k)) / kl              # lower-index projector onto transverse space
    n = len(k)
    R = np.zeros((len(B), len(B)))
    for a, Ta in enumerate(B):
        for b, Tb in enumerate(B):
            R[a, b] = np.einsum('mr,ns,mn,rs->', Pi, Pi, Ta, Tb) - np.einsum('mn,mn->', Pi, Ta) * np.einsum('rs,rs->', Pi, Tb) / (n - 2)
    return R
def residue_frame(k, l, eta, B):
    # explicit light-cone frame: transverse covectors e_a orthonormal (up to the overall sign of eta), TT polarisations
    n = len(k)
    W = nullspace(np.array([eta @ k, eta @ l]))                    # covectors e with <e,k> = <e,l> = 0
    Gw = W.T @ eta @ W
    sgn = np.sign(Gw[0, 0]) if n > 2 else 1.0                      # +1 mostly plus, -1 mostly minus
    w, U = np.linalg.eigh(sgn * Gw); assert np.all(w > 0)
    Wo = W @ U / np.sqrt(w)                                        # sgn * Wo^T eta Wo = 1
    m = n - 2
    pols = []
    for a in range(m):
        for b in range(a + 1, m):
            pols.append((np.outer(Wo[:, a], Wo[:, b]) + np.outer(Wo[:, b], Wo[:, a])) / np.sqrt(2))
    # traceless diagonal ones: Gell-Mann-like
    for j in range(1, m):
        d = np.zeros(m); d[:j] = 1; d[j] = -j; d /= np.linalg.norm(d)
        pols.append(sum(d[a] * np.outer(Wo[:, a], Wo[:, a]) for a in range(m)))
    F = np.array([coords(e, B) for e in pols]) if pols else np.zeros((0, len(B)))
    return F.T @ F, len(pols)

print('### T1. Helicity sum on C_k: independence of the auxiliary vector, value, rank, sign')
for n in (3, 4, 5, 6):
    for name, eta in (('mostly plus', np.diag([-1.0] + [1.0] * (n - 1))), ('mostly minus', np.diag([1.0] + [-1.0] * (n - 1)))):
        B = sym_basis(n); ok_ind = ok_val = ok_frame = True; ranks = set(); minev = 0.0; maxoff = 0.0
        for t in range(12):
            k = random_null(n, eta); C = C_of_k(k, B, n)
            assert C.shape[1] == n * (n - 1) // 2
            Rs = []
            for s in range(3):
                l = random_null(n, eta)
                while abs(k @ eta @ l) < 1e-2: l = random_null(n, eta)
                Rs.append(residue_projector(k, l, eta, B))
            Rf, npol = residue_frame(k, l, eta, B)
            assert npol == n * (n - 3) // 2
            Rc = [C.T @ R @ C for R in Rs]
            ok_ind &= np.allclose(Rc[0], Rc[1], atol=1e-8) and np.allclose(Rc[0], Rc[2], atol=1e-8)
            maxoff = max(maxoff, np.abs(Rs[0] - Rs[1]).max())      # off C_k the residues DO depend on l
            ok_frame &= np.allclose(C.T @ Rf @ C, Rc[0], atol=1e-8)
            ok_val &= np.allclose(Rc[0], C.T @ coG(-1 / (n - 2), eta, B) @ C, atol=1e-8)
            ranks.add(rank(Rc[0])); ev = np.linalg.eigvalsh((Rc[0] + Rc[0].T) / 2); minev = min(minev, ev.min())
        print(f'n={n} {name:12s}: dim C_k={n*(n-1)//2}; R_k|C_k independent of l: {ok_ind} (off C_k the l-dependence is {maxoff:.2f});'
              f' frame = projector: {ok_frame}; = coG_(-1/(n-2)): {ok_val}; rank {sorted(ranks)} (expected {n*(n-3)//2}); min eigenvalue {minev:.1e}')

print()
print('### T2. Exact span of C_k (x) C_k over integer null k (rank mod p), and the minimal number of generic k')
def rank_mod(rows, p=P_MOD):
    rows = [list(r) for r in rows]; r = 0; ncol = len(rows[0]) if rows else 0
    for c in range(ncol):
        piv = None
        for i in range(r, len(rows)):
            if rows[i][c] % p: piv = i; break
        if piv is None: continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], p - 2, p); rows[r] = [(x * inv) % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] % p:
                f = rows[i][c]; rr = rows[r]; rows[i] = [(x - f * y) % p for x, y in zip(rows[i], rr)]
        r += 1
        if r == len(rows): break
    return r
def int_null(n, box=6, centre=None):
    # integer null covector from stereographic coordinates s in Z^{n-2}/den: unit vector (2s, |s|^2-1)/(|s|^2+1)
    while True:
        s = [random.randint(-box, box) for _ in range(n - 2)]
        if centre is not None: s = [centre[i] * 40 + s[i] for i in range(n - 2)]; den = 40
        else: den = random.randint(1, 4)
        s2 = sum(x * x for x in s)
        k = [s2 + den * den] + [2 * x * den for x in s] + [s2 - den * den]
        if k[0] != 0: return k                      # -k0^2 + sum ki^2 = 0
def sym_idx(n): return [(i, j) for i in range(n) for j in range(i, n)]
def Ck_int(k, n):
    # C_k = Sym^2(ker k): ker k spanned by u_i = k0 e_i - k_i e_0
    us = []
    for i in range(1, n):
        u = [0] * n; u[i] = k[0]; u[0] = -k[i]; us.append(u)
    idx = sym_idx(n); out = []
    for a in range(len(us)):
        for b in range(a, len(us)):
            M = [[us[a][i] * us[b][j] + us[b][i] * us[a][j] for j in range(n)] for i in range(n)]
            assert all(sum(M[i][j] * k[j] for j in range(n)) == 0 for i in range(n))
            out.append([M[i][j] for (i, j) in idx])
    return out
def span_rows(ks, n):
    rows = []
    for k in ks:
        C = Ck_int(k, n)
        for a in C:
            for b in C:
                rows.append([x * y % P_MOD for x in a for y in b])
    return rows
for n in (3, 4, 5):
    d = n * (n + 1) // 2; per = (n * (n - 1) // 2) ** 2
    out = []
    for N in range(1, 9):
        ks = [int_null(n) for _ in range(N)]
        r = rank_mod(span_rows(ks, n)); out.append((N, r))
        if r == d * d or (n == 3 and r == d * d - 1): break
    print(f'n={n}: d^2={d*d}, constraints per k = {per}; (number of generic null k, exact rank of the span): {out}')
for n in (4, 5):
    d = n * (n + 1) // 2
    ks = [int_null(n, box=3, centre=[1] * (n - 2)) for _ in range(8)]
    dirs = np.array([[x / k[0] for x in k[1:]] for k in ks])
    ang = np.degrees(np.arccos(np.clip(dirs @ dirs[0], -1, 1))).max()
    print(f'n={n}: 8 null k in a small patch of the cone (all within {ang:.2f} degrees of the first): exact rank {rank_mod(span_rows(ks, n))} of {d*d}')

print()
print('### T3. n = 3: what SF1 becomes')
n = 3; eta = np.diag([-1.0, 1, 1]); B = sym_basis(n); d = len(B)
rows = []
for t in range(40):
    k = random_null(n, eta); C = C_of_k(k, B, n)
    for a in range(C.shape[1]):
        for b in range(C.shape[1]):
            rows.append(np.outer(C[:, a], C[:, b]).ravel())
A = np.array(rows); ns = nullspace(A)
Q0 = ns[:, 0].reshape(d, d); G = coG(-1.0, eta, B)
c = np.sum(Q0 * G) / np.sum(G * G)
print(f'n=3: forms Q with Q|C_k = 0 for all null k: solution space of dimension {ns.shape[1]}; it is spanned by coG_(-1): {np.allclose(Q0, c * G, atol=1e-9)};'
      f' coG_(-1) nondegenerate: {rank(G) == d}; so Q = c coG_(-1), c free (c = 0 allowed), and the inverse is G_(-1/2)/c')

print()
print('### T4. All k instead of null k (off-shell exchange between conserved sources)')
for n in (2, 3, 4):
    eta = np.diag([-1.0] + [1.0] * (n - 1)); B = sym_basis(n); d = len(B); rows = []; ok = True
    for t in range(60):
        k = rng.normal(size=n); C = C_of_k(k, B, n)
        if n > 2:
            # de Donder numerator restricted to C_k: gauge independent; compare with a general covariant-gauge numerator
            # N(k) = coG_(-1/(n-2)) + a (k-dependent terms): terms contain a free index contracted with k, vanish on C_k
            pass
        for a in range(C.shape[1]):
            for b in range(C.shape[1]):
                rows.append(np.outer(C[:, a], C[:, b]).ravel())
    print(f'n={n}: span of C_k (x) C_k over all k (not only null): {rank(np.array(rows))} of {d*d}')

print()
print('### T5. Complexification: Euclidean metric, complex null k')
for n in (3, 4, 5):
    B = sym_basis(n); d = len(B); rows = []
    for t in range(40):
        while True:
            x = rng.normal(size=n); y = rng.normal(size=n)
            y -= x * (x @ y) / (x @ x); y *= np.linalg.norm(x) / np.linalg.norm(y)
            k = x + 1j * y
            if abs(k @ k) < 1e-10: break
        A = np.array([[(b @ k)[m] for b in B] for m in range(n)])
        u, s, vh = np.linalg.svd(A); C = vh[np.sum(s > 1e-10):].conj().T
        assert np.allclose(A @ C, 0, atol=1e-9)
        for a in range(C.shape[1]):
            for b in range(C.shape[1]):
                rows.append(np.outer(C[:, a], C[:, b]).ravel())
    print(f'n={n} Euclidean, complex null k: complex span of C_k (x) C_k: {rank(np.array(rows))} of {d*d}')

print()
print('### T6. Rank and sign only (no values): a degenerate counterexample, and the DeWitt family')
n = 4; eta = np.diag([-1.0, 1, 1, 1]); B = sym_basis(n); d = len(B)
f1 = coords(eta, B); f2 = coords(np.eye(n), B)                    # functionals T -> eta_{mu nu}T^{mu nu}, delta_{mu nu}T^{mu nu}
Qc = np.outer(f1, f1) + np.outer(f2, f2)
rk = set(); mn = 0.0
for t in range(200):
    k = random_null(n, eta); C = C_of_k(k, B, n); M = C.T @ Qc @ C
    rk.add(rank(M)); mn = min(mn, np.linalg.eigvalsh(M).min())
print(f'n=4: Q = eta(x)eta + delta(x)delta (rank {rank(Qc)} on Sym^2, not Lorentz invariant): rank of Q|C_k over 200 null k = {sorted(rk)}, min eigenvalue {mn:.1e}')
print('     -> positive semidefinite of rank 2 = n(n-3)/2 on every C_k, and not a multiple of coG_(-1/2). The rank form needs Q nondegenerate.')
for n in (4, 5):
    eta = np.diag([-1.0] + [1.0] * (n - 1)); B = sym_basis(n); k = random_null(n, eta); C = C_of_k(k, B, n)
    line = []
    for mu in (-0.9, -1 / (n - 2) - 0.05, -1 / (n - 2), -1 / (n - 1), -1 / n - 0.01, -1 / n + 0.01, 0.0, 0.5):
        G = coG(mu, eta, B); ev = np.linalg.eigvalsh(G); M = C.T @ G @ C; e2 = np.linalg.eigvalsh(M)
        lam = -mu / (1 + n * mu)
        line.append(f'  mu={mu:+.4f} (lambda={lam:+.4f}): signature ({int(np.sum(ev>1e-9))},{int(np.sum(ev<-1e-9))}); on C_k: rank {rank(M)}, '
                    f'(+,-) = ({int(np.sum(e2>1e-9))},{int(np.sum(e2<-1e-9))})')
    print(f'n={n}: scalar-tensor family T.T\' + mu trT trT\' (inverse of G_lambda, lambda = -mu/(1+n mu)); graviton states {n*(n-3)//2}')
    print('\n'.join(line))

print()
print('### T7. SF1 linear system rebuilt with this construction (values imposed), arbitrary bilinear Q')
for n in (4, 5, 6):
    eta = np.diag([1.0] + [-1.0] * (n - 1)); B = sym_basis(n); d = len(B); rows = []; rhs = []
    for t in range(3 * n):
        k = random_null(n, eta); C = C_of_k(k, B, n)
        l = random_null(n, eta)
        while abs(k @ eta @ l) < 1e-2: l = random_null(n, eta)
        Rc = C.T @ residue_projector(k, l, eta, B) @ C
        for a in range(C.shape[1]):
            for b in range(C.shape[1]):
                rows.append(np.outer(C[:, a], C[:, b]).ravel()); rhs.append(Rc[a, b])
    A = np.array(rows); b = np.array(rhs)
    sol, res, rk, sv = np.linalg.lstsq(A, b, rcond=None); Q = sol.reshape(d, d)
    # inverse on fields: with the Frobenius-orthonormal basis the pairing is the identity, so B = Q^-1
    Gm = np.array([[np.trace(eta @ a @ eta @ c) - 0.5 * np.trace(eta @ a) * np.trace(eta @ c) for c in B] for a in B])
    print(f'n={n} (mostly minus, {3*n} null k, random auxiliary vectors): rank {rk} of {d*d}; residual {np.abs(A@sol-b).max():.1e};'
          f' Q = coG_(-1/(n-2)): {np.allclose(Q, coG(-1/(n-2), eta, B), atol=1e-8)}; Q symmetric: {np.allclose(Q, Q.T, atol=1e-8)};'
          f' Q^-1 = G_(-1/2): {np.allclose(np.linalg.inv(Q), Gm, atol=1e-7)}; Q = G_(-1/2) as matrices (self-inverse): {np.allclose(Q, Gm, atol=1e-7)}')
