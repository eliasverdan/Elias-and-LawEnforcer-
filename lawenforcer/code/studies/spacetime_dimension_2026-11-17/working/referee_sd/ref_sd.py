"""Referee script for Test SD. Independent constructions; does not import sd_test.py.
Run: py -3.11 ref_sd.py > ref_sd_output.txt"""
import itertools, math, random
import numpy as np
import sympy as sp
random.seed(7); rng = np.random.default_rng(7)

# ---------------------------------------------------------------- 1. inertia, exact, general lambda and general (t,s)
def inertia(t, s, lam):
    D = t + s; m = [-1] * t + [1] * s
    idx = [(i, j) for i in range(D) for j in range(i, D)]
    n = len(idx); M = sp.zeros(n, n)
    def E(i, j):
        e = sp.zeros(D, D); e[i, j] = 1; e[j, i] = 1; return e
    mm = sp.diag(*m)
    B = [mm * E(i, j) for i, j in idx]
    for a in range(n):
        for b in range(a, n):
            v = (B[a] * B[b]).trace() + lam * B[a].trace() * B[b].trace()
            M[a, b] = v; M[b, a] = v
    # exact inertia: Descartes rule on the characteristic polynomial (all roots real)
    x = sp.symbols('x'); cp = sp.Poly(M.charpoly(x).as_expr(), x)
    co = list(cp.all_coeffs())
    zero = 0
    while co and co[-1] == 0:
        co.pop(); zero += 1
    nz = [c for c in co if c != 0]
    pos = sum(1 for a, b in zip(nz, nz[1:]) if a * b < 0)
    return pos, n - zero - pos, zero

print("1. exact inertia (pos, neg, null) of G_lam on Sym^2 R^(1,D-1)")
allok = True
for D in range(2, 8):
    row = []
    for lam in (sp.Rational(-1, 2), sp.Rational(-1), None, sp.Rational(-1, D), sp.Integer(0)):
        if lam is None:
            if D == 2:
                row.append('n/a'); continue
            lam = sp.Rational(-1, D - 2)
        row.append(inertia(1, D - 1, lam))
    exp = (D * (D - 1) // 2, D, 0) if D > 2 else (1, 1, 1)
    allok &= row[0] == exp
    print(f"   D={D}: lam=-1/2 {row[0]} | lam=-1 {row[1]} | lam=-1/(D-2) {row[2]} | lam=-1/D {row[3]} | lam=0 {row[4]}")
print("   lam=-1/2 matches (D(D-1)/2, D) [D=2: (1,1,1)]:", allok)
print("   other spacetime signatures (t,s), lam=-1/2; formula (t(t+1)/2+s(s+1)/2-1, ts+1):")
for t, s in [(0, 4), (2, 2), (1, 3), (3, 1), (2, 4), (1, 5), (0, 3), (3, 3)]:
    got = inertia(t, s, sp.Rational(-1, 2)); f = (t*(t+1)//2 + s*(s+1)//2 - 1, t*s + 1, 0)
    print(f"      ({t},{s}): {got}  formula {f}  {'ok' if got == f else 'MISMATCH'}")

print("   (D2) symbolic: G(k.xi,k.zeta) - 2 k^2 xi.zeta - (2+4 lam)(k.xi)(k.zeta) == 0 ?")
for D in range(2, 7):
    k = sp.Matrix(sp.symbols(f'k0:{D}')); xi = sp.Matrix(sp.symbols(f'x0:{D}')); ze = sp.Matrix(sp.symbols(f'z0:{D}'))
    lam = sp.symbols('lam'); m = sp.diag(-1, *([1] * (D - 1)))
    a = k * xi.T + xi * k.T; c = k * ze.T + ze * k.T
    Gv = (m*a*m*c).trace() + lam * (m*a).trace() * (m*c).trace()
    d = sp.expand(Gv - 2*(k.T*m*k)[0]*(xi.T*m*ze)[0] - (2 + 4*lam)*(k.T*m*xi)[0]*(k.T*m*ze)[0])
    print(f"      D={D}: {d == 0}")

# ---------------------------------------------------------------- 2. explicit Clifford matrices
s1 = np.array([[0, 1], [1, 0]], dtype=complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex)
def kron(*ms):
    g = ms[0]
    for x in ms[1:]:
        g = np.kron(g, x)
    return g
def cliff(N):
    k = N // 2; out = []
    for j in range(k):
        for s in (s1, s2):
            out.append(kron(*([s3] * j + [s] + [np.eye(2)] * (k - j - 1))))
    chi = kron(*([s3] * k)) if k else np.eye(1, dtype=complex)
    if N % 2:
        out.append(chi)
    return out, chi
def nullspace(A, tol=1e-9):
    u, s, vh = np.linalg.svd(A)
    rank = int((s > tol * max(1, s[0])).sum())
    return vh[rank:].conj().T
def inv_bilinear(gens):
    """all B with g^T B + B g = 0 for g in gens (vec row-major)"""
    n = gens[0].shape[0]; I = np.eye(n)
    A = np.vstack([np.kron(g.T, I) + np.kron(I, g.T) for g in gens])
    ns = nullspace(A)
    out = [ns[:, i].reshape(n, n) for i in range(ns.shape[1])]
    for B in out:
        assert max(np.abs(g.T @ B + B @ g).max() for g in gens) < 1e-7
    return out
def symtype(Bs):
    if not Bs:
        return 'none'
    ns = sum(1 for _ in Bs)
    S = [np.abs(B - B.T).max() < 1e-7 for B in Bs]; A = [np.abs(B + B.T).max() < 1e-7 for B in Bs]
    if ns == 1:
        return 'sym' if S[0] else ('antisym' if A[0] else '?')
    return f'{ns} forms'

print("\n2a. Spin(n) half-spin modules: invariant bilinear forms by nullspace on explicit matrices (no rule used)")
for n in range(2, 13, 2):
    g, chi = cliff(n)
    vals, vecs = np.linalg.eigh(chi); Pp = vecs[:, vals > 0]
    gens = [Pp.conj().T @ (g[a] @ g[a + 1]) @ Pp for a in range(n - 1)]
    print(f"   compact so({n:2d}): dim S+ = {Pp.shape[1]:3d}  invariant bilinear form: {symtype(inv_bilinear(gens))}")
print("   Lorentzian so(1,D-1) (gamma_0 -> i gamma_0), one Weyl module: bilinear and sesquilinear invariant forms")
for n in range(2, 13, 2):
    g, chi = cliff(n); g = [1j * g[0]] + g[1:]
    vals, vecs = np.linalg.eigh(chi); Pp = vecs[:, vals > 0]
    gens = [Pp.conj().T @ (g[a] @ g[a + 1]) @ Pp for a in range(n - 1)]
    I = np.eye(Pp.shape[1])
    A = np.vstack([np.kron(x.conj().T, I) + np.kron(I, x.T) for x in gens])   # g^dagger H + H g = 0
    print(f"   D={n:2d}: bilinear: {symtype(inv_bilinear(gens)):8s}  sesquilinear: {nullspace(A).shape[1]}")

print("\n2b. S restricted to K = Spin(p) x Spin(q), explicit matrices: invariant bilinear forms and traces")
def K_on_S(p, q):
    N = p + q; g, chi = cliff(N)
    if N % 2 == 0:
        vals, vecs = np.linalg.eigh(chi); P = vecs[:, vals > 0]
    else:
        P = np.eye(g[0].shape[0])
    return [P.conj().T @ (g[a] @ g[b]) @ P / 2 for a in range(N) for b in range(a + 1, N) if (a < p) == (b < p)]
for D, (p, q) in [(3, (3, 3)), (4, (6, 4)), (4, (7, 3)), (4, (5, 5)), (4, (8, 2)), (5, (10, 5))]:
    gens = K_on_S(p, q); n = gens[0].shape[0]
    if n <= 32:
        Bs = inv_bilinear(gens)
        nb = f"{len(Bs)} (sym {sum(np.abs(B - B.T).max() < 1e-7 for B in Bs)}, antisym {sum(np.abs(B + B.T).max() < 1e-7 for B in Bs)})"
    else:
        nb = 'skipped (size)'
    tr = {}
    for d in range(0, 8):
        v = 0
        for _ in range(3):
            X = sum(rng.normal() * x for x in gens)
            v = max(v, abs(np.trace(np.linalg.matrix_power(X, d))))
        tr[d] = 0 if v < 1e-7 else round(float(v), 2)
    print(f"   ({p},{q}) [D={D}] dim S={n}: K-invariant bilinear forms: {nb}\n        max|Tr X^d|, d=0..7: {tr}")

# ---------------------------------------------------------------- 3. odd power sums of half-spin weights of so(2r)
print("\n3. half-spin of so(2r): sum_w (w.h)^d for odd d, brute force over weights (doubled), random integer h")
for r in range(1, 12):
    h = [random.randint(1, 9) for _ in range(r)]
    ws = [w for w in itertools.product((1, -1), repeat=r) if w.count(-1) % 2 == 0]
    v = [sum(a * b for a, b in zip(w, h)) for w in ws]
    odd = {d: sum(x ** d for x in v) for d in range(1, r + 3, 2)}
    first = next((d for d in sorted(odd) if odd[d] != 0), None)
    msg = ''
    if r % 2:
        pred = math.factorial(r) * 2 ** (r - 1) * math.prod(h)
        msg = f"   value at d=r equals r! 2^(r-1) prod(h): {odd[r] == pred}"
    print(f"   r={r:2d}: first nonvanishing odd degree <= r+2: {first}   (claim: r if r odd, none if r even){msg}")

# ---------------------------------------------------------------- 4. classification from first principles
print("\n4. classification, 2<=D<=40, own arithmetic (half-spin of so(n) self-dual iff n=0 mod 4; real n=0, pseudoreal")
print("   n=4 mod 8 [2a, n<=12]; C on a Weyl module sym D=0, antisym D=4 mod 8 [2a])")
def classify(p, q, D):
    if D % 2:
        return ''
    if p % 2 or q % 2:
        cplx = False; selfd = False
    else:
        a, b = p % 4, q % 4
        cplx = (a + b) % 4 == 2
        selfd = (a == 0 and b == 0)
    grav = D % 4 == 2
    r = (p + q) // 2
    oddtr_ok = True if (p % 2 or q % 2) else (r % 2 == 0 or r > D // 2 + 1)
    anomaly_free = (not grav) and oddtr_ok
    Csym = {0: 'sym', 4: 'antisym'}.get(D % 8, 'pairs')
    if cplx or Csym == 'pairs':
        mass = False
    elif selfd:
        typ = 'real' if (p % 8) == (q % 8) else 'pseudoreal'
        mass = (typ == 'pseudoreal') == (Csym == 'sym')
    else:
        mass = True
    return ('STRONG ' if cplx and anomaly_free else '') + ('WEAK' if (not mass) and anomaly_free else '')
print("   lam < -1/D: strong", [D for D in range(2, 41) if 'STRONG' in classify(D*(D-1)//2, D, D)],
      " weak", [D for D in range(2, 41) if 'WEAK' in classify(D*(D-1)//2, D, D)])
print("   lam > -1/D: strong", [D for D in range(2, 41) if 'STRONG' in classify(D*(D-1)//2 + 1, D - 1, D)],
      " weak", [D for D in range(2, 41) if 'WEAK' in classify(D*(D-1)//2 + 1, D - 1, D)])
print("   complex alone (Y1s without Y0, Y2), lam < -1/D:",
      [D for D in range(2, 41) if D % 2 == 0 and (D*(D-1)//2) % 2 == 0 and (D*(D+1)//2) % 4 == 2])
print("   with c spectator scalars (p+c, q), c<=8:")
for D in range(4, 21, 4):
    print(f"      D={D:2d}: strong c={[c for c in range(9) if 'STRONG' in classify(D*(D-1)//2+c, D, D)]}"
          f"  weak c={[c for c in range(9) if 'WEAK' in classify(D*(D-1)//2+c, D, D)]}")
