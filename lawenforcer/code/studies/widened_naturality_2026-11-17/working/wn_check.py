"""Test WN: widening the naturality premise (17 Nov 2026). See ../PROTOCOL_WN.txt.

Run: py -3.11 wn_check.py > wn_check_output.txt
Numerical linear algebra in float64; tolerances printed. Seeds fixed.
"""
import itertools, math
import numpy as np
from scipy.linalg import null_space, orth as _orth

def orth(X):
    return _orth(X, rcond=1e-8)

def null_abs(M, tol=1e-9):
    """null space with an ABSOLUTE singular-value tolerance (relative rcond misreads all-zero matrices)"""
    M = np.atleast_2d(M)
    u, sv, vt = np.linalg.svd(M)
    r = int((sv > tol).sum())
    return vt[r:].T


TOL = 1e-9
rng = np.random.default_rng(20261117)
FAILS = []

def check(name, cond, info=""):
    print(f"  [{'PASS' if cond else 'FAIL'}] {name} {info}")
    if not cond:
        FAILS.append(name)

# ---------------------------------------------------------------- so(1,3) generators
EPS = np.zeros((3, 3, 3))
for i, j, k in itertools.permutations(range(3)):
    EPS[i, j, k] = np.linalg.det(np.eye(3)[[i, j, k]])

def spin_mats(j):
    d = int(round(2 * j + 1)); ms = [j - a for a in range(d)]
    Jz = np.diag(ms).astype(complex); Jp = np.zeros((d, d), complex)
    for a in range(1, d):
        m = ms[a]; Jp[a - 1, a] = math.sqrt(j * (j + 1) - m * (m + 1))
    Jm = Jp.conj().T
    return [(Jp + Jm) / 2, (Jp - Jm) / (2j), Jz]

def realify(A):
    return np.block([[A.real, -A.imag], [A.imag, A.real]])

def rep_j0(j):
    J = spin_mats(j)
    return [realify(-1j * Ji) for Ji in J] + [realify(-Ji) for Ji in J]   # R1..3, X1..3

def rep_V():
    R = []
    for i in range(3):
        M = np.zeros((4, 4))
        for a in range(3):
            for b in range(3):
                M[1 + a, 1 + b] = -EPS[i, a, b]
        R.append(M)
    X = []
    for i in range(3):
        M = np.zeros((4, 4)); M[0, 1 + i] = M[1 + i, 0] = 1; X.append(M)
    return R + X

ETA = np.diag([-1., 1, 1, 1])

def sym_basis(n):
    B = []
    for a in range(n):
        for b in range(a, n):
            M = np.zeros((n, n)); M[a, b] = M[b, a] = 1 / (1 if a == b else math.sqrt(2)); B.append(M)
    return B

GV = rep_V()
SB = sym_basis(4)
SBmat = np.array([M.ravel() for M in SB]).T          # 16 x 10, orthonormal columns

def rep_sym2():
    out = []
    for G in GV:
        out.append(np.array([[np.sum(SB[a] * (G @ SB[b] + SB[b] @ G.T)) for b in range(10)] for a in range(10)]))
    return out

GS2 = rep_sym2()
trace_fun = np.array([np.sum(ETA * M) for M in SB])   # eta_{mu nu} T^{mu nu}
YB = null_space(trace_fun[None, :])                     # 10 x 9 orthonormal
GY = [YB.T @ G @ YB for G in GS2]
etainv_coords = np.array([np.sum(SB[a] * np.linalg.inv(ETA)) for a in range(10)])

IRREPS = {
    '1': [np.zeros((1, 1))] * 6,
    'V': GV,
    'M': rep_j0(0.5),
    'L2': rep_j0(1.0),
    'S3': rep_j0(1.5),
    'Y': GY,
    'W': rep_j0(2.0),
}

def brackets_ok(G):
    R, X = G[:3], G[3:]
    c = lambda A, B: A @ B - B @ A
    err = 0
    for i in range(3):
        for j in range(3):
            err = max(err, np.abs(c(R[i], R[j]) - sum(EPS[i, j, k] * R[k] for k in range(3))).max())
            err = max(err, np.abs(c(R[i], X[j]) - sum(EPS[i, j, k] * X[k] for k in range(3))).max())
            err = max(err, np.abs(c(X[i], X[j]) + sum(EPS[i, j, k] * R[k] for k in range(3))).max())
    return err

print("=== Generators")
for nm, G in IRREPS.items():
    e = brackets_ok(G)
    check(f"so(1,3) brackets on {nm} (dim {G[0].shape[0]})", e < 1e-12, f"err {e:.1e}")

def dsum(names):
    dims = [IRREPS[n][0].shape[0] for n in names]; N = sum(dims)
    G = [np.zeros((N, N)) for _ in range(6)]; off = 0; blocks = []
    for n, d in zip(names, dims):
        for a in range(6):
            G[a][off:off + d, off:off + d] = IRREPS[n][a]
        blocks.append((n, off, d)); off += d
    return G, blocks

def inv_forms(G):
    N = G[0].shape[0]; basis = sym_basis(N)
    rows = []
    for g in G:
        rows.append(np.array([(g.T @ B + B @ g).ravel() for B in basis]).T)
    A = np.vstack(rows)
    ns = null_space(A, rcond=1e-10)
    return [sum(c * B for c, B in zip(col, basis)) for col in ns.T]

def signature(B, tol=1e-8):
    w = np.linalg.eigvalsh((B + B.T) / 2)
    return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())

# null ray k = (1,0,0,1); H = X3 has H k = k; stabiliser of the ray
k = np.array([1., 0, 0, 1])
check("H k = k", np.allclose(GV[5] @ k, k))
Mrow = []
for g in GV:
    v = g @ k; Mrow.append(v - (v @ k / (k @ k)) * k)  # component off k (Euclidean)
STAB = null_space(np.array(Mrow).T)                     # coefficient vectors, 6 x 4
check("ray stabiliser has dim 4", STAB.shape[1] == 4)

def gen(G, c):
    return sum(ci * g for ci, g in zip(c, G))

# ---------------------------------------------------------------- Stage A
def weight_split(G):
    H = G[5]
    w, U = np.linalg.eig(H)
    w = w.real
    if np.abs(np.linalg.eigvals(H).imag).max() > 1e-9:
        raise RuntimeError("boost not real-diagonalisable")
    pos = null_space(np.zeros((0, H.shape[0]))) if False else None
    Tpos = []; T0 = null_space(H, rcond=1e-10)
    for lam in sorted(set(np.round(w[w > 1e-9], 6))):
        Tpos.append(null_space(H - lam * np.eye(H.shape[0]), rcond=1e-10))
    Tpos = np.hstack(Tpos) if Tpos else np.zeros((H.shape[0], 0))
    return Tpos, T0

def helicity_sectors(G, T0):
    J = G[2]                                   # R3, rotation about k
    Jr = np.linalg.lstsq(T0, J @ T0, rcond=None)[0]
    ev = np.linalg.eigvals(Jr)
    ms = sorted(set(np.round(np.abs(ev.imag), 6)))
    secs = []
    for m in ms:
        S = null_abs(Jr @ Jr + m * m * np.eye(Jr.shape[0]), tol=1e-8)   # absolute tolerance (referee m1)
        secs.append((m, T0 @ S))
    assert sum(S.shape[1] for _m, S in secs) == T0.shape[1], "helicity sectors do not fill T_0"
    return secs

def criterion(B, secs):
    sig = [(m, *signature(S.T @ B @ S)[:2]) for m, S in secs]
    qsec = [s for s in sig if s[1] - s[2] == 2]
    ok = len(qsec) == 1 and all(s[1] == s[2] for s in sig if s not in qsec)
    return ok, sig

def jinv_null(B, S, Jc):
    """maximal J-invariant null subspace in span(S); Jc = complex structure (or None for m = 0)"""
    Bs = S.T @ B @ S
    if Jc is None:
        w, U = np.linalg.eigh(Bs)
        P = [U[:, i] / math.sqrt(w[i]) for i in range(len(w)) if w[i] > 1e-9]
        Q = [U[:, i] / math.sqrt(-w[i]) for i in range(len(w)) if w[i] < -1e-9]
        return [S @ (p + q) for p, q in zip(P, Q)]
    E = np.eye(len(Bs)); E = (E + Jc.T @ E @ Jc) / 2
    A = np.linalg.solve(E, Bs); w, U = np.linalg.eig(A); w = w.real; U = U.real
    def adapted(sel, sgn):
        if not sel.any():
            return []
        Wsp = orth(U[:, sel]); vecs = []
        for _ in range(Wsp.shape[1] // 2):
            for c in Wsp.T:
                v = c.copy()
                for u in vecs:
                    v -= sgn * (u @ Bs @ v) * u
                if abs(v @ Bs @ v) > 1e-8:
                    break
            v /= math.sqrt(abs(v @ Bs @ v))
            Jv = Jc @ v
            for u in vecs:
                Jv -= sgn * (u @ Bs @ Jv) * u
            Jv /= math.sqrt(abs(Jv @ Bs @ Jv)); vecs += [v, Jv]
        return vecs[0::2]
    Pp = adapted(w > 1e-9, 1); Pm = adapted(w < -1e-9, -1); out = []
    for p, q in zip(Pp, Pm):
        z = p + q; out += [S @ z, S @ (Jc @ z)]
    return out

def build_P(G, B, Tpos, secs):
    vecs = [Tpos[:, i] for i in range(Tpos.shape[1])]
    J = G[2]
    for m, S in secs:
        if m < 1e-9:
            vecs += jinv_null(B, S, None)
        else:
            Jr = np.linalg.lstsq(S, J @ S, rcond=None)[0] / m
            vecs += jinv_null(B, S, Jr)
    return np.array(vecs).T

def verify_P(G, B, P):
    res = {}
    res['dim'] = np.linalg.matrix_rank(P, tol=1e-8)
    Qp = orth(P)
    proj = np.eye(len(B)) - Qp @ Qp.T
    res['p_inv'] = max(np.abs(proj @ gen(G, c) @ Qp).max() for c in STAB.T)
    res['null'] = np.abs(Qp.T @ B @ Qp).max()
    Pperp = null_space(Qp.T @ B, rcond=1e-10)
    C = null_space(Qp.T @ Pperp) if Pperp.shape[1] > res['dim'] else None
    comp = Pperp @ C if C is not None and C.size else np.zeros((len(B), 0))
    res['quot_sig'] = signature(comp.T @ B @ comp)[:2] if comp.shape[1] else (0, 0)
    res['sig'] = signature(B)
    return res

DIMS = {n: IRREPS[n][0].shape[0] for n in IRREPS}
parts = ['W', 'Y', 'S3', 'L2', 'V', 'M', '1']
modules = []
def rec(rem, start, cur):
    if rem == 0:
        modules.append(tuple(cur)); return
    for i in range(start, len(parts)):
        if DIMS[parts[i]] <= rem:
            rec(rem - DIMS[parts[i]], i, cur + [parts[i]])
rec(10, 0, [])
modules = [m for m in modules if set(m) != {'1'}]

print("\n=== Stage A: abstract classification")
print(f"  {len(modules)} rank-10 modules (10 x 1 excluded)")
survivors = {}
for mod in modules:
    G, blocks = dsum(mod)
    F = inv_forms(G)
    name = '+'.join(mod)
    Bs = [sum(c * f for c, f in zip(rng.normal(size=len(F)), F)) for _ in range(400)] if F else []
    Bs += [f for f in F] + [F[a] + s * F[b] for a in range(len(F)) for b in range(a + 1, len(F)) for s in (1, -1)]
    nondeg = [B for B in Bs if signature(B)[2] == 0]
    if not nondeg:
        print(f"  {name:14s} forms {len(F)}: no nondegenerate symmetric invariant form -> OUT")
        continue
    Tpos, T0 = weight_split(G); secs = helicity_sectors(G, T0)
    passing = []; sigs = set()
    for B in nondeg:
        ok, sig = criterion(B, secs); sigs.add(tuple(sig))
        if ok:
            passing.append(B)
    if not passing:
        print(f"  {name:14s} forms {len(F)}, dim T0 {T0.shape[1]}: criterion never met in {len(nondeg)} forms -> OUT;"
              f" sector signatures seen (m,p,q): {sorted(sigs)[:4]}")
        continue
    worst = {'dim': set(), 'p_inv': 0, 'null': 0, 'quot': set(), 'sig': set()}
    for B in passing[:40]:
        P = build_P(G, B, Tpos, secs); r = verify_P(G, B, P)
        worst['dim'].add(r['dim']); worst['p_inv'] = max(worst['p_inv'], r['p_inv'])
        worst['null'] = max(worst['null'], r['null']); worst['quot'].add(r['quot_sig']); worst['sig'].add(r['sig'])
    print(f"  {name:14s} forms {len(F)}, dim T0 {T0.shape[1]}: criterion met by {len(passing)}/{len(nondeg)} forms;"
          f" P dims {worst['dim']}, p-inv err {worst['p_inv']:.1e}, null err {worst['null']:.1e},"
          f" P^perp/P sig {worst['quot']}, B sig {worst['sig']}")
    good = worst['dim'] == {4} and worst['p_inv'] < 1e-8 and worst['null'] < 1e-8 and worst['quot'] == {(2, 0)} \
        and worst['sig'] == {(6, 4, 0)}
    check(f"survivor {name}: constructed P valid", good)
    survivors[name] = (mod, G, blocks, F, passing, secs, Tpos)

predicted = {'Y+1', 'L2+V', 'L2+1+1+1+1', 'V+V+1+1', 'V+1+1+1+1+1+1', 'M+M+1+1'}
found = set(survivors)
print(f"\n  survivors: {sorted(found)}")
print(f"  STAGE A WORD: {'A-AS-PREDICTED' if found == predicted else 'A-DIFFERS: ' + str(found ^ predicted)}")

# sign pattern on Y+1: which forms pass (relative to B on a graviton and on the scalar)
if 'Y+1' in survivors:
    mod, G, blocks, F, passing, secs, Tpos = survivors['Y+1']
    grav = [S for m, S in secs if abs(m - 2) < 1e-6][0][:, 0]
    sc = np.zeros(10); sc[9] = 1
    pats = set()
    tested = 0
    for _ in range(400):
        B = sum(c * f for c, f in zip(rng.normal(size=len(F)), F))
        ok, _s = criterion(B, secs); tested += 1
        pats.add((ok, np.sign(grav @ B @ grav), np.sign(sc @ B @ sc)))
    print(f"  Y+1 pass pattern (pass, sign B(graviton), sign B(scalar)): {sorted(pats)}")
    check("Y+1 passes iff gravitons positive and scalar negative",
          all(p[0] == (p[1] > 0 and p[2] < 0) for p in pats))

# ---------------------------------------------------------------- Stage B
print("\n=== Stage B: reach of diffeomorphism symbols at null k")

def sym_power_rep(n):
    mons = list(itertools.combinations_with_replacement(range(4), n))
    idx = {m: i for i, m in enumerate(mons)}
    reps = []
    for g in GV:
        M = np.zeros((len(mons), len(mons)))
        for c, m in enumerate(mons):
            for r in range(n):
                for a in range(4):
                    if g[a, m[r]] != 0:
                        new = tuple(sorted(m[:r] + (a,) + m[r + 1:]))
                        M[idx[new], c] += g[a, m[r]]
        reps.append(M)
    kn = np.zeros(len(mons))
    for m in mons:
        cnt = [m.count(a) for a in range(4)]
        coef = math.factorial(n) / np.prod([math.factorial(x) for x in cnt])
        kn[idx[m]] = coef * np.prod([k[a] ** cnt[a] for a in range(4)])
    return reps, kn

def intertwiners(GD, GT):
    dD, dT = GD[0].shape[0], GT[0].shape[0]
    A = np.vstack([np.kron(gd.T, np.eye(dT)) - np.kron(np.eye(dD), gt) for gd, gt in zip(GD, GT)])
    ns = null_space(A, rcond=1e-9)
    return [col.reshape(dD, dT).T for col in ns.T]   # column-major vec

reach = {}
for n in range(1, 6):              # n = j + 1
    GSn, kn = sym_power_rep(n)
    GD = [np.kron(gv, np.eye(len(kn))) + np.kron(np.eye(4), gs) for gv, gs in zip(GV, GSn)]
    xi_kn = [np.kron(np.eye(4)[a], kn) for a in range(4)]
    if n == 1:   # restrict to the symmetric part of V (x) V: phi_0 vanishes on Lambda^2
        S = np.zeros((16, 0)); vecs = []
        for a in range(4):
            for b in range(a, 4):
                v = np.zeros(16); v[4 * a + b] += 1; v[4 * b + a] += 1; vecs.append(v)
        Ssym = np.linalg.qr(np.array(vecs).T)[0]
    for U in ['1', 'V', 'L2', 'Y', 'W', 'M', 'S3']:
        Ts = intertwiners(GD, IRREPS[U])
        if n == 1:
            Ts = [T for T in Ts]  # restriction applied below
            # keep the intertwiners that vanish on the antisymmetric part
            if Ts:
                Asym = np.eye(16) - Ssym @ Ssym.T
                Mres = np.array([(T @ Asym).ravel() for T in Ts]).T
                # absolute tolerance: the residual is ~1e-16 when the intertwiner is symmetric
                u_, s_, vt_ = np.linalg.svd(Mres)
                rank_ = int((s_ > 1e-9).sum())
                coeffs = vt_[rank_:].T
                Ts = [sum(c * T for c, T in zip(col, Ts)) for col in coeffs.T]
        imgs = [T @ x for T in Ts for x in xi_kn]
        r = np.linalg.matrix_rank(np.array(imgs), tol=1e-8) if imgs else 0
        reach[(U, n)] = (len(Ts), r)
print("  (type, j): (dim of intertwiner space, dim of span of images at null k), nonzero entries only")
for key, val in sorted(reach.items(), key=lambda x: (x[0][1], x[0][0])):
    if val[0]:
        print(f"    {key[0]:3s} j={key[1]-1}: {val}")
check("nothing reached at j >= 3", all(v[1] == 0 for (U, n), v in reach.items() if n >= 4))
check("Lambda^2, Weyl and spinor types never reached", all(reach[(U, n)][1] == 0 for U in ['L2', 'W', 'M', 'S3']
                                                             for n in range(1, 6)))

def bound(mod):
    from collections import Counter
    cnt = Counter(mod); b = 0
    for (U, n), (h, r) in reach.items():
        if U in cnt:
            b += min(cnt[U], h) * r
    return b

stageB = {}
for name, (mod, *_r) in survivors.items():
    stageB[name] = bound(mod)
    print(f"  {name:14s}: fixed-realisation bound on dim P_k = {stageB[name]}")

# realisation on Y+1 and the value of lambda
if 'Y+1' in survivors:
    mod, G, blocks, F, passing, secs, Tpos = survivors['Y+1']
    lams = []
    for trial in range(20):
        a, b = rng.normal(size=2)
        def phi0(hcoords):           # Sym^2 V (orthonormal coords) -> T = Y + 1
            tr = trace_fun @ hcoords
            h0 = hcoords - tr / 4 * etainv_coords
            return np.concatenate([a * (YB.T @ h0), [b * tr]])
        kk = [np.array([np.sum(SB[c] * (np.outer(k, e) + np.outer(e, k))) for c in range(10)]) for e in np.eye(4)]
        P = np.array([phi0(h) for h in kk]).T
        # forms alpha*BY + beta*s^2: find the one(s) making P null
        BY = [f for f in F]
        Mn = np.array([[(P.T @ f @ P)[i, j] for f in BY] for i in range(4) for j in range(4)])
        cs = null_abs(Mn)
        if cs.shape[1] != 1:
            continue
        B = sum(c * f for c, f in zip(cs[:, 0], BY))
        if signature(B)[2]:
            continue
        r = verify_P(G, B, P)
        if r['quot_sig'] != (2, 0):
            B = -B; r = verify_P(G, B, P)
        Phi = np.array([phi0(e) for e in np.eye(10)]).T
        Bpull = Phi.T @ B @ Phi       # on Sym^2 orthonormal coords
        trh2 = np.array([[np.trace(ETA @ SB[i] @ ETA @ SB[j]) for j in range(10)] for i in range(10)])
        trtr = np.outer(trace_fun, trace_fun)
        Abasis = np.array([trh2.ravel(), trtr.ravel()]).T
        c = np.linalg.lstsq(Abasis, Bpull.ravel(), rcond=None)[0]
        resid = np.linalg.norm(Abasis @ c - Bpull.ravel()) / np.linalg.norm(Bpull)   # referee m3
        lams.append((c[1] / c[0], r['dim'], r['quot_sig'], r['sig'], c[0] > 0, resid))
    print(f"  Y+1 with P_k = phi0(k.V): {len(lams)}/20 trials usable; lambda values"
          f" {sorted(set(round(l[0], 9) for l in lams))}, max relative fit residual {max(l[5] for l in lams):.1e},"
          f" dims {set(l[1] for l in lams)}, quotient {set(l[2] for l in lams)}, sig {set(l[3] for l in lams)}")
    check("Y+1: (N3a) on phi0(k.V) forces G_{-1/2}, (6,4)", len(lams) >= 15 and all(
        abs(l[0] + 0.5) < 1e-8 and l[3] == (6, 4, 0) and l[5] < 1e-10 for l in lams))
others_fail = all(stageB[n] < 4 for n in stageB if n != 'Y+1')
word = 'WN-HOLDS' if others_fail and 'Y+1' in stageB and stageB['Y+1'] >= 4 and not FAILS else 'WN-FAILS'
print(f"  STAGE B WORD: {word}")

# ---------------------------------------------------------------- Stage C
print("\n=== Stage C: symbol-level realisation by other local symmetries (exploratory)")
def wedge_coords(a, b):     # Lambda^2 V as antisymmetric 4x4, flattened
    return (np.outer(a, b) - np.outer(b, a)).ravel()
L2V_basis = []
for a in range(4):
    for b in range(a + 1, 4):
        L2V_basis.append(wedge_coords(np.eye(4)[a], np.eye(4)[b]) / math.sqrt(2))
L2V_basis = np.array(L2V_basis).T             # 16 x 6
GL2V = [L2V_basis.T @ (np.kron(g, np.eye(4)) + np.kron(np.eye(4), g)) @ L2V_basis for g in GV]
iotas = intertwiners(GL2V, IRREPS['L2'])
check("Hom(Lambda^2 V, L2) has dim 2 (identity and Hodge star)", len(iotas) == 2)
LEVI = np.zeros((4,) * 4)
for p in itertools.permutations(range(4)):
    LEVI[p] = np.linalg.det(np.eye(4)[list(p)])

def stage_c(name, Pvecs):
    mod, G, blocks, F, passing, secs, Tpos = survivors[name]
    P = np.array(Pvecs).T
    # choose a passing form for which P is null and P^perp/P positive, if one exists in the form space
    Mn = np.array([[(P.T @ f @ P)[i, j] for f in F] for i in range(P.shape[1]) for j in range(P.shape[1])])
    cs = null_abs(Mn)
    best = None
    for _ in range(300):
        B = sum(c * f for c, f in zip(cs @ rng.normal(size=cs.shape[1]), F)) if cs.shape[1] else None
        if B is None:
            break
        if signature(B)[2]:
            continue
        r = verify_P(G, B, P)
        if r['dim'] == 4 and r['p_inv'] < 1e-8 and r['null'] < 1e-8 and r['quot_sig'] == (2, 0):
            best = r; break
    print(f"  {name:14s}: {'REALISED' if best else 'NOT REALISED'}" + (f" (B sig {best['sig']})" if best else ""))
    return best is not None

def emb(mod, which, vec):
    G, blocks = dsum(mod); N = G[0].shape[0]; out = np.zeros(N)
    n, off, d = blocks[which]; out[off:off + d] = vec; return out

kvec = k
C = {}
if 'L2+V' in survivors:
    mod = survivors['L2+V'][0]
    for th in np.linspace(0, math.pi, 13)[:-1]:
        iota = math.cos(th) * iotas[0] + math.sin(th) * iotas[1]
        vecs = [emb(mod, 1, kvec)] + [emb(mod, 0, iota @ (L2V_basis.T @ wedge_coords(kvec, e))) for e in np.eye(4)]
        P = np.array(vecs).T; Qp = orth(P)
        vecs = list(Qp.T)
        if len(vecs) == 4:
            mod_, G, blocks, F, *_r = survivors['L2+V']
            Mn = np.array([[(Qp.T @ f @ Qp)[i, j] for f in F] for i in range(4) for j in range(4)])
            if null_abs(Mn).shape[1]:
                C['L2+V'] = stage_c('L2+V', vecs); break
if 'L2+1+1+1+1' in survivors:
    mod, G, blocks, F, passing, secs, Tpos = survivors['L2+1+1+1+1']
    for th in np.linspace(0, math.pi, 13)[:-1]:
        iota = math.cos(th) * iotas[0] + math.sin(th) * iotas[1]
        vecs = [emb(mod, 0, iota @ (L2V_basis.T @ wedge_coords(kvec, e))) for e in np.eye(4)]
        cvec = np.zeros(10); cvec[6] = 1; cvec[9] = 1     # a scalar direction, null for a (3,1) scalar form
        P = np.array(vecs + [cvec]).T; Qp = orth(P)
        if Qp.shape[1] == 4:
            Mn = np.array([[(Qp.T @ f @ Qp)[i, j] for f in F] for i in range(4) for j in range(4)])
            if null_abs(Mn).shape[1]:
                C['L2+1+1+1+1'] = stage_c('L2+1+1+1+1', list(Qp.T)); break
if 'V+V+1+1' in survivors:
    mod = survivors['V+V+1+1'][0]
    def star_k(Om):   # vector *(k ^ Omega), raised with eta
        return np.linalg.inv(ETA) @ np.einsum('mnrs,n,rs->m', LEVI, kvec, Om)   # v_m = eps_mnrs k^n Om^rs, raised
    Om_list = [np.outer(a, b) - np.outer(b, a) for a, b in itertools.combinations(np.eye(4), 2)]
    vecs = [emb(mod, 1, kvec) - emb(mod, 0, np.zeros(4))]
    vecs = [emb(mod, 0, kvec) + emb(mod, 1, kvec)]                       # k (x) w'  (w' = (1,1))
    vecs += [emb(mod, 0, star_k(Om)) for Om in Om_list]                   # k^perp (x) w  (w = (1,0))
    P = np.array(vecs).T; Qp = orth(P)
    C['V+V+1+1'] = stage_c('V+V+1+1', list(Qp.T))
if 'V+1+1+1+1+1+1' in survivors:
    mod = survivors['V+1+1+1+1+1+1'][0]
    vecs = [emb(mod, 0, kvec)]
    for a in range(3):
        c = np.zeros(10); c[4 + a] = 1; c[7 + a] = 1; vecs.append(c)  # null 3-plane of a (3,3) scalar form
    C['V+1+1+1+1+1+1'] = stage_c('V+1+1+1+1+1+1', vecs)
if 'M+M+1+1' in survivors:
    mod = survivors['M+M+1+1'][0]
    GVM = [np.kron(g, np.eye(4)) + np.kron(np.eye(4), m) for g, m in zip(GV, IRREPS['M'])]
    slash = intertwiners(GVM, IRREPS['M'])
    check("Hom(V (x) M, M) has dim 2", len(slash) == 2)
    for c in [(1, 0), (0, 1), (1, 1)]:
        f = c[0] * slash[0] + c[1] * slash[1]
        im = np.array([f @ np.kron(kvec, e) for e in np.eye(4)]).T
        Qi = orth(im)
        vecs = [emb(mod, 0, q) for q in Qi.T] + [emb(mod, 1, q) for q in Qi.T]
        if len(vecs) == 4:
            C['M+M+1+1'] = stage_c('M+M+1+1', vecs); break

# ---------------------------------------------------------------- Parity
print("\n=== Parity (reported)")
def parity_solutions(Gi):
    d = Gi[0].shape[0]
    rows = []
    for a, g in enumerate(Gi):
        s = 1 if a < 3 else -1        # P commutes with rotations, anticommutes with boosts
        rows.append(np.kron(np.eye(d), g) - s * np.kron(g.T, np.eye(d)))
    ns = null_space(np.vstack(rows), rcond=1e-9)
    return [col.reshape(d, d).T for col in ns.T]

PAR = {}
for nm in IRREPS:
    sols = parity_solutions(IRREPS[nm])
    dets = set()
    for _ in range(50):
        Pm = sum(c * s for c, s in zip(rng.normal(size=len(sols)), sols))
        if abs(np.linalg.det(Pm)) > 1e-6:
            dets.add(int(np.sign(np.linalg.det(Pm))))
    PAR[nm] = dets
    print(f"  {nm:3s}: parity solution space dim {len(sols)}, det signs {sorted(dets)}")
for name, (mod, *_r) in survivors.items():
    combos = set()
    for choice in itertools.product(*[sorted(PAR[n]) for n in mod]):
        combos.add(int(np.prod(choice)))
    print(f"  {name:14s}: det of P over twists and lifts: {sorted(combos)}"
          f" -> {'compatible possible' if -1 in combos else 'never compatible (det +1)'}")

# ---------------------------------------------------------------- Parity, registered checks (referee S3; run 4)
print("\n=== Parity: isometry of B and P_k -> P_{Pk} (registered in the protocol; added in run 4)")
from scipy.linalg import expm
from scipy.optimize import least_squares
# a rotation g with g k = P k: rotation by pi about the x axis maps (1,0,0,1) to (1,0,0,-1)
c_rot = np.array([np.pi, 0, 0, 0, 0, 0])
Pv = np.diag([1., -1, -1, -1])
check("rotation by pi about x maps k to P k", np.allclose(expm(gen(GV, c_rot)) @ k, Pv @ k))
check("P on V satisfies the parity relations", all(np.allclose(Pv @ g @ Pv, (1 if a < 3 else -1) * g)
                                                    for a, g in enumerate(GV)))
for name, (mod, G, blocks, F, passing, secs, Tpos) in survivors.items():
    Sfull = parity_solutions(G)                     # all maps with Pi R Pi^-1 = R, Pi X Pi^-1 = -X on T
    ginv = expm(-gen(G, c_rot))
    results = []
    for B in passing[:6]:
        P = orth(build_P(G, B, Tpos, secs))
        proj = np.eye(len(B)) - P @ P.T
        # linear condition: g^-1 Pi P subset P
        rows = np.array([(proj @ ginv @ S @ P).ravel() for S in Sfull]).T
        coef = null_abs(rows, tol=1e-9)
        if coef.shape[1] == 0:
            results.append(('no P_k-compatible parity', None)); continue
        basis = [sum(c * S for c, S in zip(col, Sfull)) for col in coef.T]
        found = set()
        for start in range(40):
            x0 = rng.normal(size=len(basis))
            f = lambda x: (sum(xi * b for xi, b in zip(x, basis)).T @ B @ sum(xi * b for xi, b in zip(x, basis)) - B).ravel()
            sol = least_squares(f, x0, xtol=1e-14, ftol=1e-14, gtol=1e-14)
            if np.abs(sol.fun).max() < 1e-9:
                Pi = sum(xi * b for xi, b in zip(sol.x, basis))
                found.add(int(np.sign(np.linalg.det(Pi))))
        results.append(('isometric, P_k-compatible parity found, det signs', sorted(found)) if found
                       else ('P_k-compatible maps exist, none isometric', None))
    summary = {}
    for r in results:
        key = (r[0], tuple(r[1]) if r[1] else None); summary[key] = summary.get(key, 0) + 1
    print(f"  {name:14s}: over {len(results)} passing forms: {summary}")

print(f"\nFAILS: {len(FAILS)} {FAILS}")
