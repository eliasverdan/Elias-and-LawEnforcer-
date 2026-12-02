"""Test RV: Feynman structures on the rank-10 Lorentz modules (17 Nov 2026). See ../PROTOCOL_RV.txt.

Run: py -3.11 rv_check.py > rv_check_output.txt
Reuses the module constructions of Test WN (wn_check.py, generators and helper functions only).
All null spaces use ABSOLUTE tolerances (lesson of Test WN).
"""
import io, contextlib, math, pathlib, sys, itertools, time
import numpy as np
from scipy.optimize import least_squares

HERE = pathlib.Path(__file__).resolve().parent
WN = HERE.parent.parent / 'widened_naturality_2026-11-17' / 'working' / 'wn_check.py'
src = WN.read_text(encoding='utf-8')
ns = {}
with contextlib.redirect_stdout(io.StringIO()) as buf:      # the generator checks of WN print PASS lines
    exec(src[:src.index('# ---------------------------------------------------------------- Stage A')], ns)
if 'FAIL' in buf.getvalue():
    print(buf.getvalue()); sys.exit('WN generator checks failed')
IRREPS, GV, GS2, SB, dsum, inv_forms, signature, null_abs, orth, k0, STAB, gen = (
    ns[n] for n in ['IRREPS', 'GV', 'GS2', 'SB', 'dsum', 'inv_forms', 'signature', 'null_abs', 'orth', 'k', 'STAB', 'gen'])
YB, trace_fun, etainv_coords = ns['YB'], ns['trace_fun'], ns['etainv_coords']
ETA = np.diag([-1., 1, 1, 1])
rng = np.random.default_rng(20261118)
FAILS = []

def check(name, cond, info=''):
    print(f"  [{'PASS' if cond else 'FAIL'}] {name} {info}", flush=True)
    if not cond:
        FAILS.append(name)

def kk_coords(k):
    """coordinates of the contravariant tensor k k^T in the orthonormal basis SB of Sym^2"""
    M = np.outer(k, k)
    return np.array([np.sum(S * M) for S in SB])

def ksq(k):
    return float(k @ ETA @ k)

def random_k():
    return rng.normal(size=4)

def random_null_k():
    n = rng.normal(size=3); n /= np.linalg.norm(n)
    return rng.uniform(0.5, 2.0) * np.concatenate([[1.0], n])

def cov_basis(G):
    """basis of Hom_L(Sym^2 V, End T): list of arrays phi of shape (d, d, 10); Pi(k) = sum_c phi[:, :, c] kk_c"""
    d = G[0].shape[0]
    rows = []
    for a in range(6):
        ad = np.kron(G[a], np.eye(d)) - np.kron(np.eye(d), G[a].T)          # acts on vec(X), row-major
        # equivariance: phi @ GS2_a = ad_a @ phi, phi of shape (d*d, 10); vec column-major in the 10-index
        rows.append(np.kron(GS2[a].T, np.eye(d * d)) - np.kron(np.eye(10), ad))
    A = np.vstack(rows)
    nsp = null_abs(A, tol=1e-9)
    return [col.reshape(10, d * d).T.reshape(d, d, 10) for col in nsp.T]

def make_Pi(basis, x):
    Phi = sum(xi * b for xi, b in zip(x, basis))
    return lambda k: Phi @ kk_coords(k)

def solve(G, rank_target, n_starts, label):
    d = G[0].shape[0]
    basis = cov_basis(G)
    m = len(basis)
    ks = [random_k() for _ in range(10)]
    KK = np.array([kk_coords(k) for k in ks]); K2 = np.array([ksq(k) for k in ks])
    Bst = np.stack(basis)                                    # m, d, d, 10
    Pk = np.einsum('mabc,nc->nmab', Bst, KK)                 # n, m, d, d : basis evaluated at each k
    def resid(x):
        Pi = np.einsum('m,nmab->nab', x, Pk)
        r1 = (Pi @ Pi - K2[:, None, None] * Pi).ravel()
        r2 = np.trace(Pi, axis1=1, axis2=2) - rank_target * K2
        return np.concatenate([r1, 3.0 * r2])
    sols = []
    t0 = time.time()
    for s in range(n_starts):
        x0 = rng.normal(size=m) * rng.choice([0.3, 1.0, 3.0])
        try:
            out = least_squares(resid, x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
        except Exception:
            continue
        if np.abs(out.fun).max() < 1e-9:
            sols.append(out.x)
    print(f"  {label}: covariant basis dim {m}; {len(sols)}/{n_starts} starts converged to exact solutions"
          f" ({time.time() - t0:.0f} s)", flush=True)
    return basis, sols

def ranks(Pi):
    rg = sorted({int(np.linalg.matrix_rank(Pi(random_k()), tol=1e-7)) for _ in range(5)})
    rn = sorted({int(np.linalg.matrix_rank(Pi(random_null_k()), tol=1e-7)) for _ in range(5)})
    return tuple(rg), tuple(rn)

def b_space(G, Pi):
    F = inv_forms(G)
    if not F:
        return []
    rows = []
    for _ in range(4):
        P = Pi(random_k())
        rows.append(np.array([(f @ P - (f @ P).T).ravel() for f in F]).T)
    coef = null_abs(np.vstack(rows), tol=1e-8)
    return [sum(c * f for c, f in zip(col, F)) for col in coef.T]

def f5(G, Pi, Bs, tries=300):
    """is there a nondegenerate B in span(Bs) with im Pi(k) null, of dim 4, positive quotient, at null k?"""
    if not Bs:
        return None
    cands = list(Bs) + [sum(c * b for c, b in zip(rng.normal(size=len(Bs)), Bs)) for _ in range(tries)]
    nulls = [k0] + [random_null_k() for _ in range(3)]
    for B in cands:
        for sgn in (1, -1):
            Bc = sgn * B
            if signature(Bc)[2]:
                continue
            ok = True
            for kn in nulls:
                P = orth(Pi(kn))
                if P.shape[1] != 4 or np.abs(P.T @ Bc @ P).max() > 1e-7:
                    ok = False; break
                Pperp = null_abs(P.T @ Bc, tol=1e-9)
                C = null_abs(P.T @ Pperp, tol=1e-9)
                comp = Pperp @ C
                if comp.shape[1] != 2 or signature(comp.T @ Bc @ comp)[:2] != (2, 0):
                    ok = False; break
            if ok:
                return Bc
    return None

# ------------------------------------------------------------------------------------------------ controls
print("=== Controls", flush=True)
# Maxwell on V
basis, sols = solve(IRREPS['V'], 1, 60, 'Maxwell on V (target rank 1)')
kt = random_k()
maxw = np.outer(kt, kt) @ ETA
found = any(np.allclose(make_Pi(basis, x)(kt), maxw, atol=1e-7) for x in sols)
check("Maxwell structure Pi = k k^T eta found", found)
c_maxwell = found
if sols:
    rs = {ranks(make_Pi(basis, x)) for x in sols}
    print(f"    (generic ranks, null ranks) seen: {sorted(rs)}")
# reducible two-form on L2
basis, sols = solve(IRREPS['L2'], 3, 120, 'two-form on L2 (target rank 3)')
rs = {ranks(make_Pi(basis, x)) for x in sols}
print(f"    (generic ranks, null ranks) seen: {sorted(rs)}")
c_kr = any(r[0] == (3,) and max(r[1]) < 3 for r in rs)
check("two-form: a generic-rank-3 structure exists and its rank drops at null k (reducibility seen by F4)", c_kr)
check("two-form: no structure of constant rank 3", not any(r == ((3,), (3,)) for r in rs))

# ------------------------------------------------------------------------------------------------ modules
print("\n=== Rank-10 modules (target: generic rank 4)", flush=True)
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
N_STARTS = 400
results = {}
fp_ok = None
for mod in modules:
    name = '+'.join(mod)
    G, blocks = dsum(mod)
    if not any(signature(sum(c * f for c, f in zip(rng.normal(size=len(F)), F)))[2] == 0 for F in [inv_forms(G)] for _ in range(20) if F):
        print(f"  {name}: no nondegenerate invariant symmetric form -> not a candidate (as in WN)", flush=True)
        results[name] = 'NO FORM'
        continue
    basis, sols = solve(G, 4, N_STARTS, name)
    groups = {}
    passing = []
    for x in sols:
        Pi = make_Pi(basis, x)
        rg, rn = ranks(Pi)
        key = (rg, rn)
        groups.setdefault(key, []).append(x)
    for key in sorted(groups):
        xs = groups[key]
        const4 = key == ((4,), (4,))
        n_b = n_f5 = 0
        if const4:
            for x in xs[:40]:
                Pi = make_Pi(basis, x)
                Bs = b_space(G, Pi)
                if Bs:
                    n_b += 1
                B = f5(G, Pi, Bs)
                if B is not None:
                    n_f5 += 1; passing.append((x, B))
        print(f"    (generic rank, null rank) = {key}: {len(xs)} solutions"
              + (f"; of {min(len(xs), 40)} examined, {n_b} admit a compatible invariant form, {n_f5} satisfy (F5)" if const4 else
                 "  -> fails (F4)"), flush=True)
    results[name] = 'PASSES' if passing else 'FAILS (search)'
    print(f"  => {name}: {results[name]}", flush=True)
    if name == 'Y+1' and passing:
        # identify with Sym^2 through the gauge plane and read off lambda
        lams = []
        for x, B in passing[:20]:
            Pi = make_Pi(basis, x)
            P = orth(Pi(k0))
            xi = np.array([1.0, 0.3, -0.2, 0.5])
            h = np.array([np.sum(S * (np.outer(k0, xi) + np.outer(xi, k0))) for S in SB])
            tr = trace_fun @ h; y = YB.T @ (h - tr / 4 * etainv_coords)
            Mls = np.hstack([P, -np.eye(10)[:, [9]]])
            sol = np.linalg.lstsq(Mls, np.concatenate([y, [0.0]]), rcond=None)
            res = np.linalg.norm(Mls @ sol[0] - np.concatenate([y, [0.0]]))
            c = sol[0][-1] / tr
            E = np.vstack([YB.T @ (np.eye(10) - np.outer(etainv_coords, trace_fun) / 4), c * trace_fun[None, :]])
            Bp = E.T @ B @ E
            trh2 = np.array([[np.trace(ETA @ SB[i] @ ETA @ SB[j]) for j in range(10)] for i in range(10)])
            trtr = np.outer(trace_fun, trace_fun)
            Ab = np.array([trh2.ravel(), trtr.ravel()]).T
            co = np.linalg.lstsq(Ab, Bp.ravel(), rcond=None)[0]
            fit = np.linalg.norm(Ab @ co - Bp.ravel()) / np.linalg.norm(Bp)
            # is the plane the de Donder one, i.e. E(k (.) V)?
            kV = np.array([E @ np.array([np.sum(S * (np.outer(k0, e) + np.outer(e, k0))) for S in SB]) for e in np.eye(4)]).T
            same = np.linalg.matrix_rank(np.hstack([P, kV]), tol=1e-7) == 4
            lams.append((co[1] / co[0], co[0] > 0, res, fit, same))
        print(f"    Y+1 passing structures: lambda values {sorted(set(round(l[0], 8) for l in lams))};"
              f" c > 0: {all(l[1] for l in lams)}; plane = k.V: {all(l[4] for l in lams)};"
              f" max identification residual {max(l[2] for l in lams):.1e}, max fit residual {max(l[3] for l in lams):.1e}")
        fp_ok = bool(lams) and all(abs(l[0] + 0.5) < 1e-6 and l[1] and l[4] and l[2] < 1e-6 and l[3] < 1e-6 for l in lams)
        check("control: Fierz-Pauli / de Donder found on Y+1 with B = c G_{-1/2}, c > 0", fp_ok)

print("\n=== Summary")
for name, r in results.items():
    print(f"  {name:16s} {r}")
controls = c_maxwell and c_kr and bool(fp_ok)
passers = [n for n, r in results.items() if r == 'PASSES']
if not controls:
    word = 'RV-NO-CONTROL'
elif passers == ['Y+1']:
    word = 'RV-UNIQUE'
else:
    word = 'RV-RIVALS: ' + ', '.join(p for p in passers if p != 'Y+1') if 'Y+1' in passers else 'RV-NO-CONTROL (Y+1 did not pass)'
print(f"\nWORD: {word}")
print(f"FAILS: {len(FAILS)} {FAILS}")
