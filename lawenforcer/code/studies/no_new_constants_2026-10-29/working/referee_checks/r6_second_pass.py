"""r6_second_pass.py -- referee second pass on NOTE.md §8 (the positivity route), 29 Oct 2026.

 (1) Lemma B, both ways, on random forms: P null of dim d => P^perp/P has signature (p-d, q-d); positive iff q = d.
 (2) (N2) is used by Theorem 2 only through the rank: on every rival with a nontrivial SO+ part E_nt there is a
     vector v in E_nt with B(v, v) = 0 for EVERY admissible B, and P_k lies in E^{SO+}; so (N3b+) fails for every B,
     whatever its signature. Certified on C3's 168 modules and on the referee's ten second-order modules (r4).
 (3) dim P_k <= 1 on all of C3's 168 modules (C3's own W data, which nnc_positivity.py partly drops).
 (4) The survivors without (N0) depend on the section convention: L_0 + nine weight-0.3 densities, and a mixed
     scalar/pseudo-scalar R^10, survive (N2) + (N3a) + (N3b+) at a suitable natural section.
Run from this folder: python r6_second_pass.py > r6_second_pass_output.txt
"""
import contextlib
import io
import itertools
import numpy as np
from rc_modules import (FirstOrder, P_REF, T_REF, lorentz_elements, inv_forms, fixed_vectors, null_covectors, n3a,
                        inertia, nullspace, span_rank, alt_coords)

LOR = lorentz_elements(4)
KS = null_covectors(6)
FAILS = []


def report(tag, ok, msg):
    print(('PASS ' if ok else 'FAIL ') + tag + '  ' + msg)
    if not ok:
        FAILS.append(tag)


def quotient_sig(B, P):
    Pp = nullspace((B @ P).T) if P.size else np.eye(B.shape[0])
    ev = np.linalg.eigvalsh(Pp.T @ B @ Pp)
    sc = np.max(np.abs(B))           # Pp is orthonormal, so |ev| <= |B|; this scale also handles P^perp = P (d = n/2)
    return int(np.sum(ev > 1e-9 * sc)), int(np.sum(ev < -1e-9 * sc)), int(np.sum(np.abs(ev) <= 1e-9 * sc))


# ---- (1) Lemma B on random forms
rng = np.random.default_rng(1)
ok = True
for _ in range(300):
    n = 10
    p = rng.integers(1, n)
    q = n - p
    d = rng.integers(0, min(p, q) + 1)
    S = rng.normal(size=(n, n))
    D = np.diag([1.0] * p + [-1.0] * q)
    B = S.T @ D @ S                              # signature (p, q) in a random basis
    # a random d-dim B-null subspace: hyperbolic pairs e_i + f_i in the D-basis, mapped back
    Pd = np.zeros((n, d))
    for i in range(d):
        Pd[i, i], Pd[p + i, i] = 1.0, 1.0
    P = np.linalg.solve(S, Pd)
    pq, qq, zq = quotient_sig(B, P)
    ok = ok and (pq, qq, zq) == (p - d, q - d, d) and ((qq == 0) == (q == d))
report('LB', ok, '300 random (p,q) forms with a random d-dim null P: P^perp/P has signature (p-d, q-d), so it is '
                 'positive definite iff q = d (Lemma B and its converse)')


# ---- (2) the null-vector certificate
def certificate(mod_dim, blocks_slices, L, planes_list, fixed_SO):
    """v in a nontrivial SO+ block with B(v,v) = 0 for all B in L; and P_k inside E^{SO+}."""
    worst = 0.0
    found = False
    for kind, sl, nW in blocks_slices:
        if kind in ('T', 'Ts'):
            base = np.array([1.0, 1.0, 0.0, 0.0])                    # null for eta and eta^-1
        elif kind in ('L2', 'L2s'):
            n_, e_ = np.array([1.0, 1.0, 0.0, 0.0]), np.array([0.0, 0.0, 1.0, 0.0])
            base = alt_coords(np.outer(n_, e_) - np.outer(e_, n_))   # null bivector: eta- and epsilon-null
        else:
            continue
        w = np.zeros(nW)
        w[0] = 1.0
        v = np.zeros(mod_dim)
        v[sl] = np.kron(base, w)
        worst = max([worst] + [abs(v @ F @ v) / max(np.max(np.abs(F)), 1e-300) for F in L])
        found = True
    inside = all(np.max(np.abs(G @ P - P)) < 1e-8 for P in planes_list for G in fixed_SO) if planes_list else True
    return found, worst, inside


def first_order_case(blocks):
    mod = FirstOrder(blocks)
    lor = [mod.rho(G) for G in LOR]
    forms = inv_forms(lor + [mod.rho(P_REF), mod.rho(T_REF)], mod.dim)
    secs = fixed_vectors(lor, mod.dim)
    s = np.array(secs).T @ np.random.default_rng(4).normal(size=len(secs)) if secs else None
    L = n3a(forms, mod.lie, s, KS) if s is not None else forms
    planes = [np.array([mod.lie(np.outer(np.eye(4)[i], k)) @ s for i in range(4)]).T for k in KS] if s is not None \
        else []
    off = np.cumsum([0] + mod.dims)
    bs = [(v, slice(off[i], off[i + 1]), M.shape[0]) for i, (v, M, _) in enumerate(mod.blocks)]
    dP = max((span_rank(list(P.T)) for P in planes), default=0)
    return mod, L, planes, bs, lor, dP


W1 = {'w0': [[0.0]], 'w.3': [[0.3]]}
W2 = {'distinct': np.diag([0.3, -0.7]), 'equal': 0.3 * np.eye(2), 'jordan': [[0.3, 1.0], [0.0, 0.3]],
      'complex': [[0.2, -0.5], [0.5, 0.2]]}


def wvariants(n):
    if n == 1:
        return W1
    if n == 2:
        return W2
    base = np.diag(np.linspace(-1.3, 1.1, n) + 0.05)
    zero, jord, cplx = base.copy(), base.copy(), base.copy()
    zero[0, 0] = 0.0
    jord[0, 1], jord[1, 1] = 1.0, jord[0, 0]
    cplx[0:2, 0:2] = [[0.2, -0.5], [0.5, 0.2]]
    return {'distinct': base, 'with0': zero, 'jordan': jord, 'complex': cplx}


SHAPES = [[('L2', 1), ('T', 1)], [('L2', 1), ('Ts', 1)], [('L2', 1), ('triv', 4)],
          [('T', 2), ('triv', 2)], [('T', 1), ('Ts', 1), ('triv', 2)], [('Ts', 2), ('triv', 2)],
          [('T', 1), ('triv', 6)], [('Ts', 1), ('triv', 6)], [('triv', 10)]]
n_mod = n_cert = 0
max_dP = 0
bad = []
for shape in SHAPES:
    for choice in itertools.product(*[list(wvariants(k).items()) for _, k in shape]):
        for eps0 in (0, 1):
            blocks = [(v, M, eps0 if i == 0 else 0) for i, ((v, _), (_, M)) in enumerate(zip(shape, choice))]
            mod, L, planes, bs, lor, dP = first_order_case(blocks)
            n_mod += 1
            max_dP = max(max_dP, dP)
            if all(v == 'triv' for v, _, _ in mod.blocks):
                continue
            found, worst, inside = certificate(mod.dim, bs, L, planes, lor)
            n_cert += found and worst < 1e-9 and inside
            if not (found and worst < 1e-9 and inside):
                bad.append((shape, [c[0] for c in choice], eps0, worst, inside))
report('C3P', max_dP <= 1, f'{n_mod} C3 modules (with C3\'s own W data): largest gauge plane {max_dP}')
report('N2X', not bad and n_cert == 160,
       f'{n_cert} of the 160 non-Lorentz-trivial C3 modules: a vector of the T or L2 block is null for every '
       f'admissible B, and P_k is SO+-fixed; so (N3b+) fails there for every signature, (N2) unused')

with contextlib.redirect_stdout(io.StringIO()):
    import r4_jet_modules as r4
cert2 = []
for name, mod in r4.MODS.items():
    r = r4.analyse(mod)
    off = mod.off
    bs = [(v, slice(off[i], off[i + 1]), M.shape[0]) for i, (v, M, _) in enumerate(mod.fo.blocks)]
    planes = [np.array([mod.lie(np.outer(np.eye(4)[i], k)) @ r['s'] for i in range(4)]).T for k in KS] \
        if r['s'] is not None else []
    found, worst, inside = certificate(mod.dim, bs, r['L'], planes, r['lor'])
    cert2.append(found and worst < 1e-9 and inside)
report('N2X2', all(cert2), f'the same certificate on all {len(cert2)} second-order modules of r4 (H1-H3, N1-N7)')

# ---- (4) survivors without (N0) depend on the section convention
def survives(blocks, section=None):
    mod = FirstOrder(blocks)
    lor = [mod.rho(G) for G in LOR]
    forms = inv_forms(lor + [mod.rho(P_REF), mod.rho(T_REF)], mod.dim)
    secs = fixed_vectors(lor, mod.dim)
    s = section if section is not None else np.array(secs).T @ np.random.default_rng(8).normal(size=len(secs))
    L = n3a(forms, mod.lie, s, KS)
    A = np.array([F.ravel() for F in L]).T
    I = np.eye(mod.dim)
    inL = np.linalg.norm(A @ np.linalg.lstsq(A, I.ravel(), rcond=None)[0] - I.ravel()) < 1e-9
    planes = [np.array([mod.lie(np.outer(np.eye(4)[i], k)) @ s for i in range(4)]).T for k in KS]
    pos = all(quotient_sig(I, P)[1:] == (0, span_rank(list(P.T))) for P in planes) if inL else False
    return inL and pos


blk = [('triv', [[0.0]], 0), ('triv', 0.3 * np.eye(9), 0)]
s0 = np.zeros(10)
s0[0] = 1.0
gen, special = survives(blk), survives(blk, s0)
report('SC1', (not gen) and special, f'L_0 + nine weight-0.3 densities: Euclidean form survives at the section in '
                                     f'L_0: {special}; at a generic section: {gen}')
mixed = [('triv', np.zeros((5, 5)), 0), ('triv', np.zeros((5, 5)), 1)]
report('SC2', survives(mixed), 'R^5 + (R (x) o)^5, all weights 0: the block-diagonal Euclidean form survives at a '
                               'generic section (a third parity version of the trivial bundle)')
# ---- (5) "only the space of metrics" needs N = 10: Sym^2T* + L_0 (rank 11) passes (N3a), (N3b+) and (N0)
mod = FirstOrder([('S2s', [[0.0]], 0), ('triv', [[0.0]], 0)])
lor = [mod.rho(G) for G in LOR]
forms = inv_forms(lor + [mod.rho(P_REF), mod.rho(T_REF)], mod.dim)
secs = fixed_vectors(lor, mod.dim)
s = np.array(secs).T @ np.random.default_rng(3).normal(size=len(secs))
L = n3a(forms, mod.lie, s, KS)
planes = [np.array([mod.lie(np.outer(np.eye(4)[i], k)) @ s for i in range(4)]).T for k in KS]
dP = max(span_rank(list(P.T)) for P in planes)
rng = np.random.default_rng(5)
passing = set()
for _ in range(3000):
    B = sum(c * F for c, F in zip(rng.normal(size=len(L)), L))
    sig = inertia(B)
    if sig[2] == 0 and all(quotient_sig(B, P)[1:] == (0, span_rank(list(P.T))) for P in planes):
        passing.add(sig[:2])
report('R11', len(L) == 3 and dP == 4 and passing == {(7, 4)},
       f'Sym^2T* + L_0 (rank 11), generic section: dim L {len(L)}, dim P_k {dP}; members passing (N3a)+(N3b+): '
       f'{sorted(passing)}. (N0) holds; only the rank, from (N2), excludes it')
print(f"\nSUMMARY: {len(FAILS)} FAIL" + (f" {sorted(set(FAILS))}" if FAILS else ''))
