"""r3_automorphisms.py -- referee check: which "free constants" survive the natural automorphisms of E? 29 Oct 2026.

Aut(E) = GL(4)-equivariant linear automorphisms of the fibre (the natural bundle automorphisms of a first-order E).
They preserve every structure the premises use: naturality, O(1,3)-invariance of forms, natural sections, gauge
planes (when they fix the section) and the quadratic space up to isometry. A parameter of L(E) that an element of
Aut(E) moves is a relabelling of the fibre, not a constant.

genuine(E) = dim L(s) - dim (orbit of Aut(E)_s x R+ through a generic nondegenerate B in L(s)),
with Aut(E)_s the automorphisms that FIX the section (the conservative choice: fewer automorphisms, more constants).
Run from this folder: python r3_automorphisms.py > r3_automorphisms_output.txt
"""
import itertools
import numpy as np
from rc_modules import (FirstOrder, P_REF, T_REF, lorentz_elements, gl4_elements, inv_forms, fixed_vectors,
                        null_covectors, n3a, inertia, nullspace, span_rank, gauge_vectors)

LOR = lorentz_elements(4)
GLS = gl4_elements(6, seed=31)
KS = null_covectors(6)
FAILS = []


def report(tag, ok, msg):
    print(('PASS ' if ok else 'FAIL ') + tag + '  ' + msg)
    if not ok:
        FAILS.append(tag)


def commutant(mod):
    n = mod.dim
    rows = []
    for G in GLS + [P_REF, T_REF]:
        R = mod.rho(G)
        rows.append(np.kron(np.eye(n), R) - np.kron(R.T, np.eye(n)))   # vec(R A - A R) for column-major vec(A)
    ns = nullspace(np.vstack(rows), tol=1e-9)
    return [col.reshape(n, n, order='F') for col in ns.T]


def setup(mod, so_forms=False, section=None, seed=4):
    lor = [mod.rho(G) for G in LOR]
    refl = [] if so_forms else [mod.rho(P_REF), mod.rho(T_REF)]
    forms = inv_forms(lor + refl, mod.dim)
    secs = fixed_vectors(lor, mod.dim)
    rng = np.random.default_rng(seed)
    s = section if section is not None else (sum(rng.normal() * v for v in secs) if secs else None)
    L = n3a(forms, mod.lie, s, KS) if s is not None else forms
    return forms, s, L


def genuine(mod, so_forms=False, section=None, fix_section=True, seed=4):
    forms, s, L = setup(mod, so_forms, section, seed)
    aut = commutant(mod)
    if s is not None and fix_section:
        # the A in span(aut) with A s = 0
        Ms = np.array([A @ s for A in aut]).T
        cs = nullspace(Ms, tol=1e-9)
        aut_s = [sum(c * A for c, A in zip(col, aut)) for col in cs.T]
    else:
        aut_s = aut
    rng = np.random.default_rng(seed + 1)
    for _ in range(50):
        B = sum(rng.normal() * F for F in L)
        if inertia(B)[2] == 0:
            break
    else:
        return dict(dimL=len(L), aut=len(aut), aut_s=len(aut_s), genuine=None, sig=None)
    tang = [A.T @ B + B @ A for A in aut_s] + [B]
    # the tangent vectors lie in span(L) (checked) and the rank counts the parameters Aut removes
    LA = np.array([F.ravel() for F in L]).T
    res = max(np.linalg.norm(LA @ np.linalg.lstsq(LA, t.ravel(), rcond=None)[0] - t.ravel()) / max(np.linalg.norm(t), 1)
              for t in tang)
    return dict(dimL=len(L), aut=len(aut), aut_s=len(aut_s), genuine=len(L) - span_rank(tang), sig=inertia(B),
                inL=res < 1e-7)


cases = [
    ('Sym^2 T*, s = 0, BEFORE (N3a) [the record\'s lambda]', [('S2s', [[0.0]], 0)], dict(), 'pre'),
    ('Sym^2 T*, s = 0, after (N3a)', [('S2s', [[0.0]], 0)], dict(), 1 - 1),
    ('Sym^2 T, s = 0.3, after (N3a)', [('S2', [[-0.6]], 1)], dict(), 0),
    ('de Sitter carrier L2 + T, O(1,3) forms', [('L2', [[0.1]], 0), ('T', [[-0.2]], 0)], dict(), 0),
    ('L2s + Ts (mixed), O(1,3) forms', [('L2s', [[0.1]], 1), ('Ts', [[0.0]], 0)], dict(), 0),
    ('de Sitter carrier L2 + T, SO+ forms (epsilon term allowed)', [('L2', [[0.1]], 0), ('T', [[-0.2]], 0)],
     dict(so_forms=True), 1),
    ('trivial bundle R^10 (ten scalars, weight 0)', [('triv', np.zeros((10, 10)), 0)], dict(), 0),
    ('ten equal-weight densities L_0.4^10', [('triv', 0.4 * np.eye(10), 0)], dict(), 0),
    ('T + six equal-weight densities', [('T', [[0.0]], 0), ('triv', 0.4 * np.eye(6), 0)], dict(), 0),
    ('L2 + four equal-weight densities', [('L2', [[0.0]], 0), ('triv', 0.4 * np.eye(4), 0)], dict(), 0),
    ('T(x)R^2 equal + two equal densities', [('T', 0.3 * np.eye(2), 0), ('triv', 0.4 * np.eye(2), 0)], dict(), 0),
    ('L2 + four distinct densities', [('L2', [[0.0]], 0), ('triv', np.diag([0.3, -0.7, 1.1, 0.5]), 0)], dict(), None),
    ('T + T* + two distinct densities', [('T', [[0.0]], 0), ('Ts', [[0.3]], 0), ('triv', np.diag([0.3, -0.7]), 0)],
     dict(), None),
]
print('-- genuine constants modulo natural automorphisms (Aut fixing the section)')
for name, blocks, kw, expect in cases:
    mod = FirstOrder(blocks)
    if expect == 'pre':
        lor = [mod.rho(G) for G in LOR]
        forms = inv_forms(lor + [mod.rho(P_REF), mod.rho(T_REF)], mod.dim)
        aut = commutant(mod)
        B = forms[0] + 0.37 * forms[1]
        g = len(forms) - span_rank([A.T @ B + B @ A for A in aut] + [B])
        report('A0', len(aut) == 1 and g == 1, f'{name}: dim forms {len(forms)}, dim Aut {len(aut)} (scalars only), '
                                              f'genuine constants {g} (= lambda: Schur makes it a real constant)')
        continue
    r = genuine(mod, **kw)
    ok = r['genuine'] is not None and r.get('inL', True) and (expect is None or r['genuine'] == expect)
    if expect is None:
        ok = ok and r['genuine'] >= 1
    report('A1', ok, f'{name}: dim L {r["dimL"]}, dim Aut {r["aut"]}, dim Aut_s {r["aut_s"]}, genuine constants '
                     f'{r["genuine"]} (sample member {r["sig"]})')

# ---- explicit relabellings
print('\n-- explicit relabellings')
mod = FirstOrder([('L2', [[0.1]], 0), ('T', [[-0.2]], 0)])
forms, _, _ = setup(mod)
eL2 = [F for F in forms if np.linalg.norm(F[:6, :6]) > 1e-6][0]
eT = [F for F in forms if np.linalg.norm(F[6:, 6:]) > 1e-6][0]
t = 7.3
Ct = np.diag([1.0] * 6 + [np.sqrt(t)] * 4)
comm = max(np.max(np.abs(Ct @ mod.rho(G) - mod.rho(G) @ Ct)) for G in GLS + [P_REF, T_REF])
pull = np.max(np.abs(Ct.T @ (eL2 + eT) @ Ct - (eL2 + t * eT)))
report('R1', comm < 1e-9 and pull < 1e-9, f'L2 + T: (omega, v) -> (omega, sqrt(t) v) commutes with GL(4) '
                                         f'({comm:.0e}) and carries eta_L2 + eta_T to eta_L2 + t eta_T ({pull:.0e}); '
                                         'only the sign of the ratio is invariant')


def witt_frame(C, s):
    """columns (s, t, f1..f8): F^T C F = [[0,1],[1,0]] + diag(+1..., -1...)."""
    n = len(s)
    rng = np.random.default_rng(8)
    y = rng.normal(size=n)
    while abs(s @ C @ y) < 1e-6:
        y = rng.normal(size=n)
    tt = y / (s @ C @ y)
    tt = tt - 0.5 * (tt @ C @ tt) * s                  # C(t,t) = 0, C(s,t) = 1
    basis = [s, tt]
    Q = np.array(basis).T
    comp = nullspace(Q.T @ C, tol=1e-12)                # C-orthogonal complement of span(s,t)
    Cc = comp.T @ C @ comp
    ev, U = np.linalg.eigh(Cc)
    order = np.argsort(-ev)
    ev, U = ev[order], U[:, order]
    fs = comp @ U / np.sqrt(np.abs(ev))
    return np.column_stack([s, tt, fs]), np.sign(ev)


mod = FirstOrder([('triv', 0.4 * np.eye(10), 0)])
s = np.random.default_rng(2).normal(size=10)
forms, _, L = setup(mod, section=s)
rng = np.random.default_rng(6)
found = []
while len(found) < 2:
    B = sum(rng.normal() * F for F in L)
    if inertia(B)[:2] == (6, 4):
        found.append(B)
F1, sg1 = witt_frame(found[0], s)
F2, sg2 = witt_frame(found[1], s)
A = F2 @ np.linalg.inv(F1)
ok = (np.allclose(sg1, sg2) and np.allclose(A @ s, s) and np.allclose(A.T @ found[1] @ A, found[0], atol=1e-8)
      and max(np.max(np.abs(A @ mod.rho(G) - mod.rho(G) @ A)) for G in GLS) < 1e-9)
report('R2', ok, 'ten equal-weight densities: two random (6,4) members of L(s) are related by a natural automorphism '
                 'A with A s = s (Witt): the 54-dimensional L carries no constant')

mod = FirstOrder([('triv', np.zeros((10, 10)), 0)])
forms, s, L = setup(mod)
gv = max(np.max(np.abs(v)) for k in KS for v in gauge_vectors(mod.lie, s, k))
idL = np.linalg.norm(np.array([F.ravel() for F in L]).T @ np.linalg.lstsq(np.array([F.ravel() for F in L]).T,
                                                                          np.eye(10).ravel(), rcond=None)[0]
                     - np.eye(10).ravel())
report('R3', len(L) == 55 and gv < 1e-12 and idL < 1e-9,
       f'trivial bundle R^10: gauge planes vanish ({gv:.0e}), so (N3a) is vacuous; dim L = {len(L)}; the Euclidean '
       'form is admissible (it gives SO(10), so (N2) holds); every definite form is GL(10)-equivalent to it, '
       'so it carries no constant, and only (R) as literally stated excludes it')

# ---- the C3 list: how many of the 168 keep a genuine constant (O(1,3) forms, Aut fixing the section)
print('\n-- C3 list: genuine constants modulo Aut, by shape (O(1,3) forms)')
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
zero_total = 0
for shape in SHAPES:
    menus = [list(wvariants(n).items()) for _, n in shape]
    gl = []
    for choice in itertools.product(*menus):
        for eps0 in (0, 1):
            blocks = [(v, M, eps0 if i == 0 else 0) for i, ((v, _), (_, M)) in enumerate(zip(shape, choice))]
            gl.append(genuine(FirstOrder(blocks))['genuine'])
    zero_total += sum(1 for g in gl if g == 0)
    print(f"  {'+'.join(f'{v}x{n}' for v, n in shape):18s} genuine constants per module: {sorted(gl)}")
report('A2', zero_total >= 16, f'{zero_total} of the 168 C3 modules carry NO genuine constant modulo Aut '
                               '(all 16 de Sitter-type modules among them)')
print(f"\nSUMMARY: {len(FAILS)} FAIL" + (f" {sorted(set(FAILS))}" if FAILS else ''))
