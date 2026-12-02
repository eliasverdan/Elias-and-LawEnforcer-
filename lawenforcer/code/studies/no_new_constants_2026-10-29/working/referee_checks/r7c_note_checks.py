"""r7c_note_checks.py -- referee third pass (30 Oct 2026): power of nnc_reading2.py's checks, and the section convention
on its own R1 modules.

This script IMPORTS the note's nnc_reading2.py (its printing suppressed) so as to test the note's functions and modules
as they are. The independent checks are r7a_types.py and r7b_modules.py.
  V1  R0.sum is an identity: sum_p L_p(C) = 1 for ANY C and any distinct nodes, so it passes with wrong eigenvalues.
      The non-vacuous completeness test is prod_p (C - c_p) = 0 on the whole tensor space; it holds with the right
      nodes and fails with wrong ones.
  V2  R0.2a is empty: at j = 2 the only allowed type present is the excluded (1/2,1/2) channel.
  V3  R1's sampling has no power: on 'J1(L_w) + 5 densities' 60 random members of L never pass (N3b+), but the R2
      form does, at the same section; on the control '10 densities, weights 0.1..1.0' a (9,1) form passes although the
      table's "(N3b+) passing" column is empty.
  V4  The section convention on the twelve R1 rivals:
      - every nonzero natural section: every rival fails (N3a) + (N3b+) whatever its signature (certificates below);
      - a single chosen section: the only R1 rival with a passing form is 'J1(L_w) + 5 densities' (the (½,½)
        multiplicity m, the L2 multiplicity n and the second-order direction decide it; see the report).
Run from this folder: python -B r7c_note_checks.py > r7c_note_checks_output.txt
"""
import contextlib
import io
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
with contextlib.redirect_stdout(io.StringIO()):
    import nnc_reading2 as N                        # noqa: E402  (runs the note's script once, output discarded)

FAILS = []
rng = np.random.default_rng(7302)


def report(tag, ok, msg):
    print(('PASS ' if ok else 'FAIL ') + tag + '  ' + msg)
    if not ok:
        FAILS.append(tag)


# ---------------------------------------------------------------------------------------------------------------
print('== V1-V2. R0\'s projector checks')
v1_ok = True
for j in (1, 2, 3, 4):
    CA, CB = N.casimirs(j)
    ps = N.spins(j)
    right = [N.C0 * p * (p + 1) for p in ps]
    wrong = [c + 0.37 * (i + 1) for i, c in enumerate(right)]          # deliberately wrong eigenvalues
    v = rng.normal(size=4 ** (j + 1))

    def parts_with(nodes):
        out = []
        for i, p in enumerate(nodes):
            vp = N.project(CA, p, [x for x in nodes if x != p], v)
            for q in nodes:
                out.append(N.project(CB, q, [x for x in nodes if x != q], vp))
        return out

    sum_wrong = np.linalg.norm(sum(parts_with(wrong)) - v) / np.linalg.norm(v)
    sum_right = np.linalg.norm(sum(parts_with(right)) - v) / np.linalg.norm(v)

    def minpoly_residual(C, nodes):
        w = v.astype(complex)
        for c in nodes:
            w = C @ w - c * w
        return np.linalg.norm(w) / np.linalg.norm(v)

    mp_right = max(minpoly_residual(CA, right), minpoly_residual(CB, right))
    mp_wrong = min(minpoly_residual(CA, wrong), minpoly_residual(CB, wrong))
    v1_ok &= sum_wrong < 1e-10 and sum_right < 1e-10 and mp_right < 1e-9 and mp_wrong > 1e-3
    print(f'  j = {j}: sum of parts = v with the RIGHT nodes ({sum_right:.0e}) and with WRONG nodes ({sum_wrong:.0e}); '
          f'prod (C - c_p) v: right nodes {mp_right:.0e}, wrong nodes {mp_wrong:.1e}')
report('V1', v1_ok, 'R0.sum1-4 cannot fail (Lagrange basis polynomials sum to 1 for any C); the minimal-polynomial '
                    'test prod_p (C - c_p) = 0 is the completeness check, and it passes here with the right nodes')
CA2, CB2 = N.casimirs(2)
keys2 = set(N.type_parts(rng.normal(size=64), 2, CA2, CB2).keys())
allowed_present = keys2 & N.ALLOWED
report('V2', allowed_present == {(0.5, 0.5)},
       f'R0.2a is empty: at j = 2 the types present are {sorted(keys2)}; the only allowed one is the (1/2,1/2) channel '
       f'that R0.2a excludes, so its "0.0e+00" is by construction')

# ---------------------------------------------------------------------------------------------------------------
print('\n== V3. Power of R1\'s sampling')
mod = N.compose('J1(L_w) + 5 densities', [N.J1(N.w), N.dens(0.0), N.dens(0.2), N.dens(-0.5), N.dens(0.7), N.dens(1.1)])
lie = [mod.lie(X) for X in N.SO13]
secs = N.invariant_vectors(lie, [], mod.dim)
s = sum(rng.normal() * x for x in secs)
L, planes = N.n3a_space(mod, s)
n_pass = 0
for _ in range(60):
    B = sum(rng.normal() * b for b in L)
    p, q, z = N.inertia(B)
    n_pass += int(z == 0 and all(N.positive_on_quotient(B, P) for P in planes))
Bc = N.constructed(mod, [0, 5, 6, 7, 8, 9], [1, 2, 3, 4], s)
c_pass = N.in_span(Bc, L) and all(N.positive_on_quotient(Bc, P) for P in planes)
ctrl = N.compose('control: 10 densities, weights 0.1..1.0', [N.dens(0.1 * (i + 1)) for i in range(10)])
lie_c = [ctrl.lie(X) for X in N.SO13]
s_c = sum(rng.normal() * x for x in N.invariant_vectors(lie_c, [], 10))
Lc, planes_c = N.n3a_space(ctrl, s_c)
mh = ctrl.lie(np.eye(4)) @ s_c                                   # rho_1(1) s, the gauge direction
mh = mh / np.linalg.norm(mh)
fh = N.nullspace(np.array([mh]))[:, 0]
Bc91 = np.eye(10) - np.outer(mh, mh) - np.outer(fh, fh) + np.outer(mh, fh) + np.outer(fh, mh)   # hyperbolic pair + 1
c91 = N.in_span(Bc91, Lc) and all(N.positive_on_quotient(Bc91, P) for P in planes_c) and N.inertia(Bc91)[:2] == (9, 1)
report('V3', n_pass == 0 and c_pass and c91,
       f'on J1(L_w) + 5 densities, {n_pass}/60 random members of L (dim {len(L)}) pass (N3b+), yet R2\'s form passes at '
       f'the same section; on the weighted-density control a (9,1) form passes (N3b+): {c91}. So R1\'s "(N3b+) '
       f'passing" column reports what 60 samples found, not what exists, and R1.B cannot fail')

# ---------------------------------------------------------------------------------------------------------------
print('\n== V4. The section convention on the twelve R1 rivals')


def hom_dim(mod, target):
    """real dim of Hom_{so(1,3)}(W, E) for W = T* or L2T* (the note's generators, eta = diag(-1,1,1,1))."""
    rows = []
    for X in N.SO13:
        RE = mod.lie(X)
        RW = -X.T if target == 'T*' else N.l2s_lie(X)
        dW = RW.shape[0]
        rows.append(np.kron(np.eye(dW), RE) - np.kron(RW.T, np.eye(mod.dim)))
    return N.nullspace(np.vstack(rows)).shape[1]


def plane_dims(mod, Fb, coeffs):
    s = Fb @ coeffs
    return max(N.gauge_plane(mod, s, k).shape[1] for k in N.KS)


rivals = [m for m in N.MODULES if m.control is None]
v4_every, v4_single = True, True
for m in rivals:
    lie = [m.lie(X) for X in N.SO13]
    grp = [m.grp(R) for R in N.REFLECTIONS]
    secs = N.invariant_vectors(lie, [], m.dim)
    Fb = np.array(secs).T if secs else np.zeros((m.dim, 0))
    mT, mL2 = hom_dim(m, 'T*'), hom_dim(m, 'L2T*') // 2
    lorentz = any(np.linalg.norm(x) > 1e-9 for x in lie)
    # ---- every nonzero section
    if Fb.shape[1] == 0:
        cert = 'no section: P_k = 0, so (N3b+) needs a definite form, impossible since Lorentz acts'
        every_fail = lorentz
    else:
        lin = [m.lie(np.outer(np.eye(4)[i], k)) @ Fb for k in N.KS for i in range(4)] + [m.b1(k) @ Fb for k in N.KS]
        K = N.nullspace(np.vstack(lin))
        if K.shape[1] and lorentz:
            cert = f'a {K.shape[1]}-dim space of nonzero sections with P_k = 0: (N3b+) needs a definite form there'
            every_fail = True
        else:
            dims = {plane_dims(m, Fb, rng.normal(size=Fb.shape[1])) for _ in range(8)}
            dims |= {plane_dims(m, Fb, np.eye(Fb.shape[1])[i]) for i in range(Fb.shape[1])}
            if len(dims) > 1:
                cert = f'dim P_k takes the values {sorted(dims)} on nonzero sections, but Lemma B fixes it to q(B)'
                every_fail = True
            else:
                forms = N.invariant_forms(lie, grp, m.dim)
                rows = []
                for _ in range(10):
                    s = Fb @ rng.normal(size=Fb.shape[1])
                    for k in N.KS[:3]:
                        P = N.gauge_plane(m, s, k)
                        rows += [[P[:, a] @ B @ P[:, b] for B in forms] for a in range(P.shape[1])
                                 for b in range(a, P.shape[1])]
                ns = N.nullspace(np.array(rows))
                Lall = [sum(c * B for c, B in zip(col, forms)) for col in ns.T]
                rk = max((np.linalg.matrix_rank(sum(rng.normal() * B for B in Lall), tol=1e-8) for _ in range(10)),
                         default=0)
                cert = f'dim P_k = {dims.pop()} at every section; forms with (N3a) at all sections have rank <= {rk}'
                every_fail = rk < m.dim
    v4_every &= every_fail
    # ---- single chosen section: prediction from (m, n, second-order direction), see the report
    a_nonzero = Fb.shape[1] > 0 and any(np.linalg.norm(m.b1(k) @ Fb) > 1e-9 for k in N.KS)
    if mL2 >= 1 or mT >= 2 or Fb.shape[1] == 0:
        single = 'none'
    elif mT == 1 and a_nonzero:
        single = 'rival (8,2) or (9,1)'
    elif mT == 1:
        single = 'none'
    else:
        single = 'Lorentz-trivial'
    expected_single = 'rival (8,2) or (9,1)' if m.name == 'J1(L_w) + 5 densities' else 'none'
    v4_single &= single == expected_single
    print(f'  {m.name}: (1/2,1/2) mult {mT}, L2 mult {mL2}, sections {Fb.shape[1]} | every nonzero section: '
          f'{"FAILS" if every_fail else "?"} ({cert}) | single section: {single}')
report('V4a', v4_every, 'with (N3) at every nonzero natural section, all twelve R1 rivals fail (N3a) + (N3b+) whatever '
                        'the signature, so (N2) would again be used only for the rank')
report('V4b', v4_single, 'at a single chosen section, the only R1 rival that can pass (N3a) + (N3b+) is J1(L_w) + 5 '
                         'densities (m = 1, no L2, a second-order direction); R2 builds its (8,2) form')
print(f"\nSUMMARY: {len(FAILS)} FAIL" + (f" ({FAILS})" if FAILS else ''))
