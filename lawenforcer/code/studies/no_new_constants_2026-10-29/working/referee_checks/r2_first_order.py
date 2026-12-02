"""r2_first_order.py -- referee check of Lemma 1 and C1-C4 with an independent builder (rc_modules.py), 29 Oct 2026.
Run from this folder: python r2_first_order.py > r2_first_order_output.txt
"""
import itertools
import numpy as np
from rc_modules import (FirstOrder, ETA, P_REF, T_REF, lorentz_elements, gl4_elements, inv_forms, fixed_vectors,
                        null_covectors, n3a, inertia, sample_sigs, span_rank, sym_from, PAIRS_LE, gauge_vectors)

LOR = lorentz_elements(4)
GLS = gl4_elements(5)
KS = null_covectors(6)
S_SIGS = {(6, 4, 0), (4, 6, 0), (10, 0, 0), (0, 10, 0)}
FAILS = []


def report(tag, ok, msg):
    print(('PASS ' if ok else 'FAIL ') + tag + '  ' + msg)
    if not ok:
        FAILS.append(tag)


def analyse(mod, seed=21, section=None, samples=600):
    lor = [mod.rho(G) for G in LOR]
    refl = [mod.rho(R) for R in (P_REF, T_REF)]
    f_o = inv_forms(lor + refl, mod.dim)
    f_so = inv_forms(lor, mod.dim)
    secs = fixed_vectors(lor, mod.dim)              # SO+-fixed, as the note allows with the orientation character
    if section is not None:
        s = section
    elif secs:
        rng = np.random.default_rng(seed)
        s = sum(rng.normal() * v for v in secs)
    else:
        s = None
    L = n3a(f_o, mod.lie, s, KS) if s is not None else f_o
    sig = sample_sigs(L, n=samples) if L else set()
    nondeg = {g for g in sig if g[2] == 0}
    verdict = 'DEGENERATE' if not nondeg else ('RIGID' if len(L) == 1 else 'FREE')
    return dict(d_o=len(f_o), d_so=len(f_so), secs=len(secs), L=L, nondeg=nondeg, verdict=verdict, s=s)


# ---- 0. the builder is a group homomorphism and the FD Lie action matches the expected formula
mods0 = [FirstOrder([('S2s', [[0.3]], 1), ('T', [[0.2, 1.0], [0.0, 0.2]], 0)]),
         FirstOrder([('L2', [[0.2, -0.5], [0.5, 0.2]], 1), ('triv', [[-0.4]], 1)]),
         FirstOrder([('L3s', [[0.1]], 0), ('Ts', [[0.0]], 1), ('triv', [[0.0, 1.0], [0.0, 0.0]], 0)])]
err = max(np.max(np.abs(m.rho(A @ B) - m.rho(A) @ m.rho(B))) for m in mods0 for A in GLS for B in GLS)
report('B0', err < 1e-9, f'rho(AB) = rho(A) rho(B) on random GL(4) elements (both det signs), max error {err:.1e}')
X = np.random.default_rng(3).normal(size=(4, 4))
mT = FirstOrder([('T', [[0.7]], 0)])
e1 = np.max(np.abs(mT.lie(X) - (X + 0.7 * np.trace(X) * np.eye(4))))
report('B1', e1 < 1e-8, f'FD Lie action on T (x) density = X + w tr(X) 1, error {e1:.1e}')

# ---- 1. irreducible controls (C1/C2 analogue), with the lambda fit
SB = [sym_from(np.eye(10)[k]) for k in range(10)]
G1 = np.array([[np.trace(ETA @ a @ ETA @ b) for b in SB] for a in SB])
G2 = np.array([[np.trace(ETA @ a) * np.trace(ETA @ b) for b in SB] for a in SB])
for kind, sg in (('S2s', 1), ('S2', -1)):
    for sv in (0.0, 0.1, -0.1, 0.5, -0.3, 2.0):
        for eps in (0, 1):
            r = analyse(FirstOrder([(kind, [[-2 * sv]], eps)]))
            pred = -0.25 - 0.25 / (1 + 4 * sg * sv) ** 2
            lam = np.nan
            if len(r['L']) == 1:
                A = np.stack([G1.ravel(), G2.ravel()], 1)
                c, res, *_ = np.linalg.lstsq(A, r['L'][0].ravel(), rcond=None)
                lam = c[1] / c[0]
            ok = (r['d_o'] == 2 and r['secs'] == 1 and len(r['L']) == 1 and abs(lam - pred) < 1e-7
                  and r['nondeg'] <= {(6, 4, 0), (4, 6, 0)})
            report('I1', ok, f'{kind} s={sv} eps={eps}: d_O={r["d_o"]} secs={r["secs"]} dimL={len(r["L"])} '
                             f'lambda={lam:.9f} (closed {pred:.9f}) sig={sorted(r["nondeg"])}')
    su = -0.25 * sg
    r = analyse(FirstOrder([(kind, [[-2 * su]], 0)]))
    report('I2', r['verdict'] == 'DEGENERATE', f'{kind} unimodular s={su}: dim L={len(r["L"])}, nondegenerate: none')

# ---- 2. de Sitter carrier and every mixed / twisted version
print('\n-- de Sitter carrier T+L2 and its mixed versions, every sign twist on either block')
for v6, v4, e6, e4 in itertools.product(('L2', 'L2s'), ('T', 'Ts'), (0, 1), (0, 1)):
    mod = FirstOrder([(v6, [[0.13]], e6), (v4, [[-0.21]], e4)])
    r = analyse(mod)
    # exact signature set of a*eta_L2 + b*eta_T: the two blocks are orthogonal, eta_L2 is (3,3), eta_T is (3,1)
    blocks_sig = []
    for F in r['L']:
        blocks_sig.append((inertia(F[:6, :6]) if np.linalg.norm(F[:6, :6]) > 1e-9 else None,
                           inertia(F[6:, 6:]) if np.linalg.norm(F[6:, 6:]) > 1e-9 else None))
    cross = max(np.max(np.abs(F[:6, 6:])) for F in r['L'])
    ok = r['d_o'] == 2 and r['d_so'] == 3 and r['secs'] == 0 and cross < 1e-9 and r['nondeg'] == {(6, 4, 0), (4, 6, 0)}
    report('D1', ok, f'{v6}^{e6} + {v4}^{e4}: d_O={r["d_o"]} d_SO={r["d_so"]} sections={r["secs"]} '
                     f'L2-T cross block {cross:.0e}; nondegenerate signatures {sorted(r["nondeg"])}')
mod = FirstOrder([('L2', [[0.0]], 0), ('T', [[0.0]], 0)])
lor = [mod.rho(G) for G in LOR]
f_o = inv_forms(lor + [mod.rho(P_REF), mod.rho(T_REF)], 10)
eta_L2 = [F for F in f_o if np.linalg.norm(F[:6, :6]) > 1e-6][0][:6, :6]
eta_T = [F for F in f_o if np.linalg.norm(F[6:, 6:]) > 1e-6][0][6:, 6:]
tab = {}
for a, b in itertools.product((1, -1), (1, -1)):
    B = np.zeros((10, 10))
    B[:6, :6], B[6:, 6:] = a * eta_L2 / np.abs(eta_L2).max(), b * eta_T / np.abs(eta_T).max()
    tab[(a, b)] = inertia(B)[:2]
print('  exact signatures of a eta_L2 + b eta_T (normalised so that eta_T ~ eta):', tab)
report('D2', sorted(set(tab.values())) == [(4, 6), (6, 4)],
       'only (6,4) and (4,6) occur; up to overall sign every sign pattern is (6,4), so O(B) = O(6,4) for both '
       'signs of the ratio')

# ---- 3. Lemma 1 structure: P_k inside D, D orthogonal to R, rho(xi k^T) = (k.xi) M on D
print('\n-- Lemma 1 structure')
for blocks, dD in (([('L2', [[0.3]], 0), ('triv', np.diag([0.3, -0.7, 1.1, 0.5]), 0)], 4),
                   ([('T', [[0.0]], 0), ('Ts', [[0.3]], 0), ('triv', [[0.2, -0.5], [0.5, 0.2]], 0)], 2),
                   ([('T', [[0.3, 1.0], [0.0, 0.3]], 1), ('triv', [[0.3, 1.0], [0.0, 0.3]], 0)], 2)):
    mod = FirstOrder(blocks)
    r = analyse(mod)
    nR = mod.dim - dD
    pk_out = max(np.max(np.abs(v[:nR])) for k in KS for v in gauge_vectors(mod.lie, r['s'], k))
    lor = [mod.rho(G) for G in LOR]
    f_o = inv_forms(lor + [mod.rho(P_REF), mod.rho(T_REF)], mod.dim)
    cross = max(np.max(np.abs(F[:nR, nR:])) for F in f_o)
    M = blocks[-1][1]
    k, xi = KS[0], np.array([0.3, -1.1, 0.4, 2.0])
    lhs = mod.lie(np.outer(xi, k)) @ r['s']
    rhs = np.concatenate([np.zeros(nR), (k @ xi) * (np.array(M, dtype=float) @ r['s'][nR:])])
    report('L1', pk_out < 1e-8 and cross < 1e-8 and np.max(np.abs(lhs - rhs)) < 1e-8 and r['verdict'] == 'FREE',
           f'{[b[0] for b in blocks]}: gauge vectors outside D {pk_out:.0e}; D-R cross terms {cross:.0e}; '
           f'rho(xi k^T)s - (k.xi)Ms = {np.max(np.abs(lhs - rhs)):.0e}; verdict {r["verdict"]}, dim L {len(r["L"])}')

# ---- 4. modules that C3 does not contain
print('\n-- modules not in C3')
extra = {
    'T + T(x)sgn + L + L(x)sgn': [('T', [[0.2]], 0), ('T', [[0.4]], 1), ('triv', [[0.3]], 0), ('triv', [[-0.5]], 1)],
    'L2 + 2 dens + 2 pseudo-dens': [('L2', [[0.1]], 0), ('triv', np.diag([0.3, -0.6]), 0),
                                    ('triv', np.diag([0.8, 0.25]), 1)],
    '10 dens: 3x3 Jordan + 4x4 complex Jordan + 3': [('triv', np.block([
        [np.array([[0.3, 1, 0], [0, 0.3, 1], [0, 0, 0.3]]), np.zeros((3, 7))],
        [np.zeros((4, 3)), np.array([[0.2, -0.5, 1, 0], [0.5, 0.2, 0, 1], [0, 0, 0.2, -0.5], [0, 0, 0.5, 0.2]]),
         np.zeros((4, 3))],
        [np.zeros((3, 7)), np.diag([-0.9, 0.6, 1.4])]]), 0)],
    'Ts + 6 equal-weight dens': [('Ts', [[0.0]], 0), ('triv', 0.4 * np.eye(6), 0)],
    '10 equal-weight dens': [('triv', 0.4 * np.eye(10), 0)],
    'trivial bundle R^10 (all weights 0)': [('triv', np.zeros((10, 10)), 0)],
}
for name, blocks in extra.items():
    r = analyse(FirstOrder(blocks), samples=1500)
    defin = bool(r['nondeg'] & {(10, 0, 0), (0, 10, 0)})
    report('X1', r['verdict'] != 'RIGID', f'{name}: d_O={r["d_o"]} sections={r["secs"]} dim L={len(r["L"])} '
                                          f'verdict {r["verdict"]}; (6,4)/(4,6)/definite member: '
                                          f'{bool(r["nondeg"] & S_SIGS)}; definite: {defin}')

# section with Ms = 0 in a 4,4,1,1 shape: (N3a) is vacuous there, and (6,4) appears
mod = FirstOrder([('T', np.diag([0.3, -0.7]), 0), ('triv', np.diag([0.0, 0.6]), 0)])
s0 = np.zeros(10)
s0[8] = 1.0                                       # the weight-0 scalar: a natural section with M s = 0
r_gen = analyse(mod, samples=3000)
r_ker = analyse(mod, section=s0, samples=3000)
report('X2', not (r_gen['nondeg'] & S_SIGS) and bool(r_ker['nondeg'] & S_SIGS),
       f'T(x)R^2 + L_0 + L_0.6: generic section -> {sorted(r_gen["nondeg"])}; section in ker M -> dim L '
       f'{len(r_ker["L"])}, {sorted(r_ker["nondeg"] & S_SIGS)} appears (C3 never has a zero weight for n = 2)')

# ---- 5. the C3 list, re-derived: verdicts and the "72" with an exact signature-set formula
print('\n-- C3 list rebuilt: exact signature sets (formula) against sampling of the referee-built L')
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


def sig_formula(shape, eps0):
    """achievable nondegenerate signatures, generic section (M invertible on D in every C3 module)."""
    vec_types = {}
    l2 = 0
    dD = 0
    for i, (v, n) in enumerate(shape):
        e = eps0 if i == 0 else 0
        if v == 'L2':
            l2 += n
        elif v in ('T', 'Ts'):
            vec_types[e] = vec_types.get(e, 0) + n   # T and T* are one O(1,3)-type; T(x)sgn another
        else:
            dD += n
    sets = [{(3 * l2, 3 * l2)}] if l2 else [{(0, 0)}]
    for n in vec_types.values():
        sets.append({(3 * a + (n - a), a + 3 * (n - a)) for a in range(n + 1)})
    if dD:
        sets.append({(a, dD - a) for a in range(1, dD)})   # one isotropic vector Ms != 0
    tot = {(0, 0)}
    for S in sets:
        tot = {(p + x, q + y) for p, q in tot for x, y in S}
    return tot


count_formula = count_sampled = n_mod = 0
mismatch = []
for shape in SHAPES:
    menus = [list(wvariants(n).items()) for _, n in shape]
    for choice in itertools.product(*menus):
        for eps0 in (0, 1):
            blocks = [(v, M, eps0 if i == 0 else 0) for i, ((v, _), (_, M)) in enumerate(zip(shape, choice))]
            r = analyse(FirstOrder(blocks), samples=400)
            sf = sig_formula(shape, eps0)
            has_f = bool({(p, q, 0) for p, q in sf} & S_SIGS)
            has_s = bool(r['nondeg'] & S_SIGS)
            count_formula += has_f
            count_sampled += has_s
            n_mod += 1
            if r['verdict'] != 'FREE' or not ({g[:2] for g in r['nondeg']} <= sf) or has_f != has_s:
                mismatch.append((shape, [c[0] for c in choice], eps0, r['verdict'], sorted(r['nondeg']), sorted(sf)))
report('C3r', n_mod == 168 and not mismatch and count_formula == 72,
       f'{n_mod} modules, all FREE; (6,4)/(4,6)/definite members: formula {count_formula}, sampling {count_sampled}; '
       f'mismatches {len(mismatch)}')
for m in mismatch[:5]:
    print('   mismatch:', m)
print(f"\nSUMMARY: {len(FAILS)} FAIL" + (f" {sorted(set(FAILS))}" if FAILS else ''))
