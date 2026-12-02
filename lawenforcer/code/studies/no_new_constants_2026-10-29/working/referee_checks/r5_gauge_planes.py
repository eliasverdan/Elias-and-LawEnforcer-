"""r5_gauge_planes.py -- referee check: how big are the gauge planes on the rivals, and what does (N3b) do? 29 Oct 2026.

Claim checked [A]: X -> rho(X) s (s an O(1,3)-fixed vector) is O(1,3)-equivariant and kills o(1,3), so it factors
through gl(4)/o(1,3) = (1,1) + (0,0), and P_k is the image of N_k. If E|O(1,3) has no (1,1) component -- every rank-10
natural vector bundle except Sym^2 -- then P_k lies in the image of the trace part: dim P_k <= 1.
Then, reading (N3b) as "B is positive definite on P_k^perp / P_k":
  dim P_k = 1 (isotropic line): the quotient has signature (p-1, q-1), so q = 1: (9,1), which (N2) excludes;
  dim P_k = 0: B must be definite: possible only on Lorentz-trivial E (forms on T, L2 are indefinite).
Run from this folder: python r5_gauge_planes.py > r5_gauge_planes_output.txt
"""
import itertools
import numpy as np
from rc_modules import (FirstOrder, P_REF, T_REF, lorentz_elements, inv_forms, fixed_vectors, null_covectors, n3a,
                        inertia, nullspace, span_rank)

LOR = lorentz_elements(4)
KS = null_covectors(6)
S_SIGS = {(6, 4), (4, 6), (10, 0), (0, 10)}
FAILS = []


def report(tag, ok, msg):
    print(('PASS ' if ok else 'FAIL ') + tag + '  ' + msg)
    if not ok:
        FAILS.append(tag)


def build(mod, seed=3, section=None):
    lor = [mod.rho(G) for G in LOR]
    forms = inv_forms(lor + [mod.rho(P_REF), mod.rho(T_REF)], mod.dim)
    secs = fixed_vectors(lor, mod.dim)
    s = section if section is not None else (np.array(secs).T @ np.random.default_rng(seed).normal(size=len(secs))
                                            if secs else None)
    L = n3a(forms, mod.lie, s, KS) if s is not None else forms
    return s, L


def planes(mod, s):
    return [np.array([mod.lie(np.outer(np.eye(4)[i], k)) @ s for i in range(4)]).T for k in KS]


def n3b_ok(B, Pk):
    """B positive definite on Pk^perp / Pk (Pk given by spanning columns)."""
    U, sv, _ = np.linalg.svd(Pk) if Pk.size else (np.zeros((B.shape[0], 0)), np.array([]), None)
    r = int(np.sum(sv > 1e-9 * max(sv[0], 1))) if sv.size else 0
    P = U[:, :r]
    perp = nullspace(P.T @ B) if r else np.eye(B.shape[0])
    # quotient: complement of P inside perp
    Q = nullspace(P.T) if r else np.eye(B.shape[0])
    comp = perp - P @ np.linalg.lstsq(P, perp, rcond=None)[0] if r else perp
    Ub, sb, _ = np.linalg.svd(comp)
    m = int(np.sum(sb > 1e-9 * max(sb[0], 1)))
    C = Ub[:, :m]
    ev = np.linalg.eigvalsh(C.T @ B @ C)
    return bool(np.all(ev > 1e-9 * np.max(np.abs(ev)))), m


# ---- Sym^2: dim P_k = 4 and (N3b) holds on a 2-dimensional quotient, for one sign of the form
for kind, sv in (('S2s', 0.0), ('S2s', 0.3), ('S2', -0.2), ('S2s', -0.25)):
    mod = FirstOrder([(kind, [[-2 * sv]], 0)])
    s, L = build(mod)
    dP = max(span_rank(list(P.T)) for P in planes(mod, s))
    msg = f'{kind} s={sv}: dim P_k = {dP}'
    if inertia(L[0])[2] == 0:
        oks = [(sgn, [n3b_ok(sgn * L[0], P) for P in planes(mod, s)]) for sgn in (1, -1)]
        good = [sg for sg, lst in oks if all(o for o, _ in lst)]
        msg += f'; quotient dim {oks[0][1][0][1]}; (N3b) holds for sign {good}'
        report('S', dP == 4 and len(good) == 1, msg)
    else:
        report('S', dP == 4, msg + ' (unimodular: no nondegenerate member; P_k still 4-dimensional)')

# ---- every reducible rank-10 first-order shape: dim P_k <= 1, and (N2) + (N3b) never both hold
W = {1: [np.array([[0.3]]), np.array([[0.0]])], 2: [np.diag([0.3, -0.7]), np.array([[0.3, 1.0], [0.0, 0.3]])],
     4: [np.diag([0.3, -0.7, 1.1, 0.5])], 6: [np.diag([0.3, -0.7, 1.1, 0.5, -1.2, 0.9])],
     10: [np.diag(np.linspace(-1.3, 1.1, 10) + 0.05), np.zeros((10, 10))]}
SHAPES = [[('L2', 1), ('T', 1)], [('L2', 1), ('Ts', 1)], [('L2', 1), ('triv', 4)], [('T', 2), ('triv', 2)],
          [('T', 1), ('Ts', 1), ('triv', 2)], [('Ts', 2), ('triv', 2)], [('T', 1), ('triv', 6)],
          [('Ts', 1), ('triv', 6)], [('triv', 10)]]
rng = np.random.default_rng(12)
maxP, both, n = 0, [], 0
for shape in SHAPES:
    for choice in itertools.product(*[W[k] for _, k in shape]):
        mod = FirstOrder([(v, M, 0) for (v, _), M in zip(shape, choice)])
        s, L = build(mod)
        Ps = planes(mod, s) if s is not None else [np.zeros((mod.dim, 0))]
        dP = max(span_rank(list(P.T)) if P.size else 0 for P in Ps)
        maxP = max(maxP, dP)
        n += 1
        # look for a member with an (N2) signature that passes (N3b) (positivity on the quotient), either sign
        for _ in range(400):
            B = sum(c * F for c, F in zip(rng.normal(size=len(L)) * rng.choice([0.05, 1, 20], size=len(L)), L))
            sig = inertia(B)
            if sig[2] or sig[:2] not in S_SIGS:
                continue
            for sgn in (1, -1):
                if all(n3b_ok(sgn * B, P)[0] for P in Ps):
                    both.append((shape, sig, sgn))
                    break
            if both and both[-1][0] == shape:
                break
        print(f"  {'+'.join(f'{v}x{k}' for v, k in shape):18s} weights {[np.round(np.diag(M), 2).tolist() for M in choice]}"
              f"  dim P_k {dP}")
trivial = [b for b in both if b[0] == [('triv', 10)]]
report('R1', maxP <= 1, f'{n} reducible modules: max dim P_k = {maxP} (Sym^2: 4)')
report('R2', all(b[0] == [('triv', 10)] for b in both),
       f'(N2)-signature members passing (N3b) found only in Lorentz-trivial modules: {sorted(set((str(b[0]), b[1][:2]) for b in both))}')
mod = FirstOrder([('triv', np.zeros((10, 10)), 0)])
s, L = build(mod)
I10 = np.eye(10)
inL = np.linalg.norm(np.array([F.ravel() for F in L]).T @ np.linalg.lstsq(np.array([F.ravel() for F in L]).T,
                                                                         I10.ravel(), rcond=None)[0] - I10.ravel())
report('R3', inL < 1e-9 and all(n3b_ok(I10, P)[0] for P in planes(mod, s)),
       'trivial bundle R^10: the Euclidean form is admissible and passes (N3b) (P_k = 0); with SO(10) it passes '
       '(N2): only (R) as stated, or irreducibility, excludes it')
print(f"\nSUMMARY: {len(FAILS)} FAIL" + (f" {sorted(set(FAILS))}" if FAILS else ''))
