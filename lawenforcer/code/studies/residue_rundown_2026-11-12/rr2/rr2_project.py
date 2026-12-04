# rr2_project.py - item RR2, step S2: orbifold projections on the record's Killing-sector model (64 = 32 (x) C^2),
# controls C-b, C-d, C-e. numpy only. Run:  python rr2_project.py > rr2_project_runN_output.txt
import sys, itertools
import numpy as np
from rr2_common import *

rng = np.random.default_rng(20261112)
FAIL = []
a, b = A_RAD, B_RAD
M0 = dirac_model(a, b, 0.0, 0.0)
PAULI = [('1', I2), ('s1', SX), ('s2', SY), ('s3', SZ)]
TUNED = [(1, 1), (1, -1), (-1, 1), (-1, -1)]


def say(*x):
    print(*x); sys.stdout.flush()


def check(label, cond, detail=''):
    say('  [%s] %s %s' % ('PASS' if cond else 'FAIL', label, detail))
    if not cond:
        FAIL.append(label)
    return cond


def sigma_factor(U):
    """All 2x2 X with (U (x) X) M0 = M0 (U (x) X). Returns (dimension, name of the Pauli element, X)."""
    cols = [(np.kron(U, s) @ M0 - M0 @ np.kron(U, s)).reshape(-1) for (_, s) in PAULI]
    N = null_space(np.array(cols).T)
    if N.shape[1] != 1:
        return N.shape[1], None, None
    v = N[:, 0]; k = int(np.argmax(np.abs(v)))
    pure = np.max(np.abs(np.delete(v, k))) < 1e-9
    return 1, (PAULI[k][0] if pure else 'mixed'), PAULI[k][1]


def closure(mats, maxn=400):
    key = lambda m: tuple(np.round(m, 6).reshape(-1) + 0.0)
    elems = {key(np.eye(10)): np.eye(10)}
    frontier = [np.eye(10)]
    while frontier:
        new = []
        for h in frontier:
            for g in mats:
                p = g @ h; k = key(p)
                if k not in elems:
                    elems[k] = p; new.append(p)
                    if len(elems) > maxn:
                        raise RuntimeError('closure too large')
        frontier = new
    return list(elems.values())


def order_of(R, maxn=200):
    P = np.eye(10)
    for n in range(1, maxn + 1):
        P = P @ R
        if np.max(np.abs(P - np.eye(10))) < 1e-8:
            return n
    raise RuntimeError('order not found')


def fixed_loci(elems):
    """Fixed loci on S^5 x S^3 of the non-trivial elements (the closure contains z, so both signs are covered)."""
    out = set()
    for h in elems:
        if np.max(np.abs(h - np.eye(10))) < 1e-8 or np.max(np.abs(h + np.eye(10))) < 1e-8:
            continue
        p = int(np.sum(np.abs(np.linalg.eigvals(h[:6, :6]) - 1) < 1e-7))
        q = int(np.sum(np.abs(np.linalg.eigvals(h[6:, 6:]) - 1) < 1e-7))
        if p >= 1 and q >= 1:
            out.add((p - 1, q - 1))
    return sorted(out)


def sector_dims(V, gint=None):
    out = {}
    if V.shape[1] == 0:
        return out
    Q, _ = np.linalg.qr(V); PV = Q @ Q.conj().T
    for (s5, s3), nm in PS_NAMES.items():
        P = np.kron(P6(s5) @ P4(s3), I2)
        d = float(np.trace(PV @ P).real)
        if d > 1e-6:
            out[nm] = round(d, 6)
    return out


def axis_rot(i, j, k, th):
    """Spin lift of the rotation by th about the axis (1,1,1)/sqrt3 of the 3-space spanned by axes i, j, k."""
    B = (G10[j - 1] @ G10[k - 1] + G10[k - 1] @ G10[i - 1] + G10[i - 1] @ G10[j - 1]) / np.sqrt(3.0)
    return np.cos(th / 2) * I32 - np.sin(th / 2) * B


def inv_word(p, q):
    return [('ref', i) for i in range(p + 1, 7)] + [('ref', i) for i in range(6 + q + 1, 11)]


t3, t4, t5, t6 = 2 * np.pi / 3, np.pi / 2, 2 * np.pi / 5, np.pi / 3
GROUPS = []
for p in range(0, 7):
    for q in range(0, 5):
        if (p, q) in ((6, 4), (0, 0), (6, 0), (0, 4)):
            continue
        if (6 - p, 4 - q) < (p, q):
            continue
        GROUPS.append(('inv(%d,%d)' % (p, q), [inv_word(p, q)]))
GROUPS += [
    ('Z3a  rot(9,10;2pi/3)', [[('rot', 9, 10, t3)]]),
    ('Z3b  rot(5,6;2pi/3)', [[('rot', 5, 6, t3)]]),
    ('Z3c  rot(3,4)(5,6)(9,10) all 2pi/3', [[('rot', 3, 4, t3), ('rot', 5, 6, t3), ('rot', 9, 10, t3)]]),
    ('Z3d  rot(3,4;+)(5,6;-)(9,10;+) 2pi/3', [[('rot', 3, 4, t3), ('rot', 5, 6, -t3), ('rot', 9, 10, t3)]]),
    ('Z3e  FREE control: rot(1,2)(3,4)(5,6)(9,10) 2pi/3', [[('rot', 1, 2, t3), ('rot', 3, 4, t3), ('rot', 5, 6, t3),
                                                          ('rot', 9, 10, t3)]]),
    ('Z4a  rot(9,10;pi/2)', [[('rot', 9, 10, t4)]]),
    ('Z4b  rot(5,6;pi/2)(9,10;pi/2)', [[('rot', 5, 6, t4), ('rot', 9, 10, t4)]]),
    ('Z4c  rot(3,4;pi/2)(5,6;pi/2)(7,8;pi)(9,10;pi/2)', [[('rot', 3, 4, t4), ('rot', 5, 6, t4), ('rot', 7, 8, np.pi),
                                                         ('rot', 9, 10, t4)]]),
    ('Z5   rot(5,6;2pi/5)(9,10;4pi/5)', [[('rot', 5, 6, t5), ('rot', 9, 10, 2 * t5)]]),
    ('Z6a  rot(5,6;pi/3)(9,10;2pi/3)', [[('rot', 5, 6, t6), ('rot', 9, 10, t3)]]),
    ('Z6b  rot(3,4;pi/3)(5,6;2pi/3)(9,10;pi/3)', [[('rot', 3, 4, t6), ('rot', 5, 6, t3), ('rot', 9, 10, t6)]]),
    ('C4   ref2 rot(3,4;pi/2)(5,6;pi/2) ref8 rot(9,10;pi/2)', [[('ref', 2), ('rot', 3, 4, t4), ('rot', 5, 6, t4),
                                                               ('ref', 8), ('rot', 9, 10, t4)]]),
    ('C12  ref2 rot(3,4;2pi/3)(5,6;pi/2) ref8 rot(9,10;2pi/3)', [[('ref', 2), ('rot', 3, 4, t3), ('rot', 5, 6, t4),
                                                                 ('ref', 8), ('rot', 9, 10, t3)]]),
    ('B4   ref8 rot(9,10;pi/2)', [[('ref', 8), ('rot', 9, 10, t4)]]),
    ('D3   <rot(4,5)(8,9) 2pi/3, rot(5,6)(9,10) pi>', [[('rot', 4, 5, t3), ('rot', 8, 9, t3)],
                                                      [('rot', 5, 6, np.pi), ('rot', 9, 10, np.pi)]]),
    ('V4   <rot(8,9;pi), rot(9,10;pi)> (lift Q8)', [[('rot', 8, 9, np.pi)], [('rot', 9, 10, np.pi)]]),
    ('V4m  <rot(5,6)(9,10) pi, rot(4,5)(8,9) pi>', [[('rot', 5, 6, np.pi), ('rot', 9, 10, np.pi)],
                                                   [('rot', 4, 5, np.pi), ('rot', 8, 9, np.pi)]]),
    ('A4   <rot(8,9;pi), 3-cycle of axes 8,9,10> on S^3', [[('rot', 8, 9, np.pi)], [('U', axis_rot(8, 9, 10, t3), 0)]]),
    ('A4m  the same on axes (4,5,6) and (8,9,10)', [[('rot', 4, 5, np.pi), ('rot', 8, 9, np.pi)],
                                                  [('U', axis_rot(4, 5, 6, t3) @ axis_rot(8, 9, 10, t3), 0)]]),
]


def build(spec):
    if len(spec) == 1 and spec[0][0] == 'U':
        return spec[0][1], spec[0][2]
    return word(spec)


say('=' * 116)
say('RR2 S2: orbifold projections on the Killing-sector model 64 = 32 (x) C^2 (copy of fsk_run.py F4; a = sqrt2, b = 1)')
say('=' * 116)

# ----------------------------------------------------------------------------------------------------------------
# controls C-b, C-d, C-e
# ----------------------------------------------------------------------------------------------------------------
say('\n-- control C-b (record F4) --')
chk = np.max(np.abs(M0 - M0.conj().T)) < 1e-12 and np.max(np.abs(M0 @ GINT + GINT @ M0)) < 1e-12
check('M Hermitian and {M, Gamma_int} = 0 at c = 0', chk)
ALG_PS = np.eye(len(SO_BASIS)); IDX_ALL = list(range(len(SO_BASIS)))
for eps in (-1j, 1j):
    Z = np.kron(eps * OMEGA, I2)
    for (s5, s3) in TUNED:
        c5, c3 = tuned(s5, s3)
        M = dirac_model(a, b, c5, c3)
        K = null_space(M)
        KL = joint_invariants([], [M, GINT - I64]); KR = joint_invariants([], [M, GINT + I64])
        V = joint_invariants([Z], [M])
        VL = joint_invariants([Z], [M, GINT - I64]); VR = joint_invariants([Z], [M, GINT + I64])
        say('  eps = %+dj tuned (%+d,%+d): ker M %d (Gamma_int +,- = %d,%d) %s; twisted quotient keeps %d (L %d, R %d) %s'
            % (int(eps.imag), s5, s3, K.shape[1], KL.shape[1], KR.shape[1], sector_dims(K), V.shape[1], VL.shape[1],
               VR.shape[1], sector_dims(V)))
        if eps == -1j:
            want = 16 if s5 * s3 == 1 else 0
            check('  record: kernel 16 with (8,8); twisted quotient keeps %d' % want,
                  K.shape[1] == 16 and KL.shape[1] == 8 and KR.shape[1] == 8 and V.shape[1] == want)
            if want:
                check('  control C-e: the free twisted Z2 is VECTORLIKE under Pati-Salam in reading KK',
                      same_rep(ALG_PS, IDX_ALL, VL, VR, rng))
gap = np.min(np.abs(np.linalg.eigvalsh(M0)))
check('no zero modes without flux: min |eig M(0,0)| = %.6f = sqrt((5/2a)^2 + (3/2b)^2) = %.6f'
      % (gap, np.sqrt((5 / (2 * a)) ** 2 + (3 / (2 * b)) ** 2)), abs(gap - np.sqrt((5 / (2 * a)) ** 2 + (3 / (2 * b)) ** 2)) < 1e-9)

say('\n-- control C-d (positive control of the detector) --')
Z = np.kron(-1j * OMEGA, I2)
F_L = joint_invariants([Z], [GINT - I64])                      # the hybrid's declared family: eps omega = 1, Gamma_int = +1
F_R = np.zeros((64, 0), complex)
check('declared family has dimension 16', F_L.shape[1] == 16, str(sector_dims(F_L)))
check('detector: declared family (16 at L, nothing at R) is reported NOT vectorlike', not same_rep(ALG_PS, IDX_ALL, F_L, F_R, rng))
A_ = joint_invariants([np.kron(P6(1) @ P4(1), I2)], [GINT - I64])       # (4,2,1), L
B_ = joint_invariants([np.kron(P6(-1) @ P4(-1), I2)], [GINT + I64])     # (4bar,1,2), R
check('detector: (4,2,1) at L against (4bar,1,2) at R (equal dimensions %d, %d) is reported NOT vectorlike'
      % (A_.shape[1], B_.shape[1]), not same_rep(ALG_PS, IDX_ALL, A_, B_, rng))
B2 = joint_invariants([np.kron(P6(1) @ P4(1), I2)], [GINT + I64])       # (4,2,1), R
check('detector: (4,2,1) at L against (4,2,1) at R is reported vectorlike', same_rep(ALG_PS, IDX_ALL, A_, B2, rng))
check('detector: the declared 16 is NOT self-conjugate under Pati-Salam', not self_conjugate(ALG_PS, IDX_ALL, F_L, rng))

# ----------------------------------------------------------------------------------------------------------------
# the classes
# ----------------------------------------------------------------------------------------------------------------
say('\n-- the classes --')
SUMMARY = []
for name, gens in GROUPS:
    say('\n' + '-' * 116)
    say('GROUP %s' % name)
    lifts = []; vecs = []; dets = []; xs = []
    ok_struct = True
    for spec in gens:
        U, par = build(spec)
        R = vec_action(U, par)
        offb = max(np.max(np.abs(R[:6, 6:])), np.max(np.abs(R[6:, :6])))
        orth = np.max(np.abs(R @ R.T - np.eye(10)))
        d6 = int(round(np.linalg.det(R[:6, :6]))); d4 = int(round(np.linalg.det(R[6:, 6:])))
        nd, xn, X = sigma_factor(U)
        if offb > 1e-9 or orth > 1e-9 or nd != 1 or xn == 'mixed':
            ok_struct = False
            say('  STRUCTURE PROBLEM: offblock %.1e orth %.1e sigma-factor dim %s name %s' % (offb, orth, nd, xn))
            continue
        want = {(1, 1): '1', (-1, 1): 's2', (1, -1): 's1', (-1, -1): 's3'}[(d6, d4)]
        L = np.kron(U, X)
        comm_g = np.max(np.abs(L @ GINT - GINT @ L)) < 1e-9
        anti_g = np.max(np.abs(L @ GINT + GINT @ L)) < 1e-9
        say('  generator: det g6 = %+d, det g4 = %+d, order %d; action on C^2 solved: %s (claim M: %s); lift %s Gamma_int'
            % (d6, d4, order_of(R), xn, want, 'commutes with' if comm_g else ('anticommutes with' if anti_g else '??')))
        if xn != want:
            FAIL.append('%s: sigma factor %s, expected %s' % (name, xn, want))
        lifts.append(L); vecs.append(R); dets.append((d6, d4)); xs.append(xn)
    if not ok_struct:
        FAIL.append('%s: structure' % name); continue
    elems = closure(vecs + [-np.eye(10)])
    loci = fixed_loci(elems)
    cl = 'A' if all(d == (1, 1) for d in dets) else ('B' if any(d[0] * d[1] == -1 for d in dets) else 'C')
    cb, idx = centraliser(vecs); c6, _ = centraliser(vecs, block=6); c4, _ = centraliser(vecs, block=4)
    g4s = [R[6:, 6:] for R in vecs]
    has3 = c6.shape[1] in (9, 15)
    say('  |Gamma~| = %d (|Gamma| on N = %d); class %s; fixed loci on S^5 x S^3: %s; dim c(Gamma) = %d + %d; contains su(3)_c: %s'
        % (len(elems), len(elems) // 2, cl, ', '.join('S^%d x S^%d' % l for l in loci) if loci else 'NONE (free)',
           c6.shape[1], c4.shape[1], 'yes' if has3 else 'no'))
    if not loci:
        say('  FREE on N: outside the class (kept as a control of the bookkeeping).')
    # flux allowed
    ok5 = all(np.max(np.abs(L @ dirac_model(a, b, 0.3, 0.0) - dirac_model(a, b, 0.3, 0.0) @ L)) < 1e-9 for L in lifts)
    ok3 = all(np.max(np.abs(L @ dirac_model(a, b, 0.0, -0.7) - dirac_model(a, b, 0.0, -0.7) @ L)) < 1e-9 for L in lifts)
    want5 = all(d[0] == 1 for d in dets); want3 = all(d[1] == 1 for d in dets)
    say('  lift commutes with the flux terms: c5 %s, c3 %s (claim M: c5 %s, c3 %s)' % (ok5, ok3, want5, want3))
    if (ok5, ok3) != (want5, want3):
        FAIL.append('%s: flux invariance differs from claim M' % name)
    row = dict(name=name, cl=cl, loci=loci, free=(not loci), flux=(ok5, ok3), cdim=(c6.shape[1], c4.shape[1]))
    if not (ok5 and ok3):
        # zero modes impossible? scan the allowed fluxes
        gmin = 1e9
        grid = np.linspace(-3.0, 3.0, 241)
        for c5 in (grid if ok5 else [0.0]):
            for c3 in (grid if ok3 else [0.0]):
                gmin = min(gmin, np.min(np.abs(np.linalg.eigvalsh(dirac_model(a, b, c5, c3)))))
        for (s5, s3) in TUNED:
            c5, c3 = tuned(s5, s3)
            gmin = min(gmin, np.min(np.abs(np.linalg.eigvalsh(dirac_model(a, b, c5 if ok5 else 0.0, c3 if ok3 else 0.0)))))
        bound = min([5 / (2 * a)] * (not ok5) + [3 / (2 * b)] * (not ok3)) if (ok5 or ok3) else np.sqrt((5 / (2 * a)) ** 2 + (3 / (2 * b)) ** 2)
        say('  reading KK: over the Gamma-invariant fluxes min |eig M| = %.6f (bound %.6f): NO ZERO MODES' % (gmin, bound))
        row['kk'] = 'no zero modes (gap %.4f)' % gmin
        if gmin < bound - 1e-6:
            FAIL.append('%s: gap below the bound' % name)
    else:
        # all four tuned points are Gamma-invariant; project with every character
        orders = [order_of(R) for R in vecs]
        phase_sets = [[np.exp(2j * np.pi * j / (4 * n)) for j in range(4 * n)] for n in orders]
        outcomes = {}; nonvl = 0; tot = 0
        for eps in (-1j, 1j):
            Z = np.kron(eps * OMEGA, I2)
            for (s5, s3) in TUNED:
                c5, c3 = tuned(s5, s3); M = dirac_model(a, b, c5, c3)
                for ph in itertools.product(*phase_sets):
                    ops = [Z] + [c * L for c, L in zip(ph, lifts)]
                    V = joint_invariants(ops, [M])
                    if V.shape[1] == 0:
                        continue
                    VL = joint_invariants(ops, [M, GINT - I64]); VR = joint_invariants(ops, [M, GINT + I64])
                    tot += 1
                    vl = (VL.shape[1] + VR.shape[1] == V.shape[1]) and same_rep(cb, idx, VL, VR, rng)
                    if not vl:
                        nonvl += 1
                    key = (int(eps.imag), (s5, s3), VL.shape[1], VR.shape[1], vl)
                    outcomes[key] = outcomes.get(key, 0) + 1
        say('  reading KK (12D Weyl): %d (eps, tuned point, character) choices with a non-empty invariant kernel; NOT vectorlike: %d'
            % (tot, nonvl))
        for key in sorted(outcomes):
            say('     eps %+dj tuned %s: dim V_L = %d, dim V_R = %d, V_L = V_R under c(Gamma): %s   [%d characters]'
                % (key[0], key[1], key[2], key[3], key[4], outcomes[key]))
        row['kk'] = 'vectorlike in %d/%d' % (tot - nonvl, tot)
        if nonvl:
            row['kk'] = 'CHIRAL in %d of %d' % (nonvl, tot)
    # reading HY: the declared family
    if cl in ('A', 'C'):
        Z = np.kron(-1j * OMEGA, I2)
        pres = all(np.max(np.abs(L @ Z - Z @ L)) < 1e-9 and np.max(np.abs(L @ GINT - GINT @ L)) < 1e-9 for L in lifts)
        orders = [order_of(R) for R in vecs]
        phase_sets = [[np.exp(2j * np.pi * j / (4 * n)) for j in range(4 * n)] for n in orders]
        hy = {}
        for ph in itertools.product(*phase_sets):
            ops = [Z] + [c * L for c, L in zip(ph, lifts)]
            V = joint_invariants(ops, [GINT - I64])
            if V.shape[1] == 0:
                continue
            sc = self_conjugate(cb, idx, V, rng)
            key = (V.shape[1], sc, tuple(sorted(sector_dims(V).items())))
            hy[key] = hy.get(key, 0) + 1
        say('  reading HY (declared family {eps omega = 1, Gamma_int = +1}; preserved by the lift: %s): surviving parts' % pres)
        mx = 0
        for key in sorted(hy):
            mx = max(mx, key[0])
            say('     dim %2d, self-conjugate under c(Gamma): %-5s, sectors %s   [%d characters]' % (key[0], key[1], dict(key[2]), hy[key]))
        row['hy'] = 'max %d of 16 kept' % mx
    else:
        Z = np.kron(-1j * OMEGA, I2)
        flips = all(np.max(np.abs(L @ Z @ np.linalg.inv(L) @ Z + I64)) < 1e-9 for L, d in zip(lifts, dets) if d[0] * d[1] == -1)
        say('  reading HY: an orientation-reversing lift L has L Z L^-1 = Z^-1 * (-1)? check (L Z L^-1) Z = -1: %s' % flips)
        say('     so the lift exchanges the twist eps with -eps (the 16 with the mirror 16\') and Gamma_int = +1 with -1:')
        say('     the declared family is not preserved; the orbifold needs the mirror family as well.')
        row['hy'] = 'family not preserved (needs the mirror)'
    SUMMARY.append(row)

say('\n' + '=' * 116)
say('SUMMARY TABLE')
say('%-52s %-3s %-26s %-7s %-12s %-30s %s' % ('group', 'cl', 'fixed loci (cover)', 'c(G)', 'flux c5,c3', 'reading KK: bulk zero modes', 'reading HY'))
for r in SUMMARY:
    say('%-52s %-3s %-26s %-7s %-12s %-30s %s' % (r['name'][:52], r['cl'], ('free' if r['free'] else ' '.join('S%dxS%d' % l for l in r['loci']))[:26],
                                             '%d+%d' % r['cdim'], '%s,%s' % tuple('y' if f else 'n' for f in r['flux']),
                                             r.get('kk', '-'), r.get('hy', '-')))
nchiral = sum(1 for r in SUMMARY if 'CHIRAL' in r.get('kk', ''))
say('\nclasses computed: %d (non-free: %d). With bulk zero modes not vectorlike under c(Gamma): %d.'
    % (len(SUMMARY), sum(1 for r in SUMMARY if not r['free']), nchiral))
say('S2 SUMMARY: %s' % ('ALL CHECKS PASS' if not FAIL else 'FAILURES: %s' % FAIL))
say('=' * 116)
