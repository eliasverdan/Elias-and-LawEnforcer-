"""h22_haar_quench.py -- test T2 of KILL_TESTS.txt (door H22-dagger scoping, 14 Oct 2026).

Toy model MEH (maximum-entropy holonomy): the holonomy around the generator of pi_1(K) = Z3 starts Haar-distributed
on G = SU(4) x SU(2)_L x SU(2)_R and relaxes, with no energy discrimination between sectors, to the nearest class of
order dividing 3. P(sector) = Haar measure of its basin; it factorises over the three simple factors.

Metrics (stated in KILL_TESTS.txt before this script existed):
  primary  the bi-invariant (Killing) metric: the conjugacy-class space G/Ad G is isometric to T/W with the flat
           metric of the maximal torus, so the distance from g to a class is the torus distance minimised over Weyl
           images and lattice translates (SU(4): coroot lattice A3 = {n in Z^4, sum n = 0}, nearest point by the
           Conway-Sloane algorithm);
  variant  the chordal (Frobenius) metric on the defining representation; by Hoffman-Wielandt the distance between
           unitary orbits of normal matrices is attained at diagonal representatives with an optimal eigenvalue
           matching (minimum over permutations).

Two estimators for SU(4): rejection Monte Carlo of the Weyl density |Delta|^2 (max 4^4 = 256 on the circle) and a
randomly shifted grid quadrature on the 3-torus weighted by |Delta|^2/(|W| N^3), |W| = 24, averaged over several
independent shifts (Cranley-Patterson). SU(2): analytic and Monte Carlo.

Run history (outputs h22_haar_quench_runN_output.txt beside this file, never overwritten):
  run 1  superseded. Self-test 1 reported FAIL because its brute-force box {-3..3}^4 was too small (on 16 of 3000
         points the fast routine had found a closer lattice point outside the box; checked against a local brute
         force, max deviation 0). The unshifted midpoint grid put about 2.4 % of its points exactly on basin
         boundaries (ties, broken towards the lower class index), which biased the grid column by up to 0.7 %; the
         Monte Carlo column, the SU(2) factor and every label were unaffected.
  run 2  self-test 1 uses a local box around round(x); the grid is randomly shifted (no exact ties).

Codex 3.12 runtime; numpy from SR/scripts/_deps.  Usage: python h22_haar_quench.py --run N
"""
import os
import sys
import io
import itertools

HERE = os.path.dirname(os.path.abspath(__file__))
DEPS = os.path.normpath(os.path.join(HERE, '..', '..', '..', 'scripts', '_deps'))
sys.path.insert(0, DEPS)
import numpy as np  # noqa: E402

OUT = io.StringIO()
SEED = 20261014
RUN = int(sys.argv[sys.argv.index('--run') + 1]) if '--run' in sys.argv else 2


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')


W3 = np.exp(2j * np.pi / 3)
# class representatives: angles / (2 pi), summing to zero (hyperplane of the SU(4) Cartan)
REP4 = {
    'A': np.array([0, 0, 0, 0], float),
    'B': np.array([1, 1, 1, -3], float) / 3.0,
    'Binv': np.array([-1, -1, -1, 3], float) / 3.0,
    'C': np.array([0, 0, 1, -1], float) / 3.0,
    'D': np.array([1, 1, -1, -1], float) / 3.0,
}
EIG4 = {k: np.exp(2j * np.pi * v) for k, v in REP4.items()}
CLASSES4 = list(REP4.keys())
PERMS = np.array(list(itertools.permutations(range(4))))           # 24


def nearest_A3(x):
    """Conway-Sloane closest point of {n in Z^4, sum n = 0} to rows of x (each row sums to 0). Vectorised."""
    f = np.rint(x)
    d = f.sum(axis=1).astype(int)
    err = f - x
    out = f.copy()
    order_desc = np.argsort(-err, axis=1)       # largest f - x first
    order_asc = np.argsort(err, axis=1)         # smallest f - x first
    for k in range(1, 4):
        pos = d == k
        if pos.any():
            idx = order_desc[pos, :k]
            rows = np.where(pos)[0][:, None]
            out[rows, idx] -= 1
        neg = d == -k
        if neg.any():
            idx = order_asc[neg, :k]
            rows = np.where(neg)[0][:, None]
            out[rows, idx] += 1
    return out


def classify_killing(theta):
    """theta: (n,4) angles/(2 pi), rows summing to 0. Returns class index (into CLASSES4) and squared distances."""
    n = theta.shape[0]
    best = np.full((n, len(CLASSES4)), np.inf)
    for ci, c in enumerate(CLASSES4):
        reps = REP4[c][PERMS]                                     # (24,4)
        for r in reps:
            x = theta - r[None, :]
            m = nearest_A3(x)
            d2 = ((x - m) ** 2).sum(axis=1)
            best[:, ci] = np.minimum(best[:, ci], d2)
    return best.argmin(axis=1), best


def classify_chordal(z):
    """z: (n,4) eigenvalues. Hoffman-Wielandt: min over permutations of sum |z_i - c_sigma(i)|^2."""
    n = z.shape[0]
    best = np.full((n, len(CLASSES4)), np.inf)
    for ci, c in enumerate(CLASSES4):
        for p in PERMS:
            d2 = (np.abs(z - EIG4[c][p][None, :]) ** 2).sum(axis=1)
            best[:, ci] = np.minimum(best[:, ci], d2)
    return best.argmin(axis=1), best


def vdm2(z):
    v = np.ones(z.shape[0])
    for i in range(4):
        for j in range(i + 1, 4):
            v *= np.abs(z[:, i] - z[:, j]) ** 2
    return v


def su4_mc(n_accept, rng, chunk=2_000_000):
    counts_k = np.zeros(len(CLASSES4))
    counts_c = np.zeros(len(CLASSES4))
    agree = 0
    tot = 0
    draws = 0
    vmax = 0.0
    while tot < n_accept:
        t3 = rng.random((chunk, 3))
        th = np.concatenate([t3, -t3.sum(axis=1, keepdims=True)], axis=1)     # angles/(2 pi), sum 0
        z = np.exp(2j * np.pi * th)
        v = vdm2(z)
        vmax = max(vmax, v.max())
        acc = rng.random(chunk) * 256.0 < v
        draws += chunk
        th, z = th[acc], z[acc]
        kk, _ = classify_killing(th)
        kc, _ = classify_chordal(z)
        counts_k += np.bincount(kk, minlength=len(CLASSES4))
        counts_c += np.bincount(kc, minlength=len(CLASSES4))
        agree += int((kk == kc).sum())
        tot += th.shape[0]
    return counts_k / tot, counts_c / tot, tot, draws, vmax, agree / tot


def su4_grid(N, shift):
    """Randomly shifted grid on the 3-torus (Cranley-Patterson): points (k + shift)/N mod 1, weight
    |Delta|^2/(24 N^3). Unbiased for any fixed integrand; no exact ties with probability one.
    Returns P (Killing), P (chordal), norm."""
    g1 = ((np.arange(N) + shift[0]) / N) % 1.0
    g2 = ((np.arange(N) + shift[1]) / N) % 1.0
    g3 = ((np.arange(N) + shift[2]) / N) % 1.0
    pk = np.zeros(len(CLASSES4))
    pc = np.zeros(len(CLASSES4))
    norm = 0.0
    for a in g1:                                        # slice in the first angle to bound memory
        t2, t3 = np.meshgrid(g2, g3, indexing='ij')
        t1 = np.full(t2.size, a)
        th3 = np.stack([t1, t2.ravel(), t3.ravel()], axis=1)
        th = np.concatenate([th3, -th3.sum(axis=1, keepdims=True)], axis=1)
        z = np.exp(2j * np.pi * th)
        w = vdm2(z) / (24.0 * N ** 3)
        norm += w.sum()
        kk, _ = classify_killing(th)
        kc, _ = classify_chordal(z)
        pk += np.bincount(kk, weights=w, minlength=len(CLASSES4))
        pc += np.bincount(kc, weights=w, minlength=len(CLASSES4))
    return pk, pc, norm


def self_tests(rng):
    """(1) the A3 closest point against brute force; (2) every class representative (and Weyl/lattice images)
    classifies to itself at distance 0 in both metrics; (3) small perturbations of a representative stay in it."""
    x = rng.normal(size=(3000, 4)) * 1.3
    x -= x.mean(axis=1, keepdims=True)
    m = nearest_A3(x)
    d_fast = ((x - m) ** 2).sum(axis=1)
    # brute force over a local box round(x) + {-2..2}^4 restricted to sum zero (run 1 used a fixed box, too small)
    offs = np.array(list(itertools.product(range(-2, 3), repeat=4)), float)
    base = np.rint(x)
    d_brute = np.full(len(x), np.inf)
    for o in offs:
        cand = base + o
        d = ((x - cand) ** 2).sum(axis=1)
        d[np.abs(cand.sum(axis=1)) > 1e-9] = np.inf
        d_brute = np.minimum(d_brute, d)
    ok1 = bool(np.allclose(d_fast, d_brute, atol=1e-12)) and bool((m.sum(axis=1) == 0).all())
    reps = []
    lab = []
    for ci, c in enumerate(CLASSES4):
        for p in PERMS[[0, 7, 13, 23]]:
            for shift in [np.zeros(4), np.array([1, -1, 0, 0.]), np.array([0, 2, -1, -1.])]:
                reps.append(REP4[c][p] + shift)
                lab.append(ci)
    reps = np.array(reps)
    lab = np.array(lab)
    kk, dk = classify_killing(reps)
    kc, dc = classify_chordal(np.exp(2j * np.pi * reps))
    ok2 = bool((kk == lab).all() and (kc == lab).all() and np.allclose(dk.min(axis=1), 0, atol=1e-20)
               and np.allclose(dc.min(axis=1), 0, atol=1e-20))
    pert = reps + rng.normal(size=reps.shape) * 0.01
    pert -= pert.mean(axis=1, keepdims=True) - reps.mean(axis=1, keepdims=True)
    kp, _ = classify_killing(pert)
    ok3 = bool((kp == lab).all())
    return ok1, ok2, ok3


def main():
    rng = np.random.default_rng(SEED)
    say('h22_haar_quench.py  (door H22-dagger, test T2 of KILL_TESTS.txt: maximum-entropy holonomy, MEH)  run %d'
        % RUN)
    say('python', sys.version.split()[0], '| numpy', np.__version__, '| seed', SEED)
    say('')
    ok1, ok2, ok3 = self_tests(rng)
    say('self-tests: A3 closest point vs brute force %s ; representatives classify to themselves (both metrics) %s ;'
        ' small perturbations stay %s' % ('PASS' if ok1 else 'FAIL', 'PASS' if ok2 else 'FAIL',
                                          'PASS' if ok3 else 'FAIL'))
    if not (ok1 and ok2 and ok3):
        say('SELF-TEST FAILURE: no T2 conclusion is drawn from this run.')
    say('')

    # ---------------------------------------------------------------- SU(2)
    say('=' * 100)
    say('SU(2): classes I (theta = 0) and w-type (theta = 2 pi/3); Haar density (1/pi) sin^2 theta on [0, 2 pi)')
    say('=' * 100)
    p2_exact = 1.0 / 3.0 - np.sqrt(3.0) / (4.0 * np.pi)
    # Monte Carlo: Haar SU(2) via unit quaternions; trace = 2 cos theta
    q = rng.normal(size=(2_000_000, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    theta = np.arccos(np.clip(q[:, 0], -1, 1))                # in [0, pi]
    # nearest of {0, 2 pi/3}: boundary pi/3 (Killing and chordal agree: chordal distance is monotone in arc length)
    p2_mc = float((theta < np.pi / 3).mean())
    say('  P2(I) analytic 1/3 - sqrt(3)/(4 pi) = %.6f ; Monte Carlo (2e6) = %.6f' % (p2_exact, p2_mc))
    say('  P2(w) = %.6f' % (1 - p2_exact))
    say('')

    # ---------------------------------------------------------------- SU(4)
    say('=' * 100)
    say('SU(4): basins of A, B, B^-1, C, D (Weyl density |Delta|^2)')
    say('=' * 100)
    pk_mc, pc_mc, nacc, ndraw, vmax, agree = su4_mc(1_500_000, rng)
    say('  rejection MC: accepted %d of %d draws (acceptance %.4f, expected 24/256 = %.4f); max |Delta|^2 seen %.3f'
        ' (bound 256)' % (nacc, ndraw, nacc / ndraw, 24 / 256, vmax))
    say('  Killing/chordal assignments agree on %.4f of samples' % agree)
    N = 100
    NSHIFT = 4
    shifts = rng.random((NSHIFT, 3))
    pks, pcs, norms = [], [], []
    for sh in shifts:
        a_, b_, n_ = su4_grid(N, sh)
        pks.append(a_ / n_)
        pcs.append(b_ / n_)
        norms.append(n_)
    pks, pcs = np.array(pks), np.array(pcs)
    pk_gr, pc_gr = pks.mean(axis=0), pcs.mean(axis=0)
    sk_gr = pks.std(axis=0, ddof=1) / np.sqrt(NSHIFT)
    say('  shifted grids: N = %d per angle, %d random shifts; normalisations %s (exact 1)'
        % (N, NSHIFT, ' '.join('%.6f' % v for v in norms)))
    say('')
    say('  %-6s %12s %12s %12s %12s %12s' % ('class', 'Killing MC', 'Killing grid', '(grid s.e.)', 'chordal MC',
                                             'chordal grid'))
    for i, c in enumerate(CLASSES4):
        say('  %-6s %12.5f %12.5f %12.5f %12.5f %12.5f' % (c, pk_mc[i], pk_gr[i], sk_gr[i], pc_mc[i], pc_gr[i]))
    se = np.sqrt(pk_mc * (1 - pk_mc) / nacc)
    say('  MC standard errors (Killing): ' + ' '.join('%s %.5f' % (c, s) for c, s in zip(CLASSES4, se)))
    say('  B and B^-1 must agree (theta -> -theta): MC %.5f vs %.5f ; grid %.5f vs %.5f'
        % (pk_mc[1], pk_mc[2], pk_gr[1], pk_gr[2]))
    say('')

    # ---------------------------------------------------------------- sectors
    p2 = {'I': p2_exact, 'w': 1 - p2_exact}
    for label, p4raw in [('Killing (primary), grid', pk_gr), ('Killing (primary), MC', pk_mc),
                         ('chordal (variant), grid', pc_gr), ('chordal (variant), MC', pc_mc)]:
        p4 = dict(zip(CLASSES4, p4raw))
        p4m = {'A': p4['A'], 'B': p4['B'] + p4['Binv'], 'C': p4['C'], 'D': p4['D']}       # merge B with B^-1
        sect = {(a, b, c): p4m[a] * p2[b] * p2[c] for a in p4m for b in p2 for c in p2}
        ranked = sorted(sect.items(), key=lambda kv: -kv[1])
        say('-' * 100)
        say('  metric %s: the 16 sectors ranked by basin probability' % label)
        for k, v in ranked:
            say('    %-8s %.5f%s' % ('-'.join(k), v, '   <- W_B sector (B-I-I)' if k == ('B', 'I', 'I') else ''))
        top = ranked[0][0]
        pb = sect[('B', 'I', 'I')]
        survives = all(pb > v for k, v in sect.items() if k != ('B', 'I', 'I'))
        say('    most probable: %s ; P(B-I-I) = %.5f (rank %d of 16) ; P(B-w-w)/P(B-I-I) = %.3f'
            % ('-'.join(top), pb, [k for k, _ in ranked].index(('B', 'I', 'I')) + 1,
               sect[('B', 'w', 'w')] / pb))
        cond = pb / (pb + sect[('A', 'I', 'I')])
        say('    recorded (circular conditioning): P(B-I-I | {A-I-I, B-I-I}) = %.4f' % cond)
        say('    MEH selects W_B in this metric: %s' % ('YES (survives)' if survives else 'NO (kill fires)'))
    say('')
    say('T2 VERDICT LINE: see the four blocks above; MEH survives only if B-I-I is the unique most probable sector in'
        ' both metrics.')

    path = os.path.join(HERE, 'h22_haar_quench_run%d_output.txt' % RUN)
    if os.path.exists(path):
        raise SystemExit('refusing to overwrite ' + path)
    with open(path, 'w', newline='\n', encoding='utf-8') as fh:
        fh.write(OUT.getvalue())


if __name__ == '__main__':
    main()
