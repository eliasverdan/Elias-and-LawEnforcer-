"""h22_post_referee_meh_gps.py -- post hoc checks after the referee report (14 Oct 2026). No kill condition attached.

  S  P1 critical tree ratio: with one one-loop coefficient per spin (gauge, X), the largest V2/V1 at which tree
     (rank-based) plus one loop still lets B-I-I be the strict unique global minimum (bisection on the LP of
     h22_post_referee_lp_variants.py).
  G  MEH on the faithful group G_PS = (SU(4) x SU(2)_L x SU(2)_R)/<(-1,-1,-1)> (referee F5): a Haar element of G_PS
     has two lifts g, -g in G; its distance to a class is the minimum over both lifts. Metric: the trace metric of the
     defining representations (equal couplings: Euclidean on all eigen-angles, unit weight per angle). Classes of
     order 3 in G_PS correspond one to one to those of G (odd order).
  F  MEH with the Chern-Simons filter (referee F8): relaxation to the nearest class among those with integral CS in
     every factor ({A, B, B^-1} x {I} x {I}), on G and on G_PS; and nearest-then-filter (the conditional).
Output: h22_post_referee_meh_gps_output.txt beside this file.
"""
import os
import sys
import io
import itertools

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import h22_post_referee_lp_variants as LPV      # noqa: E402  (imports h22_twist_identity, numpy, scipy)
import numpy as np                              # noqa: E402

OUT = io.StringIO()


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')


# ---------------------------------------------------------------------------------------------------------------- S
def block_S():
    say('=' * 100)
    say('S. P1 (one gauge coefficient, one X coefficient): the largest V2/V1 admitting a B-I-I window')
    say('=' * 100)
    M = LPV.MAPS['P1 gauge common, X common']
    lo, hi = 1.0 + 1e-9, 2.0
    if LPV.solve(M, hi) is not None:
        say('  feasible even at V2 = 2 V1')
        return
    if LPV.solve(M, lo + 1e-6) is None:
        say('  infeasible already just above V2 = V1')
        return
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if LPV.solve(M, mid) is not None:
            lo = mid
        else:
            hi = mid
    say('  critical ratio V2/V1 = %.6f (feasible below, infeasible above)' % lo)
    x = LPV.solve(M, 0.5 * (1.0 + lo))
    say('  witness at V2/V1 = %.4f: (Delta_gauge, Delta_X) = %s, V1 = %.3f, V2 = %.3f'
        % (0.5 * (1.0 + lo), np.round(x[:2], 4), x[2], x[3]))
    say('')


# ---------------------------------------------------------------------------------------------------------------- G, F
W3 = np.exp(2j * np.pi / 3)
REP4 = {'A': [0, 0, 0, 0], 'B': [1, 1, 1, -3], 'Binv': [-1, -1, -1, 3], 'C': [0, 0, 1, -1], 'D': [1, 1, -1, -1]}
REP2 = {'I': [0, 0], 'w': [1, -1]}
CL4 = list(REP4.keys())
CL2 = list(REP2.keys())
PERM4 = np.array(list(itertools.permutations(range(4))))
PERM2 = np.array(list(itertools.permutations(range(2))))


def haar_su(n, size, rng):
    """Haar SU(n) eigen-angles (radians) via QR of Ginibre matrices with phase fix and a random det root."""
    Z = (rng.normal(size=(size, n, n)) + 1j * rng.normal(size=(size, n, n))) / np.sqrt(2)
    Q, R = np.linalg.qr(Z)
    d = np.diagonal(R, axis1=1, axis2=2)
    Q = Q * (d / np.abs(d))[:, None, :]
    det = np.linalg.det(Q)
    root = np.exp(1j * np.angle(det) / n) * np.exp(2j * np.pi * rng.integers(0, n, size) / n)
    Q = Q / root[:, None, None]
    ev = np.linalg.eigvals(Q)
    return np.angle(ev)


def dist2_classes(angles, reps, perms):
    """Squared trace-metric distance (chordal-free, flat torus) from eigen-angles to each class: min over Weyl images
    and lattice translates. Works with eigen-angles mod 2 pi per entry (the SU(n) constraint is respected because both
    the sample and the representative lie in SU(n); per-entry wrapping to (-pi, pi] is the nearest translate when the
    entries are independent, and the A_{n-1} constraint is restored by checking the sum)."""
    n = angles.shape[1]
    out = np.full((angles.shape[0], len(reps)), np.inf)
    for ci, (c, r) in enumerate(reps.items()):
        rr = 2 * np.pi * np.array(r, float) / 3.0
        for p in perms:
            x = (angles - rr[p][None, :]) / (2 * np.pi)
            # x sums to an integer k (both points lie in SU(n)); the torus distance is the distance from x to the
            # nearest m in Z^n with sum m = k (Conway-Sloane for the coset of A_{n-1})
            s = np.rint(x.sum(axis=1))
            f = np.rint(x)
            d = (f.sum(axis=1) - s).astype(int)
            err = f - x
            od = np.argsort(-err, axis=1)
            oa = np.argsort(err, axis=1)
            for k in range(1, n):
                pos = d == k
                if pos.any():
                    rows = np.where(pos)[0][:, None]
                    f[rows, od[pos, :k]] -= 1
                neg = d == -k
                if neg.any():
                    rows = np.where(neg)[0][:, None]
                    f[rows, oa[neg, :k]] += 1
            d2 = ((x - f) ** 2).sum(axis=1)
            out[:, ci] = np.minimum(out[:, ci], d2)
    return out


def classify(a4, aL, aR, allowed4=CL4, allowed2=CL2, faithful=False):
    """Return (class4, classL, classR) index arrays of the nearest allowed class in G (faithful=False) or G_PS."""
    reps4 = {k: REP4[k] for k in allowed4}
    reps2 = {k: REP2[k] for k in allowed2}
    lifts = [(a4, aL, aR)]
    if faithful:
        lifts.append((a4 + np.pi, aL + np.pi, aR + np.pi))      # the other lift: (-1,-1,-1) g
    best = None
    for (b4, bL, bR) in lifts:
        d4 = dist2_classes(b4, reps4, PERM4)
        dL = dist2_classes(bL, reps2, PERM2)
        dR = dist2_classes(bR, reps2, PERM2)
        i4, iL, iR = d4.argmin(1), dL.argmin(1), dR.argmin(1)
        tot = d4.min(1) + dL.min(1) + dR.min(1)
        if best is None:
            best = [tot, i4, iL, iR]
        else:
            better = tot < best[0]
            for j, v in enumerate([tot, i4, iL, iR]):
                best[j] = np.where(better, v, best[j])
    names4 = list(reps4.keys())
    names2 = list(reps2.keys())
    c4 = np.array(names4, dtype=object)[best[1]]
    cL = np.array(names2, dtype=object)[best[2]]
    cR = np.array(names2, dtype=object)[best[3]]
    c4 = np.where(c4 == 'Binv', 'B', c4)
    return c4, cL, cR


def tally(c4, cL, cR):
    keys = ['%s-%s-%s' % t for t in zip(c4, cL, cR)]
    u, n = np.unique(keys, return_counts=True)
    return dict(zip(u, n / len(keys)))


def block_GF(rng, N=400_000):
    say('=' * 100)
    say('G, F. MEH on G and on the faithful G_PS (trace metric, equal couplings); with and without the CS filter')
    say('=' * 100)
    a4 = haar_su(4, N, rng)
    aL = haar_su(2, N, rng)
    aR = haar_su(2, N, rng)
    for faithful in (False, True):
        grp = 'G_PS' if faithful else 'G'
        P = tally(*classify(a4, aL, aR, faithful=faithful))
        ranked = sorted(P.items(), key=lambda kv: -kv[1])
        bii = P.get('B-I-I', 0.0)
        aii = P.get('A-I-I', 0.0)
        rank = [k for k, _ in ranked].index('B-I-I') + 1 if 'B-I-I' in P else None
        say('  %-5s top %s ; P(B-I-I) = %.5f (rank %s of %d) ; P(A-I-I) = %.6f ; P(B-I-I | {A-I-I, B-I-I}) = %.4f'
            % (grp, ', '.join('%s %.3f' % kv for kv in ranked[:3]), bii, rank, len(P), aii,
               bii / (bii + aii) if bii + aii > 0 else float('nan')))
        # relaxation to the nearest CS-integral class (SU(4) in {A, B, B^-1}, SU(2) in {I})
        Pf = tally(*classify(a4, aL, aR, allowed4=['A', 'B', 'Binv'], allowed2=['I'], faithful=faithful))
        say('  %-5s nearest CS-integral class: %s' % (grp, ', '.join('%s %.4f' % kv for kv in sorted(Pf.items()))))
    se = np.sqrt(0.5 * 0.5 / N)
    say('  (Monte Carlo N = %d per group; standard error at most %.4f)' % (N, se))
    say('')


def main():
    rng = np.random.default_rng(20261016)
    say('h22_post_referee_meh_gps.py (post hoc; referee F3, F5, F8)')
    say('')
    block_S()
    block_GF(rng)
    with open(os.path.join(HERE, 'h22_post_referee_meh_gps_output.txt'), 'w', newline='\n', encoding='utf-8') as fh:
        fh.write(OUT.getvalue())


if __name__ == '__main__':
    main()
