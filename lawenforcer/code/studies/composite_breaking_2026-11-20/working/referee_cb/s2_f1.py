"""s2_f1.py - referee, item 2: F1 when c = +1 fermions are admitted (own enumeration, own SU(4) data).
Sets = multisets of complex irreducibles of the quotient G_PS, no conjugate pair, SU(4)^3 = 0, sum T_L and sum T_R
integers (Witten), one-loop b > 0 for all three factors with fermions only: sum T_4 < 22, sum T_L < 11, sum T_R < 11.
EXPECTATION (before running): if the report is right: c = -1 only -> 10 sets (k x 16, k x 16bar, k = 1..5);
all irreducibles -> 38 sets, 28 not family multiples, smallest dimension 42; exactly 4 of the 28 contain a full 16 or
16bar and none contains two. With X and Phi (b shifted by 1/3, 1/3, 1 -> bounds 21.5, 10.5, 9.5): 28 sets, 8 families
(k = 1..4), 20 others. I also test the claim 'with two or more families no chiral addition' directly, and I add a
check the report does not make: sets containing two families when PSEUDO-REAL or REAL irreps are allowed once (they
are not chiral, so this is only a remark).
"""
from fractions import Fraction as Fr
from ref_lib import *


def irreps(bound, conly=None, maxlab=7, maxm=8):
    out = []
    for a in range(maxlab):
        for b in range(maxlab):
            for c in range(maxlab):
                if su4_dim(a, b, c) > 700:
                    continue
                for m in range(1, maxm):
                    for n in range(1, maxm):
                        r = (a, b, c, m, n)
                        if not ps_allowed(r) or ps_conj(r) == r:
                            continue
                        T = ps_T(r)
                        if any(T[i] >= bound[i] for i in range(3)):
                            continue
                        if conly is not None and ps_c(r) != conly:
                            continue
                        out.append(r)
    return sorted(out, key=lambda r: (ps_dim(r), r))


def scan(reps, bound):
    n = len(reps)
    T = [ps_T(r) for r in reps]
    A = [ps_A(r) for r in reps]
    idx = {r: i for i, r in enumerate(reps)}
    found = []
    mult = [0] * n

    def go(i, t, a):
        if i == n:
            if a == 0 and any(mult) and t[1].denominator == 1 and t[2].denominator == 1:
                found.append(tuple(mult))
            return
        cj = idx.get(ps_conj(reps[i]), -1)
        k = 0
        while True:
            tt = tuple(t[j] + k * T[i][j] for j in range(3))
            if any(tt[j] >= bound[j] for j in range(3)):
                break
            if k > 0 and cj >= 0 and cj < i and mult[cj] > 0:
                break
            mult[i] = k
            go(i + 1, tt, a + k * A[i])
            k += 1
        mult[i] = 0

    go(0, (Fr(0),) * 3, Fr(0))
    return found


Q, Qc, Qb, Qcb = (1, 0, 0, 2, 1), (0, 0, 1, 1, 2), (0, 0, 1, 2, 1), (1, 0, 0, 1, 2)


def fam_count(reps, s):
    d = {reps[i]: s[i] for i in range(len(reps)) if s[i]}
    k16 = min(d.get(Q, 0), d.get(Qc, 0))
    k16b = min(d.get(Qb, 0), d.get(Qcb, 0))
    is_fam = set(d) in ({Q, Qc}, {Qb, Qcb}) and len(set(d.values())) == 1
    return d, k16, k16b, is_fam


def show(d):
    return ' + '.join(('%d ' % v if v > 1 else '') + nm(r) for r, v in sorted(d.items(), key=lambda x: (ps_dim(x[0]), x[0])))


def run(title, bound, conly=None):
    reps = irreps(bound, conly)
    sets = scan(reps, bound)
    info = [fam_count(reps, s) for s in sets]
    nf = [x for x in info if x[3]]
    oth = [x for x in info if not x[3]]
    print('==', title, '==')
    print(' complex irreducibles inside the per-irrep bound:', len(reps), [nm(r) for r in reps])
    print(' sets:', len(sets), ' family multiples:', len(nf), ' others:', len(oth))
    if oth:
        dims = sorted(sum(ps_dim(r) * v for r, v in x[0].items()) for x in oth)
        print(' dimensions of the others:', dims)
        print(' others containing >= 1 full 16 or 16bar:', sum(1 for x in oth if x[1] + x[2] >= 1),
              ' >= 2:', sum(1 for x in oth if x[1] >= 2 or x[2] >= 2 or (x[1] >= 1 and x[2] >= 1)))
        for x in oth:
            if x[1] + x[2] >= 1:
                print('    ', show(x[0]))
        print(' others whose c = -1 part alone is k x 16 or k x 16bar:',
              sum(1 for x in oth if fam_count(list(x[0]), [v if ps_c(r) == -1 else 0 for r, v in x[0].items()])[3]))
    return reps, sets


run('c = -1 only, fermions only', (Fr(22), Fr(11), Fr(11)), conly=-1)
run('all irreducibles, fermions only', (Fr(22), Fr(11), Fr(11)))
# with X (complex (4b,1,2): T = (1,0,2)) and Phi (complex (1,2,2): T = (0,1,1)): b lowered by (1/3,1/3,1)
# -> (2/3) sum T < (2/3) bound - shift  => bound' = bound - (3/2) shift
run('all irreducibles, X + Phi present', (Fr(22) - Fr(1, 2), Fr(11) - Fr(1, 2), Fr(11) - Fr(3, 2)))
run('c = -1 only, X + Phi present', (Fr(22) - Fr(1, 2), Fr(11) - Fr(1, 2), Fr(11) - Fr(3, 2)), conly=-1)

# b coefficients quoted in the report for R1
print('== R1 coefficients, b = (11/3)C2 - (2/3) sum T_Weyl - (1/3) sum T_complex scalar ==')
for N in range(1, 6):
    b4 = Fr(44, 3) - Fr(2, 3) * 2 * N - Fr(1, 3) * 1
    bL = Fr(22, 3) - Fr(2, 3) * 2 * N - Fr(1, 3) * 1
    bR = Fr(22, 3) - Fr(2, 3) * 2 * N - Fr(1, 3) * (2 + 1)
    print(' N = %d: b = (%s, %s, %s)' % (N, b4, bL, bR))
print(' scalar indices used: X (4b,1,2):', ps_T(Qc), ' Phi (1,2,2):', ps_T((0, 0, 0, 2, 2)), ' (10,1,3):', ps_T((2, 0, 0, 1, 3)))
for ncopy in range(1, 6):
    b4 = Fr(44, 3) - 4 - Fr(1, 3) * ncopy
    bR = Fr(22, 3) - 4 - Fr(1, 3) - Fr(2, 3) * ncopy
    print(' n = %d copies of X, N = 3, Phi: b = (%s, 3, %s)' % (ncopy, b4, bR))
print(" hidden-group coefficients: SO(2)' (16 complex charges 1): b' =", -Fr(1, 3) * 16,
      "; SO(3)' = SU(2)' triplets (8 complex triplets, T = 2, C2 = 2): b' =", Fr(22, 3) - Fr(1, 3) * 8 * 2,
      "; SU(2)' with 16 complex doublets (SO(4)' factor, or two doublet flavours): b' =", Fr(22, 3) - Fr(1, 3) * 16 * Fr(1, 2),
      "; SU(2)' with one doublet X: b' =", Fr(22, 3) - Fr(1, 3) * 8 * Fr(1, 2),
      "; SU(2)' spin-3/2 X (8 complex quartets, T = 5): b' =", Fr(22, 3) - Fr(1, 3) * 8 * 5)
