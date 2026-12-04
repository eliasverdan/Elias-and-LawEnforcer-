"""O1 leg (ii) (PROTOCOL.txt): exact CS values of flat Z3 sectors on L(3,1) (control) and S^5/Z3."""
import itertools
from fractions import Fraction as Fr
from math import factorial

LIFTS = {'SU4': {'A': (0, 0, 0, 0), 'B': (1, 1, 1, -3), 'C': (0, 0, 1, -1), 'D': (1, 1, -1, -1)},
         'SU2': {'I': (0, 0), 'w': (1, -1)}}


def cs(a, m, p, s):
    return (s * Fr(sum(x ** m for x in a), factorial(m) * p)) % 1


def lift_independent(a, m, p, s):
    v = cs(a, m, p, s)
    for k in itertools.product(range(-2, 3), repeat=len(a)):
        if sum(k) == 0 and cs(tuple(x + p * y for x, y in zip(a, k)), m, p, s) != v:
            return False
    return True


def table(m, s):
    return {g: {c: cs(a, m, 3, s) for c, a in d.items()} for g, d in LIFTS.items()}


def main():
    t2 = table(2, -1)
    want = {'SU4': {'A': 0, 'B': 0, 'C': Fr(2, 3), 'D': Fr(1, 3)}, 'SU2': {'I': 0, 'w': Fr(2, 3)}}
    c1 = t2 == want
    print('C1 L(3,1), m = 2, s = -1: %s ; matches CSP l.113: %s' % ({g: {c: str(v) for c, v in d.items()} for g, d in t2.items()}, c1))
    c2 = all(lift_independent(a, m, 3, s) for m in (2, 3) for s in (1, -1) for d in LIFTS.values() for a in d.values())
    print('C2 lift independence (m = 2, 3; both signs): %s' % c2)
    for s in (1, -1):
        t3 = table(3, s)
        print('S^5/Z3, m = 3, s = %+d: %s' % (s, {g: {c: str(v) for c, v in d.items()} for g, d in t3.items()}))
    t3 = table(3, 1)
    if not (c1 and c2):
        print('VERDICT: INCONCLUSIVE (controls)')
    elif t3['SU4']['B'] != 0:
        keep4 = [c for c, v in t3['SU4'].items() if v == 0]
        keep2 = [c for c, v in t3['SU2'].items() if v == 0]
        print('integral classes: SU(4) %s, SU(2) %s' % (keep4, keep2))
        print('VERDICT: LEGII-AGAINST (W_B has fractional CS5)')
    else:
        print('VERDICT: LEGII-KEEPS-B')


if __name__ == '__main__':
    main()
