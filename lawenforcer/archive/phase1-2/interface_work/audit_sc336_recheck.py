import itertools
from fractions import Fraction as Fr
import numpy as np

eta = (Fr(167,144), Fr(-25,144), Fr(-25,144))
# committed: each sector APS operator has index 1  =>  B_a = 1 + eta_a/2
B = tuple(1 + e/2 for e in eta)
print("B_a =", [str(b) for b in B])
print("B0-B1 =", B[0]-B[1], "   (eta0-eta1)/2 =", (eta[0]-eta[1])/2)

assignments = [n for n in itertools.product(range(4), repeat=3) if sum(n)==3]

def texture_rank(ch):
    M = np.zeros((3,3))
    for i in range(3):
        for j in range(3):
            if (ch[i]+ch[j]) % 3 == 0: M[i,j]=1.0
    return np.linalg.matrix_rank(M)

print(f"\n{'n':14s} {'SC336 defect diff':>18s} {'int?':>5s} {'TRUE total index':>17s} {'int?':>5s} {'texture rank':>13s}")
for n in assignments:
    diff = sum((n[v]-1)*eta[v] for v in range(3))/2          # SC336 F2 quantity
    tot  = sum(n[v]*(B[v]-eta[v]/2) for v in range(3))        # actual total APS index
    ch = [v for v in range(3) for _ in range(n[v])]
    print(f"{str(n):14s} {str(diff):>18s} {str(diff.denominator==1):>5s} "
          f"{str(tot):>17s} {str(Fr(tot).denominator==1):>5s} {texture_rank(ch):>13d}")

surv = [n for n in assignments if texture_rank([v for v in range(3) for _ in range(n[v])])==3]
print("\nassignments with rank-3 Z3 texture:", surv)
