# A4 check of A1 F4: number of SO(1,3) (= complexified SU(2)xSU(2)) invariants in Lambda^k V,
# V = Sym^2(R^{1,3}) = (1,1) + (0,0). Weights of (1,1): (a,b), a,b in {-1,0,1}; plus (0,0).
from itertools import combinations
from collections import Counter
W=[(a,b) for a in (-1,0,1) for b in (-1,0,1)]+[(0,0)]
for k in range(0,11):
    c=Counter()
    for S in combinations(range(10),k):
        c[(sum(W[i][0] for i in S), sum(W[i][1] for i in S))]+=1
    mult=c[(0,0)]-c[(1,0)]-c[(0,1)]+c[(1,1)]
    # SO(3) (diagonal, rotations) invariants: weights m=a+b, spin0 mult = c0 - c1
    d=Counter()
    for (a,b),n in c.items(): d[a+b]+=n
    print(k, "Lorentz invariants:", mult, " SO(3) invariants:", d[0]-d[1])
