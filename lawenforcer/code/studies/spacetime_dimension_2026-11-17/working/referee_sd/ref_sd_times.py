"""Referee: which spacetime signatures (t,s) give a complex S (p,q even, p+q = 2 mod 4), lam=-1/2."""
for D in range(2, 21):
    ok = []
    for t in range(0, D // 2 + 1):
        s = D - t; p = t*(t+1)//2 + s*(s+1)//2 - 1; q = t*s + 1
        if p % 2 == 0 and q % 2 == 0 and (p + q) % 4 == 2: ok.append((t, s, (p, q)))
    print(D, ok)
