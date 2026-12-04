#!/usr/bin/env python3
"""rp4_y14_check.py - Stiefel-Whitney classes of the metric bundle Y^14 over RP^4.

H^*(RP^4; Z2) = F2[a]/(a^5).  T RP^4 + 1 = 5L, w(L) = 1 + a.
Sym^2(T + 1) = Sym^2 T + T + 1 and Sym^2(5L) = 15 (L x L) = 15 (trivial),
so w(Sym^2 T) = w(T)^{-1}.  TY = pi^*(TX + Sym^2 T*X), so w(TY) = pi^*(w(T) w(Sym^2 T)).
Cross-check against the record's general formula (scripts/503): w1(Sym^2 E) = w1(E),
w2(Sym^2 E) = w1(E)^2 for rank 4.
"""

N = 5  # truncate at a^5 = 0


def mul(p, q):
    r = [0] * N
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            if i + j < N:
                r[i + j] ^= x & y
    return r


def inv(p):
    # p = 1 + higher; invert in F2[a]/(a^5)
    r = [1] + [0] * (N - 1)
    for k in range(1, N):
        s = 0
        for j in range(1, k + 1):
            s ^= p[j] & r[k - j]
        r[k] = s
    return r


one_a = [1, 1, 0, 0, 0]
wT = [1, 0, 0, 0, 0]
for _ in range(5):
    wT = mul(wT, one_a)
wS2 = inv(wT)
wTY = mul(wT, wS2)

fmt = lambda p: " + ".join(("1" if k == 0 else f"a^{k}") for k, c in enumerate(p) if c) or "0"
print("w(T RP4)      =", fmt(wT))
print("w(Sym^2 T)    =", fmt(wS2))
print("w(TX + Sym^2) =", fmt(wTY))

w1T, w2T = wT[1], wT[2]
w1S, w2S = wS2[1], wS2[2]
ok = True
ok &= (w1S == w1T)                       # record: w1(Sym^2) = w1
ok &= (w2S == (w1T * w1T) % 2)           # record: w2(Sym^2) = w1^2
ok &= (wTY == [1, 0, 0, 0, 0])
print("Pin+ (w2 = 0) for T RP4:", w2T == 0, "| Pin- (w2 + w1^2 = 0):", (w2T + w1T) % 2 == 0)
print("Sym^2 T: w1 =", w1S, " w2 =", w2S, " -> Pin+:", w2S == 0, " Pin-:", (w2S + w1S) % 2 == 0)
print("Y^14 over RP4: w1 = 0, w2 = 0 (orientable, spin):", wTY[1] == 0 and wTY[2] == 0)
print("consistent with record formula (503):", ok)
