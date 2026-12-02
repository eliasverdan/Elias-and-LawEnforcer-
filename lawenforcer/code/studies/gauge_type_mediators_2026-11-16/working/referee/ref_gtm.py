"""Referee checks for Screen GTM (independent; imports nothing from gtm_check.py)."""
import itertools, math
from fractions import Fraction as F
import numpy as np

DEC = (9, 0, 8, 12); S10 = (5, 0, 0, 4); S126 = (5, 0, 0, 20); SRR = (5, 0, 0, 12)
A = (0, 3, 3, 6); B = (0, 3, 3, 18); C = (8, 3, 3, 14); D = (8, 3, 3, 10)
Z = (0, 0, 0, 0)


def dot(w, x, y):
    return sum(wi * (xi - yi) for wi, xi, yi in zip(w, x, y))


print("PART 0. normalisation: gauge loop ~ g4^2 C6/2 + gL^2 CL/4 + gR^2 CR/4 (C6 = 2 x std, CL = 4 j(j+1) = 4 x std)")
for n, v, std in (("(15,2,2)", C, 5.5), ("(1,2,2)", A, 1.5), ("decuplet", DEC, 6.5), ("sextet", S10, 2.5)):
    print(f"   {n}: C6/2+CL/4+CR/4 = {v[0]/2+v[1]/4+v[2]/4}  (BIG's Casimir {std})")
print("   SO(10) total (std) = C6/2+CL/4+CR/4+Cp/2 on DEC,S126,C | S10,A | B,D:",
      [v[0]/2+v[1]/4+v[2]/4+v[3]/2 for v in (DEC, S126, C, S10, A, B, D)])
print("   => C_X = Cp/2 on S126, (15,2,2), DEC:", [v[3]/2 for v in (S126, C, DEC)], "(record: 10, 7, 6)")

print()
print("PART 1. exact feasible sets on a rational grid incl. zeros and boundaries (aL = aR), grid 0..4 step 1/4")
grid = [F(k, 4) for k in range(0, 17)]


def run(case):
    bad = 0; n = 0; minr = None; cnt = {}
    for s, t in itertools.product((1, -1), repeat=2):
        c = 0
        for a6, aR, p in itertools.product(grid, repeat=3):
            w = (s*a6, s*aR, s*aR, t*p)
            ordr = dot(w, DEC, S10) < 0 and dot(w, DEC, S126) < 0
            if case == 1:
                ok = ordr and dot(w, C, A) > 0
                hand = s == -1 and t == 1 and a6 < p < a6/2 + aR
            elif case == 2:
                ok = ordr and dot(w, B, A) > 0 and dot(w, C, A) > 0 and dot(w, D, A) > 0
                hand = s == -1 and t == 1 and 2*a6 < p < a6/2 + aR
            elif case == 3:   # L120 definition: lightest is a (1,2,2) (A or B), strictly below C and D
                l = min(dot(w, A, Z), dot(w, B, Z))
                ok = ordr and l < dot(w, C, Z) and l < dot(w, D, Z)
                hand = s == -1 and 2*a6 < p < a6/2 + aR     # either t
            elif case == 4:   # single R-only sextet, one family
                ok = dot(w, DEC, SRR) < 0 and dot(w, C, A) > 0
                hand = s == -1 and t == 1 and p > a6 and (4*a6 + 8*aR > 0)
            elif case == 5:   # one family (no B, D present), 3-family-like question "A below D too" not asked
                ok = ordr and dot(w, C, A) > 0 and dot(w, B, A) > 0
                hand = s == -1 and t == 1 and a6 < p < a6/2 + aR
            n += 1; bad += (ok != hand); c += ok
            if ok and a6 > 0:
                r = aR/a6; minr = r if minr is None or r < minr else minr
        cnt[(s, t)] = c
    return bad, n, cnt, minr


for case, name in ((1, "one family, both sextets, (iv)=C above A"), (2, "3 fam, multiplets, A strictly lightest"),
                   (3, "3 fam, multiplets, lightest is ANY (1,2,2) (L120 def.)"),
                   (4, "one family, single R-only sextet (5,0,0,12)")):
    bad, n, cnt, minr = run(case)
    print(f"   case {case} ({name}): mismatches {bad}/{n}; feasible by (s,t) {cnt}; min aR/a6 on grid {minr}")
print("   case 3: with t=-1 the lightest is B (L120), with t=+1 it is A; BOTH need aR > 3a6/2.")
print("   case 4: no condition on aR/a6 (grid minimum 0: aR = 0 allowed).")
# window a6 < p < 2 a6 with three families, whole multiplets: who is lightest?
w = (-1, -2, -2, 1.5)
print("   three families, whole multiplets, w = (-1,-2,-2,+1.5) (a6 < p < 2 a6): masses A,B,C,D =",
      [dot(w, x, Z) for x in (A, B, C, D)], "-> lightest is D = (15,2,2) x Lambda^2: (iv) FAILS")

print()
print("   fixed matrices, both sextets: random test of hand form  aR/a6 > 8/|k'| - 1/2")
rng = np.random.default_rng(7); N = 400000
a6, aR, p = (10**rng.uniform(-2, 2, N) for _ in range(3)); x1, x15 = rng.random(N), rng.random(N); k = 8 - 4*x15 - 12*x1
for s, t in itertools.product((1, -1), repeat=2):
    w6, wR, wp = s*a6, s*aR, t*p
    ordr = (4*w6 + 8*wR + 8*wp < 0) & (4*w6 + 8*wR - 8*wp < 0); iv = 8*w6 + wp*k > 0; ok = ordr & iv
    hand = (s == -1) & (t*k > 0) & (p*np.abs(k) > 8*a6) & (p < a6/2 + aR)
    extra = f"; min (aR/a6)/(8/|k|-1/2) = {(aR[ok]/a6[ok]/(8/np.abs(k[ok])-.5)).min():.4f}" if ok.any() else ""
    print(f"   s={s:+d} t={t:+d}: feasible {ok.sum()}, hand agrees {bool((ok == hand).all())}{extra}")
    ok2 = (4*w6 + 8*wR < 0) & iv
    if ok2.any():
        print(f"        single R-only sextet: feasible {ok2.sum()}, min aR/a6 {(aR[ok2]/a6[ok2]).min():.4f} (no bound)")
print("   top-dominated (x1 <= 1/2): t=-1 has kappa <= 2 -> aR/a6 > 3.5")
print("   other Majorana multiplets, s=-1, t=+1: dec-(6,1,3) = -4 a6 ; dec-(10,1,1) = -8 aR ; L-dec = R-dec at aL = aR")
print("   DT point in this normalisation: w = ((b-a)/2,(b-a)/4,(b-a)/4,(a+b)/2) = gauge type at equal couplings:")
print("      C-A = 8b ; dec-S126 = -8a ; dec-S10 = 4(b-a)/2 + 8(b-a)/4 + 8(a+b)/2 = +8b : (iv) wants b>0, S10 wants b<0")

print()
print("PART 3. couplings")
MZ = 91.1876; a3 = 0.1179
aem = 1/127.95; s2 = 0.23122; a1 = (5/3)*aem/(1 - s2); a2b = aem/s2
b = np.array([41/10, -19/6, -7.0])


def one(mu):
    t = math.log(mu/MZ); return np.array((1/a1, 1/a2b, 1/a3)) - b*t/(2*math.pi)


for mu in (4.5e13, 4.518e13, 5.17e13):
    i = one(mu)
    print(f"   1-loop mu={mu:.3e}: 1/a1,1/a2,1/a3 = {i.round(3)}; a2/a3 = {i[2]/i[1]:.4f}; "
          f"G=1/a1-.6/a2-.4/a3 = {i[0]-.6*i[1]-.4*i[2]:+.3f}")
tG = (1/a1 - .6/a2b - .4/a3)/((b[0] - .6*b[1] - .4*b[2])/(2*math.pi))
print(f"   1-loop m_R (G=0) = {MZ*math.exp(tG):.3e} GeV (record: 5.17e13 one loop, 4.518e13 two loop)")
tx = (1/a2b - 1/a3)/((b[1] - b[2])/(2*math.pi))
print(f"   1-loop SM a2=a3 at {MZ*math.exp(tx):.3e} GeV  (SM running is NOT the theory above m_R)")
bij = np.array([[199/50, 27/10, 44/5], [9/10, 35/6, 12], [11/10, 9/2, -26]]); ct = np.array([17/10, 3/2, 2])


def rhs(y):
    al = y[:3]; yt2 = y[3]
    d = al**2/(2*math.pi)*(b + (bij@al)/(4*math.pi) - ct*yt2/(4*math.pi))
    dy = yt2/(2*math.pi)*(4.5*yt2 - (17/20*al[0] + 9/4*al[1] + 8*al[2]))
    return np.append(d, dy)


y = np.array([a1, a2b, a3, 0.94**2/(4*math.pi)]); t = 0.0; T = math.log(4.518e13/MZ); h = 0.01
while t < T - 1e-12:
    hh = min(h, T - t); k1 = rhs(y); k2 = rhs(y + hh/2*k1); k3 = rhs(y + hh/2*k2); k4 = rhs(y + hh*k3)
    y = y + hh/6*(k1 + 2*k2 + 2*k3 + k4); t += hh
print(f"   2-loop (gauge + y_t, crude M_Z start, no thresholds) at 4.518e13: 1/a = {(1/y[:3]).round(3)}; "
      f"a2/a3 = {y[1]/y[2]:.4f}; G = {1/y[0]-.6/y[1]-.4/y[2]:+.3f}")
i4, iR = 38.9368, 42.9733
print(f"   RECORD (theory_lambda_run1_output): 1/a4(m_R) = {i4}, 1/aR(m_R) = {iR}: aR/a4 = {i4/iR:.4f} "
      f"-> shortfall {100*(1-i4/iR):.1f} %")

print()
print("PART 3b. Pati-Salam running ABOVE m_R (record contents, one loop, d(1/a)/dt = -b/2pi); integrated condition")
mR = 4.518e13


def I(b0, i0, T):
    return T/i0 if abs(b0) < 1e-12 else -(2*math.pi/b0)*math.log(1 - b0*T/(2*math.pi*i0))


def ps(b4, bR, label):
    tc = (iR - i4)*2*math.pi/(bR - b4)
    tp = 2*math.pi*iR/bR if bR > 0 else float('inf')
    lo, hi = tc, min(tp*0.999999, 200)
    f = lambda T: I(bR, iR, T) - I(b4, i4, T)
    Ts = None
    if f(hi) > 0:
        for _ in range(200):
            mid = (lo + hi)/2
            if f(mid) > 0: hi = mid
            else: lo = mid
        Ts = hi
    print(f"   {label}: b4={b4:+.3f} bR={bR:+.3f}")
    print(f"        g4 = gR at {mR*math.exp(tc):.3e} GeV ({tc:.2f} e-folds); "
          + (f"int aR dt = int a4 dt for a boundary at {mR*math.exp(Ts):.3e} GeV ({Ts:.2f} e-folds)" if Ts
             else "integrated never crosses") + f"; aR Landau pole at {mR*math.exp(tp):.2e} GeV")
    for mu in (1.235e15, 1e16, 4e16, 1e17, 2.435e18):
        T = math.log(mu/mR)
        if T < tp:
            print(f"        boundary {mu:.3e}: local aR/a4 = {(i4-b4*T/(2*math.pi))/(iR-bR*T/(2*math.pi)):.3f}; "
                  f"int aR/int a4 = {I(bR,iR,T)/I(b4,i4,T):.3f}")


ps(-4, 11/3, "Phi+Delta_R+Delta_L+2 sextets (record benchmark, Lambda = 1.235e15)")
ps(-14/3, 11/3, "Phi+Delta_R+Delta_L")
ps(2/3, 26/3, "+ (15,2,2)  [same b as the FNS three-family engine, b_4=-2/3, b_R=-26/3 in its sign]")
ps(4/3, 26/3, "full one-family menu, LR")

print()
print("PART 4. D5 vector masses (derived here: delta(z z^T) = Tz z^T + z (Tz)^T, z = unit vector, tr T^2 = 1/2)")
gR2, g42 = 4*math.pi/iR, 4*math.pi/i4
mW2 = gR2/2; mX2 = g42/2; mZ2 = gR2 + 1.5*g42
print(f"   M_WR^2 : M_X^2 : M_Z'^2 = gR^2/2 : g4^2/2 : gR^2 + 3 g4^2/2 ; tr M^4 at g = 1: {2*.25+6*.25+2.5**2} "
      f"(= 33/4; x w^4/16 gives the record's 33/64)")
print(f"   at m_R couplings: M_X/M_WR = {math.sqrt(mX2/mW2):.4f}, M_Z'/M_WR = {math.sqrt(mZ2/mW2):.4f}")
f4 = 1.5*g42/mZ2; fR = gR2/mZ2
for mu in (2e14, 1.235e15, 1e16, 1e17, 2.435e18):
    L = math.log(mu**2/mR**2)
    L4 = (8*L + 6*(L - math.log(mX2/mW2)) + (L - f4*math.log(mZ2/mW2)))/15
    LR = (2*L + (L - fR*math.log(mZ2/mW2)))/3
    print(f"   boundary {mu:.3e}: L = {L:.2f}, L_4 ~ {L4:.2f}, L_R ~ {LR:.2f}, L_R/L_4 = {LR/L4:.4f}; "
          f"(aR/a4)(L_R/L_4) = {i4/iR*LR/L4:.4f} (needs > 1); needs L_R - L_4 = +{(iR/i4-1)*L4:.2f}; "
          f"mass logs give {LR-L4:+.2f}")
