# Referee checks for the gravity effective-theory statement (11 Nov 2026). Independent code, numpy-free.
# 1 numbers; 2 anomalies; 3 even-dimension rule (own grading, brute force); 4 Racah-Speiser count of quartics,
# total against U(1)_X-neutral (is baryon number accidental at dimension four?).
import math, itertools
from collections import defaultdict
pi = math.pi
Mbar, MPl = 2.435e18, 1.221e19
Lb, mR, v, vK1 = 1.5e15, 4.518e13, 1.33e14, 1.352e14

print("=== 1. numbers ===")
print("G_N Lb^2 = (Lb/MPl)^2 = %.3e ; Lb^2/(8 pi Mbar^2) = %.3e" % ((Lb/MPl)**2, Lb**2/(8*pi*Mbar**2)))
eps = lambda mu: mu**2/(16*pi**2*Mbar**2)
print("eps(Lb) = %.3e, eps(mR) = %.3e, integral dln mu = %.3e" % (eps(Lb), eps(mR), (eps(Lb)-eps(mR))/2))
ns = 60+60+8+120; nv = 21; nw = 48
N = ns + 2*nv + 2*nw
print("real scalars %d, vectors %d, Weyl %d, helicity states %d (+2 graviton)" % (ns, nv, nw, N))
defs = {"Mbar/sqrt(N)": Mbar/math.sqrt(N), "MPl/sqrt(N)": MPl/math.sqrt(N),
        "Mbar*4pi/sqrt(N) (loop-counted)": 4*pi*Mbar/math.sqrt(N),
        "Han-Willenbrock sqrt(20/(G Nw)), Nw=2Ns/3+Nf+4Nv": MPl*math.sqrt(20/(2*ns/3+nw+4*nv)),
        "one-loop propagator sqrt(120 pi/(G N_eff)), N_eff=Ns+Nw+4Nv... (order only)": MPl*math.sqrt(120*pi/(ns+nw+4*nv))}
for k, x in defs.items():
    print("  species scale %-75s %.3e  = %.0f Lb" % (k, x, x/Lb))
print("Mbar/Lb = %.0f ; MPl/Lb = %.0f" % (Mbar/Lb, MPl/Lb))
print("Robinson-Wilczek 3/pi * G Lb^2 = %.3e" % (3/pi*(Lb/MPl)**2))
print("gravity mass dm^2/Lb^2 = eps(Lb) = %.3e ; ratio to B3 tolerance 1.9e-5..5.2e-5: %.2e .. %.2e"
      % (eps(Lb), eps(Lb)/1.9e-5, eps(Lb)/5.2e-5))
print("  same with all %d states in the loop (if a_m ~ N): %.2e .. %.2e" % (N, N*eps(Lb)/1.9e-5, N*eps(Lb)/5.2e-5))
print("Planck dim-6: (v/Mbar)^2 = %.3e ; (v/MPl)^2 = %.3e ; (Lb/Mbar)^2 = %.3e" % ((vK1/Mbar)**2, (vK1/MPl)**2, (Lb/Mbar)**2))
print("  M_h via portal 325*10.6*(v/Mbar)^2 = %.2e GeV; direct 325*(v/Mbar)^2 = %.2e GeV" % (325*10.6*(vK1/Mbar)**2, 325*(vK1/Mbar)**2))
for Ms in (5.1e15, 6.5e15):
    for M, nm in ((Mbar, "Mbar"), (MPl, "MPl")):
        print("  tau_p(c/%s^2, c=1, g^2=0.30) from M*=%.1e: %.2e yr" % (nm, Ms, 2.4e34*(0.30*M**2/Ms**2)**2))
    print("  c' <= g^2 Lb^2/M*^2 = %.4f ; M*/g = %.2e" % (0.30*Lb**2/Ms**2, Ms/math.sqrt(0.30)))
slope = (19/6 + 14/3 + 41/6)/(2*pi)
ia2 = 29.57 + 19/(12*pi)*math.log(mR/91.19)
print("parity: slope %.3f per e-fold; 1/alpha_2(mR) one loop %.2f; d ln mR/d(gR/gL) = %.1f" % (slope, ia2, 2*ia2/slope))
print("  convention spread 2.6 %% in m_R <-> gR/gL - 1 = %.1e" % (0.026/(2*ia2/slope)))
print("  Planck dim-6 parity breaking v^2/(4 Mbar^2) = %.2e -> d ln mR = %.1e" % (vK1**2/(4*Mbar**2), 2*ia2/slope*vK1**2/(4*Mbar**2)))
r = (v/Lb)**2
print("Lambda_b sector: (v/Lb)^2 = %.3e (K1 v: %.3e)" % (r, (vK1/Lb)**2))
print("  M_h, absolute shift of low-scale K (note's route): 325*10.6*r = %.1f GeV per unit c'" % (325*10.6*r))
print("  M_h, relative shift of K=0.045: %.2f GeV ; record slope 400 GeV per unit sAF * r = %.1f GeV" % (325*10.6*0.045*r, 400*r))
print("  portal windows 1.5-2.3 %%: relative reading %.2f..%.2f c' ; absolute reading on K=0.045: %.0f..%.0f c'"
      % (r/0.023, r/0.015, r/(0.023*0.045), r/(0.015*0.045)))
for w, nm in ((0.05, "5 % (GLHE_REPORT, superseded)"), (0.21, "21 % (referee_glhe M1)")):
    print("  b84 window %s = %.2e absolute: Lambda_b dim-6 PQ-odd term r c' is %.0f c' windows" % (nm, w*9.23e-4, r/(w*9.23e-4)))
df = vK1**2/(2*Lb**2)
print("  Majorana couplings: delta f = c' v^2/(2 Lb^2) = %.2e c' against f_1 = 2.95e-10: %.1e c' ; f_2 7.06e-5: %.0f c'" % (df, df/2.95e-10, df/7.06e-5))
print("  Dirac: against y_u ~ 2.5e-6: %.0f c'" % (df/2.5e-6))
print("vacuum decay: Fubini S = 8 pi^2/(3|lam|): lam=-0.00524: %.0f ; -0.0176: %.0f" % (8*pi**2/(3*0.00524), 8*pi**2/(3*0.0176)))
for lam in (0.00524, 0.0176):
    for mu in (mR, 1.33e14):
        print("  gravitational shift (Isidori et al. form, from memory) 256 pi^3/(45 lam^2) (mu/MPl)^2, lam=%.4f, 1/R=%.2e: %.2e"
              % (lam, mu, 256*pi**3/(45*lam**2)*(mu/MPl)**2))
print("nonminimal coupling: unitarity scale Mbar/xi reaches Lb at xi = %.0f ; Mbar/(xi sqrt(Ns)) at xi = %.0f" % (Mbar/Lb, Mbar/Lb/math.sqrt(ns)))
print("  xi^2 v^2/Mbar^2 = 1e-3 (B1-face size) at xi = %.0f" % (math.sqrt(2.9e-3)*Mbar/vK1))
print("class N scenario A (record, SO77 l.378, l.595): boost mass 8.6e14 = %.2f Lb ; f = 1.28e15 = %.2f Lb" % (8.6e14/Lb, 1.28e15/Lb))

print("=== 2. anomalies (one family: (4,2,1) + (4bar,1,2), left-handed Weyl) ===")
print("SU(4)^3: 2*A(4) + 2*A(4bar) = %d ; no U(1) factor, so no mixed gauge-gravitational anomaly" % (2*1 + 2*(-1)))
print("Witten SU(2)_L: doublets per family 4 (even) ; SU(2)_R: 4 (even) ; three families 12, 12")
print("isospin 4r+3/2 multiplets (new SU(2) anomaly): none (fermions are doublets only)")

print("=== 3. even-dimension rule, own grading ===")
# fields: (twice dim, quadrality, nL, nR, undotted, dotted); curvature added (dimension 2, no indices mod 2)
F = {"FL": (3, 1, 1, 0, 1, 0), "FLb": (3, 3, 1, 0, 0, 1), "FRc": (3, 3, 0, 1, 1, 0), "FRcb": (3, 1, 0, 1, 0, 1),
     "Del": (2, 2, 0, 0, 0, 0), "PhiSig": (2, 0, 1, 1, 0, 0), "X": (4, 0, 0, 0, 0, 0), "D": (2, 0, 0, 0, 1, 1),
     "Riem": (4, 0, 0, 0, 0, 0)}
names = list(F); bad = []; cnt = defaultdict(int)
for n in range(1, 10):
    for c in itertools.combinations_with_replacement(names, n):
        d2 = sum(F[x][0] for x in c)
        if d2 > 18: continue
        if all(x == "D" for x in c): continue
        s = [sum(F[x][i] for x in c) for i in range(1, 6)]
        if s[0] % 4 == 0 and s[1] % 2 == 0 and s[2] % 2 == 0 and s[3] % 2 == 0 and s[4] % 2 == 0:
            cnt[d2] += 1
            if d2 % 4: bad.append(c)
print("classes passing the necessary conditions by 2*dim:", dict(sorted(cnt.items())))
print("odd or half-integer dimension up to 9:", bad[:5], "count", len(bad))
# with a gauge singlet real scalar S (dimension 1) the rule must fail
print("with a singlet scalar S: S x (any dimension-4 operator) has dimension 5 (rule lost), as the note says")

print("=== 4. Racah-Speiser: PS-invariant real quartics, total against X-neutral ===")
def su4w(t):  # 4-tuple of e-weights -> reduced
    return (t[0]-t[3], t[1]-t[3], t[2]-t[3], t[0]+t[1]+t[2]+t[3])
e = [tuple(1 if i == j else 0 for i in range(4)) for j in range(4)]
add = lambda a, b: tuple(x+y for x, y in zip(a, b))
neg = lambda a: tuple(-x for x in a)
w10 = [add(e[i], e[j]) for i in range(4) for j in range(i, 4)]
w15 = [add(e[i], neg(e[j])) for i in range(4) for j in range(4) if i != j] + [(0, 0, 0, 0)]*3
def rep(w4, mL, mR, X, PQ):
    out = []
    for a in w4:
        for l in mL:
            for r_ in mR:
                out.append((a[0]-a[3], a[1]-a[3], a[2]-a[3], l, r_, X, PQ))
    return out
def conj(ws): return [tuple(-x for x in w) for w in ws]
T, Dd, S1 = (2, 0, -2), (1, -1), (0,)
def content(with_sigma):
    DR = rep(w10, S1, T, 2, 0); DL = rep(w10, T, S1, 2, 0)   # both written as 10 (the record's W1 convention)
    Ph = rep([(0, 0, 0, 0)], Dd, Dd, 0, 1)
    ws = DR + conj(DR) + DL + conj(DL) + Ph + conj(Ph)
    if with_sigma:
        Sg = rep(w15, Dd, Dd, 0, 1); ws += Sg + conj(Sg)
    return ws
def char(ws, k=1):
    d = defaultdict(int)
    for w in ws: d[tuple(k*x for x in w)] += 1
    return d
def mul(a, b):
    d = defaultdict(int)
    for u, x in a.items():
        for w, y in b.items(): d[tuple(p+q for p, q in zip(u, w))] += x*y
    return d
# targets: w(rho) - rho for SU(4) x SU(2) x SU(2)
rho = (3, 2, 1, 0); targets = []
for p in itertools.permutations(range(4)):
    sg = 1
    for i in range(4):
        for j in range(i+1, 4):
            if p[i] > p[j]: sg = -sg
    t = tuple(rho[p[i]] - rho[i] for i in range(4))
    for l, sl in ((0, 1), (-2, -1)):
        for r_, sr in ((0, 1), (-2, -1)):
            targets.append(((t[0]-t[3], t[1]-t[3], t[2]-t[3], l, r_), sg*sl*sr))
def count(with_sigma):
    ws = content(with_sigma)
    p1, p2, p3, p4 = char(ws), char(ws, 2), char(ws, 3), char(ws, 4)
    A = mul(p1, p1)
    idx = defaultdict(list)
    for u, x in A.items(): idx[u[:5]].append((u[5], u[6], x))
    res = defaultdict(int)   # (X, PQ) -> 24 * signed multiplicity
    def acc(a, b, coef):
        ib = defaultdict(list)
        for u, x in b.items(): ib[u[:5]].append((u[5], u[6], x))
        for u, x in a.items():
            for tg, sg in targets:
                key = tuple(tg[i]-u[i] for i in range(5))
                for (X2, P2, y) in ib.get(key, ()):
                    res[(u[5]+X2, u[6]+P2)] += coef*sg*x*y
    acc(A, A, 1); acc(A, p2, 6); acc(p2, p2, 3); acc(p1, p3, 8)
    one = {(0,)*7: 1}
    acc(p4, one, 6)
    return {k: val//24 for k, val in res.items() if val}
for ws_ in (False, True):
    r_ = count(ws_)
    tot = sum(r_.values()); xn = sum(val for (X, P), val in r_.items() if X == 0)
    xpn = r_.get((0, 0), 0)
    print("with Sigma" if ws_ else "Delta_R, Delta_L, Phi", ": total invariants in Sym^4 = %d ; X-neutral %d ; X- and PQ-neutral %d" % (tot, xn, xpn))
    print("   by X charge:", dict(sorted(defaultdict(int, {X: sum(val for (X2, P), val in r_.items() if X2 == X) for X in {k[0] for k in r_}}).items())))
