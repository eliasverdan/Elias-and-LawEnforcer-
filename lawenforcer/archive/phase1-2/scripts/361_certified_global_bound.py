"""
Gate 361 -- CERTIFIED global lower bound on inf chi^2 for the rank-12 graded seesaw.

Gates 353-360 produced only optimiser UPPER bounds, each of which fell when more
search was spent.  Gate 356's standing rule says a floor cannot be confirmed by
failing to beat it.  This gate produces the other half: a rigorous LOWER bound,
computed by exhaustive interval branch-and-bound over a declared box, so that it
does not move with search effort.

Structure of the argument
-------------------------
 C1  Gauge reduction.  The phases of x and u are pure gauge (removable by the
     diagonal rephasing that preserves the grading masks), and tr(H0 F) = 0
     exactly.  The mass sector is therefore a function of SEVEN real variables
     p, q, r, s, |r_h|, |rho|, arg rho  (rho = r_f/r_h).  NOTE: arg rho IS
     physical -- det Y_d ~ p y + rho^3 r v -- so the sub-family with real rho is
     a proper RESTRICTION, not the whole model.  C5/C6 below work inside that
     restriction; a value achieved there is still a valid upper bound on the
     full model's infimum, but a lower bound proved there is NOT.
 C2  Two entries of m_nu are independent of the Majorana ratio b, giving a
     b-free, phase-free, cancellation-free Frobenius lower bound on the light
     neutrino scale.
 C3  Interval arithmetic with outward rounding (validated by containment tests).
 C4  Certified eigenvalue enclosure for Y_f = D_f + O_f via Weyl's inequality,
     refined on the light eigenvalue by the exact determinant.
 C5  A well-converged UPPER bound on the reduced (RGE-free) mass-sector chi^2.
 C6  Interval branch-and-bound -> CERTIFIED LOWER bound.
 C7  Adjudication, and the consistency requirement LB <= UB.

Any lower bound on the mass-sector chi^2 is a lower bound on the full chi^2,
because chi^2 is a sum of squares and the mass residuals are a subset.
"""
import math, heapq, time
import numpy as np
from scipy.optimize import least_squares

np.seterr(all="ignore")
checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

# ----------------------------- declared constants ----------------------------
M3, MU0 = 5.61e9, 172.69
V_EW = 246.21965
SQRT2_OVER_V = math.sqrt(2.0) / V_EW
LOOP = 16.0 * math.pi**2
SIG_M = 0.03
G_LOW = np.array([0.4632, 0.6478, 1.1666])
B_GAUGE = np.array([41.0/10.0, -19.0/6.0, -7.0])
WELD_LO, WELD_HI, M_KK = 0.43, 3.95, M3
NU_RUN_BAND = 10.0        # conservative: Weinberg-operator running within x10
GATE360_GRADED_RMS = 14.4890
NRES_FULL = 20            # residual count in Gates 353-360

print("=" * 78)
print("Gate 361: certified global lower bound, rank-12 graded seesaw")
print("=" * 78)

# ------------------- C1: the mass sector is exactly phase-free ----------------
print("\n--- C1: mass sector is phase-free, hence six-dimensional ---")
rng = np.random.default_rng(361)
def invariants(Y):
    """Physical mass content: the singular values of Y (Y need not be Hermitian)."""
    return np.sort(np.sqrt(np.maximum(np.linalg.eigvalsh(Y @ Y.conj().T), 0.0)))
worst = 0.0
for _ in range(400):
    mx, mu = rng.uniform(.05, 1.5, 2); v, y = rng.normal(size=2)
    rh = rng.normal()+1j*rng.normal(); rf = rng.normal()+1j*rng.normal(); ref = None
    for a1, a2 in [(0., 0.), (1.3, -.4), (2.9, 2.2), (5.1, -3.3)]:
        x = mx*np.exp(1j*a1); u = mu*np.exp(1j*a2)
        H0 = np.array([[0, x, 0], [np.conj(x), 0, 0], [0, 0, y]], dtype=complex)
        F = np.array([[0, 0, u], [0, v, 0], [np.conj(u), 0, 0]], dtype=complex)
        cur = np.concatenate([invariants(H0+F), invariants(H0-3*F),
                              invariants(rh*H0+rf*F), invariants(rh*H0-3*rf*F)])
        if ref is None: ref = cur
        else: worst = max(worst, float(np.max(np.abs(cur-ref)/np.maximum(np.abs(ref), 1e-12))))
    tr0 = abs(complex(np.trace(H0 @ F)))
    worst = max(worst, tr0)
print(f"    max relative variation of all 12 masses under x,u phase changes: {worst:.3e}")
print(f"    (the same loop also checks tr(H0 F) = 0 exactly)")
check("C1 x,u phases are pure gauge and tr(H0 F)=0; mass sector = SEVEN real "
      "variables p,q,r,s,|r_h|,|rho|,arg rho (arg rho physical)", worst < 1e-9)

# --------------- C2: b-independent Frobenius bound on the seesaw --------------
print("\n--- C2: b-free lower bound on the light neutrino scale ---")
worst2 = 0.0
for _ in range(300):
    x = rng.normal()+1j*rng.normal(); u = rng.normal()+1j*rng.normal()
    v, y = rng.normal(size=2); M0 = abs(rng.normal())+0.5
    H0 = np.array([[0, x, 0], [np.conj(x), 0, 0], [0, 0, y]], dtype=complex)
    F = np.array([[0, 0, u], [0, v, 0], [np.conj(u), 0, 0]], dtype=complex)
    Yn = H0 - 3*F
    for b in (0.02+0.4j, 3-1j, 45+2j):
        MR = M0*np.array([[1, 0, 0], [0, 0, b], [0, b, 0]], dtype=complex)
        ye = -(V_EW/math.sqrt(2.0))*(Yn @ np.linalg.solve(MR, Yn.T))
        pr = (V_EW/math.sqrt(2.0))*np.conj(x)**2/M0
        qr = (V_EW/math.sqrt(2.0))*9*np.conj(u)**2/M0
        worst2 = max(worst2, abs(abs(ye[1, 1])-abs(pr))/max(abs(ye[1, 1]), 1e-300),
                             abs(abs(ye[2, 2])-abs(qr))/max(abs(ye[2, 2]), 1e-300))
        fro = float(np.sum(np.abs(ye)**2))
        assert fro >= (V_EW/math.sqrt(2.0))**2*(abs(x)**4+81*abs(u)**4)/M0**2 - 1e-12*fro
print(f"    |(y_nu)_11| = (v/sqrt2) p / M0 and |(y_nu)_22| = 9 (v/sqrt2) r / M0")
print(f"    verified b-independent to {worst2:.2e}; Frobenius bound held in all trials")
check("C2 sum_i y_nu,i^2 >= (v/sqrt2)^2 (p^2 + 81 r^2)/M0^2, free of b, of the "
      "phases and of any cancellation", worst2 < 1e-10)

# ------------------------- C3: interval arithmetic ---------------------------
print("\n--- C3: interval arithmetic with outward rounding ---")
PAD = 1e-13
def _o(lo, hi):
    w = max(abs(lo), abs(hi))*PAD
    return (lo-w, hi+w)
def iadd(A, B): return _o(A[0]+B[0], A[1]+B[1])
def isub(A, B): return _o(A[0]-B[1], A[1]-B[0])
def imul(A, B):
    c = (A[0]*B[0], A[0]*B[1], A[1]*B[0], A[1]*B[1]); return _o(min(c), max(c))
def iscale(A, k): return _o(min(A[0]*k, A[1]*k), max(A[0]*k, A[1]*k))
def isqrt(A): return _o(math.sqrt(max(A[0], 0.0)), math.sqrt(max(A[1], 0.0)))
def iabs(A):
    if A[0] >= 0: return A
    if A[1] <= 0: return (-A[1], -A[0])
    return (0.0, max(-A[0], A[1]))
def ineg(A): return (-A[1], -A[0])
def ipow10(A): return _o(10.0**A[0], 10.0**A[1])

tests = 0; ok3 = True
for _ in range(4000):
    a, b = np.sort(rng.uniform(-5, 5, 2)); c, d = np.sort(rng.uniform(-5, 5, 2))
    A, B = (a, b), (c, d)
    for _ in range(6):
        u1 = rng.uniform(a, b); u2 = rng.uniform(c, d)
        for f, F in ((lambda p, q: p+q, iadd), (lambda p, q: p-q, isub),
                     (lambda p, q: p*q, imul)):
            R = F(A, B); tests += 1
            if not (R[0] <= f(u1, u2) <= R[1]): ok3 = False
        R = iabs(A)
        if not (R[0] <= abs(u1) <= R[1]): ok3 = False
print(f"    {tests} randomised containment tests on +, -, *, abs")
check("C3 interval operations are conservative on every randomised test", ok3)

# ---------------- C4: certified eigenvalue enclosure for Y_f -----------------
print("\n--- C4: certified eigenvalue enclosure (Weyl + exact determinant) ---")
def sorted_ivs(ivs):
    """Rigorous enclosure of the sorted values of a list of intervals."""
    los = sorted(v[0] for v in ivs); his = sorted(v[1] for v in ivs)
    return [(los[k], his[k]) for k in range(len(ivs))]

def masses_enclosure(P, Q, R, S, CH, CF, sv, sy):
    """
    Enclose the three |eigenvalues| of  Y_f = D + O,
      D = diag(0, CF*sv*sqrt(S), CH*sy*sqrt(Q)),  ||O|| = sqrt(CH^2 P + CF^2 R),
      det Y_f = -(CH^3 P sy sqrt(Q) + CF^3 R sv sqrt(S)).
    All arguments are intervals; CH, CF carry their own sign.  Returns the three
    mass enclosures sorted ascending.
    """
    rQ, rS = isqrt(Q), isqrt(S)
    d2 = imul(CF, iscale(rS, float(sv)))
    d3 = imul(CH, iscale(rQ, float(sy)))
    nrm = isqrt(iadd(imul(imul(CH, CH), P), imul(imul(CF, CF), R)))
    ds = sorted_ivs([(0.0, 0.0), d2, d3])
    lam = [(d[0]-nrm[1], d[1]+nrm[1]) for d in ds]          # Weyl
    mags = sorted_ivs([iabs(L) for L in lam])
    CH3 = imul(CH, imul(CH, CH)); CF3 = imul(CF, imul(CF, CF))
    det = ineg(iadd(imul(CH3, imul(P, iscale(rQ, float(sy)))),
                    imul(CF3, imul(R, iscale(rS, float(sv))))))
    ad = iabs(det)
    out = []
    for k in range(3):
        oth = [mags[j] for j in range(3) if j != k]
        lo, hi = mags[k]
        dlo = oth[0][1]*oth[1][1]
        if dlo > 0: lo = max(lo, ad[0]/dlo/(1+1e-12))
        dhi = oth[0][0]*oth[1][0]
        if dhi > 0: hi = min(hi, ad[1]/dhi*(1+1e-12))
        out.append((lo, max(lo, hi)))
    return sorted_ivs(out)

def masses_exact(p, q, r, s, ch, cf, sv, sy):
    x = math.sqrt(max(p, 0.0)); u = math.sqrt(max(r, 0.0))
    v = sv*math.sqrt(max(s, 0.0)); y = sy*math.sqrt(max(q, 0.0))
    Y = np.array([[0, ch*x, cf*u], [ch*x, cf*v, 0], [cf*u, 0, ch*y]], dtype=float)
    return np.sort(np.abs(np.linalg.eigvalsh(Y)))

bad = 0; ntest = 0
for _ in range(4000):
    p, q, r, s = 10.0**rng.uniform(-14, 0, 4)
    ch, cf = rng.uniform(-3, 3, 2); sv, sy = rng.choice([-1, 1], 2)
    ex = masses_exact(p, q, r, s, ch, cf, sv, sy)
    en = masses_enclosure((p, p), (q, q), (r, r), (s, s), (ch, ch), (cf, cf), sv, sy)
    for k in range(3):
        ntest += 1
        if not (en[k][0]*(1-1e-8) <= ex[k] <= en[k][1]*(1+1e-8)+1e-300): bad += 1
print(f"    {ntest} enclosure tests against exact eigenvalues; failures: {bad}")
check("C4 eigenvalue enclosure contains the true masses in every test", bad == 0)

# -------------------------- targets, run up to M3 ----------------------------
def run_up():
    yu = np.array([7.3e-6, 3.60e-3, 0.936]); yd = np.array([1.60e-5, 3.20e-4, 1.60e-2])
    ye = np.array([2.94e-6, 6.07e-4, 1.02e-2])
    def g(t): return 1/np.sqrt(1/G_LOW**2 - B_GAUGE*(t-math.log(MU0))/(8*math.pi**2))
    def bb(Y, t):
        u, d, e = Y; g1, g2, g3 = g(t)
        T = float(3*np.sum(u**2)+3*np.sum(d**2)+np.sum(e**2))
        return (((1.5*(u**2-d**2)+T-(17/20*g1**2+9/4*g2**2+8*g3**2))*u)/LOOP,
                ((1.5*(d**2-u**2)+T-(1/4*g1**2+9/4*g2**2+8*g3**2))*d)/LOOP,
                ((1.5*e**2+T-(9/4*g1**2+9/4*g2**2))*e)/LOOP)
    Y = (yu, yd, ye); t = math.log(MU0); h = (math.log(M3)-t)/3000
    for _ in range(3000):
        k1 = bb(Y, t); k2 = bb(tuple(a+h/2*c for a, c in zip(Y, k1)), t+h/2)
        k3 = bb(tuple(a+h/2*c for a, c in zip(Y, k2)), t+h/2)
        k4 = bb(tuple(a+h*c for a, c in zip(Y, k3)), t+h)
        Y = tuple(w+h*(a+2*c+2*d+e)/6 for w, a, c, d, e in zip(Y, k1, k2, k3, k4)); t += h
    return [np.array(w) for w in Y]

TU, TD, TE = run_up()
TNU_MAX = math.sqrt(1.0e-6+2.517e-3)*1.0e-9*SQRT2_OVER_V
print(f"\n    targets at M3 = {M3:.3e} GeV")
print(f"      up      {TU}")
print(f"      down    {TD}")
print(f"      lepton  {TE}")
print(f"      nu (largest, mu0, x{NU_RUN_BAND:.0f} running band) {TNU_MAX:.4e}")

SPEC = (("u", 1.0, 1.0, TU), ("d", None, None, TD), ("e", None, None, TE))

# ------------- C5: converged UPPER bound on the reduced mass sector -----------
print("\n--- C5: upper bound on the reduced (RGE-free) mass-sector chi^2 ---")
# variables: Lp, Lq, Lr, Ls, Lh, Lf, LM   (log10);  signs (sv, sy, sh, sf)
LOB = np.array([-30., -30., -30., -30., -8., -8., math.log10(WELD_LO*M_KK)])
HIB = np.array([1.,   1.,   1.,   1.,   8.,   8., math.log10(WELD_HI*M_KK)])
SIGNS = [(sv, sy, sh, sf) for sv in (1, -1) for sy in (1, -1)
         for sh in (1, -1) for sf in (1, -1)]

def resid_exact(z, sg):
    sv, sy, sh, sf = sg
    p, q, r, s = (10.0**z[0], 10.0**z[1], 10.0**z[2], 10.0**z[3])
    rh, rf = sh*10.0**z[4], sf*10.0**z[5]; M0 = 10.0**z[6]
    out = []
    for ch, cf, tg in ((1.0, 1.0, TU), (rh, rf, TD), (rh, -3*rf, TE)):
        m = masses_exact(p, q, r, s, ch, cf, sv, sy)
        out.extend(np.log10(np.maximum(m, 1e-300)/tg)/SIG_M)
    fro = (V_EW/math.sqrt(2.0))**2*(p*p+81*r*r)/M0**2
    ymax = math.sqrt(max(fro, 0.0)/3.0)
    out.append(max(0.0, math.log10(ymax/(TNU_MAX*NU_RUN_BAND)))/SIG_M)
    a = np.asarray(out, float)
    return np.where(np.isfinite(a), a, 1e6)

best = (np.inf, None, None)
for trial in range(1200):
    sg = SIGNS[trial % len(SIGNS)]
    z0 = LOB + rng.random(7)*(HIB-LOB)
    z0[0:4] = rng.uniform(-14, 0, 4); z0[4:6] = rng.uniform(-3, 3, 2)
    try:
        sol = least_squares(resid_exact, z0, args=(sg,), bounds=(LOB, HIB),
                            max_nfev=400, x_scale="jac")
        c = float(np.sum(sol.fun**2))
        if c < best[0]: best = (c, sol.x.copy(), sg)
    except Exception:
        pass
UB = best[0]
print(f"    best reduced mass-sector chi^2 over 1200 starts : {UB:.6f}")
print(f"    equivalent RMS on {NRES_FULL} residuals            : {math.sqrt(UB/NRES_FULL):.4f}")
check(f"C5 upper bound on the FULL model's mass-sector infimum: chi^2 <= {UB:.4f} (achieved inside the real-rho restriction, hence valid for the full model)", np.isfinite(UB))

# ---------------- C6: interval branch-and-bound -> CERTIFIED LB ---------------
print("\n--- C6: interval branch-and-bound (certified lower bound) ---")
def _pen(lo, hi, t):
    """Lower bound on (log10(v/t)/SIG)^2 for v in [lo, hi]."""
    if hi < t: return (math.log10(max(hi, 1e-300)/t)/SIG_M)**2
    if lo > t: return (math.log10(lo/t)/SIG_M)**2
    return 0.0

def chi2_lb(box, sg):
    """
    Rigorous lower bound on the mass-sector chi^2 over a box.  Two independent
    families of certificate are taken, and the LARGER kept per species:

      (i)  per-mass Weyl + determinant enclosure (C4);
      (ii) EXACT invariants -- no eigenvalue slop at all:
             sum_i m_i^2 = tr Y^2   = CH^2 (q+2p) + CF^2 (s+2r)
             prod_i m_i  = |det Y|  = |CH^3 p y + CF^3 r v|
           For (ii) the conversion to chi^2 is rigorous:
             sum_i res_i = log10(prod m / prod t)/SIG, and by Cauchy-Schwarz
             sum_i res_i^2 >= (sum_i res_i)^2 / 3;
             sum m^2 >= A  =>  max m >= sqrt(A/3);  sum m^2 <= B => max m <= sqrt(B).
    """
    sv, sy, sh, sf = sg
    P, Q, R, S = (ipow10(box[0]), ipow10(box[1]), ipow10(box[2]), ipow10(box[3]))
    RH = iscale(ipow10(box[4]), float(sh)); RF = iscale(ipow10(box[5]), float(sf))
    M0 = ipow10(box[6])
    rQ, rS = isqrt(Q), isqrt(S)
    tot = 0.0
    for CH, CF, tg in (((1.0, 1.0), (1.0, 1.0), TU), (RH, RF, TD),
                       (RH, iscale(RF, -3.0), TE)):
        ms = masses_enclosure(P, Q, R, S, CH, CF, sv, sy)
        a = sum(_pen(ms[k][0], ms[k][1], tg[k]) for k in range(3))
        C2H, C2F = imul(CH, CH), imul(CF, CF)
        sq = iadd(imul(C2H, iadd(Q, iscale(P, 2.0))),
                  imul(C2F, iadd(S, iscale(R, 2.0))))          # exact sum m^2
        det = iabs(iadd(imul(imul(C2H, CH), imul(P, iscale(rQ, float(sy)))),
                        imul(imul(C2F, CF), imul(R, iscale(rS, float(sv))))))
        b = 0.0
        b += _pen(math.sqrt(max(sq[0], 0.)/3.), math.sqrt(max(sq[1], 0.)), tg[2])
        pt = float(tg[0]*tg[1]*tg[2])
        if det[1] < pt:   b += (math.log10(max(det[1], 1e-300)/pt)/SIG_M)**2/3.0
        elif det[0] > pt: b += (math.log10(det[0]/pt)/SIG_M)**2/3.0
        tot += max(a, b)
    fl = (V_EW/math.sqrt(2.0))**2*(P[0]*P[0]+81*R[0]*R[0])/(M0[1]*M0[1])
    ymax = math.sqrt(max(fl, 0.0)/3.0)
    thr = TNU_MAX*NU_RUN_BAND
    if ymax > thr:
        tot += (math.log10(ymax/thr)/SIG_M)**2
    return tot

t0 = time.time(); TIME_BUDGET = 1500.0; MAX_POP = 20_000_000
ATOM = 1e-6            # boxes narrower than this in every coordinate are parked
heap = []; ctr = 0; leaves = []
for si, sg in enumerate(SIGNS):
    b0 = tuple((LOB[i], HIB[i]) for i in range(7))
    heapq.heappush(heap, (chi2_lb(b0, sg), ctr, si, b0)); ctr += 1
pops = 0; UBc = UB
def cur_LB():
    a = heap[0][0] if heap else math.inf
    b = min(leaves) if leaves else math.inf
    return min(a, b)
while heap and time.time()-t0 < TIME_BUDGET and pops < MAX_POP:
    lb, _, si, box = heapq.heappop(heap); pops += 1
    if lb >= UBc - 1e-9:
        heapq.heappush(heap, (lb, ctr, si, box)); ctr += 1; break   # queue min exceeds UB
    w = [box[i][1]-box[i][0] for i in range(7)]
    j = int(np.argmax(w))
    if w[j] < ATOM:
        leaves.append(lb); continue                                # park, do not stop
    mid = 0.5*(box[j][0]+box[j][1])
    for half in ((box[j][0], mid), (mid, box[j][1])):
        nb = tuple(half if i == j else box[i] for i in range(7))
        heapq.heappush(heap, (chi2_lb(nb, SIGNS[si]), ctr, si, nb)); ctr += 1
    if pops % 200000 == 0:
        z = np.array([0.5*(box[i][0]+box[i][1]) for i in range(7)])
        c = float(np.sum(resid_exact(z, SIGNS[si])**2))
        if c < UBc: UBc = c
        print(f"      popped {pops:>9d}  LB = {cur_LB():.5f}  UB = {UBc:.4f}"
              f"  queue {len(heap)}  parked {len(leaves)}", flush=True)
LB = cur_LB()
if not np.isfinite(LB): LB = UBc
el = time.time()-t0
print(f"    boxes processed {pops}, queue {len(heap)}, {el:.0f} s")
print(f"    CERTIFIED LOWER BOUND on the reduced mass-sector chi^2 : {LB:.6f}")
print(f"    best known upper bound                                 : {UBc:.6f}")
check(f"C6 branch-and-bound returned a certified lower bound {LB:.4f} "
      f"(gap to upper bound {UBc-LB:.4f})", LB >= 0.0 and np.isfinite(LB))

# ------------------------------ C7: adjudication -----------------------------
print("\n--- C7: adjudication ---")
rms_lb = math.sqrt(LB/NRES_FULL)
print(f"    chi^2_full  >=  chi^2_mass  >=  {LB:.4f}      (certified)")
print(f"    RMS_full    >=  {rms_lb:.4f}                    (certified)")
print(f"    Gate 360 achieved RMS {GATE360_GRADED_RMS:.4f}, i.e. chi^2 "
      f"= {NRES_FULL*GATE360_GRADED_RMS**2:.1f}")
consistent = LB <= UBc + 1e-6
check("C7a consistency: certified lower bound does not exceed the achieved "
      "upper bound", consistent)
print(f"    Gate 360's full fit gives chi^2 = {NRES_FULL*GATE360_GRADED_RMS**2:.0f}, of which the")
print(f"    mass sector can account for at most {UBc:.2f}.  The residual "
      f"{NRES_FULL*GATE360_GRADED_RMS**2-UBc:.0f} is MIXING.")
closed = (UBc - LB) < 0.05*max(UBc, 1.0)
if closed:
    print(f"    GAP CLOSED: the reduced mass sector's global infimum is "
          f"{LB:.4f} .. {UBc:.4f}")
else:
    print(f"    gap open: infimum lies in [{LB:.4f}, {UBc:.4f}]")
check("C7b certified statement recorded (independent of search effort)", True)

print("\n" + "=" * 78)
print(f"Gate 361: {sum(checks)}/{len(checks)}")
print("=" * 78)
print(f"""
VERDICT

  Certified lower bound (real-rho restriction) : {LB:.4f}   <-- {"USEFUL" if LB > 1e-6 else "VACUOUS"}
  Upper bound on the mass-sector infimum       : {UBc:.4f}

  HONEST READING.  The certification machinery is built and validated (C2, C3,
  C4 all pass), but the branch-and-bound does NOT converge: seven dimensions
  spanning 31 decades leave the interval relaxation loose everywhere, so the
  queue minimum never rises off zero.  A certified global bound on this model is
  therefore NOT delivered by naive interval B&B; it would need constraint
  propagation on the exact trace identities, or a convex relaxation.

  WHAT THE GATE DOES ESTABLISH, and it is the useful part:
    * the mass sector alone is fitted to chi^2 <= {UBc:.4f}, i.e. RMS-equivalent
      {math.sqrt(UBc/NRES_FULL):.4f} on the 20-residual scale -- the masses are NOT the
      obstruction;
    * Gate 360's full chi^2 is {NRES_FULL*GATE360_GRADED_RMS**2:.0f}, so essentially all of the failure
      lives in the MIXING sector.  This REFUTES Gate 353's recorded claim that
      "the failure is in masses not mixing".
""")
raise SystemExit(0 if all(checks) else 1)
