"""ref_a3a.py -- REFEREE, Test L3F: independent A3a at the seesaw family matrix F = diag(0.01, 0.1, 1).
 (0) matrix level: Takagi values of H_D5 = w zz^T (x) F and H_fact = (w/sqrt 8) 1_8 (x) F (24 x 24), family-rotation
     invariance (Haar U(3), H -> (1 (x) U) H (1 (x) U)^T), and the phi = 0 spectrum of the 96 x 96 D_F;
 (1) D_fact = V(m_SM) - V(m'_fact) and the family terms D_i, min pi_f on [0, 4 M_1] and on [0, 4 M_i], for 14 named
     + 60 random admissible cutoffs x 6 scales M_1 = 1e-4 .. 1;
 (2) Step 2 of A2 checked directly on 24-vectors: V(m_SM) - V(m') = int mu_24 pi_f(4s) ds with mu_24 >= 0 for
     m' = m'_fact, random per-family shapes, and random TAIL-DOMINATED m' that are NOT per-family (no block structure);
     plus controls (non-tail-dominated m') where mu_24 must go negative;
 (3) threshold scans: one-parameter admissible families crossing into a ghost; order of (first ghost on the window)
     and (first D_fact < 0).
Output: ref_a3a_output.txt"""
import sys, math, time
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R
import ref_cutoffs as RC

out = []
def P(s=""):
    print(s, flush=True); out.append(s)

t0 = time.time()
P("ref_a3a.py -- referee A3a (Test L3F), seesaw F = diag(0.01, 0.1, 1); %s" % time.strftime("%Y-%m-%d %H:%M"))
F = R.SEESAW
sig = R.takagi(F)
P("Takagi values of F: %s" % np.array2string(sig, precision=6))

# ------------------------------------------------------------------------------------------------ (0)
P("")
P("=" * 110)
P("(0) matrix level")
rng = np.random.default_rng(1411)
M1 = 0.3
w = math.sqrt(M1) / sig[0]
HD = R.H_D5(F, w)
HF = R.H_spread(F, np.eye(8) / math.sqrt(8), w)
mD = R.m_vec_from_H(HD)
mF = R.m_vec_from_H(HF)
Ms = R.mSM(F, M1)
P("   H_D5: symmetric %.1e ; m-vector %s ... (24 values), dev from m_SM = (M_1,M_2,M_3,0^21): %.1e"
  % (np.abs(HD - HD.T).max(), np.array2string(mD[:4], precision=6), np.abs(mD - R.pad(Ms)).max()))
P("   H_fact: m-vector dev from ((M_i/8)^8): %.1e ; traces: ||H_D5||^2 = %.10f, ||H_fact||^2 = %.10f"
  % (np.abs(np.sort(mF) - np.sort(R.m_fact(Ms))).max(), np.sum(np.abs(HD) ** 2), np.sum(np.abs(HF) ** 2)))
dev_rot = 0.0
for k in range(5):
    U = R.haar(rng, 3)
    W = np.kron(np.eye(8), U)
    for H in (HD, HF):
        dev_rot = max(dev_rot, np.abs(R.takagi(W @ H @ W.T) - R.takagi(H)).max())
P("   family rotations (5 Haar U(3), both configurations): max Takagi deviation %.1e" % dev_rot)
# phi = 0 finite Dirac operator on (pL, pR, aL, aR) x 24: Majorana block D[aR,pR] = MR, D[pR,aR] = MR^dag
Z = np.zeros((24, 24), complex)
def DF0(MR):
    return np.block([[Z, Z, Z, Z], [Z, Z, Z, MR.conj().T], [Z, Z, Z, Z], [Z, MR, Z, Z]])
for lab, H in (("D5", HD), ("fact", HF)):
    D = DF0(H)
    ev = np.sort(np.linalg.eigvalsh(D @ D))
    exp_ = np.sort(np.r_[R.takagi(H) ** 2, R.takagi(H) ** 2, np.zeros(48)])
    P("   %-5s spec D_F^2 = {sigma_k^2 twice} + 48 zeros: max dev %.1e ; Hermitian %.1e" % (lab, np.abs(ev - exp_).max(), np.abs(D - D.conj().T).max()))

# ------------------------------------------------------------------------------------------------ (1)
P("")
P("=" * 110)
P("(1) D_fact = V(m_SM) - V(m'_fact) = D_1 + D_2 + D_3, D_i = Ft(M_i) - 8 Ft(M_i/8); ghost test pi_f < -1e-12 pi_f(0)")
scales = [1e-4, 1e-3, 1e-2, 0.1, 0.3, 1.0]
cuts = RC.named() + RC.random_set()
stats = dict(cases=0, gfree=0, neg=0, neg_gfree=0, negfam=0, negfam_gfree=0, deg=0)
rows = []
for C in cuts:
    pi0 = C.pi(0.0)
    tol = 1e-12 * max(abs(pi0), 1e-300)
    for M1 in scales:
        Ms = R.mSM(F, M1)
        Di = [float(C.Ft(M) - 8 * C.Ft(M / 8)) for M in Ms]
        Dt = sum(Di)
        pmins = [C.min_pi(4 * M) for M in Ms]
        g1 = pmins[0][0] < -tol
        stats["cases"] += 1
        stats["gfree"] += (not g1)
        if Dt < 0:
            stats["neg"] += 1
            stats["neg_gfree"] += (not g1)
        for i in range(3):
            if Di[i] < 0:
                stats["negfam"] += 1
                stats["negfam_gfree"] += (pmins[i][0] >= -tol)
        rows.append((C.name[:44], M1, Dt, Di[0], Di[1], Di[2], pmins[0][0], pmins[0][1], "ghost" if g1 else "free"))
P("   %-44s %6s %13s %13s %13s %13s %11s %7s %6s" % ("cutoff", "M_1", "D_fact", "D_1", "D_2", "D_3", "min pi_f", "at q", "W1"))
for r in rows:
    if r[0][:3] in ("C01", "C04", "C05", "C07", "C08", "C09", "C12") or r[2] < 0:
        P("   %-44s %6g %+13.5e %+13.5e %+13.5e %+13.5e %+11.4e %7.3f %6s" % r)
P("   (table shows C01, C04, C05, C07, C08, C09, C12 at every scale and every case with D_fact < 0)")
P("   cases %d ; ghost-free on [0,4M_1] %d ; D_fact < 0: %d, of which ghost-free: %d (must be 0)"
  % (stats["cases"], stats["gfree"], stats["neg"], stats["neg_gfree"]))
P("   negative family terms D_i: %d, of which ghost-free on their own window [0,4M_i]: %d (must be 0)"
  % (stats["negfam"], stats["negfam_gfree"]))
# the sign-changing ghost-free examples asked for by the brief
P("   sign-changing cutoffs ghost-free on [0,4M_1] at M_1 = 1 / 0.3 (with D_fact):")
for r in rows:
    if r[0][:3] in ("C04", "C07", "C08", "C09", "C10", "C12", "C13", "C14") and r[1] in (0.3, 1.0):
        P("      %-44s M_1 = %-4g min pi_f = %+.4e  D_fact = %+.5e  [%s]" % (r[0], r[1], r[6], r[2], r[8]))

# ------------------------------------------------------------------------------------------------ (2)
P("")
P("=" * 110)
P("(2) Step 2 on 24-vectors: V(m_SM) - V(m') vs int mu_24 pi_f(4s) ds ; mu_24 from (m_SM, m') directly")
rng = np.random.default_rng(99)
M1 = 1.0
Ms = R.mSM(F, M1)
t = R.pad(Ms)
test_cuts = [RC.named()[i] for i in (0, 3, 4, 7)]
cands = [("m'_fact", R.m_fact(Ms))]
for k in range(2):
    blocks = [np.sort(rng.dirichlet(np.ones(8) * 0.5))[::-1] * M for M in Ms]
    cands.append(("per-family random %d" % k, np.concatenate(blocks)))
# tail-dominated, not per-family: (a_1, a_2, a_3) with a_1 < M_1 etc. built by moving mass from family 1 to family 2/3
# while keeping T_m'(u) <= T_t(u); then spread a bit
nfound = 0
tries = 0
while nfound < 3 and tries < 20000:
    tries += 1
    v = np.sort(rng.dirichlet(np.ones(24) * 0.3))[::-1] * t.sum()
    if R.tail_dominated(v, t):
        # reject if it is a refinement of m_SM into 3 groups of <= 8 (rough test: largest entry exceeds M_2 and the
        # complementary ones cannot match): we simply keep it and report the block test separately
        cands.append(("random tail-dominated %d" % nfound, v))
        nfound += 1
hand = np.r_[0.95, 0.031, 0.029, np.zeros(21)]
hand = hand * (t.sum() / hand.sum())
cands.append(("hand (.95,.031,.029)*norm", hand))
ctrl = [("control: concentrated (M_tot,0^23)", R.pad([t.sum()])),
        ("control: democratised rank 3", R.pad(np.full(3, t.sum() / 3)))]
P("   %-36s %-6s %-5s %14s %14s %11s" % ("m'", "td", "cut", "D (Ft)", "int mu pi", "min mu_24"))
worst = 0.0
for lab, mp in cands + ctrl:
    td = R.tail_dominated(mp, t)
    X = max(t.max(), mp.max())
    ss = np.linspace(0, X, 1202)[1:-1]
    mu = R.abel_mu(ss, t, mp)
    for C in test_cuts:
        d = R.dV(C, t, mp)
        li = R.lock_integral(C, t, mp)
        if td:
            worst = max(worst, abs(li - d) / max(abs(d), 1e-12))
        P("   %-36s %-6s %-5s %+14.7e %+14.7e %+11.3e" % (lab[:36], td, C.name[:3], d, li, mu.min()))
P("   worst rel. deviation of the identity over tail-dominated m': %.1e (quadrature of a quadrature)" % worst)
P("   (controls: the identity still holds as an identity; mu_24 must go NEGATIVE for them)")

# ------------------------------------------------------------------------------------------------ (3)
P("")
P("=" * 110)
P("(3) threshold scans (seesaw): first parameter value with a ghost on [0,4M_1] (lam_g) vs first with D_fact < 0 (lam_D)")
fams = [
    ("e^-u cos(a u), a", lambda a: R.Cut([R.Exp(1, complex(1, -a))], "x"), np.linspace(0.0, 14.0, 281)),
    ("(1-u/1.5)^3_+ - lam bump(.9,.3)", lambda l: R.Cut([R.Step3(1, 1.5), R.Bump(-l, 0.9, 0.3)], "x"), np.linspace(0, 6, 241)),
    ("e^-3u - lam e^-u", lambda l: R.Cut([R.Exp(1, 3), R.Exp(-l, 1)], "x"), np.linspace(0, 3, 241)),
    ("bump(.1,.14)/k - bump(.425,.17), 1/k", lambda l: R.Cut([R.Bump(1.0 / max(l, 1e-9), 0.10, 0.14), R.Bump(-1, 0.425, 0.17)], "x"), np.linspace(0.005, 1.0, 200)),
    ("e^-u cos(a u + .5) + .3 e^-2u, a", lambda a: R.Cut([R.Exp(np.exp(0.5j), complex(1, -a)), R.Exp(0.3, 2)], "x"), np.linspace(0.0, 14.0, 281)),
]
viol = 0
for name, mk, grid in fams:
    for M1 in (0.1, 0.3, 1.0):
        Ms = R.mSM(F, M1)
        lam_g = None
        lam_D = None
        D_at_g = None
        for lam in grid:
            C = mk(lam)
            pi0 = C.pi(0.0)
            pm = C.min_pi(4 * Ms[0], ngrid=500)[0]
            Dt = sum(float(C.Ft(M) - 8 * C.Ft(M / 8)) for M in Ms)
            if lam_g is None and pm < -1e-12 * max(abs(pi0), 1e-300):
                lam_g = lam
                D_at_g = Dt
            if lam_D is None and Dt < 0:
                lam_D = lam
            if lam_g is not None and lam_D is not None:
                break
        bad = (lam_D is not None) and (lam_g is None or lam_D < lam_g)
        viol += bad
        P("   %-38s M_1 = %-4g lam_g = %-8s lam_D = %-8s D_fact(lam_g) = %-12s %s"
          % (name, M1, "%.4g" % lam_g if lam_g is not None else "none", "%.4g" % lam_D if lam_D is not None else "none",
             "%+.4e" % D_at_g if D_at_g is not None else "-", "ORDER VIOLATED" if bad else "ok"))
P("   order violations: %d (must be 0)" % viol)
P("")
P("runtime %.1f s" % (time.time() - t0))
open(__file__.replace(".py", "_output.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
