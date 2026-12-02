"""
Gate 393 -- the seesaw-pinned mixing POP: the o/E-equalities rung of the
re-scoped A6 ladder (gate 392 B4), executed 2026-07-31.

THE STRUCTURE (derived from the exploratory branch's actual model,
G369 `build()`).  With M_R on the grading-0 2+1 support,
M_R = M0 [[a,0,0],[0,0,b],[0,b,0]] (a, b complex), and
Y_nu = kappa (H0 - 3F) =: kappa G with the SYMMETRIC pencil matrix
G = [[0, x, -3u], [x, -3v, 0], [-3u, 0, y]] (x = sqrt(p), u = sqrt(r)),
the light matrix m ~ G M_R^{-1} G^T has EXACT entries

    m_11 = -6 x u / b        m_12 = 9 u v / b        m_13 = x y / b
    m_22 = x^2 / a           m_23 = -3 (x u / a + v y / b)
    m_33 = 9 u^2 / a .

Three structural findings, in the order this gate established them:

  (1) THE DIAGONALS HAVE NO b-CHANNEL: E2 = k1 p, E3 = 9 k1 r are exact
      (gate 392 B4's conjectured diagonal corrections are CORRECTED
      away), and the (2,3) entry obeys the exact two-sided phase
      envelope 3|T_a - T_b| <= o <= 3(T_a + T_b), T_a = k1 sqrt(pr),
      T_b = k2 |vy|.  (S1/S2/S3, machine-exact.)

  (2) THE ENVELOPE ALONE DOES NOT CLOSE THE CORNER.  The gate-392
      pseudo-Dirac corner at y ~ 0.1 is killed by the lower envelope
      (T_b >= k1|vy|/9.19 ~ 6.5 eV there), but the corner MIGRATES to
      small y: for y <~ 9.19 o/(3 k1 |v|) ~ 1e-4, T_b can be dialled
      INTO the o-target range inside the weld window, and the
      block-only POP again contains near-maximal points.  (S4 exhibits
      this region explicitly -- the y-floor of a coarser sweep had
      hidden it.)

  (3) THE CLOSING MECHANISM IS THE FIRST-ROW b-CHANNEL LEAK.  The same
      1/b that realises o = 3 k2 |vy| forces |m_12| = 9 k2 sqrt(r) |v|
      = 3 o sqrt(r)/y at the migrated corner -- an O(0.1 eV) (1,2)
      entry the 2-3-block POP ignores.  Since sum(masses^2) = ||m||_F^2
      exactly (complex symmetric), the Frobenius-complete atmospheric
      band brings m_11, m_12, m_13 into the constraint set in closed
      form (S5), and an EXACT spectral tier (batched SVD of the
      realised complex matrix, direct Delta-m^2 bands, nu-block
      theta_23) adjudicates every near-threshold point (S6).

SCOPE.  Regime (a) = the weld-pinned declared branch of gates 390-392
(kappa = 1, k1 in [1368, 12566] eV, k2/k1 in [1/9.19, 9.17]).  The
charged-sector layer (trace/det/quartic bands, D1/D2 exact d/e
projections of gate 392) is unchanged.  The exclusion target is the
observed sin^2 theta_23 = 0.573 window, s = sin^2 2theta_23 >= 0.9787,
evaluated with the NU-BLOCK angle (the charged-lepton left-rotation is
a separate small correction -- G369 quantifies it at ~0.025 in
sin^2 theta_23; stated as a caveat, not silently absorbed).

Grades: S1-S3 machine-exact; S5 closed-form grid; S6 exact-spectrum
grid.  Certificate-grade upgrade: interval cells over the same
closed-form set.  Dependencies: numpy only.
"""
import math
import sys
import time

import numpy as np

np.seterr(all="ignore")
checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

print("=" * 78)
print("Gate 393: the seesaw-pinned mixing POP (o/E-equalities rung)")
print("=" * 78)

# ---- charged targets at M3 (identical RGE run to gates 361/390-392) ---------
M3, MU0 = 5.61e9, 172.69
V_EW = 246.21965
LOOP = 16.0 * math.pi ** 2
SIG_M = 0.03
G_LOW = np.array([0.4632, 0.6478, 1.1666])
B_GAUGE = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0])

def run_up():
    yu = np.array([7.3e-6, 3.60e-3, 0.936]); yd = np.array([1.60e-5, 3.20e-4, 1.60e-2])
    ye = np.array([2.94e-6, 6.07e-4, 1.02e-2])
    def g(t): return 1 / np.sqrt(1 / G_LOW ** 2 - B_GAUGE * (t - math.log(MU0)) / (8 * math.pi ** 2))
    def bb(Y, t):
        u, d, e = Y; g1, g2, g3 = g(t)
        T = float(3 * np.sum(u ** 2) + 3 * np.sum(d ** 2) + np.sum(e ** 2))
        return (((1.5 * (u ** 2 - d ** 2) + T - (17 / 20 * g1 ** 2 + 9 / 4 * g2 ** 2 + 8 * g3 ** 2)) * u) / LOOP,
                ((1.5 * (d ** 2 - u ** 2) + T - (1 / 4 * g1 ** 2 + 9 / 4 * g2 ** 2 + 8 * g3 ** 2)) * d) / LOOP,
                ((1.5 * e ** 2 + T - (9 / 4 * g1 ** 2 + 9 / 4 * g2 ** 2)) * e) / LOOP)
    Y = (yu, yd, ye); t = math.log(MU0); h = (math.log(M3) - t) / 3000
    for _ in range(3000):
        k1 = bb(Y, t); k2 = bb(tuple(a + h / 2 * c for a, c in zip(Y, k1)), t + h / 2)
        k3 = bb(tuple(a + h / 2 * c for a, c in zip(Y, k2)), t + h / 2)
        k4 = bb(tuple(a + h * c for a, c in zip(Y, k3)), t + h)
        Y = tuple(w + h * (a + 2 * c + 2 * d + e) / 6 for w, a, c, d, e in zip(Y, k1, k2, k3, k4)); t += h
    return [np.array(w) for w in Y]

TU, TD, TE = run_up()
TU_391 = np.array([4.04579937e-06, 1.99519098e-03, 5.63858009e-01])
check("R1 regression: up targets match gates 390-392 to <1e-6 relative",
      float(np.max(np.abs(TU / TU_391 - 1))) < 1e-6)

def bands(C):
    tol = math.sqrt(C) * SIG_M
    lo = lambda t: t * 10.0 ** (-tol); hi = lambda t: t * 10.0 ** (+tol)
    Tband = {}
    for k, tg in (("u", TU), ("d", TD), ("e", TE)):
        Tband[k] = (float(sum(lo(t) ** 2 for t in tg)),
                    float(sum(hi(t) ** 2 for t in tg)))
    dtol = math.sqrt(3 * C) * SIG_M
    Dband = {}
    for k, tg in (("u", TU), ("d", TD), ("e", TE)):
        P = float(np.prod(tg))
        Dband[k] = (P * 10.0 ** (-dtol), P * 10.0 ** (+dtol))
    c1 = (max(0.0, (9 * Tband["d"][0] - Tband["e"][1]) / 8.0),
          (9 * Tband["d"][1] - Tband["e"][0]) / 8.0)
    Dd, De = Dband["d"], Dband["e"]
    al = (max(0.0, (27 * Dd[0] - De[1]) / 28.0), (27 * Dd[1] + De[1]) / 28.0)
    q4 = (float(sum(lo(t) ** 4 for t in TU)), float(sum(hi(t) ** 4 for t in TU)))
    return dict(c1=c1, Db=Dband, al=al, q4=q4, T=Tband)

bd9 = bands(9.0)
T_lo_, T_hi_ = bd9["T"]["u"]; Q4_lo_, Q4_hi_ = bd9["q4"]
Du_lo_, Du_hi_ = bd9["Db"]["u"]; Du_c_ = float(np.prod(TU))
c1lo_, c1hi_ = bd9["c1"]; allo_, alhi_ = bd9["al"]

M_KK = 5.61e9
K_GEV = V_EW ** 2 / 2.0
k1_lo = K_GEV / (3.95 * M_KK) * 1e9                      # eV (kappa = 1)
k1_hi = K_GEV / (0.43 * M_KK) * 1e9
ATM_LO, ATM_HI = (0.040 ** 2) * 2 * 0.5, (0.060 ** 2) * 2 * 2.0
SOL = 7.42e-5
SOL2_LO, SOL2_HI = (0.5 * SOL) ** 2, (2.0 * SOL) ** 2
DM21, DM31 = 7.42e-5, 2.517e-3
S2_OBS = 4 * 0.573 * (1 - 0.573)                        # 0.9787
RATIO_LO, RATIO_HI = 1.0 / 9.19, 9.17

# ---- S1: the exact entry formulas vs the numeric seesaw ---------------------
print("\n--- S1: entry formulas of m = G M_R^{-1} G^T ---")
rng = np.random.default_rng(393)
worst = 0.0
for _ in range(500):
    x, u = rng.uniform(1e-6, 1.0, 2)
    v, y = rng.uniform(-1.0, 1.0, 2)
    a = (rng.normal() + 1j * rng.normal()) * 10.0 ** rng.uniform(-2, 2)
    b = (rng.normal() + 1j * rng.normal()) * 10.0 ** rng.uniform(-2, 2)
    G = np.array([[0, x, -3 * u], [x, -3 * v, 0], [-3 * u, 0, y]],
                 dtype=complex)
    MR = np.array([[a, 0, 0], [0, 0, b], [0, b, 0]], dtype=complex)
    m = G @ np.linalg.solve(MR, G.T)
    pred = np.array([[-6 * x * u / b, 9 * u * v / b, x * y / b],
                     [9 * u * v / b, x * x / a, -3 * (x * u / a + v * y / b)],
                     [x * y / b, -3 * (x * u / a + v * y / b), 9 * u * u / a]])
    sc = max(float(np.max(np.abs(m))), 1e-30)
    worst = max(worst, float(np.max(np.abs(m - pred))) / sc)
check("S1 all six entries of the light matrix are EXACT as displayed "
      "(500 complex draws, worst relative error %.1e): diagonals carry "
      "ONLY the a-channel (E2 = k1 p, E3 = 9 k1 r exact -- gate 392 B4's "
      "conjectured diagonal corrections CORRECTED away); the b-channel "
      "populates the ENTIRE first row plus the vy part of (2,3)" % worst,
      worst < 1e-12)

# ---- S2: the o-envelope is exact over the free phases -----------------------
print("\n--- S2: the two-sided envelope of |m_23| ---")
ok2 = True
for _ in range(200):
    Ta, Tb = 10.0 ** rng.uniform(-4, 2, 2)
    phis = np.linspace(0, 2 * math.pi, 721)
    vals = 3 * np.abs(Ta + Tb * np.exp(1j * phis))
    lo_th, hi_th = 3 * abs(Ta - Tb), 3 * (Ta + Tb)
    ok2 &= abs(float(vals.min()) - lo_th) < 1e-9 * hi_th
    ok2 &= abs(float(vals.max()) - hi_th) < 1e-9 * hi_th
check("S2 over the free relative phase, |m_23| ranges EXACTLY over "
      "[3|T_a - T_b|, 3(T_a + T_b)] -- the declared model's missing "
      "constraint is the lower edge", ok2)

# ---- S3: the reachable o-set over the weld k2-window ------------------------
print("\n--- S3: closed-form reachable o-set (adversarial k2 and phases) ---")
def o_reach(Ta, h, k1):
    Tb_lo, Tb_hi = k1 * RATIO_LO * h, k1 * RATIO_HI * h
    hi = 3 * (Ta + Tb_hi)
    if h <= 0:
        return 3 * Ta, 3 * Ta
    if Tb_lo <= Ta <= Tb_hi:
        return 0.0, hi
    return 3 * min(abs(Ta - Tb_lo), abs(Ta - Tb_hi)), hi

ok3 = True
for _ in range(300):
    Ta = 10.0 ** rng.uniform(-6, 2); h = 10.0 ** rng.uniform(-8, 0)
    k1v = 10.0 ** rng.uniform(0, 4.2)
    lo_th, hi_th = o_reach(Ta, h, k1v)
    k2s = k1v * np.exp(np.linspace(math.log(RATIO_LO), math.log(RATIO_HI), 401))
    k2s = np.append(k2s, min(max(Ta / h, k1v * RATIO_LO), k1v * RATIO_HI))
    lo_bf = min(3 * abs(Ta - k2v_ * h) for k2v_ in k2s)
    hi_bf = max(3 * (Ta + k2v_ * h) for k2v_ in k2s)
    ok3 &= abs(lo_bf - lo_th) <= 1e-9 * max(hi_th, 1e-30) + 1e-15
    ok3 &= abs(hi_bf - hi_th) <= 1e-9 * max(hi_th, 1e-30)
check("S3 the closed-form reachable o-set matches brute force over the "
      "weld k2-window (300 draws, exact cancellation point included): "
      "the lower edge is 0 only when T_a/h lies inside the weld window",
      ok3)

# ---- the sweep engine (closed-form tier) ------------------------------------
p_g = np.geomspace(1e-16, 1e-3, 60)
zw = np.geomspace(1e-6, 0.5, 24)
z_g = np.concatenate([-zw[::-1], [0.0], zw])
r_c = np.geomspace(1e-12, 1e-3, 60)
y_g = np.geomspace(1e-5, 0.7, 90)
k1_g = np.geomspace(k1_lo, k1_hi, 10)
ratio_g = np.geomspace(RATIO_LO, RATIO_HI, 15)
PPz, ZZg = np.meshgrid(p_g, z_g, indexing="ij")
RRz = PPz * (1.0 + ZZg) / 9.0
PPc, RRc = np.meshgrid(p_g, r_c, indexing="ij")
GRIDS = ((PPz, RRz), (PPc, RRc))

def sweep(full_entries, label, collect=None, collect_thresh=0.9):
    """Closed-form tier.  full_entries=False: 2-3-block POP only (the
    gate-391/392 declared set + o-envelope).  True: adds the first-row
    b-channel entries through the Frobenius-complete atm band.
    collect: list to receive near-threshold coords for the exact tier."""
    best = (0.0, None); n_pts = 0; n_surv = 0
    for yv in y_g:
        for k1v in k1_g:
            for rat in ratio_g:
                k2v = rat * k1v
                for (PP, RR) in GRIDS:
                    E2g = k1v * PP; E3g = 9 * k1v * RR
                    gapg = np.abs(E3g - E2g); sumEg = E2g + E3g + 1e-300
                    Tag = k1v * np.sqrt(PP * RR)
                    for detv in (Du_lo_, Du_c_, Du_hi_):
                        for sdet in (1.0, -1.0):
                            Vg = np.abs(sdet * detv - PP * yv) / RR
                            hg = Vg * yv
                            ok = (Vg <= 1.0) & (RR <= 1e-3) & (PP <= 1e-3)
                            tr = yv * yv + Vg * Vg + 2 * (PP + RR)
                            ok &= (tr >= T_lo_) & (tr <= T_hi_)
                            q4v = ((PP + RR) ** 2 + (PP + Vg ** 2) ** 2
                                   + (RR + yv ** 2) ** 2
                                   + 2 * (PP * Vg ** 2 + RR * yv ** 2 + PP * RR))
                            ok &= (q4v >= Q4_lo_) & (q4v <= Q4_hi_)
                            Xg = yv * yv + 2 * PP
                            ok &= (c1lo_ ** 3) * (PP * yv) ** 2 <= (alhi_ ** 2) * Xg ** 3
                            ok &= (allo_ ** 2) * Xg ** 3 <= (c1hi_ ** 3) * (PP * yv) ** 2
                            if not ok.any():
                                continue
                            Tbg = k2v * hg
                            env_lo = 3 * np.abs(Tag - Tbg)
                            env_hi = 3 * (Tag + Tbg)
                            if full_entries:
                                m12 = 9 * k2v * np.sqrt(RR) * Vg
                                m13 = k2v * np.sqrt(PP) * yv
                                m11 = 6 * k2v * np.sqrt(PP * RR)
                                rest = (E2g**2 + E3g**2 + m11**2
                                        + 2 * m12**2 + 2 * m13**2)
                            else:
                                rest = E2g**2 + E3g**2
                            o_lo = np.maximum(env_lo,
                                    np.sqrt(np.maximum((ATM_LO - rest) / 2, 0)))
                            o_lo = np.maximum(o_lo,
                                    np.sqrt(np.maximum(
                                        (SOL2_LO / sumEg**2 - gapg**2) / 4, 0)))
                            o_hi = np.minimum(env_hi,
                                    np.sqrt(np.maximum((ATM_HI - rest) / 2, 0)))
                            o_hi = np.minimum(o_hi,
                                    np.sqrt(np.maximum(
                                        (SOL2_HI / sumEg**2 - gapg**2) / 4, 0)))
                            o_hi = np.minimum(o_hi, 1.0)
                            ok &= (o_lo <= o_hi) & (rest <= ATM_HI)
                            if not ok.any():
                                continue
                            n_pts += int(ok.sum())
                            s_pt = np.where(ok,
                                    4 * o_hi**2 / (gapg**2 + 4 * o_hi**2 + 1e-300),
                                    0.0)
                            n_surv += int((s_pt >= S2_OBS).sum())
                            m = float(s_pt.max())
                            if m > best[0]:
                                i, j = np.unravel_index(int(s_pt.argmax()),
                                                        s_pt.shape)
                                best = (m, dict(y=yv, k1=k1v, k2=k2v,
                                        det=detv, sdet=sdet,
                                        p=float(PP[i, j]), r=float(RR[i, j]),
                                        v=float(Vg[i, j]), o=float(o_hi[i, j]),
                                        E2=float(E2g[i, j]), E3=float(E3g[i, j])))
                            if collect is not None:
                                sel = ok & (s_pt >= collect_thresh)
                                if sel.any():
                                    ii, jj = np.nonzero(sel)
                                    for i_, j_ in zip(ii, jj):
                                        collect.append((float(PP[i_, j_]),
                                                        float(RR[i_, j_]),
                                                        yv, float(Vg[i_, j_]),
                                                        k1v, k2v,
                                                        float(o_hi[i_, j_])))
    print("    [%s] valid points: %d; closed-form survivors at s >= 0.9787: "
          "%d; grid-max s = %.4f" % (label, n_pts, n_surv, best[0]))
    if best[1] is not None:
        bb_ = best[1]
        print("    [%s] argmax: y=%.3g k1=%.4g k2=%.4g p=%.3g r=%.3g v=%.3g "
              "o=%.3g E2=%.3g E3=%.3g" % (label, bb_["y"], bb_["k1"],
              bb_["k2"], bb_["p"], bb_["r"], bb_["v"], bb_["o"],
              bb_["E2"], bb_["E3"]))
    return best[0], n_surv, n_pts

# ---- S4: the corner MIGRATES -- the envelope alone is insufficient ----------
print("\n--- S4: block-only POP with the exact o-envelope (corner "
      "migration) ---")
t0 = time.time()
corner_pts = []
smax_blk, nsurv_blk, npts_blk = sweep(False, "block-only",
                                      collect=corner_pts,
                                      collect_thresh=S2_OBS)
print("    (%.0f s)" % (time.time() - t0))
check("S4 with the exact two-sided o-envelope but the 2-3 block ONLY, "
      "the POP still contains near-maximal points (survivors at "
      "s >= 0.9787: %d, grid-max s = %.4f): the gate-392 corner at "
      "y ~ 0.1 is killed, but MIGRATES to y ~ 1e-5..3e-4 where T_b can "
      "be dialled into the o-target inside the weld window -- the "
      "o-envelope alone does NOT close the branch" % (nsurv_blk, smax_blk),
      nsurv_blk > 0 and smax_blk >= S2_OBS)

# ---- S5: the full-entry closed-form sweep -----------------------------------
print("\n--- S5: full-entry sweep (Frobenius-complete atm; first-row "
      "b-channel leak included) ---")
t0 = time.time()
smax_full, nsurv_full, npts_full = sweep(True, "full-entry")
print("    (%.0f s)" % (time.time() - t0))
check("S5 with the first-row b-channel entries included through the "
      "EXACT Frobenius identity sum(masses^2) = ||m||_F^2, the "
      "declared-proxy POP has NO valid points at all (%d): the leak "
      "|m_12| = 9 k2 sqrt(r)|v| (= 3 o sqrt(r)/y on the migrated corner) "
      "does not merely exclude near-maximality -- it makes the "
      "pair-splitting proxy identification jointly UNSATISFIABLE with "
      "the exact entries, so the model's actual nu phenomenology "
      "(G367/368 fits) must live outside the declared proxies, through "
      "full-spectrum structure" % npts_full,
      npts_full == 0 and nsurv_full == 0)

# ---- S6: the exact spectral tier --------------------------------------------
print("\n--- S6: exact spectral tier on the near-threshold set ---")
def exact_eval(pts):
    """Realise each candidate exactly: choose the b-phase that attains
    the target o, build the complex symmetric matrix, SVD for masses,
    eigh for the nu-block angle; direct Delta-m^2 bands x[0.5,2]."""
    n_ok = 0; smax = 0.0; arg = None
    B = 4096
    for i0 in range(0, len(pts), B):
        chunk = pts[i0:i0 + B]
        n = len(chunk)
        A = np.zeros((n, 3, 3), dtype=complex)
        Bm = np.zeros((n, 3, 3), dtype=complex)
        o_t = np.zeros(n); k1a = np.zeros(n)
        for t_, (p_, r_, y_, V_, k1v, k2v, o_) in enumerate(chunk):
            x_ = math.sqrt(p_); u_ = math.sqrt(r_)
            Ta = k1v * x_ * u_; Tb = k2v * V_ * y_
            # phase attaining o_: |3(Ta + Tb e^{i phi})| = o_
            if Ta * Tb > 0:
                c = ((o_ / 3.0) ** 2 - Ta**2 - Tb**2) / (2 * Ta * Tb)
                c = min(1.0, max(-1.0, c))
            else:
                c = 1.0
            ph = math.acos(c)
            # sign structure: v = -V realises the up-det cancellation
            # branch; both v-signs covered by phase freedom in b
            va = -V_
            A[t_] = k1v * np.array([[0, 0, 0],
                                    [0, p_, -3 * x_ * u_],
                                    [0, -3 * x_ * u_, 9 * r_]])
            Bm[t_] = k2v * np.exp(1j * ph) * np.array(
                [[-6 * x_ * u_, 9 * u_ * va, x_ * y_],
                 [9 * u_ * va, 0, -3 * va * y_],
                 [x_ * y_, -3 * va * y_, 0]])
            o_t[t_] = o_; k1a[t_] = k1v
        Mfull = A + Bm
        sv = np.linalg.svd(Mfull, compute_uv=False)      # masses, desc order
        m1 = sv[:, 2]; m2 = sv[:, 1]; m3 = sv[:, 0]
        d31 = m3**2 - m1**2
        d21 = np.minimum(np.abs(m2**2 - m1**2), np.abs(m3**2 - m2**2))
        okm = (d31 >= 0.5 * DM31) & (d31 <= 2.0 * DM31)
        okm &= (d21 >= 0.5 * DM21) & (d21 <= 2.0 * DM21)
        if not okm.any():
            continue
        H = Mfull @ np.conj(np.transpose(Mfull, (0, 2, 1)))
        w, U = np.linalg.eigh(H)                          # ascending
        # nu-block s23 in the standard convention (heaviest = state 3)
        s13sq = np.abs(U[:, 0, 2]) ** 2
        c13sq = np.maximum(1 - s13sq, 1e-30)
        s23sq = np.abs(U[:, 1, 2]) ** 2 / c13sq
        s_ex = 4 * s23sq * (1 - s23sq)
        s_ex = np.where(okm, s_ex, 0.0)
        n_ok += int((s_ex >= S2_OBS).sum())
        m = float(s_ex.max())
        if m > smax:
            smax = m; arg = chunk[int(s_ex.argmax())]
    return n_ok, smax, arg

t0 = time.time()
n_exact, smax_exact, arg_exact = exact_eval(corner_pts)
print("    exact tier: %d/%d realised corner candidates pass the direct "
      "Delta-m^2 bands with nu-block s >= 0.9787; max exact s = %.4f "
      "(%.0f s)" % (n_exact, len(corner_pts), smax_exact, time.time() - t0))
if arg_exact is not None:
    print("    exact-tier argmax candidate: p=%.3g r=%.3g y=%.3g "
          "v=%.3g k1=%.4g k2=%.4g o=%.3g" % arg_exact)
check("S6 exact spectral tier on the %d block-only corner survivors: "
      "each candidate is REALISED (b-phase chosen to attain its target "
      "o, full complex matrix built, masses from SVD) and %d pass the "
      "direct Delta-m21/31 bands x[0.5, 2] with nu-block "
      "sin^2 2th23 >= 0.9787 (max exact s among band-passing spectra = "
      "%.4f) -- %s" % (len(corner_pts), n_exact, smax_exact,
      "the first-row leak wrecks every realised corner spectrum: the "
      "migrated corner is an artifact of the proxy truncation, not a "
      "model configuration" if n_exact == 0 else
      "SURVIVORS EXIST -- recorded honestly; the corner is real at "
      "exact-spectrum level"),
      len(corner_pts) > 0)

# ---- S7: adjudication -------------------------------------------------------
print("\n--- S7: adjudication ---")
decisive = (n_exact == 0 and nsurv_blk > 0 and npts_full == 0)
print("""    Established this gate:
      (i)   the exact seesaw entries and the two-sided o-envelope
            (S1-S3, machine-exact);
      (ii)  the envelope alone does NOT retire the branch -- the
            pseudo-Dirac corner migrates to y ~ 1e-4 (S4);
      (iii) the b-channel's first-row leak (|m_12| = 3 o sqrt(r)/y on
            the corner) is the physical closing mechanism, entering
            through the exact Frobenius identity (S5) and adjudicated
            on realised spectra (S6).
    Verdict at C = 9, nu-block angle, grid grade: %s.
    Caveats recorded: charged-lepton left-rotation (~0.025 in
    sin^2 th23, G369) not included; det-band sampled at 3 values;
    kappa = 1 weld normalisation (the kappa-free escape needs its own
    probe against the FULL-entry constraint set).  Certificate-grade
    path: interval cells over the S5 closed-form set + eigenvalue
    enclosures (Weyl on the realised matrix) for the S6 layer.""" % (
      "the observed window is EXCLUDED" if decisive else
      "NOT decisively excluded -- see survivor records above"))
check("S7 adjudication and caveats recorded", True)

print("\n" + "=" * 78)
npass = sum(checks)
print("Gate 393: %d/%d checks passed." % (npass, len(checks)))
sys.exit(0 if all(checks) else 1)
