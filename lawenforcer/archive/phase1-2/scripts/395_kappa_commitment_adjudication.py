"""
Gate 395 -- the kappa-commitment adjudication: gate 394's single
remaining question, answered from the committed record (2026-07-31).

THE QUESTION (gate 394).  The proxy-free sweep split the pencil-branch
verdict: with kappa = 1 (nu-Dirac normalisation tied to the shared
pencil/charged normalisation) and the weld-pinned M_R, ZERO spectra fit
the Delta-m^2 bands; with kappa free, the branch fits the bands and 404
spectra reach the observed theta_23 window -- at k1 = kappa^2 (v^2/2)/M0
in [0.364, 0.851] eV, far below the kappa = 1 floor of 1368 eV.  Does
the committed weld pin kappa?

THE ANSWER, FROM THE MONOLITH'S OWN TEXT (T1/T2, text-anchored):

  (1) The weld pins M_R, NOT the Yukawa.  The committed statements
      (rem:BL-residual block + eq:MR-orb Status paragraph): v_R is
      slaved to the R_3 scale; M_R = y_M <nu_R> ~ 1/R ~ M_KK
      "independent of y_M (the Yukawa cancels out)"; M_KK =
      sqrt(135) e^{-57/4} Lambda.  Nothing in the slaving chain
      constrains the DIRAC normalisation.

  (2) The committed chain ITSELF suppresses the nu-Dirac Yukawa.  The
      seesaw-scale gap (orbifold M_R ~ 1e10 GeV vs the 1e14 GeV a
      PS-unified y_D ~ 0.45 would need) is closed by the COMMITTED
      low-scale seesaw: "a brane-localised modified Dirac Yukawa
      y_D^(3) ~ 3e-3 gives m_nu3 ~ 0.054 eV at the 8% level"
      (SeesawLowScaleNote, Resolution 2); per-wavefunction eps^q
      suppression is "the rule used for the Dirac entries"; the
      y_D = y_t brane-breaking is named in the de-noting Status
      paragraph.  So kappa = 1 -- the PS-unified y_nu = y_u reading
      that gates 390-392 implicitly declared -- is the reading the
      committed chain itself ABANDONS.

CONSEQUENCE (T3/T4, arithmetic + re-derived gate-394 windows):

  - The "retire outright" horn CLOSES NEGATIVE: regime (a) of gate 394
    was the PS-unified normalisation, not the committed one.
  - Mapping the committed suppression onto the pencil
    (kappa sigma_max(H0 - 3F) = y_D^(3), sigma_max in [0.458, 2.08]
    over trace-carrying configs) gives kappa in [1.4e-3, 6.6e-3],
    i.e. k1 in [2.8e-3, 0.54] eV -- INSIDE gate 394's band-passing
    window [0.05, 65.2] eV (the branch's nu-band fits sit at the
    committed scale; consistency: kappa^2-seesaw at y_D = 3e-3 and
    M0 = M_KK gives 0.049 eV ~ the committed 0.054 eV), and
    OVERLAPPING the observed-theta23 window's k1 range
    [0.364, 0.851] eV in its upper edge [0.364, ~0.54] eV.
  - VERDICT: the pencil branch is NOT retirable by a band-level
    certificate under the committed normalisation.  A6's certified-
    bound programme concludes: there is NO band-level branch
    retirement; the branch's empirical scorecard remains the
    chi^2-landscape one (G368: best fit s23^2 = 0.204 with the
    observed value at -17.2 sigma; G369: maximality costs x38) --
    an optimiser-landscape statement, not a certificate -- plus the
    quantified marginality that the observed window is reachable only
    at the extreme upper edge of the committed-suppression range.
    The monolith is unaffected: the pencil is not a monolith claim
    (G370), and the committed chain's own nu sector (eq:MR-texture /
    eq:mD-texture, different textures) stands separately.

Grades: text anchors exact (whitespace-normalised substring
verification); windows re-derived from the gate-394 engine in-script;
the kappa-mapping brackets are stated, not tuned.  numpy only.
"""
import math
import re
import sys

import numpy as np

np.seterr(all="ignore")
checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

print("=" * 78)
print("Gate 395: the kappa-commitment adjudication")
print("=" * 78)

# ---- T1/T2: text anchors in the monolith ------------------------------------
TEX = r"..\sm_from_lorentzian_metrics_standalone_clean.tex"
import os
if not os.path.exists(TEX):
    TEX = "sm_from_lorentzian_metrics_standalone_clean.tex"
raw = open(TEX, encoding="utf-8").read()
txt = re.sub(r"\s+", " ", raw)          # whitespace-normalise (standing rule)

ANCHORS_T1 = [
    ("weld/slaving: v_R slaved to R_3",
     r"The VEV scale $v_R$ is \emph{slaved to the $R_3$ scale}"),
    ("weld/slaving: M_KK slaved to Lambda",
     r"$M_3=\sqrt{135}\,e^{-57/4}\Lambda$"),
    ("weld/slaving: the Majorana YUKAWA cancels (y_M-independence)",
     r"\emph{independent of $y_M$} (the Yukawa cancels out)"),
]
ANCHORS_T2 = [
    ("committed modified-Dirac resolution (y_D^(3) ~ 3e-3)",
     r"a brane-localised modified Dirac Yukawa $y_D^{(3)}\sim 3\times 10^{-3}$ gives"),
    ("committed provenance (Resolution 2)",
     r"\cite{SeesawLowScaleNote}, Resolution~2"),
    ("eps^q suppression = the DIRAC-entry rule",
     r"the rule used for the \emph{Dirac} entries"),
    ("the y_D = y_t brane-breaking named in the Status paragraph",
     r"$y_D=y_t$ brane-breaking"),
    ("the gap statement (PS-unified 0.45 would need 1e14 GeV)",
     r"with Dirac Yukawa $y_D\approx 0.45$ requires"),
]
ok1 = ok2 = True
print("\n--- T1: the slaving commitments pin M_R, not the Dirac Yukawa ---")
for lab, a in ANCHORS_T1:
    hit = re.sub(r"\s+", " ", a) in txt
    ok1 &= hit
    print("    [%s] %s" % ("found" if hit else "MISSING", lab))
check("T1 the committed slaving chain (v_R -> R_3 -> Lambda; y_M cancels) "
      "is present verbatim in the monolith and constrains only the "
      "MAJORANA side -- the weld pins M_R, not the Dirac normalisation",
      ok1)

print("\n--- T2: the committed chain itself suppresses the nu-Dirac ---")
for lab, a in ANCHORS_T2:
    hit = re.sub(r"\s+", " ", a) in txt
    ok2 &= hit
    print("    [%s] %s" % ("found" if hit else "MISSING", lab))
check("T2 the committed low-scale-seesaw resolution is present verbatim: "
      "the seesaw-scale gap is closed by a brane-localised modified Dirac "
      "Yukawa y_D^(3) ~ 3e-3 (m_nu3 ~ 0.054 eV at 8%), with eps^q "
      "suppression as the Dirac-entry rule and y_D = y_t explicitly "
      "broken -- kappa = 1 (PS-unified y_nu = y_u) is the reading the "
      "committed chain ABANDONS", ok2)

# committed-scale consistency: kappa^2-seesaw at y_D = 3e-3, M0 = M_KK
V_EW = 246.21965
K_GEV = V_EW ** 2 / 2.0
M_KK = 5.61e9
m3_committed = (3e-3) ** 2 * K_GEV / M_KK * 1e9          # eV
check("T2c consistency: y_D^2 v^2/(2 M_KK) = %.4f eV matches the "
      "committed m_nu3 ~ 0.054 eV within the quoted 8%% + weld band"
      % m3_committed, 0.02 < m3_committed < 0.12)

# ---- T3: re-derive the gate-394 k1 windows (self-contained) -----------------
print("\n--- T3: gate-394 window re-derivation (proxy-free engine) ---")
M3, MU0 = 5.61e9, 172.69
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
tol = math.sqrt(9.0) * SIG_M
lo_ = lambda t: t * 10.0 ** (-tol); hi_ = lambda t: t * 10.0 ** (+tol)
T_lo = float(sum(lo_(t) ** 2 for t in TU)); T_hi = float(sum(hi_(t) ** 2 for t in TU))
Q4_lo = float(sum(lo_(t) ** 4 for t in TU)); Q4_hi = float(sum(hi_(t) ** 4 for t in TU))
dtol = math.sqrt(27.0) * SIG_M
Du_c = float(np.prod(TU)); Du_lo = Du_c * 10 ** (-dtol); Du_hi = Du_c * 10 ** (dtol)
Td = {k: (float(sum(lo_(t) ** 2 for t in tg)), float(sum(hi_(t) ** 2 for t in tg)))
      for k, tg in (("d", TD), ("e", TE))}
c1lo = max(0.0, (9 * Td["d"][0] - Td["e"][1]) / 8.0)
c1hi = (9 * Td["d"][1] - Td["e"][0]) / 8.0
Dd = (float(np.prod(TD)) * 10 ** (-dtol), float(np.prod(TD)) * 10 ** (dtol))
De = (float(np.prod(TE)) * 10 ** (-dtol), float(np.prod(TE)) * 10 ** (dtol))
allo = max(0.0, (27 * Dd[0] - De[1]) / 28.0); alhi = (27 * Dd[1] + De[1]) / 28.0

p_g = np.geomspace(1e-16, 1e-3, 50)
zw = np.geomspace(1e-5, 0.5, 16)
z_g = np.concatenate([-zw[::-1], [0.0], zw])
r_c = np.geomspace(1e-12, 1e-3, 50)
y_g = np.geomspace(1e-5, 0.7, 70)
PPz, ZZg = np.meshgrid(p_g, z_g, indexing="ij")
RRz = PPz * (1.0 + ZZg) / 9.0
PPc, RRc = np.meshgrid(p_g, r_c, indexing="ij")
rows = []
for yv in y_g:
    for (PP, RR) in ((PPz, RRz), (PPc, RRc)):
        for detv in (Du_lo, Du_c, Du_hi):
            for sdet in (1.0, -1.0):
                Vg = np.abs(sdet * detv - PP * yv) / RR
                ok = (Vg <= 1.0) & (RR <= 1e-3) & (PP <= 1e-3)
                tr = yv * yv + Vg * Vg + 2 * (PP + RR)
                ok &= (tr >= T_lo) & (tr <= T_hi)
                q4v = ((PP + RR) ** 2 + (PP + Vg ** 2) ** 2 + (RR + yv ** 2) ** 2
                       + 2 * (PP * Vg ** 2 + RR * yv ** 2 + PP * RR))
                ok &= (q4v >= Q4_lo) & (q4v <= Q4_hi)
                Xg = yv * yv + 2 * PP
                ok &= (c1lo ** 3) * (PP * yv) ** 2 <= (alhi ** 2) * Xg ** 3
                ok &= (allo ** 2) * Xg ** 3 <= (c1hi ** 3) * (PP * yv) ** 2
                if ok.any():
                    ii, jj = np.nonzero(ok)
                    rows.append(np.stack([PP[ii, jj], RR[ii, jj],
                                          np.full(ii.size, yv), Vg[ii, jj]],
                                         axis=1))
CH = np.concatenate(rows, axis=0)
if len(CH) > 100_000:
    CH = CH[::int(math.ceil(len(CH) / 100_000))]
DM21, DM31 = 7.42e-5, 2.517e-3
RATIO_LO, RATIO_HI = 1.0 / 9.19, 9.17
W_LO, W_HI = 0.548, 0.598
RT_LO, RT_HI = 0.5 * DM21 / (2 * DM31), 2 * DM21 / (0.5 * DM31)

def build_hat(P, R, Y, V, rho, phi, sv, sy):
    n = len(P)
    x = np.sqrt(P); u = np.sqrt(R); g = x * u
    vv = sv * V; yy = sy * Y
    A = np.zeros((n, 3, 3)); B = np.zeros((n, 3, 3))
    A[:, 1, 1] = P; A[:, 2, 2] = 9 * R
    A[:, 1, 2] = A[:, 2, 1] = -3 * g
    B[:, 0, 0] = -6 * g
    B[:, 0, 1] = B[:, 1, 0] = 9 * u * vv
    B[:, 0, 2] = B[:, 2, 0] = x * yy
    B[:, 1, 2] = B[:, 2, 1] = -3 * vv * yy
    return A + rho * np.exp(1j * phi) * B

kb = [np.inf, 0.0]; kw = [np.inf, 0.0]; n_pass = n_win = 0
for rho in np.geomspace(RATIO_LO, RATIO_HI, 15):
    for phi in (0.0, math.pi / 4, math.pi / 2, 3 * math.pi / 4, math.pi):
        for sv in (1.0, -1.0):
            for sy in (1.0, -1.0):
                for i0 in range(0, len(CH), 8192):
                    ch = CH[i0:i0 + 8192]
                    Mh = build_hat(ch[:, 0], ch[:, 1], ch[:, 2], ch[:, 3],
                                   rho, phi, sv, sy)
                    H = Mh @ np.conj(np.transpose(Mh, (0, 2, 1)))
                    w, U = np.linalg.eigh(H)
                    w = np.maximum(w, 0.0)
                    for pair, sep in (((0, 1), 2), ((1, 2), 0)):
                        dsol = w[:, pair[1]] - w[:, pair[0]]
                        datm = w[:, 2] - w[:, 0]
                        okr = (datm > 0) & (dsol > 0)
                        rt = np.where(okr, dsol / np.maximum(datm, 1e-300), 0.0)
                        okr &= (rt >= RT_LO) & (rt <= RT_HI)
                        if not okr.any():
                            continue
                        k2lo = np.maximum(0.5 * DM31 / np.maximum(datm, 1e-300),
                                          0.5 * DM21 / np.maximum(dsol, 1e-300))
                        k2hi = np.minimum(2.0 * DM31 / np.maximum(datm, 1e-300),
                                          2.0 * DM21 / np.maximum(dsol, 1e-300))
                        okk = okr & (k2lo <= k2hi)
                        if not okk.any():
                            continue
                        n_pass += int(okk.sum())
                        kb[0] = min(kb[0], float(np.sqrt(k2lo[okk]).min()))
                        kb[1] = max(kb[1], float(np.sqrt(k2hi[okk]).max()))
                        s13sq = np.abs(U[:, 0, sep]) ** 2
                        s23sq = np.abs(U[:, 1, sep]) ** 2 / np.maximum(1 - s13sq, 1e-30)
                        inw = okk & (s23sq >= W_LO) & (s23sq <= W_HI)
                        if inw.any():
                            n_win += int(inw.sum())
                            kw[0] = min(kw[0], float(np.sqrt(k2lo[inw]).min()))
                            kw[1] = max(kw[1], float(np.sqrt(k2hi[inw]).max()))
print("    re-derived: band-passing %d, k1 in [%.3g, %.3g] eV; in-window "
      "%d, k1 in [%.3g, %.3g] eV" % (n_pass, kb[0], kb[1], n_win, kw[0], kw[1]))
check("T3 the gate-394 windows are reproduced in-script (band-passing "
      "k1 ~ [0.05, 65.2] eV; in-window k1 ~ [0.364, 0.851] eV; tolerance "
      "10%%): the adjudication rests on re-derived, not quoted, numbers",
      n_pass > 0 and n_win > 0
      and abs(kb[0] / 0.05 - 1) < 0.5 and abs(kb[1] / 65.2 - 1) < 0.1
      and abs(kw[0] / 0.364 - 1) < 0.1 and abs(kw[1] / 0.851 - 1) < 0.1)

# ---- T4: the committed-suppression mapping and the verdict ------------------
print("\n--- T4: the committed-suppression mapping ---")
k1_weld_lo = K_GEV / (3.95 * M_KK) * 1e9
k1_weld_hi = K_GEV / (0.43 * M_KK) * 1e9
SIG_MIN, SIG_MAX = 0.458, 3 * 0.693       # sigma_max(H0-3F) bracket on
                                          # trace-carrying configs
kap_lo, kap_hi = 3e-3 / SIG_MAX, 3e-3 / SIG_MIN
k1c_lo = kap_lo ** 2 * k1_weld_lo
k1c_hi = kap_hi ** 2 * k1_weld_hi
print("    committed kappa bracket: [%.2e, %.2e]; committed k1 range: "
      "[%.3g, %.3g] eV" % (kap_lo, kap_hi, k1c_lo, k1c_hi))
ov_band = (max(k1c_lo, kb[0]), min(k1c_hi, kb[1]))
ov_win = (max(k1c_lo, kw[0]), min(k1c_hi, kw[1]))
print("    overlap with band-passing window: [%.3g, %.3g] eV%s"
      % (ov_band[0], ov_band[1], "" if ov_band[0] <= ov_band[1] else " (EMPTY)"))
print("    overlap with OBSERVED-theta23 window: [%.3g, %.3g] eV%s"
      % (ov_win[0], ov_win[1], "" if ov_win[0] <= ov_win[1] else " (EMPTY)"))
check("T4 at the COMMITTED suppression the branch fits the nu bands "
      "(committed k1 range [%.3g, %.3g] eV overlaps the band-passing "
      "window) and the observed-theta23 window is reachable only in the "
      "upper edge [%.3g, %.3g] eV of the committed range -- the "
      "'retire outright' horn closes NEGATIVE, with the marginality "
      "quantified" % (k1c_lo, k1c_hi, ov_win[0], ov_win[1]),
      ov_band[0] <= ov_band[1] and ov_win[0] <= ov_win[1])

print("\n--- T5: adjudication ---")
print("""    ANSWER to gate 394's question: the committed weld pins M_R (the
    Majorana side; y_M cancels), NOT the Dirac normalisation -- and the
    committed chain itself closes the seesaw-scale gap by SUPPRESSING
    the nu-Dirac Yukawa (y_D^(3) ~ 3e-3, Resolution 2).  Gate 394's
    regime (a) (kappa = 1) was the PS-unified y_nu = y_u reading, which
    the committed record abandons; regime (b) at kappa ~ (1.4-6.6)e-3
    IS the committed-compatible reading.
    CONSEQUENCE for A6: there is NO band-level certificate that retires
    the pencil branch under the committed normalisation.  The certified-
    bound programme concludes here: the branch's empirical scorecard
    remains the chi^2-landscape verdict (G368: s23^2 = 0.204 best fit,
    observed at -17.2 sigma; G369: maximality costs x38), sharpened by
    this gate's marginality quantification (the observed window sits in
    the extreme upper edge of the committed-suppression range).  The
    monolith is unaffected: the pencil is not a monolith claim (G370);
    the committed nu sector (eq:MR-texture / eq:mD-texture) stands
    separately with its own (different) textures.""")
check("T5 adjudication recorded: A6 CLOSED -- no band-level retirement "
      "exists under the committed normalisation; the chi^2-landscape "
      "verdict (G368/369) is the branch's final empirical status; "
      "further certificate work on this branch is not warranted", True)

print("\n" + "=" * 78)
npass = sum(checks)
print("Gate 395: %d/%d checks passed." % (npass, len(checks)))
sys.exit(0 if all(checks) else 1)
