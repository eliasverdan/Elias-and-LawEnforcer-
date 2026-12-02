"""Referee B, check 3 (9 Nov 2026): where g4 = gR falls, the sign of beta_X(m_R) against the start scale Lambda_b,
and the like-for-like analogue of W1's premises (B1 shape-blind start, B3 GW reading) for the X_R quartic.

One-loop throughout (ESTIMATE): one-loop gauge running, the record's one-loop (alpha, beta) system for X_R alone
(verified in r2_beta_functional.py), no portals, no fermions (singlet seesaw: fermion loops are shape-blind, r2 (3)).
Chains:
  PF  = product-form content X_R + X_L + Phi, b = (b4, bR) = (10, 7/3); matching at m_R = 4.518e13 GeV with
        g4 = 0.568090, gR = 0.540755 (W1 REPORT l.193; W1_PROTOCOL l.22-23);
  PQ  = the VA chain of RESULTS_2026-09-24_planck_scale_tests.md (content Phi + X_R only, b = (31/3, 7/3)), P's
        central point: m_R = 3.821e13, Lambda = 1.223e15 GeV, g = 0.5313 (PQ l.345), k_tr = Mbar_Pl = 2.435e18 GeV.
        The record ran two-loop gauge; this one-loop rerun is a calibration against VA's gauge+scalar line
        (results/pl_VA_run_run1_output.txt: beta_X = +8.609e-4 at Lambda, +8.098e-4 at m_R).
Run: py -3.11 -B r3_chain.py > r3_chain_output.txt
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

K = 16 * np.pi ** 2
MPL = 2.435e18


def make_chain(b4, bR, mu0, g40, gR0):
    t0 = np.log(mu0)
    i40, iR0 = 1 / g40 ** 2, 1 / gR0 ** 2

    def gg(t):
        return 1 / (i40 + b4 * (t - t0) / (8 * np.pi ** 2)), 1 / (iR0 + bR * (t - t0) / (8 * np.pi ** 2))
    return gg


def rhs(t, y, gg, nsc=48.0):
    a, b = y
    G4, GR = gg(t)
    an = 22.5 * G4 + 9 * GR
    da = nsc * a * a + 48 * a * b + 12 * b * b + (27 / 32 * G4 ** 2 + 27 / 8 * G4 * GR + 9 / 8 * GR ** 2) - an * a
    db = 24 * a * b + 24 * b * b + 2.25 * G4 * (G4 - GR) - an * b
    return [da / K, db / K]


def run(gg, mu_start, mu_end, a0=0.0, b0=0.0, dense=False, nsc=48.0):
    sol = solve_ivp(rhs, (np.log(mu_start), np.log(mu_end)), [a0, b0], args=(gg, nsc), rtol=1e-11, atol=1e-15,
                    dense_output=dense)
    return sol


# ---------------------------------------------------------------- PQ calibration
ggPQ = make_chain(31 / 3, 7 / 3, 1.223e15, 0.5313, 0.5313)
mR_PQ, L_PQ = 3.821e13, 1.223e15
s = run(ggPQ, MPL, L_PQ)
bL_ = s.y[1, -1]
s2 = run(ggPQ, L_PQ, mR_PQ, *s.y[:, -1])
print("(1) PQ CHAIN, one-loop rerun of VA's gauge+scalar line (record two-loop: +8.609e-4 at Lambda, +8.098e-4 at m_R)")
print(f"    e-folds: Mbar_Pl -> Lambda {np.log(MPL / L_PQ):.3f}, Lambda -> m_R {np.log(L_PQ / mR_PQ):.3f}")
print(f"    from Mbar_Pl: beta_X(Lambda) = {bL_:+.4e}, beta_X(m_R) = {s2.y[1, -1]:+.4e}, alpha(m_R) = {s2.y[0, -1]:+.4e}")
s3 = run(ggPQ, L_PQ, mR_PQ)
print(f"    from Lambda (g4 = gR): beta_X(m_R) = {s3.y[1, -1]:+.4e}   [B's ESTIMATE: about -2e-4]")


def beta_mR(gg, Lb, mR, a0=0.0, nsc=48.0):
    return run(gg, Lb, mR, a0, 0.0, nsc=nsc).y[1, -1]


cross_PQ = np.exp(brentq(lambda x: beta_mR(ggPQ, np.exp(x), mR_PQ), np.log(L_PQ * 1.01), np.log(MPL)))
print(f"    crossover start scale (beta_X(m_R) = 0, Class A): Lambda_b* = {cross_PQ:.3e} GeV"
      f" = Lambda x {cross_PQ / L_PQ:.2f} (ln = {np.log(cross_PQ / L_PQ):.2f} e-folds above Lambda)")

# ---------------------------------------------------------------- PF chain
mR = 4.518e13
ggPF = make_chain(10.0, 7 / 3, mR, 0.568090, 0.540755)
LPF = np.exp(brentq(lambda x: ggPF(x)[0] - ggPF(x)[1], np.log(mR), np.log(MPL)))
print()
print("(2) PRODUCT-FORM CHAIN (X_R + X_L + Phi, one loop, W1's matching at m_R = 4.518e13 GeV)")
print(f"    g4 = gR at Lambda_PF = {LPF:.4e} GeV, {np.log(LPF / mR):.3f} e-folds above m_R; g there = "
      f"{np.sqrt(ggPF(np.log(LPF))[0]):.5f}")
print(f"    from Lambda_PF: beta_X(m_R) = {beta_mR(ggPF, LPF, mR):+.4e}")
print(f"    from Mbar_Pl  : beta_X(m_R) = {beta_mR(ggPF, MPL, mR):+.4e}")
crossA = np.exp(brentq(lambda x: beta_mR(ggPF, np.exp(x), mR), np.log(LPF * 1.01), np.log(MPL)))
print(f"    crossover Class A: Lambda_b* = {crossA:.3e} GeV ({np.log(crossA / LPF):.2f} e-folds above Lambda_PF;"
      f" compare Lambda_PF^2/m_R = {LPF ** 2 / mR:.2e})")
grid = [1.0e16, 3.0e16, 1.0e17, 3.0e17, 1.0e18, 2.435e18]
lamN = [0.0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0]
print("    P1-type reading (sign of beta_X at m_R; '-' = product selected, '+' = entangled), W1's grid:")
print("    Lambda_b    " + "  ".join(f"lN={l:<6g}" for l in lamN))
nprod = 0
for Lb in grid:
    row = []
    for l in lamN:
        bm = beta_mR(ggPF, Lb, mR, a0=l)
        nprod += bm < 0
        row.append(f"{bm:+.2e}")
    print(f"    {Lb:9.3e}  " + "  ".join(row))
print(f"    product selected at {nprod} of {len(grid) * len(lamN)} (Lambda_b, class) cells")
for l in (0.01, 0.1, 1.0):
    try:
        cr = np.exp(brentq(lambda x: beta_mR(ggPF, np.exp(x), mR, a0=l), np.log(LPF * 1.01), np.log(MPL)))
        print(f"    crossover Class B lambda_N = {l}: Lambda_b* = {cr:.3e} GeV")
    except ValueError:
        print(f"    crossover Class B lambda_N = {l}: none in (Lambda_PF, Mbar_Pl)")

# ---------------------------------------------------------------- GW reading (B3) on the X_R subsystem
print()
print("(3) GW READING (all masses zero): running down from Lambda_b, the first of V4(product) = alpha + beta and")
print("    V4(entangled) = alpha + beta/2 to reach zero fixes the flat direction. mu* and the direction per cell.")


def gw(gg, Lb, l, nsc=48.0):
    if l == 0.0:
        # Class A: V4 = 0 identically at Lambda_b; direction decided by the larger one-loop box there (ARGUED: the
        # CW depth scales with the box coefficient B_n; MS-bar constants ignored)
        G4, GR = gg(np.log(Lb))
        bp = 99 / 32 * G4 ** 2 + 9 / 8 * G4 * GR + 9 / 8 * GR ** 2
        be = 63 / 32 * G4 ** 2 + 9 / 4 * G4 * GR + 9 / 8 * GR ** 2
        return Lb, ('prod' if bp > be else 'ent'), 0.0

    def ev_p(t, y, *args):
        return y[0] + y[1]

    def ev_e(t, y, *args):
        return y[0] + 0.5 * y[1]
    ev_p.terminal = ev_e.terminal = True
    sol = solve_ivp(rhs, (np.log(Lb), np.log(1e2)), [l, 0.0], args=(gg, nsc), rtol=1e-11, atol=1e-15,
                    events=(ev_p, ev_e))
    tp = sol.t_events[0][0] if len(sol.t_events[0]) else -np.inf
    te = sol.t_events[1][0] if len(sol.t_events[1]) else -np.inf
    if tp == -np.inf and te == -np.inf:
        return None, 'none', 0.0
    tstar = max(tp, te)
    bstar = sol.y_events[0][0][1] if tp >= te else sol.y_events[1][0][1]
    return np.exp(tstar), ('prod' if tp >= te else 'ent'), bstar


print("    Lambda_b    " + "  ".join(f"lN={l:<9g}" for l in lamN))
for Lb in grid + [30 * mR]:
    cells = []
    for l in lamN:
        ms, d, bs = gw(ggPF, Lb, l)
        cells.append(f"{d:4s}{(ms / mR if ms else 0):8.2g}")
    print(f"    {Lb:9.3e}  " + "  ".join(cells) + "   (entries: direction, mu*/m_R)")


def lam_for_mustar(Lb, target, nsc=48.0):
    def f(x):
        ms, d, _ = gw(ggPF, Lb, np.exp(x), nsc)
        return np.log(ms) - np.log(target)
    return np.exp(brentq(f, np.log(1e-5), np.log(2.0)))


for Lb in (30 * mR, 1e16, MPL):
    for nsc, tag in ((48.0, 'X_R-only norm'), (96.0, '20-field norm, crude')):
        try:
            l1 = lam_for_mustar(Lb, mR, nsc)
            ms, d, bs = gw(ggPF, Lb, l1, nsc)
            l2 = lam_for_mustar(Lb, mR / 2.7, nsc)
            print(f"    Lambda_b = {Lb:.3e} ({tag}): mu* = m_R needs lambda_N = {l1:.4f} (direction {d},"
                  f" beta(mu*) = {bs:+.2e}); mu* = m_R/2.7 (W1's v ~ 2.7 mu*) needs {l2:.4f}")
        except ValueError as e:
            print(f"    Lambda_b = {Lb:.3e} ({tag}): no root ({e})")
