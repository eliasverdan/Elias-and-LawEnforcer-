# Main-session checks of the referee's read of Test GL-JN (11 Nov 2026).
# Standard library only; reads stored numbers, runs no engine. Every input below is copied from a named file.
import json, math, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
P = math.pi

def say(s=""):
    print(s)

say("MAIN-SESSION CHECKS, TEST GL-JN (stored numbers only)")
say()

# ---- 1. The matching formula at C1, frozen convention (numbers: referee_gljn/out/j01_q2_c1_r0_run1_output.txt,
#         equal to gljn/out/S2_c1_it1.json)
Lh, K, B = 0.0084389437, 0.0195603845, 8.130625043e-3
tree, thr, dK1 = -1.571e-08, 7.202815073e-04, 1.022782676e-03
lam0 = 4 * (Lh - K ** 2 / (4 * B)) + tree + thr
lam1 = 4 * (Lh - (K + dK1) ** 2 / (4 * B)) + tree + thr
say("1. lambda(m_R) at C1 from Lam_h, K, B, thresholds (frozen convention M1)")
say("   without dK1 %.9f (stored -0.012581675); with dK1 %.9f (stored -0.017631487)" % (lam0, lam1))
slope = (123.933040 - 122.290004) / (-0.012581675 + 0.017631487)
say("   dM_h/dlambda from the two stored points: %.1f GeV per unit" % slope)
dlam_dlnB = (K + dK1) ** 2 / B
say("   d lambda / d ln B = (K+dK1)^2/B = %.5f  -> dM_h/dlnB = %.2f GeV (B alone)" % (dlam_dlnB, slope * dlam_dlnB))
say("   so 1 %% in B is %.3f GeV, and the 0.29 GeV margin is %.1f %% in B" % (slope * dlam_dlnB * 0.01,
                                                                           0.29 / (slope * dlam_dlnB) * 100))
say()

# ---- 2. The engine's other GW convention (EXT) at C1 (referee's j01: B, dl1, dK1 at m_R)
B2, thr2, dK2 = 8.086185302e-3, 7.074618e-04, 1.009757e-03
lam2 = 4 * (Lh - (K + dK2) ** 2 / (4 * B2)) + tree + thr2
say("2. EXT convention at C1: lambda %.6f (referee -0.017864); M_h shift %.3f GeV (referee 122.213 - 122.290 = -0.077)"
    % (lam2, slope * (lam2 - lam1)))
say()

# ---- 3. The heavy-neutrino threshold: the two closed forms, derived by hand in DISPOSITIONS_GLJN.txt
ynu = 0.458478888617665            # referee j01, own Yukawas of the light state
M3, mR = 7181643240644.526, 4.518e13   # engine's M_3 (S2_c1_it1 output); m_R of the record
L = math.log(M3 ** 2 / mR ** 2)
proj = -ynu ** 4 * L / (32 * P ** 2)
exact = -ynu ** 4 * (L + 1) / (16 * P ** 2)
say("3. N_3 threshold in lambda at C1: L = ln(M_3^2/m_R^2) = %.4f" % L)
say("   projected (M^2 + m^2):          %.4e   (referee's own code, family 3: 5.144e-4)" % proj)
say("   exact (M^2 + 2m^2 - m^4/M^2):   %.4e   (referee's own code: 7.511e-4)" % exact)
say("   missing from the engine:        %.3e -> %+.3f GeV" % (exact - proj, slope * (exact - proj)))
say("   full leading log -y^4 L/(16 pi^2) = %.3e; the engine holds %.0f %% of it"
    % (-ynu ** 4 * L / (16 * P ** 2), 100 * proj / (-ynu ** 4 * L / (16 * P ** 2))))
say("   top-Yukawa target: y_nu^2 ln(m_R/M_3)/(16 pi^2) = %+.3f %%" % (100 * ynu ** 2 * (-L / 2) / (16 * P ** 2)))
for name, M3x in (("X5", 4.166e13), ("A ", 0.4 * 1.32671e14 / math.sqrt(2))):
    Lx = math.log(M3x ** 2 / mR ** 2)
    say("   at %s (M_3 %.3e): exact - projected = %+.2e -> %+.3f GeV (fermion part alone)"
        % (name, M3x, -ynu ** 4 * (Lx + 1) / (16 * P ** 2) + ynu ** 4 * Lx / (32 * P ** 2),
           slope * (-ynu ** 4 * (Lx + 1) / (16 * P ** 2) + ynu ** 4 * Lx / (32 * P ** 2))))
say()

# ---- 4. C2 without the cap (referee S3): f_need at the three vt
v2 = 1.313028e14
say("4. C2: f_need = sqrt2 M_3/v at v = %.6e" % v2)
for tag, M in (("S1 vt", 5.3307e13), ("window's lower edge", 5.3330e13), ("geometric mean", 5.4221e13),
               ("upper edge", 5.6669e13)):
    f = math.sqrt(2) * M / v2
    say("   %-20s M_3 %.4e  f_need %.4f  used/need - 1 = %+.2f %%" % (tag, M, f, 100 * (0.5682 / f - 1)))
say()

# ---- 5. The cancellation in the light mass matrix (referee S4; numbers from ref_nu_c1_it1_quick_run1_output.txt)
say("5. C1: |m^(2)|, |m^(3)| = 0.8779, 0.8795 eV against |sum| 0.0675 eV: factor %.1f" % (0.8778516950053777
                                                                                         / 0.06754887283638854))
say()

# ---- 6. The deeper stationary point of the tuned tree potential (referee Q6), and a lifetime estimate
say("6. Tuned two-field tree potential V = K h^2 (phi^2 - v^2) + Lam_h h^4 + B phi^4 (ln(phi^2/v^2) - 1/2), C1:")
say("   D5 point (phi = v, h = 0):            V = -B/2 v^4        = %.5f v^4" % (-B / 2))
say("   doublet point (phi = 0, h^2 = K v^2/(2 Lam_h) = %.3f v^2): V = -K^2/(4 Lam_h) v^4 = %.5f v^4"
    % (K / (2 * Lh), -K ** 2 / (4 * Lh)))
say("   ratio %.2f. Tree matching lambda = 4(Lam_h - K^2/(4B)) = %.5f < 0 implies K^2/(4 Lam_h) > B > B/2:"
    % ((K ** 2 / (4 * Lh)) / (B / 2), 4 * (Lh - K ** 2 / (4 * B))))
say("   every point of this kind with lambda(m_R) < 0 has the deeper doublet point (the record's DOUBLET-DEEPER).")
say("   Fubini estimate of the bounce action with the matched quartic: 8 pi^2/(3 |lambda|) = %.0f at C1 (-0.01763),"
    % (8 * P ** 2 / (3 * 0.017631487)))
say("   %.0f at A (-0.00524 before dK1; with dK1 about -0.0087: %.0f). Decay over the age of the universe needs"
    % (8 * P ** 2 / (3 * 0.00524), 8 * P ** 2 / (3 * 0.0087)))
say("   an action below about 400. ESTIMATE only: no bounce was computed in the two-field potential.")
say()

# ---- 7. The stored trend points (referee S7) as they stand in its output file
say("7. Trend file (referee_gljn/out/j045_trend_r0_run1_output.txt):")
fn = os.path.join(ROOT, "working", "referee_gljn", "out", "j045_trend_r0_run1_output.txt")
for line in open(fn, encoding="utf-8"):
    if " f3 " in line:
        w = line.split()
        say("   f3 %s a %s k %s M_h %s with dK1 %s" % (w[2].rstrip(":"), w[w.index("a") + 1], w[w.index("k") + 1],
                                                     w[w.index("Mh") + 1], w[w.index("Mh_dK1") + 1]))
