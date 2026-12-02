"""V2 item 2 (U3-d): paper H's lock y_t = g sqrt(2/3) and the mismatch n = 0.741.

(a) Positive control: reproduce H's y_t(Lambda) = 0.4015 from y_t(M_KK) = 0.5639 with H's displayed
    PS beta (script 419 beta_y) and H's n^2 = 0.5486 from H's closed form eq. (n2).
(b) Physics check with explicit matrices (independent of script 419): one PS family, top only
    (Y = h * y on the 3 quark colours of the up row), spectral kinetic c4 * 4 tr(dY^dag dY) and quartic
    c4 * 4 tr(Y^dag Y)^2, c4 = 1/(16 g^2). In the SM normalisation (canonical complex h, K = |dh|^2,
    m = y v/sqrt2) unit norm needs y_S^2 = 4 g^2/3 (CCM/RS 2g/sqrt3). In H's normalisation
    (v^T (2G) v = 1, i.e. K = (1/2)|dphi|^2, phi = sqrt2 h) the same physics reads y_H^2 = 2 g^2/3.
(c) Consistent n: anchors are SM-normalised (0.936 at M_t, SM RGEs); n_consistent = y_S(Lambda)/y_S,lock.
(d) The quartic formula lambda = b/(2 g^2) is form-invariant under (y, lambda) -> (sqrt2 y, 4 lambda);
    so exactly one of H's two band endpoints is in the other convention. Report both cases.
Controls (must fail): a wrong normalisation (v^T G v = 1 taken as H's) must NOT reproduce H's lock;
    H's mixed n must NOT equal the consistent n.
"""
import math
import numpy as np

out = []


def p(s=""):
    print(s)
    out.append(s)


PI = math.pi
g = 0.664
LOOP = 16 * PI**2
LSPAN = math.log(7.445e14 / 5.61e9)
gL = gR = 0.570


def beta(y):
    return y * (8 * y * y - 11.25 * g**2 - 2.25 * gL**2 - 2.25 * gR**2) / LOOP


def run_up(y0, n=4000):
    y, h = y0, LSPAN / n
    for _ in range(n):
        k1 = beta(y); k2 = beta(y + h / 2 * k1); k3 = beta(y + h / 2 * k2); k4 = beta(y + h * k3)
        y += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return y


yt_L = run_up(0.5639)
rho = yt_L / 0.5639
p("(a) PS run-up of y_t from 0.5639 at M_KK with H's displayed beta: y_t(Lambda) = %.4f (H: 0.4015)" % yt_L)
# H's closed form n^2 with all sectors (script 419 anchors at M_KK times rho)
yu = np.array([7.3e-6, 3.60e-3, 0.5639 / 0.936 * 0.936])  # third entry replaced below
# use only third generation dominant + small entries (as script 419: other sectors scaled by rho)
yu3, yd3, ye3, ynu3 = yt_L, 1.6e-2 * 0.5639 / 0.936 * rho, 1.02e-2 * 0.5639 / 0.936 * rho, 3.0e-3 * rho
# NOTE: script 419 runs yd, ye with SM RGEs to M_KK; their exact values hardly matter (squares < 1e-3)
P = (3 * yu3 + ynu3) / 4; Q = (3 * yd3 + ye3) / 4
n2_H = (2 / g**2) * (P**2 + Q**2) + (3 / (8 * g**2)) * ((yu3 - ynu3)**2 + (yd3 - ye3)**2)
p("    H's closed-form n^2 at these anchors = %.4f (H prints 0.5486), n = %.4f (H: 0.741)" % (n2_H, math.sqrt(n2_H)))
p("    pure-top check: n^2 = 3 y^2/(2 g^2) = %.4f ; y_lock^H = g sqrt(2/3) = %.4f ; ratio %.4f"
  % (3 * yt_L**2 / (2 * g**2), g * math.sqrt(2 / 3), yt_L / (g * math.sqrt(2 / 3))))
p("")

# (b) explicit matrices: one family, top only. Real coordinate x along the neutral direction.
c4 = 1 / (16 * g**2)          # = F0/(8 pi^2) with F0 = pi^2/(2 g^2)
ncol = 3


def Yblock(x, y):
    # up row: 3 colours, Dirac block Y = x * y * 1_3 (x real coordinate, dY/dx = y 1_3)
    return x * y * np.eye(ncol)


def G_kin(y):
    dY = Yblock(1.0, y)
    return c4 * 4 * np.trace(dY.conj().T @ dY).real     # K = G xdot^2 for the real coordinate x


def quartic_coef(y):
    Y = Yblock(1.0, y)
    YY = Y.conj().T @ Y
    return c4 * 4 * np.trace(YY @ YY).real               # V4 = coef * x^4


# SM normalisation: x = Re h_complex... the complex field h has K = G |hdot|^2; canonical complex: G = 1.
yS = math.sqrt(4 * g**2 / 3)
p("(b) explicit spectral kinetic metric (one family, top only, c4 = 1/16g^2):")
p("    SM normalisation (canonical COMPLEX h: G = 1): needs y_S^2 = 1/(4 c4 * 3) = %.5f ; 4g^2/3 = %.5f ; G(y_S) = %.6f"
  % (1 / (4 * c4 * 3), 4 * g**2 / 3, G_kin(yS)))
yH = math.sqrt(2 * g**2 / 3)
p("    H normalisation (v^T (2G) v = 1, script 419 l.378 '|phi_c|^2 = 2N'): needs 2 G(y_H) = 1 -> y_H = %.5f ;"
  " g sqrt(2/3) = %.5f ; 2 G(y_H) = %.6f" % (math.sqrt(1 / (2 * 4 * c4 * 3)), yH, 2 * G_kin(yH)))
p("    y_S/y_H = %.6f (sqrt2 = %.6f): H's lock is CCM's 2g/sqrt3 = %.4f in a real-field normalisation"
  % (yS / yH, math.sqrt(2), 2 * g / math.sqrt(3)))
ctrl = abs(math.sqrt(1 / (4 * c4 * 3)) - g * math.sqrt(2 / 3)) < 1e-9
p("    CONTROL: the canonical-complex normalisation reproduces H's lock? %s" % ("YES -> BAD" if ctrl else "NO (as required)"))
# physical masses: with h canonical complex, <h> = v/sqrt2 = 174.1: m = y_S * 174.1; with phi = sqrt2 h: m = y_H * 246.2
v = 246.22
p("    same mass both ways: y_S * v/sqrt2 = %.3f GeV ; y_H * v = %.3f GeV" % (yS * v / math.sqrt(2), yH * v))
p("")

# (c) consistent n
n_mixed = yt_L / yH
n_cons = yt_L / yS
p("(c) anchors are SM-normalised: y_t(M_t) = 0.936 (MS-bar, m = y v/sqrt2), SM RGEs to M_KK, PS beta to Lambda.")
p("    H's n (SM anchor vs H-normalised lock) = %.4f ; consistent n = y_S(L)/y_S,lock = %.4f ; n^2 %.4f -> %.4f"
  % (n_mixed, n_cons, n_mixed**2, n_cons**2))
p("    'inconsistency' 1/n - 1: %.0f%% (H: 35%%) -> %.0f%%" % (100 * (1 / n_mixed - 1), 100 * (1 / n_cons - 1)))
p("    CONTROL: mixed n equals consistent n? %s" % ("YES -> BAD" if abs(n_mixed - n_cons) < 1e-6 else "NO (as required)"))
p("    side note: 0.936/sqrt2 = %.3f (the record's 'y_t^eff = 0.66' fossil that H cites at l.203-204)" % (0.936 / math.sqrt(2)))
p("")

# (d) quartic: lambda = b/(2 g^2) in both normalisations (V = (lambda/2) X^4, X = phi or h)
bS = 3 * yS**4; bH = 3 * yH**4
lamS = 2 * quartic_coef(yS)      # V4 = (lam/2) h^4  -> lam = 2 coef  (|h|^4, canonical complex h)
lamH = 2 * quartic_coef(yH)      # V4 = (lam/2) phi^4 with phi the 2G-normalised coordinate
p("(d) lock-branch quartic: SM normalisation (lambda/2)|h|^4: %.4f = b_S/(2g^2) = %.4f = 8g^2/3 = %.4f"
  % (lamS, bS / (2 * g**2), 8 * g**2 / 3))
p("    H normalisation (lambda/2)phi^4: %.4f = b_H/(2g^2) = %.4f = 2g^2/3 = %.4f (H prints 0.2937)"
  % (lamH, bH / (2 * g**2), 2 * g**2 / 3))
p("    ratio %.4f = 4: the formula lambda = b/(2g^2) is form-invariant; values differ by 4 between conventions" % (lamS / lamH))
lam_anchor_mixed = 3 * yt_L**4 / (2 * g**2)
p("    committed-anchor endpoint: SM anchors in the formula = %.4f (H prints 0.0884) = correct value in the SM"
  " normalisation;" % lam_anchor_mixed)
p("    in H's own normalisation it is %.4f" % (lam_anchor_mixed / 4))
# interpolate H's own table lambda(Lambda) -> lambda_PS(M_KK) (committed chain, not perturbative-b)
tab_l = np.array([0.0, 0.0884, 0.140, 0.2937]); tab_m = np.array([-0.147, -0.070, -0.030, 0.072])
coef = np.polyfit(tab_l, tab_m, 2)
for lab, lam in [("case A (chain in H's phi normalisation): anchor endpoint", lam_anchor_mixed / 4),
                 ("case B (chain in SM h normalisation): lock endpoint", lamS)]:
    est = np.polyval(coef, lam)
    p("    %s lambda(L) = %.4f -> lambda_PS(M_KK) ~ %+.3f (quadratic fit to H's table; extrapolated if > 0.29),"
      " miss vs -0.030 = %+.3f (band +-0.052)" % (lab, lam, est, -0.030 - est))
p("    fit residuals on H's 4 points: %s" % np.round(np.polyval(coef, tab_l) - tab_m, 4))

# (e) the gate-400 chain (reimplemented from script 420 run_pair: y up from M_KK with beta_y, lambda down
#     with beta_lam = (12 lam^2 + 12 y^2 lam - 12 y^4 + 12 g4^4 + 2.25(gL^4+gR^4))/16pi^2). Its top-sector
#     structure (12, 12, -12) is the SM one for V = (lam/2)|h|^4 with SM-normalised y (m = y v/sqrt2); in H's
#     phi = sqrt2 h variables it would read (48, 24, -12). So the chain is SM-normalised (case B).
def beta_lam(lam, y):
    return (12 * lam**2 + 12 * y**2 * lam - 12 * y**4 + 12 * g**4 + 2.25 * (gL**4 + gR**4)) / LOOP


def run_pair(lamL, n=6000):
    h = LSPAN / n
    ys = [0.5639]
    for i in range(n):
        y = ys[-1]
        k1 = beta(y); k2 = beta(y + h / 2 * k1); k3 = beta(y + h / 2 * k2); k4 = beta(y + h * k3)
        ys.append(y + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6)
    lam = lamL
    for i in range(n):
        y = ys[n - i]
        k1 = beta_lam(lam, y); k2 = beta_lam(lam - h / 2 * k1, y); k3 = beta_lam(lam - h / 2 * k2, y)
        k4 = beta_lam(lam - h * k3, y)
        lam -= h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return lam


p("")
p("(e) gate-400 chain reimplemented (constant g4, gL, gR as script 420 run_pair default):")
for lab, lamL, ref in [("zero boundary [control]", 0.0, -0.147), ("Morse 0.0176 [control]", 0.0176, -0.131),
                       ("H committed-anchor 0.0884 [control]", 0.0884, -0.070),
                       ("H lock 0.2937 [control]", 0.2937, 0.072),
                       ("lock, SM-normalised 8g^2/3", 8 * g**2 / 3, None),
                       ("anchor in H's phi normalisation /4", 0.0884 / 4, None),
                       ("seed 0.2203 x4 (SM-normalised 2g^2)", 2 * g**2, None)]:
    v_ = run_pair(lamL)
    p("    lambda(Lambda) = %.4f  %-38s -> lambda_PS(M_KK) = %+.4f%s ; miss vs -0.030 = %+.3f"
      % (lamL, lab, v_, ("" if ref is None else " (H: %+.3f)" % ref), -0.030 - v_))

with open(__file__.replace(".py", "_output.txt"), "w") as fh:
    fh.write("\n".join(out) + "\n")
