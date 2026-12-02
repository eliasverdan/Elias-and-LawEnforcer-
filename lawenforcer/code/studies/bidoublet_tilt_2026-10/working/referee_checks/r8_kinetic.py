"""Referee check r8: how much do H-dependent kinetic terms change eta_phi?  (NOTE sec. 7: "about 2% at Test M").

Part A (toy, analytic).  Doublet r with Schmidt weight lam_r:  K_r(u) = (1 + zeta w^2 lam_r) u + a + sigma lam_r  (u = p^2,
Lambda = 1).  This is still affine in rho_B, so the sign theorem holds.  Hard cutoff (P1):
    V = sum_r (1/8 pi^2) int_0^1 u ln K_r(u) du      (4 real d.o.f. per doublet)
MS-bar (S1b): the ln Z part is scaleless; masses m_r^2/Z_r.  Leading-order prediction for P1: 32 pi^2 d(eta) = 4 zeta + 2 zeta^2.

Part B (the record's own momentum dependence).  The phi-quadratic form of the heat-kernel spectral action Tr e^{-D^2},
D = k-slash (x) 1 + gamma5 (x) D_F, at external momentum p, from the full 4D Dirac structure: for each finite channel
(from-eigenvalue lam_b at k -> to-eigenvalue lam_a at k+p, coupling gamma5 (x) |a><b|)
    c(p) = int d^4k/(2pi)^4 sum_{alpha, beta} [g'(e_alpha) - g'(e_beta)]/(e_alpha - e_beta) |<alpha|gamma5|beta>|^2,
g(e) = e^{-e^2}.  Checks: c(0) = F'(lam^2)/(2 pi^2) (lem:density), and the p^2 slope of the massless channel gives
Z = 2 f0/pi^2 (the note's D2).  Then the canonical splitting k1(p) = [c_lep,up(p) - c_0(p)]/Z (k1(0) = s(w)) and the
kinetic coefficient zeta = k1'(0)/w^2.  Finally eta (hard cutoff) with the spectral k1(p) in place of the constant sigma.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
import mpmath as mp

mp.mp.dps = 30
PI2 = mp.pi ** 2
w = 1.479 / 9.766
sig = -np.expm1(-w ** 2) / 2

# ---------------- Part A ----------------
print(f"r8 Part A: toy H-dependent kinetic term, Test M (w = {w:.5f}, sigma = {sig:.6f})")


def gP1(x):
    x = mp.mpf(x)
    xl = x ** 2 / 2 * mp.log(x) if x > 0 else 0
    return (((1 - x ** 2) / 2) * mp.log(1 + x) + xl - mp.mpf(1) / 4 + x / 2) / (32 * PI2)


def gMS(x):
    x = mp.mpf(x)
    return mp.mpf(0) if x == 0 else x ** 2 * (mp.log(x) - mp.mpf(3) / 2) / (64 * PI2)


def V_toy(lams, zeta, a, scheme):
    out = mp.mpf(0)
    for lam in lams:
        Z = 1 + zeta * mp.mpf(w) ** 2 * lam
        m2 = (a + mp.mpf(sig) * lam) / Z
        if scheme == "P1":      # (1/32pi^2) int_0^1 u ln(Z u + m^2) du = (1/64pi^2) ln Z + gP1(m^2/Z), times 4 dof
            out += 4 * (mp.log(Z) / (64 * PI2) + gP1(m2))
        else:
            out += 4 * gMS(m2)
    return out


for a_over in (0, 1):
    a = a_over * mp.mpf(sig)
    base = {s: 4 * (V_toy([0.5, 0.5], 0, a, s) - V_toy([1, 0], 0, a, s)) / mp.mpf(w) ** 4 for s in ("P1", "S1b")}
    row = []
    for zeta in (-3, -1, -0.5, 0.5, 1, 3):
        e1 = 4 * (V_toy([0.5, 0.5], zeta, a, "P1") - V_toy([1, 0], zeta, a, "P1")) / mp.mpf(w) ** 4
        e2 = 4 * (V_toy([0.5, 0.5], zeta, a, "S1b") - V_toy([1, 0], zeta, a, "S1b")) / mp.mpf(w) ** 4
        row.append(f"zeta {zeta:+}: P1 {float(e1 / base['P1'] - 1):+.1%} (pred {(4 * zeta + 2 * zeta ** 2) / float(32 * PI2 * base['P1']):+.1%}),"
                   f" S1b {float(e2 / base['S1b'] - 1):+.2%}")
    print(f"  a/sigma = {a_over}: eta(zeta = 0) P1 {float(base['P1']):.5f}, S1b {float(base['S1b']):.5f}; relative change:")
    for r_ in row:
        print("     " + r_)

# ---------------- Part B ----------------
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex); I2 = np.eye(2); Z2 = np.zeros((2, 2))
GAM = np.array([np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (s1, s2, s3)] + [np.block([[Z2, I2], [I2, Z2]])])
G5 = GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]


def gp(e):
    return -2 * e * np.exp(-e ** 2)


def gpp(e):
    return (-2 + 4 * e ** 2) * np.exp(-e ** 2)


NK, NT, KMAX = 140, 64, 7.5
xk, wk = np.polynomial.legendre.leggauss(NK)
kap = 0.5 * KMAX * (xk + 1); wkap = 0.5 * KMAX * wk
xt, wt = np.polynomial.legendre.leggauss(NT)
th = 0.5 * np.pi * (xt + 1); wth = 0.5 * np.pi * wt
KK, TT = np.meshgrid(kap, th, indexing="ij")
WW = (np.outer(wkap * kap ** 3, wth * 4 * np.pi * np.sin(th) ** 2)).ravel() / (2 * np.pi) ** 4
kvec = np.stack([KK.ravel() * np.sin(TT.ravel()), 0 * KK.ravel(), 0 * KK.ravel(), KK.ravel() * np.cos(TT.ravel())], axis=1)


def channel(p, lam_from, lam_to):
    qvec = kvec + np.array([0, 0, 0, p])
    Mb = np.einsum("nm,mij->nij", kvec, GAM) + lam_from * G5
    Ma = np.einsum("nm,mij->nij", qvec, GAM) + lam_to * G5
    eb, vb = np.linalg.eigh(Mb)
    ea, va = np.linalg.eigh(Ma)
    O = np.einsum("nia,ij,njb->nab", va.conj(), G5, vb)
    X = ea[:, :, None]; Y = eb[:, None, :]
    d = X - Y
    with np.errstate(divide="ignore", invalid="ignore"):
        K = (gp(X) - gp(Y)) / d
    K = np.where(np.abs(d) < 1e-7, gpp(0.5 * (X + Y)), K)
    return float(np.sum(WW * np.sum(K * np.abs(O) ** 2, axis=(1, 2))))


def c0(p):          # both orientations, massless channel
    return 2 * channel(p, 0.0, 0.0)


def clep(p):        # lepton up-type entry at D5: amplitude 1/sqrt2 onto each of +w, -w; particle + antiparticle
    return 0.5 * (channel(p, w, 0.0) + channel(p, -w, 0.0)) + 0.5 * (channel(p, 0.0, w) + channel(p, 0.0, -w))


print("\nr8 Part B: momentum-dependent heat-kernel spectral form (4D Dirac structure, own code)")
for lam in (0.0, w, 0.8):
    v = channel(0.0, lam, 0.0)
    print(f"  c(p=0; lam = {lam:.4f}) = {v:.12f}  vs F'(lam^2)/(2 pi^2) = {-np.exp(-lam ** 2) / (2 * np.pi ** 2):.12f}")
ps = np.array([0.0, 0.04, 0.08, 0.12, 0.16])
C0 = np.array([c0(p) for p in ps])
CL = np.array([clep(p) for p in ps])
fit0 = np.polyfit(ps ** 2, C0, 2)
fitd = np.polyfit(ps ** 2, CL - C0, 2)
Zc = 4 * fit0[1]
print(f"  p^2 slope of the massless channel: {fit0[1]:.10f} vs 1/(2 pi^2) = {1 / (2 * np.pi ** 2):.10f}"
      f"  -> Z = 4 x slope = {Zc:.10f} vs 2 f0/pi^2 = {2 / np.pi ** 2:.10f}")
k1_0 = (CL[0] - C0[0]) / Zc
zeta = fitd[1] / Zc / w ** 2
print(f"  k1(0) = {k1_0:.10f} vs s(w) = {sig:.10f};  kinetic splitting: k1'(0) = {fitd[1] / Zc:.6e} -> zeta = k1'(0)/w^2 = {zeta:.4f}")
print(f"  i.e. Z_up/Z_dn - 1 = {fitd[1] / Zc:.4f} at Test M (the note's 'O(w^2/Lambda^2), about 2%': w^2 = {w ** 2:.4f})")
# full k1(p) and base B(p) on [0, 1]
NU = 24
xu, wu = np.polynomial.legendre.leggauss(NU)
uu = 0.5 * (xu + 1); wuu = 0.5 * wu
k1 = np.array([(clep(np.sqrt(u)) - c0(np.sqrt(u))) / Zc for u in uu])
Bp = np.array([4 * (c0(np.sqrt(u)) - C0[0]) / Zc for u in uu])
print("  u = p^2 :  k1(p)/sigma   B(p)/u   (B = canonical momentum dependence of the base, = u in the note's model)")
for i in range(0, NU, 4):
    print(f"   {uu[i]:.4f}   {k1[i] / sig:.4f}   {Bp[i] / uu[i]:.4f}")


def eta_cut(B, kk, a):
    # 4[V(E) - V(D5)]/w^4, V = sum_r (1/8pi^2) int_0^1 u ln(B + a + k lam_r) du; E - D5 integrand = ln[1 + k^2/4/((B+a+k)(B+a))]
    integ = np.log1p(kk ** 2 / 4 / ((B + a + kk) * (B + a)))
    return 4 * np.sum(wuu * uu * integ) / (8 * np.pi ** 2) / w ** 4


for a_over in (0.0, 1.0):
    a = a_over * sig
    e_model = eta_cut(uu, sig * np.ones(NU), a)
    e_kin = eta_cut(uu, k1, a)
    e_full = eta_cut(Bp, k1, a)
    print(f"  a/sigma = {a_over}: hard-cutoff eta, note's model (B = u, k1 = sigma): {e_model:.5f} (24-node GL; run 3 P1:"
          f" {'0.01330' if a_over == 0 else '0.00965'}); with the spectral k1(p): {e_kin:.5f} ({e_kin / e_model - 1:+.0%});"
          f" with spectral k1(p) and B(p): {e_full:.5f} ({e_full / e_model - 1:+.0%})")
