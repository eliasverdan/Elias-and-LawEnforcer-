"""Ua1 (auditor Ua, 30 Oct 2026): kinetic normalisation and family counting in the one-loop vacuum tests.

Independent of the record's code (nothing imported from the record). Builds the one-family finite operator of
RS l.1149-1156 from scratch, the PS representation on H_F with the J-doubling, and the a4 spectral action
    S_a4 = c4 Tr_F (D_mu D_F)^2 + c4 Tr_F D_F^4 - c2 Tr_F D_F^2,   c4 = f0/(8 pi^2),  c2 = f2 Lambda^2/(4 pi^2),
with the gauge field canonically normalised, g^2 = pi^2/(2 f0) (three families, C = 12; RS l.1690), so c4 = 1/(16 g^2).

Checks (each with a control that must FAIL):
 N1  Tr_F D_F(0, dH)^2 = 2 tr|dH|^2  =>  H kinetic coefficient b = 2 c4 (the tests' "b tr|DH|^2"), not 1 (K).
 N2  Tr_F D_F(dphi, 0)^2 = 16 |dphi|^2  =>  Z = 16 c4 = 2 f0/pi^2 (bidoublet note sec. 1).
 N3  gauge covariance of the build (control: wrong antiparticle rep).
 N4  canonical vector masses at D5 and E from 2 c4 g^2 Re Tr([rho T_a, D]^dag [rho T_b, D]):
     record D5 {1/8 x8, 5/8}, E {1/16 x8, 1/8, 1/4 x3}, tr m^4 = 33/64, 15/64 (RO NOTE sec. 3).
 N5  canonical bidoublet masses at D5/E: -c2/c4 + sigma x_r^2 with sigma = w^2/2 (a4), the tests' B0.
 N6  the decisive one-loop numbers, redone: eta_vec, eta_phi (MS-bar), total, at the 6 RO points; the bidoublet
     note's P1 hard-cutoff eta_phi at Test M and P2 scales and their "% of b";
     each also in the K-normalised reading (F-2: scalar m^2 x 2c4, vector m^2 / 2c4) and in a true one-family
     normalisation (F-3: b -> 3/(8 g^2)), to show by how much the magnitudes would move had a test used them.
"""
import itertools
import numpy as np

np.set_printoptions(linewidth=140)
RNG = np.random.default_rng(20261030)
PI2 = np.pi ** 2
OUT = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


NPASS = [0, 0]


def check(name, ok, detail=""):
    NPASS[1] += 1
    NPASS[0] += bool(ok)
    say(("PASS " if ok else "FAIL ") + name + ("  [" + detail + "]" if detail else ""))
    return ok


def control(name, ok_should_fail, detail=""):
    # a control passes when the deliberately wrong statement FAILS
    NPASS[1] += 1
    NPASS[0] += (not ok_should_fail)
    say(("PASS " if not ok_should_fail else "FAIL ") + "CONTROL (must fail) " + name + ("  [" + detail + "]" if detail else ""))


# ------------------------------------------------------------------ Lie algebra bases, tr(T_a T_b) = delta/2
def E(n, i, j):
    m = np.zeros((n, n), complex)
    m[i, j] = 1
    return m


def su(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            out.append((E(n, i, j) + E(n, j, i)) / 2)
            out.append((-1j * E(n, i, j) + 1j * E(n, j, i)) / 2)
    for k in range(1, n):
        d = np.zeros(n)
        d[:k] = 1
        d[k] = -k
        out.append(np.diag(d).astype(complex) / np.sqrt(2 * k * (k + 1)))
    return out


T4, T2 = su(4), su(2)
I4, I2 = np.eye(4), np.eye(2)
Z2 = np.zeros((2, 2))


def bd(a, b):
    n, m = a.shape[0], b.shape[0]
    M = np.zeros((n + m, n + m), complex)
    M[:n, :n] = a
    M[n:, n:] = b
    return M


# particle slots: index 4*I + s, I colour (I = 3 is the lepton), s in (L1, L2, R1, R2)
def rho_p(group, T):
    if group == "4":
        return np.kron(T, I4)
    if group == "L":
        return np.kron(I4, bd(T, Z2))
    if group == "R":
        return np.kron(I4, bd(Z2, T))
    raise ValueError


def rho(group, T, anti_sign=-1.0):
    """rep on H_F = particles (+) antiparticles; the antiparticle rep is the conjugate, -T^* (J-doubling)."""
    rp = rho_p(group, T)
    return bd(rp, anti_sign * rp.conj())


GENS = [("4", T) for T in T4] + [("L", T) for T in T2] + [("R", T) for T in T2]


# ------------------------------------------------------------------ the record's one-family D_E (RS l.1149-1156)
def Tmat():
    T = np.zeros((16, 8))
    for I in range(4):
        for a in range(2):
            T[4 * I + 2 + a, 2 * I + a] = 1.0
    return T


TEMB = Tmat()


def D_F(phi, H):
    blk = np.zeros((4, 4), complex)
    blk[:2, 2:] = phi
    blk[2:, :2] = phi.conj().T
    A = np.kron(I4, blk)
    M = TEMB @ H @ TEMB.T
    D = np.zeros((32, 32), complex)
    D[:16, :16] = A
    D[:16, 16:] = M
    D[16:, :16] = M.conj().T
    D[16:, 16:] = A.conj()
    return D


def rand_sym():
    X = RNG.normal(size=(8, 8)) + 1j * RNG.normal(size=(8, 8))
    return (X + X.T) / 2


def rand_phi():
    return RNG.normal(size=(2, 2)) + 1j * RNG.normal(size=(2, 2))


def tr(X):
    return np.real(np.trace(X))


say("=== N1/N2: kinetic coefficients from c4 Tr_F (dD_F)^2 ===")
errH, errP, errHwrong = [], [], []
for _ in range(10):
    dH = rand_sym()
    D = D_F(np.zeros((2, 2)), dH)
    lhs = tr(D @ D)
    errH.append(abs(lhs - 2 * tr(dH @ dH.conj().T)) / lhs)
    errHwrong.append(abs(lhs - 1 * tr(dH @ dH.conj().T)) / lhs)
    dp = rand_phi()
    D = D_F(dp, np.zeros((8, 8)))
    errP.append(abs(tr(D @ D) - 16 * np.sum(np.abs(dp) ** 2)) / tr(D @ D))
check("N1 Tr_F D_F(0,dH)^2 = 2 tr|dH|^2 => spectral H kinetic term = 2 c4 tr|dH|^2 = b tr|dH|^2", max(errH) < 1e-13,
      f"max rel err {max(errH):.1e}")
control("N1 Tr_F D_F(0,dH)^2 = 1 x tr|dH|^2 (K's coefficient taken as the spectral one)", max(errHwrong) < 1e-6,
        f"min rel err {min(errHwrong):.2f}")
check("N2 Tr_F D_F(dphi,0)^2 = 16 |dphi|^2 => Z = 16 c4 = 2 f0/pi^2", max(errP) < 1e-13, f"max rel err {max(errP):.1e}")

say("\n=== N3: gauge covariance of the build (rep on H_F with the J-doubling) ===")


def expm_h(X):
    e, U = np.linalg.eigh(X)
    return U @ np.diag(np.exp(1j * e)) @ U.conj().T


cov, cov_wrong = [], []
for _ in range(5):
    phi, H = rand_phi(), rand_sym()
    D = D_F(phi, H)
    th = RNG.normal(size=len(GENS))
    X = sum(t * rho(g, T) for t, (g, T) in zip(th, GENS))
    Xw = sum(t * rho(g, T, anti_sign=+1.0) for t, (g, T) in zip(th, GENS))
    U, Uw = expm_h(X), expm_h(Xw)
    # finite transformation of the fields: phi -> u_L phi u_R^dag (colour blind), H -> u8 H u8^T
    uL = expm_h(sum(t * T for t, (g, T) in zip(th, GENS) if g == "L"))
    uR = expm_h(sum(t * T for t, (g, T) in zip(th, GENS) if g == "R"))
    u4 = expm_h(sum(t * T for t, (g, T) in zip(th, GENS) if g == "4"))
    u8 = np.kron(u4, uR)
    D2 = D_F(uL @ phi @ uR.conj().T, u8 @ H @ u8.T)
    cov.append(np.max(np.abs(U @ D @ U.conj().T - D2)))
    cov_wrong.append(np.max(np.abs(Uw @ D @ Uw.conj().T - D2)))
check("N3 rho(U) D_F(phi,H) rho(U)^dag = D_F(u_L phi u_R^dag, u8 H u8^T)", max(cov) < 1e-12, f"{max(cov):.1e}")
control("N3 same with the antiparticle rep +T^* (not the conjugate rep)", max(cov_wrong) < 1e-6, f"{min(cov_wrong):.2f}")

say("\n=== N4: canonical vector masses at D5 and E (Lambda = 1; w = 1) ===")
g0 = 0.53513             # Test M's g at Lambda (RESULTS_2026-09-25 l.245)
b0 = 1 / (8 * g0 ** 2)   # = 2 c4 with c4 = f0/(8 pi^2), f0 = pi^2/(2 g^2)
c4 = b0 / 2


def vec_mass2(D, g, kin):
    """M^2_ab = kin * g^2 Re Tr([rho T_a, D]^dag [rho T_b, D]); kin = 2 c4 (spectral) or 1 (K)."""
    C = [rho(gr, T) @ D - D @ rho(gr, T) for gr, T in GENS]
    n = len(C)
    M = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            M[i, j] = M[j, i] = kin * g ** 2 * tr(C[i].conj().T @ C[j])
    return np.linalg.eigvalsh(M)


def H_point(x2):
    """rank-one H = w h h^T, h = x e(lepton, R-up) + y e(colour 0, R-down) (Schmidt weights x^2, y^2)."""
    h = np.zeros(8, complex)
    h[2 * 3 + 0] = np.sqrt(x2)
    h[2 * 0 + 1] = np.sqrt(1 - x2)
    return np.outer(h, h)


specs = {}
for name, x2 in (("D5", 1.0), ("E", 0.5)):
    ev = vec_mass2(D_F(np.zeros((2, 2)), H_point(x2)), g0, 2 * c4)
    ev = np.sort(ev[ev > 1e-12])
    specs[name] = ev
    say(f"  {name}: massive vectors {len(ev)}: {np.round(ev, 6).tolist()}; tr m^2 = {ev.sum():.6f}; tr m^4 = {np.sum(ev**2):.6f}")
check("N4 D5 spectrum = {1/8 x8, 5/8}, tr m^4 = 33/64", len(specs["D5"]) == 9 and np.allclose(specs["D5"], sorted([1/8]*8 + [5/8]), atol=1e-12)
      and abs(np.sum(specs["D5"]**2) - 33/64) < 1e-12)
check("N4 E spectrum = {1/16 x8, 1/8, 1/4 x3}, tr m^4 = 15/64", len(specs["E"]) == 12 and np.allclose(specs["E"], sorted([1/16]*8 + [1/8] + [1/4]*3), atol=1e-12)
      and abs(np.sum(specs["E"]**2) - 15/64) < 1e-12)
evK = vec_mass2(D_F(np.zeros((2, 2)), H_point(1.0)), g0, 1.0)
evK = np.sort(evK[evK > 1e-12])
control("N4 K-normalised vector masses (kinetic coefficient 1) equal the record's {1/8, 5/8}", np.allclose(evK, specs["D5"], rtol=1e-6),
        f"K gives {np.round(evK[:1], 4)}..{np.round(evK[-1:], 4)} = 1/(2c4) = {1/(2*c4):.4f} times the spectral ones")
# g-independence of the spectrum in units of w^2 (b g^2 = 1/8 for every g, three-family reading)
ev_g = vec_mass2(D_F(np.zeros((2, 2)), H_point(1.0)), 0.7, 2 * (1 / (8 * 0.7 ** 2)) / 2)
ev_g = np.sort(ev_g[ev_g > 1e-12])
check("N4 spectrum in units of w^2 is g-independent when b = 1/(8 g^2) (g = 0.7)", np.allclose(ev_g, specs["D5"], atol=1e-12))

say("\n=== N5: canonical bidoublet masses at D5/E from the a4 potential c4 Tr D^4 - c2 Tr D^2, Z = 16 c4 ===")
CB = [E(2, a_, b_) * ph for a_ in range(2) for b_ in range(2) for ph in (1, 1j)]   # real coordinates of phi


def V_a4(phi, H, c2v, c4v):
    D = D_F(phi, H)
    D2 = D @ D
    return c4v * tr(D2 @ D2) - c2v * tr(D2)


def phi_hessian(H, c2v, c4v, h=1e-4):
    n = len(CB)
    Hs = np.zeros((n, n))
    V0 = V_a4(np.zeros((2, 2)), H, c2v, c4v)
    for i in range(n):
        for j in range(i, n):
            vpp = V_a4(h * (CB[i] + CB[j]), H, c2v, c4v)
            vmm = V_a4(-h * (CB[i] + CB[j]), H, c2v, c4v)
            vpm = V_a4(h * (CB[i] - CB[j]), H, c2v, c4v)
            vmp = V_a4(-h * (CB[i] - CB[j]), H, c2v, c4v)
            Hs[i, j] = Hs[j, i] = (vpp + vmm - vpm - vmp) / (8 * h * h) if i != j else (V_a4(h * CB[i], H, c2v, c4v) - 2 * V0 + V_a4(-h * CB[i], H, c2v, c4v)) / (h * h)
    return Hs


w = 0.3
c2v = 0.0      # base mass separately below; here the portal only
Z = 16 * c4
for name, x2 in (("D5", 1.0), ("E", 0.5)):
    Hs = phi_hessian(w * H_point(x2), c2v, c4)
    m2 = np.sort(np.linalg.eigvalsh(Hs) / (2 * Z))     # real fields chi = sqrt(2Z) Re/Im phi
    pred = np.sort(np.repeat([w ** 2 / 2 * x2, w ** 2 / 2 * (1 - x2)], 4))
    check(f"N5 {name}: canonical bidoublet m^2 = sigma x_r^2 (x4 each), sigma = w^2/2", np.allclose(m2, pred, atol=1e-7),
          f"{np.round(m2, 6).tolist()}")
    if name == "D5":
        m2K = np.sort(np.linalg.eigvalsh(Hs) / (2 * 8.0))  # K = (1/2) Tr (dD)^2 = 8 |dphi|^2
        control("N5 K-normalised bidoublet splitting equals w^2/2", np.allclose(m2K, pred, atol=1e-7),
                f"K gives sigma = {m2K.max():.5f} = 2c4 x w^2/2 = {2*c4*w**2/2:.5f}")
c2_test = 0.37
Hs = phi_hessian(np.zeros((8, 8)), c2_test, c4)
m2 = np.linalg.eigvalsh(Hs) / (2 * Z)
check("N5 base mass: canonical m^2 = -c2/c4 = -2 f2 Lambda^2/f0 on all 8 components", np.allclose(m2, -c2_test / c4, atol=1e-7),
      f"{m2[0]:.6f} vs {-c2_test/c4:.6f}; the record's K-normalised -2 c2 would be {-2*c2_test:.6f}")

say("\n=== N6: the decisive one-loop numbers, redone (MS-bar; Lambda = 1) ===")
LAM, MN, MR = 9.766e14, 1.479e14, 4.431e13
wMN, wMR = MN / LAM, MR / LAM
P64 = 64 * PI2


def gs(x, mu2):
    return 0.0 if x <= 0 else x * x * (np.log(x / mu2) - 1.5) / P64


def gv(x, mu2):
    return 0.0 if x <= 0 else 3 * x * x * (np.log(x / mu2) - 5 / 6) / P64


def eta_vec(w, mu0, vscale=1.0):
    VD = sum(gv(vscale * c * w * w, mu0 ** 2) for c in specs["D5"])
    VE = sum(gv(vscale * c * w * w, mu0 ** 2) for c in specs["E"])
    return 4 * (VE - VD) / w ** 4


def eta_phi_ms(w, mu0, a_over, sscale=1.0):
    sig = sscale * w * w / 2
    a = a_over * sig
    VE = 4 * (gs(a + sig / 2, mu0 ** 2) * 2)
    VD = 4 * (gs(a + sig, mu0 ** 2) + gs(a, mu0 ** 2))
    return 4 * (VE - VD) / w ** 4


REC = {  # rankone_orientation NOTE sec. 3 table: (eta_vec, eta_phi a=0, eta_phi a=sigma)
    ("M_N", 0.5): (0.0184, 0.0123, 0.0085), ("M_N", 1.0): (0.0258, 0.0167, 0.0129), ("M_N", 2.0): (0.0333, 0.0211, 0.0173),
    ("m_R", 0.5): (0.0313, 0.0199, 0.0161), ("m_R", 1.0): (0.0387, 0.0243, 0.0205), ("m_R", 2.0): (0.0461, 0.0287, 0.0249),
}
worst = 0.0
say("  point          eta_vec  eta_phi(0) eta_phi(s) | total/b     | K-normalised (F-2): eta_vec eta_phi(0) total/b | "
    "one-family b=3/8g^2 (F-3): eta_vec total/b")
for (wn, mu0), rec in REC.items():
    w = wMN if wn == "M_N" else wMR
    ev, e0, es = eta_vec(w, mu0), eta_phi_ms(w, mu0, 0.0), eta_phi_ms(w, mu0, 1.0)
    worst = max(worst, abs(ev - rec[0]), abs(e0 - rec[1]), abs(es - rec[2]))
    # F-2 alternative: a test that had used K-normalised masses with the physical c4: scalars x 2c4 = b, vectors / b
    evK, e0K, esK = eta_vec(w, mu0, vscale=1 / b0), eta_phi_ms(w, mu0, 0.0, sscale=b0), eta_phi_ms(w, mu0, 1.0, sscale=b0)
    # F-3 alternative: true one-family normalisation, b -> 3/(8 g^2): vectors x 3, bidoublet sigma unchanged (mass units)
    ev1 = eta_vec(w, mu0, vscale=3.0)
    b1 = 3 * b0
    say(f"  w={wn:3s} mu0={mu0:3.1f}  {ev:.4f}   {e0:.4f}     {es:.4f}   | {(ev+es)/b0:.3f}-{(ev+e0)/b0:.3f} | "
        f"{evK:.4f}  {e0K:.4f}  {(evK+esK)/b0:.3f}-{(evK+e0K)/b0:.3f} | {ev1:.4f}  {(ev1+es)/b1:.3f}-{(ev1+e0)/b1:.3f}")
check("N6 the 36 rankone-orientation entries (eta_vec, eta_phi(a=0), eta_phi(a=sigma)) reproduce to 6e-5", worst < 6e-5,
      f"max deviation {worst:.1e} (record quotes 4 digits)")
evK_ref = eta_vec(wMN, 1.0, vscale=1 / b0)
control("N6 K-normalised eta_vec(M_N, Lambda) equals the record's 0.0258", abs(evK_ref - 0.0258) < 6e-5, f"{evK_ref:.4f}")

# the closed form of the vector tilt for a uniform rescaling of all vector masses by lam:
lam = 1 / b0
pred = lam ** 2 * (eta_vec(wMN, 1.0) - 27 / (512 * PI2) * np.log(lam))
check("N6 closed form eta_vec(lam) = lam^2 [eta_vec - (27/512 pi^2) ln lam]", abs(pred - evK_ref) < 1e-12, f"{pred:.6f}")
say(f"  RO NOTE sec. 7 kappa-normalisation check: eta_vec at b = kappa/(8 g^2): kappa=1/3 -> {eta_vec(wMN, 1.0, 1/3):.4f} "
    f"(record 0.0035), kappa=3 -> {eta_vec(wMN, 1.0, 3.0):.4f} (record 0.180)")
check("N6 RO's kappa = 1/3 and 3 values (0.0035, 0.180)", abs(eta_vec(wMN, 1.0, 1/3) - 0.0035) < 6e-5 and abs(eta_vec(wMN, 1.0, 3.0) - 0.180) < 6e-4)

# sign-flip scale of eta_vec (RO NOTE: mu0 = 0.588 w); under K it would move
def flip_mu0(vscale):
    lo, hi = 0.05, 5.0
    f = lambda m: eta_vec(1.0, m, vscale)
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return mid


say(f"  eta_vec flip scale mu0/w: spectral {flip_mu0(1.0):.4f} (record 0.588); K-normalised {flip_mu0(1/b0):.4f}; "
    f"one-family {flip_mu0(3.0):.4f}")
check("N6 eta_vec flip at mu0 = 0.588 w", abs(flip_mu0(1.0) - 0.588) < 1e-3)

say("\n  bidoublet-tilt note (P1 hard 4D cutoff, heat-kernel s(w), r_d = 1):")


def gP1(x):
    if x <= 0:
        return (-0.25) / (32 * PI2)
    return (((1 - x * x) / 2) * np.log1p(x) + (x * x / 2) * np.log(x) - 0.25 + x / 2) / (32 * PI2)


def eta_P1(w, a_over, sscale=1.0):
    sig = sscale * (1 - np.exp(-w * w)) / 2
    a = a_over * sig
    D = 2 * gP1(a + sig / 2) - gP1(a + sig) - gP1(a)
    return 16 * D / w ** 4


BT = {("Test M", 1.479 / 9.766, 0.0): 0.0133, ("Test M", 1.479 / 9.766, 1.0): 0.0096,
      ("P2", 1 / 57, 0.0): 0.0272, ("P2", 1 / 57, 1.0): 0.0234}
bP2 = 0.4464
worst = 0.0
for (pt, w, ao), rec in BT.items():
    e = eta_P1(w, ao)
    eK = eta_P1(w, ao, sscale=b0 if pt == "Test M" else bP2)
    bb = b0 if pt == "Test M" else bP2
    worst = max(worst, abs(e - rec))
    say(f"   {pt:6s} w/L={w:.4f} a/s={ao:.0f}: eta_phi = {e:.4f} (record {rec}), = {100*e/bb:.1f}% of b; "
        f"K-normalised sigma: {eK:.4f} = {100*eK/bb:.1f}% of b")
check("N6 bidoublet note's P1 values (0.0133, 0.0096, 0.0272, 0.0234) reproduce to 6e-5", worst < 6e-5, f"{worst:.1e}")
control("N6 bidoublet P1 at Test M with the K-normalised splitting equals 0.0133", abs(eta_P1(1.479/9.766, 0.0, b0) - 0.0133) < 6e-5,
        f"{eta_P1(1.479/9.766, 0.0, b0):.4f}")

say("\n  gauge Lambda^2 term under a positive cutoff (RO/BT): eta = -(3/32 pi^2) Delta tr m^2 ... = -3/(32 pi^2 w^2):")
etaL2 = -3 / (32 * PI2 * wMN ** 2) * 1.0
say(f"   spectral: {etaL2:.4f} = {etaL2/b0:.3f} b (record -0.414 = -0.95 b); K-normalised vectors: {etaL2/b0:.4f}; one-family: {3*etaL2:.4f}")
check("N6 gauge Lambda^2 tilt -0.414 = -0.95 b at Test M", abs(etaL2 + 0.414) < 1e-3 and abs(etaL2 / b0 + 0.95) < 5e-3)

say(f"\nSUMMARY: {NPASS[0]}/{NPASS[1]} checks and controls behave as required")
with open(__file__.replace(".py", "_output.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
