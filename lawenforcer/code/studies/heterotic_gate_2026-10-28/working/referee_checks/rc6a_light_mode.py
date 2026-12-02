"""Second referee, rc6a: the construction checks and claim 1 (the light-mode reduction of NOTE Sec. 4.1 / K11).

(0) construction: gradients of all quartic pieces by finite differences; the canonical-field scalar Hessian formula
    against a finite-difference Hessian of V_D; group invariance of every piece (random SU(4) x SU(2)_R elements);
    the Majorana map is an intertwiner (its singular values are invariant).
(1) two fields Delta (10,1,3) and Delta-bar (10bar,1,3), written as phi = conj(Delta-bar) in the (10,1,3), with
    V2 = m_D^2 |Delta|^2 + m_Db^2 |phi|^2 + (B phi^dag Delta + h.c.)   [B Delta.Delta-bar + h.c.]
    V4 = (g^2/2) |mu(Delta) - mu(phi)|^2  (Delta-bar's moment map is -mu(phi));
    checks: x = cos^2 2th = dm^4/(dm^4 + 4|B|^2); |B|/dm^2 = (1/2) sqrt(1/x - 1); D-term on the light mode = x V_D(chi);
    Majorana factor cos^4 th = ((1 +- sqrt x)/2)^2 with + iff dm^2 = m_Db^2 - m_D^2 > 0; vector masses theta-free;
    the heavy mode at tree level shifts the light-mode potential only at O(chi^6 / M_H^2).
(2) the full (Delta, phi) scalar Hessian on the light direction (relevant above M_H):
    Tr H_full^2 = Tr m_V^4 + x (Tr H_chi^2 - Tr m_V^4 + B2),  B2 = sum_ab mu_a mu_b Tr(R_a R_b).
"""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
import rc6_common as C

rng = np.random.default_rng(61)
np.set_printoptions(precision=6, suppress=True)
print("rc6a  (0) construction checks")

# ---- gradients
psi0 = C.random_psi(rng)
P0 = C.pieces(psi0)
worst = 0.0
for name, (val, grad) in P0.items():
    for k in rng.choice(60, 8, replace=False):
        d = np.zeros(60); d[k] = 1e-6
        num = (C.pieces(psi0 + d, (name,))[name][0] - C.pieces(psi0 - d, (name,))[name][0]) / 2e-6
        worst = max(worst, abs(num - grad[k]) / max(1.0, abs(num)))
print(f"      analytic gradients of V_D, Tr m_V^4, S_F, Tr m_S^4, B2 vs finite differences: worst rel. dev. {worst:.1e}")
assert worst < 1e-6

# ---- scalar Hessian for canonical real fields: Phi = sqrt2 psi, V_D(Phi) = 1/2 sum (Phi R Phi / 2)^2
def VD_canon(Phi):
    psi = Phi / np.sqrt(2)
    return C.pieces(psi, ("VD",))["VD"][0]


Phi0 = np.sqrt(2) * psi0
h = 1e-4
Hnum = np.zeros((60, 60))
for i in range(60):
    for j in range(i, 60):
        di = np.zeros(60); di[i] = h
        dj = np.zeros(60); dj[j] = h
        Hnum[i, j] = Hnum[j, i] = (VD_canon(Phi0 + di + dj) - VD_canon(Phi0 + di - dj) - VD_canon(Phi0 - di + dj)
                                   + VD_canon(Phi0 - di - dj)) / (4 * h * h)
Han = C.scalar_hessian(psi0)
print(f"      scalar Hessian formula vs finite-difference Hessian of V_D in canonical fields: max dev "
      f"{np.max(np.abs(Hnum - Han)):.1e} (scale {np.max(np.abs(Han)):.2f})")
assert np.max(np.abs(Hnum - Han)) < 1e-5

# ---- vector mass^2 = v^dag {T_a, T_b} v = 2 G, and the D-term/vector normalisation, checked on a U(1) analogue
v0 = C.to_complex(psi0)
Mv = np.array([[np.real(np.vdot(v0, (C.GEN[a] @ C.GEN[b] + C.GEN[b] @ C.GEN[a]) @ v0)) for b in range(18)]
               for a in range(18)])
print(f"      v^dag{{T_a,T_b}}v vs 2 G: max dev {np.max(np.abs(Mv - C.vector_m2(psi0))):.1e}")


# ---- group invariance
def group_element(rng, scale=1.0):
    c = rng.normal(size=18) * scale
    X = np.einsum('a,aij->ij', c, C.GEN)
    U = expm(-1j * X)
    return np.block([[U.real, -U.imag], [U.imag, U.real]])


Ug = group_element(rng)
psi1 = Ug @ psi0
t0, t1 = C.table(psi0), C.table(psi1)
dev = max(abs(t0[k] - t1[k]) for k in t0)
sv0, sv1 = np.sort(C.majorana_sv(psi0)), np.sort(C.majorana_sv(psi1))
print(f"      invariance under a random group element: max |dev| over the table {dev:.1e}; Majorana singular values "
      f"{np.max(np.abs(sv0 - sv1)):.1e}")
assert dev < 1e-9 and np.max(np.abs(sv0 - sv1)) < 1e-9
print(f"      sum m_F^2 (unit |Delta|) = {np.sum(sv0 ** 2):.6f} at a random point (orbit-blind, = 1 at D5 by construction)")

print("\n      reference orbits (unit |Delta|): stabiliser dim, V_D, Tr m_V^2, Tr m_V^4, S_F, Tr m_S^2, Tr m_S^4, B2")
for n, p in C.ORB.items():
    t = C.table(p)
    d, _, _ = C.stabiliser(p)
    print(f"      {n:12s} stab {d:2d}  V_D {t['VD']:.4f}  TrV2 {t['TrV2']:.3f}  TrV4 {t['TV']:7.3f}  S_F {t['SF']:.4f}  "
          f"TrS2 {t['TrS2']:.3f}  TrS4 {t['TS']:8.3f}  B2 {t['B2']:7.3f}")

# ================================================================ (1) the light-mode reduction
print("\nrc6a  (1) light-mode reduction with a Delta Delta-bar mixing B")
for (mD2, mDb2, B) in ((-1.0, 3.0, 0.7 * np.exp(0.4j)), (-1.0, 1.5, 2.0 * np.exp(-1.1j)), (2.0, -1.0, 0.5)):
    Mm = np.array([[mD2, np.conj(B)], [B, mDb2]])          # acting on (Delta, phi): V2 = (Delta,phi)^dag Mm (Delta,phi)
    w, U = np.linalg.eigh(Mm)
    light = U[:, 0]
    cth2 = abs(light[0]) ** 2
    x_num = (2 * cth2 - 1) ** 2
    dm2 = mDb2 - mD2
    x_formula = dm2 ** 2 / (dm2 ** 2 + 4 * abs(B) ** 2)
    sgn = np.sign(dm2)
    c4_formula = ((1 + sgn * np.sqrt(x_formula)) / 2) ** 2
    print(f"      m_D^2 {mD2:+.1f}, m_Db^2 {mDb2:+.1f}, |B| {abs(B):.2f}: x numeric {x_num:.6f}, formula {x_formula:.6f}; "
          f"|B|/|dm^2| {abs(B) / abs(dm2):.4f} vs (1/2)sqrt(1/x-1) {0.5 * np.sqrt(1 / x_formula - 1):.4f}; "
          f"cos^4 th numeric {cth2 ** 2:.6f}, ((1{'+' if sgn > 0 else '-'}sqrt x)/2)^2 {c4_formula:.6f}; "
          f"heavy - light = {w[1] - w[0]:.4f} = |dm^2|/sqrt(x) {abs(dm2) / np.sqrt(x_formula):.4f}")
    # D-term and Majorana on the light direction, random chi
    chi = C.to_complex(C.random_psi(rng))
    Delta = light[0] * chi
    phi = light[1] * chi                                       # phi = conj(Delta-bar)
    mu_full = np.array([np.real(np.vdot(Delta, g @ Delta)) - np.real(np.vdot(phi, g @ phi)) for g in C.GEN])
    mu_chi = np.array([np.real(np.vdot(chi, g @ chi)) for g in C.GEN])
    ratio_D = (mu_full @ mu_full) / (mu_chi @ mu_chi)
    Dbar = phi.conj()
    mV_full = np.array([[np.real(np.vdot(Delta, (C.GEN[a] @ C.GEN[b] + C.GEN[b] @ C.GEN[a]) @ Delta))
                         + np.real(np.vdot(Dbar, (C.GEN[a].conj() @ C.GEN[b].conj() + C.GEN[b].conj() @ C.GEN[a].conj())
                                           @ Dbar)) for b in range(18)] for a in range(18)])
    mV_chi = C.vector_m2(np.concatenate([chi.real, chi.imag]))
    svD = C.majorana_sv(np.concatenate([Delta.real, Delta.imag]))
    svc = C.majorana_sv(np.concatenate([chi.real, chi.imag]))
    print(f"         D-term ratio |mu_full|^2/|mu(chi)|^2 = {ratio_D:.6f} (x = {x_formula:.6f}); vector m^2 max dev "
          f"from chi's: {np.max(np.abs(mV_full - mV_chi)):.1e}; Majorana S_F ratio {np.sum(svD ** 4) / np.sum(svc ** 4):.6f}"
          f" (cos^4 th {cth2 ** 2:.6f})")

# ---- the heavy mode at tree level: integrate it out numerically at fixed small chi
print("\n      heavy mode at tree level: V_min over h at fixed chi = eps * n, compared with the light-mode quartic")
g2 = 0.5
mD2, mDb2, B = 0.0, 1.0, 0.6            # units M^2; light eigenvalue shifted to 0 below
Mm = np.array([[mD2, B], [B, mDb2]])
w, U = np.linalg.eigh(Mm)
Mm = Mm - w[0] * np.eye(2)              # light mode exactly massless, heavy M_H^2 = w1 - w0
MH2 = w[1] - w[0]
cth, sth = U[0, 0], U[1, 0]
hv = U[:, 1]
x = (2 * cth ** 2 - 1) ** 2
n = C.random_psi(rng)
nc = C.to_complex(n)


def Vfull(Delta, phi):
    V2 = np.real(np.vdot(Delta, Mm[0, 0] * Delta) + np.vdot(phi, Mm[1, 1] * phi) + 2 * np.real(Mm[1, 0] * np.vdot(phi, Delta)))
    mu = np.array([np.real(np.vdot(Delta, g @ Delta)) - np.real(np.vdot(phi, g @ phi)) for g in C.GEN])
    return V2 + 0.5 * g2 * mu @ mu


for eps in (0.2, 0.1, 0.05):
    chi = eps * nc

    def f(z):
        hfield = z[:30] + 1j * z[30:]
        return Vfull(cth * chi + hv[0] * hfield, sth * chi + hv[1] * hfield)

    res = minimize(f, np.zeros(60), method="BFGS", options={"gtol": 1e-14})
    Vlight = x * 0.5 * g2 * C.pieces(np.concatenate([chi.real, chi.imag]), ("VD",))["VD"][0] * 2
    print(f"      eps {eps:5.2f}: V(h=0) - x(g^2/2)|mu(chi)|^2 = {f(np.zeros(60)) - Vlight:+.2e};  "
          f"V_min - V(h=0) = {res.fun - f(np.zeros(60)):+.3e}  (ratio to eps^6/M_H^2: "
          f"{(res.fun - f(np.zeros(60))) / (eps ** 6 / MH2):+.4f})")
print(f"      x = {x:.4f}, M_H^2 = {MH2:.4f}: the shift scales as eps^6 (constant last column): sextic only")

# ================================================================ (2) the full Hessian above M_H
print("\nrc6a  (2) full (Delta, phi) D-term Hessian on the light direction (canonical fields), unit coupling")
for th in (0.0, 0.3, np.pi / 4 - 0.1, np.pi / 4):
    xx = np.cos(2 * th) ** 2
    chi_psi = C.random_psi(rng)
    chi = C.to_complex(chi_psi)
    Delta, phi = np.cos(th) * chi, np.sin(th) * chi
    pD = np.concatenate([Delta.real, Delta.imag]); pP = np.concatenate([phi.real, phi.imag])
    rD = C.RG @ pD; rP = C.RG @ pP
    Dm = rD @ pD - rP @ pP
    rho = np.hstack([rD, -rP])                                              # (18, 120)
    Lam = sum(Dm[a] * np.block([[C.RG[a], np.zeros((60, 60))], [np.zeros((60, 60)), -C.RG[a]]]) for a in range(18))
    Hfull = 2 * rho.T @ rho + Lam
    t = C.pieces(chi_psi)
    pred = t["TV"][0] + xx * (t["TS"][0] - t["TV"][0] + t["B2"][0])
    print(f"      theta {th:.3f} (x {xx:.3f}): Tr H_full^2 = {np.sum(Hfull * Hfull):10.5f}; "
          f"Tr m_V^4 + x (Tr H_chi^2 - Tr m_V^4 + B2) = {pred:10.5f};  x^2 Tr H_chi^2 = {xx ** 2 * t['TS'][0]:10.5f}")
print("      -> above M_H the scalar loops are NOT x^2-suppressed: at x = 0 they equal Tr m_V^4 (a massive vector")
print("         multiplet's scalar per massive vector).")

print("\nrc6a DONE")
