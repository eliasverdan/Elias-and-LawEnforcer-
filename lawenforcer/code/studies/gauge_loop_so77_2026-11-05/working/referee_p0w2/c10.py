"""Claim 10: K6 inputs. (1) kinetic signature of linear symmetric traceless tensors of SO(7,7) and of SO(6,4);
(2) own 1- and 2-loop PS running of the W1 content (general product-group formula, validated on the SM);
(3) f_Phi, 4 pi f_Phi; (4) the weak-boost-coupling configuration: needed g_b, and the one-loop splitting of the compact
couplings at the reduced Planck mass when the 24 so(6,4) boosts sit at M_U."""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
from fractions import Fraction as Fr
from scipy.integrate import solve_ivp

print('=== (1) linear symmetric traceless tensor: invariant kinetic form tr(dPhi dPhi) ===')
for (p, q) in [(7, 7), (6, 4)]:
    eta = np.array([1.0] * p + [-1.0] * q); n = p + q
    B = []
    for i in range(n):
        for j in range(i, n):
            S = np.zeros((n, n)); S[i, j] = S[j, i] = 1.0
            B.append(np.diag(eta) @ S)          # Phi = eta S  (eta-symmetric)
    # traceless projection: remove the identity direction
    Gm = np.array([[np.trace(a @ b) for b in B] for a in B])
    tr = np.array([np.trace(a) for a in B])
    # restrict to the traceless subspace
    from scipy.linalg import null_space
    Ns = null_space(tr[None, :])
    w = np.linalg.eigvalsh(Ns.T @ Gm @ Ns)
    print(f'  SO({p},{q}): Sym^2 dim {len(B)}, traceless {Ns.shape[1]}: (+,-) = ({int((w>1e-9).sum())}, {int((w<-1e-9).sum())})')

print('\n=== (2) running ===')
def betas(groups, fermions, scalars):
    """groups: list of (name, C2G); fermions/scalars: list of dicts name -> (S_i, C_i) per group (Weyl / complex).
    b_i = -11/3 C2G + 2/3 sum_F S + 1/3 sum_S S ; B_ij (Machacek-Vaughn, Weyl fermions, complex scalars)."""
    k = len(groups)
    b = np.zeros(k); Bm = np.zeros((k, k))
    for i, (_, CG) in enumerate(groups):
        b[i] = -Fr(11, 3) * CG
        Bm[i, i] = -Fr(34, 3) * CG**2
    for F in fermions:
        for i, (_, CG) in enumerate(groups):
            S_i = F[i][0]
            b[i] += Fr(2, 3) * S_i
            for j in range(k):
                Bm[i, j] += S_i * (2 * F[j][1] + (Fr(10, 3) * CG if i == j else 0))
    for Sc in scalars:
        for i, (_, CG) in enumerate(groups):
            S_i = Sc[i][0]
            b[i] += Fr(1, 3) * S_i
            for j in range(k):
                Bm[i, j] += S_i * (4 * Sc[j][1] + (Fr(2, 3) * CG if i == j else 0))
    return b, Bm
# SM validation (GUT-normalised U(1)): rep entries per group: (S_i(R) incl. multiplicity, C_i(R))
def sm():
    groups = [('U1', 0), ('SU2', 2), ('SU3', 3)]
    def rep(d3, d2, Y, S3, C3, S2, C2):
        dim = d3 * d2
        return [(Fr(3, 5) * Y * Y * dim, Fr(3, 5) * Y * Y), (S2 * d3, C2), (S3 * d2, C3)]
    fam = [rep(3, 2, Fr(1, 6), Fr(1, 2), Fr(4, 3), Fr(1, 2), Fr(3, 4)), rep(3, 1, Fr(-2, 3), Fr(1, 2), Fr(4, 3), 0, 0),
           rep(3, 1, Fr(1, 3), Fr(1, 2), Fr(4, 3), 0, 0), rep(1, 2, Fr(-1, 2), 0, 0, Fr(1, 2), Fr(3, 4)), rep(1, 1, Fr(1), 0, 0, 0, 0)]
    H = [rep(1, 2, Fr(1, 2), 0, 0, Fr(1, 2), Fr(3, 4))]
    return betas(groups, fam * 3, H)
b, Bm = sm()
print('  SM check: b =', [str(Fr(x).limit_denominator(100)) for x in b], ' B =', [[str(Fr(x).limit_denominator(100)) for x in r] for r in Bm])
# PS content: groups SU4, SU2L, SU2R ; entries (S_i, C_i)
T4, C4f = Fr(1, 2), Fr(15, 8); T10, C10 = Fr(3), Fr(9, 2); T2, C2f = Fr(1, 2), Fr(3, 4); T3, C3 = Fr(2), Fr(2)
groupsPS = [('SU4', 4), ('SU2L', 2), ('SU2R', 2)]
QL = [(T4 * 2, C4f), (T2 * 4, C2f), (0, 0)]           # (4,2,1)
QR = [(T4 * 2, C4f), (0, 0), (T2 * 4, C2f)]           # (4b,1,2)
DR = [(T10 * 3, C10), (0, 0), (T3 * 10, C3)]          # (10,1,3) complex
DL = [(T10 * 3, C10), (T3 * 10, C3), (0, 0)]          # (10,3,1) complex
Bd = [(0, 0), (T2 * 2, C2f), (T2 * 2, C2f)]           # (1,2,2) complex
bPS, BPS = betas(groupsPS, [QL, QR] * 3, [DR, DL, Bd])
print('  PS (W1 content) b =', [str(Fr(x).limit_denominator(100)) for x in bPS])
mR = 4.518e13; g0 = np.array([0.568090, 0.540755, 0.540755])
def rge(t, g, b, B, loops):
    gg = g**2
    dg = g**3 / (16 * np.pi**2) * (b + (loops == 2) * (B @ gg) / (16 * np.pi**2))
    return dg
for loops in (1, 2):
    ev = lambda t, g, *a: g[0] - g[1]
    ev.terminal = True
    sol = solve_ivp(rge, [0, 20], g0, args=(bPS, BPS, loops), events=ev, rtol=1e-11, atol=1e-13, method='DOP853')
    tU = sol.t_events[0][0]; gU = sol.y_events[0][0]
    print(f'  {loops}-loop: M_U = {mR*np.exp(tU):.4e} GeV, g_U = {gU[0]:.5f}, 1/alpha_U = {4*np.pi/gU[0]**2:.3f}')
    if loops == 2: MU2, gU2 = mR * np.exp(tU), gU[0]
MPl = 2.435e18
a_inv = lambda g: 4 * np.pi / g**2
tP = np.log(MPl / mR)
inv1 = a_inv(g0) - bPS / (2 * np.pi) * tP
print(f'  one loop at M_Pl(reduced): 1/alpha_4 = {inv1[0]:.2f}, 1/alpha_L = 1/alpha_R = {inv1[1]:.2f}')

print('\n=== (3) f_Phi and cutoff ===')
f = MU2 / gU2
print(f'  f_Phi = M_U/g_U = {f:.3e} GeV; 4 pi f_Phi = {4*np.pi*f:.3e} GeV; with N = 24 Goldstones, 4 pi f/sqrt(N) = {4*np.pi*f/np.sqrt(24):.2e}')

print('\n=== (4) weak boost coupling: f_Phi = m_b/g_b ===')
for Ms in (MPl / 10, MPl):
    gb = 4 * np.pi * MU2 / Ms
    print(f'  4 pi f_Phi >= M_s = {Ms:.2e} with m_b = M_U needs g_b <= {gb:.2e}, i.e. |kappa_boost|/kappa_compact >= {(gU2/gb)**2:.2e}')
# one-loop running from M_U to M_Pl with the 24 boosts (massive vectors (6,2,2): gauge part -11/3 T + eaten real Goldstones +1/6 T)
Tb = np.array([4.0, 6.0, 6.0])        # Dynkin indices of the real (6,2,2) under SU4, SU2L, SU2R
db = (-11 / 3 + 1 / 6) * Tb
b1 = np.array([float(x) for x in bPS])
MU1 = 9.4749e14
inv_U = a_inv(0.5553)  # placeholder, recomputed below at one loop
sol = solve_ivp(rge, [0, 20], g0, args=(bPS, BPS, 1), events=lambda t, g, *a: g[0] - g[1], rtol=1e-12, atol=1e-14)
tU1 = sol.t_events[0][0]; gU1 = sol.y_events[0][0][0]; MU1 = mR * np.exp(tU1)
for nm, bb in (('W1 content only', b1), ('W1 + boosts at M_U', b1 + db)):
    inv = a_inv(gU1) - bb / (2 * np.pi) * np.log(MPl / MU1)
    print(f'  {nm:22s}: b = {np.round(bb, 4)}; at M_Pl(reduced) 1/alpha_4 = {inv[0]:.2f}, 1/alpha_L = {inv[1]:.2f}, '
          f'difference {inv[0]-inv[1]:+.2f} ({100*(inv[0]-inv[1])/inv[1]:+.1f}%)')
# mixed 40 generators: plane-V+ = 4 x (6,1,1), plane-V- = 4 x (1,2,2): indices
print('  indices of the mixed 40 (as 4 copies of the vector of so(6) and of so(4)): SU4', 4 * 1, ', SU2L', 4 * 1, ', SU2R', 4 * 1, '(equal)')
