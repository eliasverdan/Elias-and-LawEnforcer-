"""Referee check r6 (added after the coordinator relayed two findings of the proton-decay audit's referee, rc3).
Written independently; nothing imported from snc_checks.py or from the audit referee's rc3.

  X1  Normalisation of M_X. With the standard coupling (D Phi = dPhi - i g A^A [t^A, Phi], tr_10(t^A t^B) = delta^AB,
      i.e. T(10) = 1, the normalisation in which alpha_U = g^2/4pi comes out of the running), and a canonical Phi
      (kinetic (1/2) tr DPhi DPhi), the X mass at Phi0 = diag(a 1_6, -b 1_4) is computed from the mass matrix.
      The note uses SOL P4(c)'s M_X^2 = 2 g^2 (a+b)^2 with the standard g = 0.574.
  X2  Consequences: the sum rule in units of M_X^2, the c4 needed for the audit's corner, the r2 placement it needs,
      and the (Phi, T) numbers.
  X3  Once sign Phi = S is admitted (dimension 0 on the sector), other X-sector operators of dimension <= 4 exist:
        (i)  the gauge kinetic forms tr(F^T S F) (c') and tr(F^T S F S) (the note's 'beta term': in its table);
        (ii) an X-fermion operator J^mu . (S D_mu S), J the SO(10) current: S D S is antisymmetric and equals -2 X
             on the vacuum, 0 on the PS fields, so it shifts the X-fermion vertex only;
        (iii) a Stueckelberg-type X mass term v_S^2 tr((D S)^T D S), with a free dimension-2 coefficient.
      Checked on the vacuum and under random SO(10) rotations.
"""
import math, itertools
from pathlib import Path
import numpy as np
import scipy.linalg as sla

OUT = Path(__file__).resolve().parent / 'r6_xsector_normalisation_output.txt'
log = []
def p(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); log.append(s)
rng = np.random.default_rng(77006)
N = 10
# Hermitian generators of so(10) in the 10, tr(t^A t^B) = delta^AB
Xr = []
lab = []
for i in range(N):
    for j in range(i+1, N):
        X = np.zeros((N, N)); X[i, j] = 1/math.sqrt(2); X[j, i] = -1/math.sqrt(2); Xr.append(X)
        lab.append('so6' if j < 6 else ('so4' if i >= 6 else 'X'))
t = [1j*X for X in Xr]
p(f'X1 tr(t^A t^B): diag {np.real(np.trace(t[0]@t[0])):.3f}, max offdiag {max(abs(np.trace(t[A]@t[B])) for A in range(45) for B in range(45) if A != B):.1e}')
# su(2)_L inside so(4) on indices 6..9: J_L^k = (1/2)(L_k + K_k) with L rotations and K 'boosts' of so(4) = so(3) + R^3
def E(i, j):
    M = np.zeros((N, N)); M[i, j] = 1; M[j, i] = -1; return M
L = [E(7, 8), E(8, 6), E(6, 7)]          # rotations of the first three of (6,7,8,9)
K = [E(6, 9), E(7, 9), E(8, 9)]
JL = [-0.5j*(L[k] + K[k]) for k in range(3)]      # [L_i, L_j] = -eps L_k with E(i,j) = e_ij - e_ji, hence the sign
JR = [-0.5j*(L[k] - K[k]) for k in range(3)]
comm_ok = max(abs(JL[0]@JL[1] - JL[1]@JL[0] - 1j*JL[2]).max(), abs(JL[0]@JR[1] - JR[1]@JL[0]).max())
p(f'X1 su(2)_L closes ([J1,J2] = i J3) and commutes with su(2)_R: residual {comm_ok:.1e}; '
  f'tr_10(J_L^1 J_L^1) = {np.real(np.trace(JL[0]@JL[0])):.3f} (= T(doublet) x 2 doublets = 1/2 x 2: standard g_L is the T(10)=1 g)')
a, b = 1.3, 0.7
Phi0 = np.diag([a]*6 + [-b]*4)
g = 1.0
Mass = np.zeros((45, 45))
for A in range(45):
    for B in range(45):
        cA = -1j*g*(t[A]@Phi0 - Phi0@t[A]); cB = -1j*g*(t[B]@Phi0 - Phi0@t[B])
        Mass[A, B] = np.real(np.trace(cA.conj().T@cB))     # (1/2) tr(DPhi DPhi) = (1/2) A^A A^B Mass_AB
ev = np.linalg.eigvalsh(Mass)
Xev = sorted(set(np.round(ev, 8)))
p(f'X1 canonical mass^2 eigenvalues (g = 1): {Xev}; (a+b)^2 = {(a+b)**2:.4f}  =>  M_X = g (a+b), not sqrt(2) g (a+b)')
# the P4(c) number: unnormalised generators E_ij - E_ji (norm^2 2) give 2 (a+b)^2 per unit of the unnormalised field
Eu = E(0, 9)
c_u = Eu@Phi0 - Phi0@Eu
p(f'X1 with the unnormalised generator E_ij - E_ji: (1/2) tr([E,Phi0]^T [E,Phi0]) x 2 = {np.trace(c_u.T@c_u):.4f} = 2 (a+b)^2 '
  f'= {2*(a+b)**2:.4f} (SOL P4(c)); it is the physical M_X^2 only if g is the coupling of E_ij - E_ji, i.e. g_std/sqrt2')

# ---------- X2: consequences with the standard g
ai3, b4, tU = 38.94, 4/3, None
mR = 4.517990e13; d0 = 42.97 - 38.94
tU = 2*math.pi*d0/(22/3)
gU = math.sqrt(4*math.pi/(ai3 - b4*tU/(2*math.pi)))
MU = mR*math.exp(tU)
p(f'X2 g_U (one loop, K2) = {gU:.4f}; g_U^2 = {gU**2:.4f}')
for lab_, gg in (('note g = 0.574', 0.574), ('K2 two-loop 1/alpha_U = 37.25', math.sqrt(4*math.pi/37.25))):
    # (1,3,3) at 5 M_X and 20' at M_X/5: m2 sum = 25.04 M_X^2 = 4 c4 (a+b)^2 = 4 c4 M_X^2/g^2
    c4_can = 25.04*gg**2/4
    c4_note = 25.0*gg**2/2
    p(f'X2 corner with {lab_}: canonical c4 = 25.04 g^2/4 = {c4_can:.2f}; the note\'s (2c4/g^2) M_X^2 gives c4 >= 12.5 g^2 = {c4_note:.2f}')
x = 0.04/25.04
p(f'X2 the corner also fixes the middle root: (a - r2)/(a+b) = m2(20\')/sum = {x:.5f} = 1/{1/x:.0f}')
p(f'X2 bound "one remnant has m^2 >= ..." : canonical (2 c4/g^2) M_X^2; the note writes (c4/g^2) M_X^2')
apb_can = MU/gU; b_can = apb_can/2
mu_max = 246.22**2/(4*b_can)
p(f'X2 (Phi,T) with M_X = g (a+b): a+b = {apb_can:.3e}, b = {b_can:.3e} GeV; mu <= {mu_max:.2e} GeV (note 1.7e-11), mu/b <= {mu_max/b_can:.1e} '
  f'(note 2e-26); natural mu = b: v_T = {2*b_can:.2e}; mu = Mbar_Pl: v_T = {math.sqrt(4*2.435e18*b_can):.2e} GeV (note 1.8e15, 9.3e16)')
p(f'X2 four-fermion coefficient with minimal coupling: g_X^2/M_X^2 = 1/(a+b)^2 (canonical), not 1/(2 (a+b)^2); '
  f'the scaling tau_p ~ (f_X/fbar)^2 at fixed M_X and alpha_U is normalisation-independent')

# ---------- X3: the other degree-0 operators
S0 = np.diag([1.]*6 + [-1.]*4)
def blocks_of(F):
    return np.linalg.norm(F[:6, :6]), np.linalg.norm(F[6:, 6:]), np.linalg.norm(F[:6, 6:])
for blk in ('so6', 'so4', 'X'):
    worst_sds, worst_anti, stu = 0.0, 0.0, []
    for A, Xm in enumerate(Xr):
        if lab[A] != blk: continue
        DS = Xm@S0 - S0@Xm                   # D_mu S at the vacuum for A_mu = Xm (real antisymmetric, geometric form)
        SDS = S0@DS
        target = -2*Xm if blk == 'X' else np.zeros_like(Xm)
        worst_sds = max(worst_sds, abs(SDS - target).max())
        worst_anti = max(worst_anti, abs(SDS + SDS.T).max())
        stu.append(np.trace(DS.T@DS)/np.trace(Xm.T@Xm))
    p(f'X3 {blk:3s}: max|S DS - ({"-2X" if blk == "X" else "0"})| = {worst_sds:.1e}; S DS antisymmetric (|S DS + (S DS)^T| = {worst_anti:.1e}); '
      f'Stueckelberg tr(DS^T DS)/tr(X^T X) = {np.mean(stu):.3f}')
# covariance under a finite SO(10) rotation O: S -> O S O^T, A -> O A O^T  =>  S DS -> O (S DS) O^T
O = sla.expm(sum(rng.normal()*X for X in Xr))
Am = sum(rng.normal()*X for X in Xr)
S1, A1 = O@S0@O.T, O@Am@O.T
lhs = S1@(A1@S1 - S1@A1); rhs = O@(S0@(Am@S0 - S0@Am))@O.T
p(f'X3 covariance of S [A, S] under a random SO(10) rotation: residual {abs(lhs - rhs).max():.1e}')
# D (det -1 on each block) fixes S0: the operators are gauge-invariant, hence D-even
D = np.diag([1, 1, 1, 1, 1, -1, 1, 1, 1, -1.])
p(f'X3 D S0 D^T = S0: {np.allclose(D@S0@D.T, S0)}')
# effect on proton decay at fixed M_X and alpha_U: vertex g_X (1 + kappa) with kappa from J.(S DS)
for fX in (1.0, 17.4):
    for kap in (0.0, -0.5, 1.0):
        G = (1 + kap)**2/fX
        p(f'X3 f_X/fbar = {fX:5.1f}, X-fermion shift kappa = {kap:+.1f}: G_X/G_X(minimal, f_X = fbar) = {G:.4f} -> tau_p x {1/G**2:.1f}')
p('X3 => even with the narrower premise (gauge kinetic term = tr(F^T F) alone, f_X = fbar), kappa leaves tau_p free unless the')
p('      fermion couplings are also restricted (minimal coupling / polynomial in Phi). The Stueckelberg term moves M_X off g(a+b)')
p('      at fixed (a+b), so "proton decay sees only the vev" holds only without (ii) and (iii).')
OUT.write_text('\n'.join(log) + '\n', encoding='utf-8')
