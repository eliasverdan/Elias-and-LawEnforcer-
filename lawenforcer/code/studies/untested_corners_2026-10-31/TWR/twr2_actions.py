"""twr2_actions.py -- TWR-2: the four bosonic actions on the constant-field twisted arena (31 Oct 2026).
D_A(xi) = xi-slash + S + gamma5 P with S = D(Delta), P = D(H), Delta = (H+ - H-)/2, H = (H+ + H-)/2 (TWR-1; H+- = comp(X+-)).
A1 Tr f(D^dag D) [2002.11700 (4.29)];  A2 Tr f(D^+ D), D^+ = R D^dag R, R = gamma^0 (x) 1 [2002.11700 Def. 3.1, Sec. 4.2];
A3 Tr f(D^2);  A4 the functional of the twisted fermionic form <J xi, R D xi'> on H_R = {R xi = xi} [2002.11700 Sec. 4.1;
survey (81)]. Run: python twr2_actions.py > twr2_actions_output.txt
"""
import numpy as np
from scipy.integrate import quad
from twr_common import *

rng = np.random.default_rng(31303)
out = []


def line(tag, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {tag}: {detail}")
    out.append(ok)


def rsym(s=1.0):
    X = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    return s * (X + X.T) / 2


def DA(xi, Hp, Hm):
    return np.kron(slash(xi), np.eye(N)) + np.kron(PSp, Dmaj(Hp)) - np.kron(PSm, Dmaj(Hm))


Xp = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2)); Xm = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
Hp, Hm = 0.3 * comp(Xp), 0.3 * comp(Xm)
H, Dl = (Hp + Hm) / 2, (Hp - Hm) / 2
S, P = np.kron(I4s, Dmaj(Dl)), np.kron(I4s, Dmaj(H))
G5 = np.kron(g5, np.eye(N))
xi = rng.normal(size=4)
D = DA(xi, Hp, Hm)
line('decomposition D_A = xi-slash + S + gamma5 P', close(D, np.kron(slash(xi), np.eye(N)) + S + G5 @ P), 'S = D(Delta), P = D(H)')

# ---------------- A1: Laplace type with finite endomorphism
DD = D.conj().T @ D
lead = np.kron(slash(xi), np.eye(N)).conj().T @ np.kron(slash(xi), np.eye(N))
first = DD - lead - (S + G5 @ P) @ (S + G5 @ P)
lap = close(lead, np.dot(xi, xi) * np.eye(NT))
fo = close(first, 2 * S @ np.kron(slash(xi), np.eye(N)))
GM = [np.kron(g, np.eye(N)) for g in gam]
om = [1j * S @ GM[m] for m in range(4)]
E0 = -(S + G5 @ P) @ (S + G5 @ P) - sum(o @ o for o in om)
Etw = 3 * S @ S - P @ P - G5 @ (S @ P + P @ S)
line('A1 Laplace type', lap and fo and close(E0, Etw),
     'leading symbol |xi|^2 1; first-order term 2 S xi-slash = connection omega_mu = i S gamma_mu (not a gauge field); '
     'E = 3S^2 - P^2 - gamma5{S,P} (TW T2) at constant fields: a4 is a single trace (KS G4)')
W = np.linalg.qr(rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)))[0]
for name in CUTOFFS:
    v1 = V_A1(Hp, Hm, name); v2 = V_A1(W @ Hp @ W.T, W @ Hm @ W.T, name)
    line(f'A1 diagonal U(8) invariance [{name}]', abs(v1 - v2) < 1e-10 * abs(v1), f'V(H+,H-) = {v1:.12f}, V(W H+ W^T, W H- W^T) = {v2:.12f}')
d1 = V_A1(Hp, Hm, 'exp'); d2 = V_A1(Hp, Hp, 'exp')
print(f'  A1 is not a function of spec D(H) alone when Delta != 0: V(H+,H-) = {d1:.6f} vs V at Delta = 0 with the same H+: {d2:.6f}')

# ---------------- A3 = A1 on the paper's (selfadjoint) arena
line('A3 = A1 on the selfadjoint arena', close(D, D.conj().T) and close(D @ D, DD), 'D_A = D_A^dag (TWR-1: 1e-15), so D_A^2 = D_A^dag D_A')

# ---------------- A2: the rho-adjoint
Dp = Rtw @ D.conj().T @ Rtw
Hs = 0.3 * comp(Xp)
D0 = DA(xi, Hs, Hs)
lam = np.linalg.eigvals(Rtw @ D0.conj().T @ Rtw @ D0)
dvals = np.linalg.eigvalsh(Dmaj(Hs))
Ev = np.sqrt(np.dot(xi[1:], xi[1:]) + dvals ** 2)
pred = np.concatenate([(xi[0] + 1j * Ev) ** 2, (xi[0] - 1j * Ev) ** 2])
pred = np.concatenate([pred, pred])
ok = np.allclose(np.sort_complex(np.round(lam, 9)), np.sort_complex(np.round(pred, 9)), atol=1e-7)
leadp = Rtw @ lead @ Rtw
line('A2 spectrum at Delta = 0', ok, 'eig(D^+ D) = (xi_0 +- i sqrt(|xi_vec|^2 + d^2))^2, d in spec D(H): complex; leading symbol '
     f'(xi_0 +- i|xi_vec|)^2 (not Laplace type, not elliptic): {not close(Rtw @ np.kron(slash(xi), np.eye(N)) @ Rtw @ np.kron(slash(xi), np.eye(N)), np.dot(xi, xi) * np.eye(NT))}')
fexp, fp3 = CUTOFFS['exp'][0], CUTOFFS['pow3'][0]
grow = []
for k in (1.0, 2.0, 3.0, 4.0):
    Dk = DA(np.array([0, k, 0, 0.0]), Hs, Hs)
    lk = np.linalg.eigvals(Rtw @ Dk.conj().T @ Rtw @ Dk)
    grow.append(float(np.abs(np.sum(fexp(lk)))))
ks = np.linspace(0.5, 1.5, 20001)
minpole = min(float(np.min(np.abs(1 + np.linalg.eigvals(Rtw @ DA(np.array([0, k, 0, 0.0]), Hs, Hs).conj().T @ Rtw
                                                         @ DA(np.array([0, k, 0, 0.0]), Hs, Hs))))) for k in ks[::400])
line('A2 trace not defined for the protocol cutoffs', grow[-1] > 1e4 * grow[0] and minpole < 1e-2,
     f'f = e^-u: |tr f(D^+D)| at xi = (0,k,0,0), k = 1..4: {[f"{g:.3e}" for g in grow]} (grows like e^(k^2): no convergent '
     f'momentum integral); f = (1+u)^-3: min |1 + lambda| on xi_0 = 0, k in [0.5, 1.5] = {minpole:.2e} (poles on the real '
     f'momentum domain at xi_0 = 0, |xi_vec|^2 = 1 - d^2, a triple pole in the (xi_0, |xi_vec|) plane: not integrable)')
# informative: a declared xi_0-first contour prescription
for Ev_ in (0.5, 2.0):
    re = quad(lambda x: np.real(np.exp(-(x + 1j * Ev_) ** 2)), -12, 12, limit=400)[0]
    p3 = quad(lambda x: np.real((1 + (x + 1j * Ev_) ** 2) ** -3.0), -60, 60, limit=800, points=[0.0])[0]
    print(f'  [declared xi_0-first prescription] E = {Ev_}: int dxi_0 e^-(xi_0+iE)^2 = {re:.10f} (sqrt(pi) = {np.sqrt(np.pi):.10f}); '
          f'int dxi_0 (1+(xi_0+iE)^2)^-3 = {p3:.10f} (3pi/8 theta(1-E) = {3 * np.pi / 8 * (Ev_ < 1):.10f})')


def V_A2_declared(H):
    """xi_0-first prescription, f = (1+u)^-3: V ~ sum_d (4pi/3)(3pi/8) (1 - d^2)_+^(3/2) over d in spec D(H) (x2 spin), minus H = 0."""
    d = np.linalg.eigvalsh(Dmaj(H))
    return float(np.sum(np.clip(1 - d ** 2, 0, None) ** 1.5 - 1.0))


for Mv in (3e-4, 1e-2, 0.3):
    s = np.sqrt(Mv)
    vals = {lab: V_A2_declared(s * Hh) for lab, Hh in [('D5', H_D5), ('S8', H_S8), ('cone spread', H_conespread), ('E', H_E)]}
    print(f'  [declared, pow3, Delta = 0] M = {Mv:g}: ' + ', '.join(f'{k} {v:.6e}' for k, v in vals.items())
          + f'  -> rank one is the {"MAX" if vals["D5"] > max(vals["S8"], vals["cone spread"]) else "min"} (exp cutoff: H-blind)')

# ---------------- A4: the twisted fermionic form on H_R
PR, PmR = (np.eye(NT) + Rtw) / 2, (np.eye(NT) - Rtw) / 2
jmap = close(J(PR), PmR)
K = PmR @ Rtw @ D @ PR
xi2 = xi.copy(); xi2[0] += 1.7
K2 = PmR @ Rtw @ DA(xi2, Hp + 0.5 * comp(Xm), Hm - 0.5 * comp(Xm)) @ PR   # same H, shifted Delta and xi_0
indep = close(K, K2)
svK = np.sort(np.linalg.svd(K, compute_uv=False))[::-1][:64]
dH = np.linalg.eigvalsh(Dmaj(H))
predK = np.sort(np.sqrt(np.dot(xi[1:], xi[1:]) + np.concatenate([dH, dH]) ** 2))[::-1]
line('A4 compression', jmap and indep and np.allclose(svK, predK, atol=1e-9),
     f'J maps H_R to H_-R: {jmap}; the form <J xi, R D_A xi\'> on H_R is the map P_-R R D_A P_R; it does not depend on xi_0 '
     f'or on Delta (S): {indep}; its singular values^2 = |xi_vec|^2 + d^2, d in spec D(H): {np.allclose(svK, predK, atol=1e-9)}')
print('  => A4 = Tr_{H_R} f(K^dag K / Lambda^2) is xi_0-independent (int dxi_0 diverges; per unit xi_0 it is the 3D density '
      'F3(m) = int d^3k [f(k^2 + m) - f(k^2)]) and blind to the twist field; unrestricted, |Pf| ~ |det(R D_A)| = |det D_A| (A1-type)')


def F3(m, name):
    return (np.sqrt(np.pi) / 4) * (np.exp(-m) - 1) if name == 'exp' else (np.pi / 16) * ((1 + m) ** -1.5 - 1)


for name in CUTOFFS:
    for Mv in (3e-4, 1e-2, 0.3):
        s = np.sqrt(Mv)
        vals = {lab: float(np.sum(F3(takagi(s * Hh) ** 2, name))) for lab, Hh in
                [('D5', H_D5), ('S8', H_S8), ('cone spread', H_conespread), ('E', H_E)]}
        print(f'  [A4 per unit xi_0, {name}] M = {Mv:g}: ' + ', '.join(f'{k} {v:.6e}' for k, v in vals.items())
              + f'  -> rank one is the {"MAX" if vals["D5"] > max(vals["S8"], vals["cone spread"]) else "min"}; '
              f'eta = V(E) - V(D5) = {vals["E"] - vals["D5"]:.1e}')
mm = np.linspace(0, 2, 2001)
conv = all(np.all(np.diff(F3(mm, n), 2) > 0) for n in CUTOFFS)
line('A4 3D density convex (Schur-convex sum: rank one is the fixed-norm maximum)', conv, 'F3 for e^-u and (1+u)^-3 on m in [0, 2]')
print(f'TWR-2: {sum(out)}/{len(out)} checks PASS')
