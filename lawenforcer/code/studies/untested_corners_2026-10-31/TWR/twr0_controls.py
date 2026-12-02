"""twr0_controls.py -- TWR-0: controls (31 Oct 2026). Run: python twr0_controls.py > twr0_controls_output.txt
(a) the flip rho of the full-product-grading doubling is implemented by R = gamma^0 (x) 1 and fixes exactly the diagonal;
(b) on fixed elements twisted first order = ordinary first order; witness a = e_R, b = e_C: ordinary |.|^2 = 2, product 8;
(c) twisted commutators bounded: principal symbol xi-slash pi(a) - pi(rho(a)) xi-slash = 0; native weak-swap control 64;
plus the record's finite-space controls, the A1 density control against RS lem:density, and TW's kinetic signs
K = 2 tr[(dP)^2 - (dS)^2] (a4, flat) reproduced from the operator D_A^dag D_A, with TW's +8 / -8 shape metric.
"""
import numpy as np
from twr_common import *

rng = np.random.default_rng(31301)
out = []


def line(tag, ok, detail):
    s = f"[{'PASS' if ok else 'FAIL'}] {tag}: {detail}"
    print(s)
    out.append(ok)
    return ok


# ---- record controls (itl_checks C1, C3)
cl = all(close(Gam[a] @ Gam[b] + Gam[b] @ Gam[a], (2 * (1 if a < 6 else -1) * np.eye(N)) if a == b else np.zeros((N, N)))
         for a in range(10) for b in range(10))
jok = (close(CF @ np.conj(CF), np.eye(N)) and close(JopF(gF), -gF) and close(JopF(chi_p), -chi_p) and close(JopF(chi_m), chi_m))
line('C0 Cl(6,4) and J_F', cl and jok, f'Clifford {cl}; J_F^2 = +1, J gF = -gF J, J chi+ = -chi+ J, J chi- = chi- J: {jok}')
Hr = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)); Hr = (Hr + Hr.T) / 2
ev = np.sort(np.linalg.eigvalsh(Dmaj(Hr)))
tk = np.sort(np.concatenate([takagi(Hr), -takagi(Hr), np.zeros(16)]))
line('C0 spec D(H) = {+-sigma_k} + 16 zeros', close(ev, tk, 1e-10), f'max dev {mx(ev - tk):.1e}; J-real: {close(JopF(Dmaj(Hr)), Dmaj(Hr))}')
line('C0 Hblock inverts Dmaj', close(Hblock(Dmaj(Hr)), Hr), 'H_ab = <J r_a, D(H) r_b>')

# ---- the algebra: representation, *, order zero, commutation with gamma_F, sector units
a, b = rand_alg(rng), rand_alg(rng)
A, B = piF(*a), piF(*b)
star_ok = close(piF(*alg_star(a)), A.conj().T)
oz = close(A @ JopF(B.conj().T) - JopF(B.conj().T) @ A, 0 * A)
gfc = close(A @ gF, gF @ A)
eR, eC = piF(*E_R), piF(*E_C)
units = close(eR, SECT['R']) and close(eC, Pm) and close(piF(*ONE_ALG), np.eye(N))
line('C0 A_PS = H_L + H_R + M_4(C)', star_ok and oz and gfc and units,
     f'pi(a^*) = pi(a)^dag {star_ok}; order zero [pi(a), J pi(b)^* J^-1] = 0 {oz}; [pi(a), gamma_F] = 0 {gfc}; '
     f'e_R = P_R, e_C = P_antiparticle, 1 -> 1: {units}')
# su(4)+su(2)_L+su(2)_R generators lie in pi(A) + pi(A)^o (Lie action): check the 21 PS generators act inside sectors
line('C0 PS generators preserve sectors', all(close(G @ SECT[s], SECT[s] @ G) for G in PS for s in SECT), '21 generators')

# ---- spinor factor
cliff = all(close(gam[m] @ gam[n] + gam[n] @ gam[m], 2 * (m == n) * I4s) for m in range(4) for n in range(4))
herm = all(close(g, g.conj().T) for g in gam)
JM2 = CM @ np.conj(CM)
jm = (close(CM @ np.conj(g5) @ CMi, g5) and all(close(CM @ np.conj(-1j * g) @ CMi, -1j * g) for g in gam))
line('C0 spinors', cliff and herm and jm and close(g5 @ g5, I4s),
     f'Euclidean Clifford {cliff}, Hermitian {herm}; J_M commutes with -i gamma^mu and gamma5: {jm}; J_M^2 = '
     f'{np.real(JM2[0,0]):+.0f} (KO-dim 4 expects -1)')

# ---- TWR-0 (a): the doubling and the flip
DF = Dmaj(H_D5)
xi = rng.normal(size=4)
D0 = Dprod(np.zeros(4), DF)
anti = close(Gamma @ D0 + D0 @ Gamma, 0 * D0) and close(Gamma @ Dprod(xi, DF) + Dprod(xi, DF) @ Gamma, 0 * D0)
a1, a2 = rand_alg(rng), rand_alg(rng)
P12, P21 = pi2(a1, a2), pi2(a2, a1)
impl = close(Rtw @ P12 @ Rtw.conj().T, P21)
RG = close(Rtw @ Gamma + Gamma @ Rtw, 0 * Gamma)
diag_fixed = close(Rtw @ pi2(a1, a1) @ Rtw.conj().T, pi2(a1, a1))
nondiag = mx(Rtw @ P12 @ Rtw.conj().T - P12)
JR = Ctot @ np.conj(Rtw) @ Ctoti
eps3 = '+1' if close(JR, Rtw) else ('-1' if close(JR, -Rtw) else 'none')
JGam = close(J(Gamma), -Gamma)
line('TWR-0(a) twist by grading', anti and impl and RG and diag_fixed and nondiag > 0.1,
     f'Gamma = gamma5 (x) gamma_F anticommutes with D (xi = 0 and random xi): {anti}; R = gamma^0 (x) 1 gives '
     f'R pi(a,a\') R^dag = pi(a\',a): {impl}; R Gamma = -Gamma R: {RG}; rho fixes (a,a): {diag_fixed}, moves (a1,a2) by '
     f'{nondiag:.2f}; J R = eps\'\'\' R J with eps\'\'\' = {eps3}; J Gamma = -Gamma J: {JGam}')


def tw_comm(D, Pa, Pra):
    return D @ Pa - Pra @ D


# ---- TWR-0 (b): twisted first order on fixed elements = ordinary first order; the witness
def opp(X):
    return J(X.conj().T)                     # pi^o(b^o) = J pi(b)^* J^-1


pa = pi2(E_R, E_R); pb = pi2(E_C, E_C)
for name, Dtot in [('xi = 0', D0), ('random xi', Dprod(xi, DF))]:
    first = tw_comm(Dtot, pa, pa)             # rho(a) = a on the diagonal
    bo, rbo = opp(pb), opp(pb)                # rho^o(b^o) = (rho(b))^o = b^o on the diagonal
    res = first @ bo - rbo @ first
    ordinary = (DF @ eR - eR @ DF) @ JopF(eC.conj().T) - JopF(eC.conj().T) @ (DF @ eR - eR @ DF)
    red = close(res, np.kron(g5, ordinary))
    n_ord = float(np.real(np.trace(ordinary.conj().T @ ordinary)))
    n_prod = float(np.real(np.trace(res.conj().T @ res)))
    line(f'TWR-0(b) witness a=e_R, b=e_C ({name})', red and abs(n_ord - 2) < 1e-10 and abs(n_prod - 8) < 1e-10,
         f'residual = gamma5 (x) ordinary residual: {red}; ordinary |.|^2 = {n_ord:.6f} (VP: 2); product |.|^2 = '
         f'{n_prod:.6f} (VP: 8); ordinary residual = D(H_D5) itself: {close(ordinary, DF)}')

# general fixed elements: twisted first-order residual equals gamma5 (x) ordinary residual
ok = True
for _ in range(5):
    a0, b0 = rand_alg(rng), rand_alg(rng)
    pa, pb = pi2(a0, a0), pi2(b0, b0)
    first = tw_comm(D0, pa, pa)
    res = first @ opp(pb) - opp(pb) @ first
    A0, B0 = piF(*a0), piF(*b0)
    ordn = (DF @ A0 - A0 @ DF) @ JopF(B0.conj().T) - JopF(B0.conj().T) @ (DF @ A0 - A0 @ DF)
    ok &= close(res, np.kron(g5, ordn))
line('TWR-0(b) reduction on 5 random fixed pairs', ok, 'twisted first order on rho-fixed elements = ordinary first order')

# ---- TWR-0 (c): bounded twisted commutators (principal symbol), and the native-twist control
ps_tw = max(mx(np.kron(slash(x), np.eye(N)) @ P12 - P21 @ np.kron(slash(x), np.eye(N))) for x in rng.normal(size=(5, 4)))
ps_un = min(mx(np.kron(slash(x), np.eye(N)) @ P12 - P12 @ np.kron(slash(x), np.eye(N))) for x in rng.normal(size=(5, 4)))
eL = SECT['L']; eRp = SECT['R']
native = [float(np.real(np.trace((np.kron(g, eL - eRp)).conj().T @ np.kron(g, eL - eRp)))) for g in gam]
line('TWR-0(c) principal symbols', ps_tw < 1e-12 and ps_un > 0.1 and all(abs(v - 64) < 1e-9 for v in native),
     f'max |xi-slash pi(a) - pi(rho(a)) xi-slash| = {ps_tw:.1e} (bounded); untwisted commutator symbol >= {ps_un:.2f} '
     f'(unbounded); native weak-swap symbol |gamma (x) (e_L - e_R)|^2 = {native} (VP: 64 each)')

# ---- A1 density control: Q-matrix reduction vs brute force 128-dim, and vs RS lem:density at H+ = H- = H
Hp = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)); Hp = 0.4 * (Hp + Hp.T) / 2
Hm = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)); Hm = 0.4 * (Hm + Hm.T) / 2
okb = True; devs = []
for x in rng.normal(size=(3, 4)):
    Dx = np.kron(slash(x), np.eye(N)) + np.kron(PSp, Dmaj(Hp)) - np.kron(PSm, Dmaj(Hm))
    D00 = np.kron(slash(x), np.eye(N))
    for name in CUTOFFS:
        f = CUTOFFS[name][0]
        lhs = np.sum(f(np.linalg.eigvalsh(Dx @ Dx))) - np.sum(f(np.linalg.eigvalsh(D00 @ D00)))
        k = np.linalg.norm(x)
        Q = np.block([[Hp, k * np.eye(8)], [k * np.eye(8), -Hm.conj().T]])
        lam = np.linalg.eigvalsh(Q.conj().T @ Q)
        rhs = 4 * np.sum(f(lam) - f(k * k))
        devs.append(abs(lhs - rhs)); okb &= abs(lhs - rhs) < 1e-9
line('A1 reduction: tr f(D_A^2)(xi) = 4 sum_j [f(lam_j(|xi|)) - f(|xi|^2)] + const', okb, f'max dev {max(devs):.1e} (3 xi, 2 cutoffs)')
for name in CUTOFFS:
    for Mv in (3e-4, 1e-2, 0.3):
        for lab, H in [('D5', H_D5), ('S8', H_S8), ('E', H_E), ('rand', Hr / np.linalg.norm(Hr))]:
            Hs = np.sqrt(Mv) * H / np.linalg.norm(H)
            v = V_A1(Hs, Hs, name)
            ex = float(np.sum(F_density(takagi(Hs) ** 2, name) - F_density(0.0, name)))
            if abs(v - ex) > 1e-10 * max(1, abs(ex)) + 1e-14:
                okb = False
    print(f'  [{name}] V_A1(H,H) vs sum_k F(sigma_k^2)-F(0): checked at M = 3e-4, 1e-2, 0.3 on D5, S8, E, random')
line('A1 density at Delta = 0 = RS lem:density (quadrature control)', okb, '160-node Gauss-Legendre, rel. tol 1e-10')
e = []
for name in CUTOFFS:
    for Mv in (3e-4, 1e-2, 0.3):
        s = np.sqrt(Mv)
        e.append((name, Mv, V_A1(s * H_E, s * H_E, name) - V_A1(s * H_D5, s * H_D5, name)))
line('eta = V(E) - V(D5) at Delta = 0 (Fact 1)', all(abs(x[2]) < 1e-15 for x in e), 'values ' + ', '.join(f'{x[0]} M={x[1]:g}: {x[2]:.1e}' for x in e))

# ---- TW's kinetic signs (a4, flat): D^dag D = -(d^2 + a.d + b), omega = a/2, E = b - d.omega - omega.omega
GM = [np.kron(g, np.eye(N)) for g in gam]


def kin_form(dK0):
    """two-derivative a4 density (1/2)tr E1^2 + (1/12) sum tr Omega1^2 for a plane wave d_0 K = dK0 (others 0)."""
    E1 = 0.5j * (GM[0] @ dK0 - dK0.conj().T @ GM[0])
    tot = 0.5 * np.trace(E1 @ E1)
    for nu in range(1, 4):
        Om = 0.5j * (GM[nu] @ dK0 + dK0.conj().T @ GM[nu])      # Omega1_{0 nu} = d_0 omega_nu
        tot += (2.0 / 12.0) * np.trace(Om @ Om)
    return float(np.real(tot))


dP = Dmaj(Hr / np.linalg.norm(Hr)); dS = Dmaj(Hp / np.linalg.norm(Hp))
kP = kin_form(np.kron(g5, dP)); kS = kin_form(np.kron(I4s, dS))
trP, trS = float(np.real(np.trace(dP @ dP))), float(np.real(np.trace(dS @ dS)))
line('TW kinetic signs: K = 2 tr[(dP)^2 - (dS)^2]', abs(kP - 2 * trP) < 1e-9 and abs(kS + 2 * trS) < 1e-9,
     f'P (gamma5 part, the inherited Majorana field): {kP:.4f} = 2 x {trP:.4f}; S (spin-scalar part, the twist field): '
     f'{kS:.4f} = -2 x {trS:.4f}')
# TW's six shape directions at X+ = X- = r X0 (r = 1): common (dX+ = dX-) and relative (dX+ = -dX-)
G = []
for i in range(3):
    for ph in (1, 1j):
        dX = np.zeros((4, 2), complex); dX[i, 1] = ph
        dH = comp_mixed(X0, dX) + comp_mixed(dX, X0)
        # a4 units: the untwisted potential is (1/2) tr E^2 = 2 tr D_F^4, i.e. c4 = 2 here; TW's K = c4 tr[..] = (1/2) G at
        # c4 = 1 is therefore G_TW = 2 * (kin_form / 2) = kin_form.  (Run 1 used 2 * kin_form: a normalisation slip.)
        G.append((kin_form(np.kron(g5, Dmaj(dH))), kin_form(np.kron(I4s, Dmaj(dH)))))
line('TW shape metric (K = (1/2) G, c4 = r = 1)', all(abs(g[0] - 8) < 1e-9 and abs(g[1] + 8) < 1e-9 for g in G),
     f'common directions G = {[round(g[0], 6) for g in G]}; relative directions G = {[round(g[1], 6) for g in G]} (TW: +8 six, -8 six)')
# gauge field and twisted vector (transverse plane wave d_0 A_1)
T = 0.5 * (suR[0] - suR[0].conj().T)
kW = kin_form(-1j * GM[1] @ np.kron(I4s, T))
Xh = piF(np.zeros(4), np.zeros(4), np.diag([1, 1, 1, -3.0]).astype(complex))
kX = kin_form(-1j * GM[1] @ Gamma @ np.kron(I4s, Xh))
sa = close((-1j * GM[1] @ Gamma @ np.kron(I4s, Xh)).conj().T, -1j * GM[1] @ Gamma @ np.kron(I4s, Xh))
trT, trX = float(np.real(-np.trace(T @ T))), float(np.real(np.trace(Xh @ Xh)))
line('a4 vector kinetic signs (transverse wave)', kW > 0 and kX < 0 and sa,
     f'ordinary gauge field (su(2)_R): {kW:.4f} = (4/3) x {trT:.4f} (healthy); Gamma-odd twisted vector X '
     f'(B-L direction, selfadjoint term {sa}): {kX:.4f} = -(4/3) x {trX:.4f} (wrong sign)')
print(f'TWR-0: {sum(out)}/{len(out)} checks PASS')
