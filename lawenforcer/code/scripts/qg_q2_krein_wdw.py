"""Q2: the fibre Krein forms under the ADM split Cl(6,4) = Cl(5,1) (x)^ Cl(1,3): which coast is reading A, and where is
DeWitt's time?  Uses fst_check2's gammas: Gamma_0..5 Hermitian (positive block), Gamma_6..9 anti-Hermitian (negative block).
ADM assignment: three-metric block V_3 = {Gamma_0..Gamma_4 (traceless three-metric modes), Gamma_9 (conformal mode)};
lapse-shift block V_ls = {Gamma_5 (lapse-like), Gamma_6, Gamma_7, Gamma_8 (shifts)}.  All prints prefixed '##'."""
import json
import numpy as np
import fst_check2 as F
from fst_check2 import Gam, chi_p, chi_m, chi, close
np.set_printoptions(precision=4, suppress=True, linewidth=160)
out = {}
def P(*a): print("##", *a, flush=True)
N = 32
def prod(ms):
    Pm = np.eye(N, dtype=complex)
    for m in ms: Pm = Pm @ m
    return Pm
def sign_of(A, B):
    for ph in (1, -1, 1j, -1j):
        if close(A, ph * B): return ph
    return None
# ---------- blocks ----------
G3 = [Gam[0], Gam[1], Gam[2], Gam[3], Gam[4], Gam[9]]        # Cl(5,1): five Hermitian + conformal (anti-Hermitian)
Gls = [Gam[5], Gam[6], Gam[7], Gam[8]]                      # Cl(1,3): lapse (Hermitian) + three shifts (anti-Hermitian)
def check_cl(G, signs):
    for a in range(len(G)):
        for b in range(len(G)):
            ac = G[a] @ G[b] + G[b] @ G[a]
            want = 2 * signs[a] * np.eye(N) if a == b else 0 * ac
            if not close(ac, want): return False
    return True
P(f"Cl(5,1) block relations: {check_cl(G3, [1,1,1,1,1,-1])}; Cl(1,3) block relations: {check_cl(Gls, [1,-1,-1,-1])}; blocks anticommute: {all(close(a @ b, -b @ a) for a in G3 for b in Gls)}")
# ---------- paper's formulas per block (acting on the whole S; the block's own chirality and eta's) ----------
def paper_chi(G, p, q): return (1j) ** ((p - q) // 2) * prod(G)
def paper_etas(G, p, q, ch):
    Ms = prod([g for g in G if close(g, g.conj().T)]); Mas = prod([g for g in G if close(g, -g.conj().T)])
    return (1j) ** (q * (q - 1) // 2) * np.linalg.matrix_power(ch, q) @ Mas, (1j) ** (p * (p + 1) // 2) * np.linalg.matrix_power(ch, p) @ Ms
chi3 = paper_chi(G3, 5, 1); chils = paper_chi(Gls, 1, 3)
etap3, etam3 = paper_etas(G3, 5, 1, chi3); etapl, etaml = paper_etas(Gls, 1, 3, chils)
Gconf = Gam[9]; Glapse = Gam[5]; shifts = prod([Gam[6], Gam[7], Gam[8]])
P(f"three-metric block: eta_+(5,1) = ({sign_of(etap3, prod(G3[:5]))}) Gamma_0..Gamma_4 [product of the five traceless-mode gammas]; eta_-(5,1) = ({sign_of(etam3, Gconf)}) Gamma_conf  [i Gamma_conf up to sign]")
P(f"lapse-shift block: eta_+(1,3) = ({sign_of(etapl, Glapse)}) Gamma_lapse; eta_-(1,3) = ({sign_of(etaml, shifts)}) Gamma_sh1 Gamma_sh2 Gamma_sh3")
# Krein signs: which generators are Krein-self-adjoint under each
def krein_signs(eta, G): return [int(np.sign(np.real(np.trace(eta @ g.conj().T @ eta @ g.conj().T)))) if False else (1 if close(eta @ g.conj().T @ eta, g) else -1) for g in G]
P(f"Krein signs of the six Cl(5,1) generators under eta_+(5,1): {krein_signs(etap3, G3)}; under eta_-(5,1): {krein_signs(etam3, G3)}")
# ---------- Q2.1: chi_- and chi_+ as products ----------
P(f"Q2.1: chi_- = ({sign_of(chi_m, prod([Gam[6], Gam[7], Gam[8], Gam[9]]))}) Gamma_sh1 Gamma_sh2 Gamma_sh3 Gamma_conf ; chi_+ = ({sign_of(chi_p, prod(Gam[:6]))}) Gamma_0...Gamma_5 (phase i expected)")
# ---------- Q2.2: BBB product rule, three-metric factor first ----------
# In the graded product the total operators are eta = i^{|eta1||eta2|} eta1 chi1^{|eta2|} (x)^ eta2 chi2^{|eta1|};
# since both factors act on the same S here, (T1 (x)^ T2) = T1 chi1^{|T2|} T2 (chi1 = chi3 is the grading of the first factor).
def parity(X, ch): return 0 if close(ch @ X, X @ ch) else 1
def graded_product(e1, e2):
    a1, a2 = parity(e1, chi3), parity(e2, chils)
    E1 = e1 @ np.linalg.matrix_power(chi3, a2); E2 = e2 @ np.linalg.matrix_power(chils, a1)
    pE2 = parity(E2, chils)
    return (1j) ** (a1 * a2) * E1 @ np.linalg.matrix_power(chi3, pE2) @ E2
etaWW = graded_product(etap3, etapl); etaEE = graded_product(etam3, etaml); etaWE = graded_product(etap3, etaml); etaEW = graded_product(etam3, etapl)
for name, e in (("West(5,1) x West(1,3)", etaWW), ("East(5,1) x East(1,3)", etaEE), ("West(5,1) x East(1,3)", etaWE), ("East(5,1) x West(1,3)", etaEW)):
    P(f"Q2.2: {name}: = ({sign_of(e, chi_m)}) chi_-  or  ({sign_of(e, chi_p)}) chi_+ ; fundamental symmetry (Hermitian, square 1): {close(e, e.conj().T) and close(e @ e, np.eye(N))}")
TABLE = {(1, 1): 0, (-1, -1): 2, (-1, 1): 4, (1, -1): 6}
def mn(p, q, coast): return ((p + q) % 8, (p - q) % 8) if coast == "W" else ((p + q) % 8, (q - p) % 8)
P(f"      (m,n): West(5,1) {mn(5,1,'W')}, West(1,3) {mn(1,3,'W')}, sum {tuple((a+b)%8 for a,b in zip(mn(5,1,'W'), mn(1,3,'W')))}; East(5,1) {mn(5,1,'E')}, East(1,3) {mn(1,3,'E')}, sum {tuple((a+b)%8 for a,b in zip(mn(5,1,'E'), mn(1,3,'E')))}")
# ---------- Q2.3: which directions are 'time' (Krein-self-adjoint generators square to +1 in the West coast) under chi_- and chi_+ ----------
P(f"Q2.3: under chi_- the Krein-self-adjoint generators are {[a for a in range(10) if close(chi_m @ Gam[a].conj().T @ chi_m, Gam[a])]} (all ten: West coast of the fibre; 'time' = the six positive directions incl. the five traceless modes and the lapse; conformal mode and shifts spacelike)")
P(f"      under chi_+ the generators are Krein-ANTI-self-adjoint: {[a for a in range(10) if close(chi_p @ Gam[a].conj().T @ chi_p, -Gam[a])]} (East coast: 'time' = the four negative directions: conformal mode and shifts)")
P(f"      Dirac adjoint with the conformal factor as the single time of three-superspace = eta_-(5,1) ~ i Gamma_conf: it enters chi_+ (East x East), not chi_- (reading A).")
out.update(WW_is_chim=str(sign_of(etaWW, chi_m)), EE_is_chip=str(sign_of(etaEE, chi_p)), etap3_is_prod5=str(sign_of(etap3, prod(G3[:5]))), etam3_is_conf=str(sign_of(etam3, Gconf)))
json.dump(out, open("../results/qg_q2_numbers.json", "w"), indent=1, default=str)
P("saved ../results/qg_q2_numbers.json")
