"""TD C1: the scale gap in the model's own numbers (26 Nov 2026).
(1) heat-kernel induced gravity: Mbar^2 = Lambda^2 N_eff /(96 pi^2), N_eff = N_0 (1-6 xi) + N_Weyl - 4 N_V
    (a_1 per real scalar (1/6 - xi) R; per Weyl fermion +R/6 after the loop sign; per vector (with 2 ghosts) -4 R/6;
    cutoff regulator, coefficient regulator-dependent; graviton loop omitted).
(2) PS gauge meeting point g4 = gL (= gR by parity) from W1's matching values at m_R = 4.518e13 (record), content above
    m_R: Delta_R, Delta_L (10,1,3)+(10,3,1), Phi (1,2,2), Sigma (15,2,2) complex, 3 families; + 0/1/2 sextets (6,1,1)
    complex. One loop closed form; two loops (pure gauge; Yukawa shift 2e-8 relative in the record's ref_meet) with my
    own integrator, b and B from the same Machacek-Vaughn formulae as the record's referee (ref_meet.py), re-coded.
(3) one-loop pure-scalar pole above Lambda_b of the norm coupling, V = (lambda_N/4)(phi.phi)^2 (W1's convention),
    16pi^2 dlam/dt = 2(n+8) lam^2: equal weights n = 128, 248, 260; and the weighted perfect square of the benchmark
    (Delta weight 1, Phi pF = 0.3, Sigma pS = 0.9, sextet in the decuplets' norm), leading order in 1/N.
Usage: py -3.11 td_gap.py > td_gap_output.txt"""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

MPL = 2.435e18          # reduced Planck mass
LB_HB = 1.375e15        # benchmark H_b (adopted, Test BS)
LB_HA = 1.5e15          # K1 / H_a2
MR = 4.518e13           # record m_R (W1)
MWR_HB = 1.144 * MR     # M_WR/m_R = 1.144 at H_b (DISPOSITIONS_BS)
K16 = 16 * math.pi ** 2

print("=" * 100)
print("(1) INDUCED GRAVITY, heat-kernel a_1, cutoff regulator")
N_V = 21                # PS: 15 + 3 + 3
N_W = 48                # 3 x 16 Weyl
contents = [("triplets + bidoublet (128 real)", 128),
            ("+ Sigma complex (248)", 248),
            ("+ Sigma + one sextet (260)", 260),
            ("+ Sigma + two sextets (272)", 272)]
for xi_lab, xi in [("xi = 0", 0.0), ("xi = 1/6", 1 / 6)]:
    for lab, N0 in contents:
        Neff = N0 * (1 - 6 * xi) + N_W - 4 * N_V
        if Neff > 0:
            r = math.sqrt(Neff / (96 * math.pi ** 2))
            print(f"  {xi_lab:8s} {lab:34s} N_eff = {Neff:7.1f}  Mbar/Lambda = {r:.4f}  Lambda for Mbar = M_Pl: {MPL / r:.3e} GeV")
        else:
            print(f"  {xi_lab:8s} {lab:34s} N_eff = {Neff:7.1f}  (<= 0: induced G has the wrong sign; no cutoff)")
for lab, L in [("Lambda_b (H_b)", LB_HB), ("1e16", 1e16), ("M_* proton 6.5e15", 6.5e15)]:
    need = 96 * math.pi ** 2 * (MPL / L) ** 2
    print(f"  N_eff needed to induce M_Pl at {lab:18s}: {need:.3e}  (species-scale count (M_Pl/L)^2 = {(MPL / L) ** 2:.3e});"
          f" shortfall vs 92 / 224: x{need / 92:.2e} / x{need / 224:.2e}")
# graviton loop, rough: the graviton+ghost a_1 in de Donder gauge is O(-10 to -20) in these units (literature from
# memory, not used).

print("=" * 100)
print("(2) PS GAUGE MEETING POINT (g4 = gL = gR)")
G0 = (0.568090, 0.540755)   # W1's (g4, gL) at m_R (record)
SU4 = {'1': (1, 0.0, 0.0), '4': (4, 0.5, 15 / 8), '6': (6, 1.0, 2.5), '10': (10, 3.0, 4.5), '15': (15, 4.0, 4.0)}
SU2 = {'1': (1, 0.0, 0.0), '2': (2, 0.5, 0.75), '3': (3, 2.0, 2.0)}
CG = (4.0, 2.0, 2.0)
BASE = [('S', ('10', '1', '3'), 1), ('S', ('10', '3', '1'), 1), ('S', ('1', '2', '2'), 1), ('S', ('15', '2', '2'), 1),
        ('F', ('4', '2', '1'), 3), ('F', ('4', '1', '2'), 3)]


def bB(content):
    S2F = np.zeros(3); S2S = np.zeros(3); CasF = np.zeros((3, 3)); CasS = np.zeros((3, 3))
    for kind, r, m in content:
        d = (SU4[r[0]][0], SU2[r[1]][0], SU2[r[2]][0])
        T = (SU4[r[0]][1], SU2[r[1]][1], SU2[r[2]][1])
        C = (SU4[r[0]][2], SU2[r[1]][2], SU2[r[2]][2])
        S2 = [T[a] * np.prod([d[b] for b in range(3) if b != a]) for a in range(3)]
        for a in range(3):
            w = m if kind == 'F' else 2 * m
            if kind == 'F':
                S2F[a] += w * S2[a]
            else:
                S2S[a] += w * S2[a]
            for b in range(3):
                (CasF if kind == 'F' else CasS)[a, b] += w * S2[a] * C[b]
    kap = 0.5
    b = np.array([11 / 3 * CG[a] - 4 / 3 * kap * S2F[a] - 1 / 6 * S2S[a] for a in range(3)])
    B = np.zeros((3, 3))
    for a in range(3):
        B[a, a] += -34 / 3 * CG[a] ** 2 + kap * 20 / 3 * CG[a] * S2F[a] + 1 / 3 * CG[a] * S2S[a]
        for c in range(3):
            B[a, c] += 4 * kap * CasF[a, c] + 2 * CasS[a, c]
    return b, B


variants = [("record (Sigma, no sextet)", BASE),
            ("+ one sextet (H_b)", BASE + [('S', ('6', '1', '1'), 1)]),
            ("+ two sextets (BS2)", BASE + [('S', ('6', '1', '1'), 2)]),
            ("no Sigma, no sextet (B2)", [x for x in BASE if x[1] != ('15', '2', '2')])]
meet = {}
for lab, cont in variants:
    b, B = bB(cont)
    t1 = (1 / G0[0] ** 2 - 1 / G0[1] ** 2) * K16 / (2 * (b[1] - b[0]))
    mu1 = MR * math.exp(t1)

    def rhs(t, g):
        gv = np.array([g[0], g[1], g[1]])
        dg = -b * gv ** 3 / K16 + gv ** 3 * (B @ (gv * gv)) / K16 ** 2
        return [dg[0], dg[1]]
    sol = solve_ivp(rhs, (0, 8), list(G0), method='DOP853', rtol=1e-12, atol=1e-14, dense_output=True)
    t2 = brentq(lambda t: sol.sol(t)[0] - sol.sol(t)[1], 0.5, 7.9, xtol=1e-13)
    mu2 = MR * math.exp(t2)
    gU = sol.sol(t2)[0]
    meet[lab] = (mu1, mu2)
    print(f"  {lab:28s} b = {np.round(b, 4)}  1L meet {mu1:.4e} GeV ({mu1 / MR:6.2f} m_R)  2L(pure gauge) {mu2:.4e} "
          f"({mu2 / mu1:.4f} of 1L); 1/alpha_U(2L) = {4 * math.pi / gU ** 2:.3f}")
    print(f"      ratio to Lambda_b(H_b) = 1.375e15: 1L {mu1 / LB_HB:.3f}, 2L {mu2 / LB_HB:.3f};   to 1.5e15: 1L {mu1 / LB_HA:.3f}, 2L {mu2 / LB_HA:.3f}")
print("  (control: the record's 1L 1.0755831e15 and 2L 1.0033e15 for the first row)")

print("=" * 100)
print("(3) ONE-LOOP PURE-SCALAR POLE OF THE NORM COUPLING ABOVE Lambda_b, V = (lam/4)(phi.phi)^2")
for lab, n in [("equal weights n = 128", 128), ("equal weights n = 248", 248), ("equal weights n = 260", 260)]:
    for lam in (0.3, 1.0, 3.0):
        t = K16 / (2 * (n + 8) * lam)
        print(f"  {lab:24s} lambda_N = {lam:3.1f}: pole {t:.3f} e-fold above; from 1.375e15 -> {LB_HB * math.exp(t):.3e} GeV")
# weighted perfect square, leading order in 1/N: lam_ij = w_i w_j, 16pi^2 d lam_ij/dt = 8 sum_k n_k lam_ik lam_kj in
# V = sum lam_ij A_i A_j; translated to the (lam/4) convention the effective n is N_w = sum n_k w_k^2 (Delta weight 1).
nw = 120 + 12 + 0.3 * 8 + 0.9 * 120
for lam in (1.0,):
    t = K16 / (2 * (nw + 8) * lam)
    print(f"  weighted square (pF 0.3, pS 0.9, sextet in Delta norm): N_w = {nw:.1f}; lambda_N = 1: pole {t:.3f} e-fold, "
          f"{LB_HB * math.exp(t):.3e} GeV (leading order in 1/N; gauge terms omitted)")

print("=" * 100)
print("(4) THE LADDER (GeV), H_b")
rows = [("m_R (record)", MR), ("M_WR = 1.144 m_R", MWR_HB), ("gauge meet 2L, + sextet", meet["+ one sextet (H_b)"][1]),
        ("gauge meet 1L, + sextet", meet["+ one sextet (H_b)"][0]), ("Lambda_b (H_b)", LB_HB),
        ("scalar pole 1L (n=260, lam 1)", LB_HB * math.exp(K16 / (2 * 268))),
        ("M_* proton-decay scale (record)", 5.8e15), ("species scale 386 states (record)", 1.24e17),
        ("Mbar_Pl", MPL), ("induced-gravity cutoff, xi=0, 224", MPL / math.sqrt(224 / (96 * math.pi ** 2))),
        ("induced-gravity cutoff, xi=0, 92", MPL / math.sqrt(92 / (96 * math.pi ** 2)))]
for lab, v in rows:
    print(f"  {lab:38s} {v:.3e}   log10 {math.log10(v):6.3f}   / Lambda_b {v / LB_HB:9.3e}")
print(f"  Lambda_b/M_WR = {LB_HB / MWR_HB:.2f};  Mbar_Pl/Lambda_b = {MPL / LB_HB:.1f} ({math.log(MPL / LB_HB):.2f} e-folds, "
      f"{math.log10(MPL / LB_HB):.2f} decades); G_N Lambda_b^2 = {(LB_HB / MPL) ** 2 / (8 * math.pi):.2e}")
