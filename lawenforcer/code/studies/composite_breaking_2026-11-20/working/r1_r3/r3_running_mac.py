"""r3_running_mac.py - Scoping CB, route R3 (ii): three families, no scalars. 20 Nov 2026. Exact rationals + floats.

One loop: 1/alpha_i(mu) = 1/alpha_U - (b_i / 2 pi) ln(M/mu) below a common scale M, so the one-loop pole is at
Lambda_i = M exp(-2 pi / (b_i alpha_U)). b = (32/3, 10/3, 10/3) (REPORT_S2 s.1).
Most-attractive-channel (HEURISTIC): one-gauge-boson exchange in channel r1 x r2 -> R has strength proportional to
g^2 [C2(R) - C2(r1) - C2(r2)] / 2 ; negative = attractive. Left-handed Weyl fields: Q = (4,2,1), Qc = (4b,1,2), with a
family index. A Lorentz-scalar bilinear of two identical multiplets must be symmetric in (gauge x family) indices.

EXPECTED (written before the first run)
 E1  SU(4) is strong first for every alpha_U; Lambda_4/Lambda_2 = exp[(2 pi/alpha_U)(3/10 - 3/32)] = exp(1.296/alpha_U).
 E2  SU(4) channels: 4 x 4b -> 1 is the most attractive (-15/4); 6 is attractive (-5/4); 15 (+1/4) and 10 (+3/4) repulsive.
     So the condensate is Q Qc in (1,2,2) (QCD-like), breaking SU(2)_L x SU(2)_R -> SU(2)_V, SU(4) unbroken.
 E3  The Standard-Model-singlet B-L-breaking channel Qc Qc -> (10b,1,3) has a positive (repulsive) coefficient under
     both SU(4) (+3/4) and SU(2)_R (+1/2): for no pair (g_4^2, g_R^2) is it attractive.
 E4  Among Qc Qc channels the most attractive is (6,1,1) for every coupling ratio (record X7), family-symmetric.
"""
from fractions import Fraction as Fr
import math

b4, b2 = Fr(32, 3), Fr(10, 3)
print("== E1 one-loop scales, N = 3, no scalars: b = (32/3, 10/3, 10/3) ==")
coef = 1 / b2 - 1 / b4
print(" 1/b_2 - 1/b_4 =", coef, "; ln(Lambda_4/Lambda_2) = 2 pi (33/160)/alpha_U =", round(2 * math.pi * float(coef), 4), "/ alpha_U")
print("  alpha_U   ln(M/Lambda_4)  ln(M/Lambda_2)  Lambda_4/Lambda_2   alpha_2(Lambda_4)")
for inv in (10, 20, 25, 30, 40, 50):
    a = 1 / inv
    l4 = 2 * math.pi / (float(b4) * a)
    l2 = 2 * math.pi / (float(b2) * a)
    a2 = 1 / (inv - float(b2) / (2 * math.pi) * l4)
    print(f"  1/{inv:<3d}    {l4:8.2f}        {l2:8.2f}        {math.exp(l2 - l4):10.3e}       1/{1/a2:.2f}")
print(" alpha_2 at Lambda_4: 1/alpha_2 = (1/alpha_U)(1 - b_2/b_4) = (11/16)/alpha_U: SU(2)s still weak when SU(4) confines.")
print(" unequal start: SU(2)_R is strong first only if 1/(b_2 alpha_R) < 1/(b_4 alpha_4), i.e. alpha_R/alpha_4 > b_4/b_2 =", b4 / b2)

print("\n== E2-E4 channels ==")
C4 = {"1": Fr(0), "4": Fr(15, 8), "6": Fr(5, 2), "10": Fr(9, 2), "15": Fr(4)}
C2 = {1: Fr(0), 2: Fr(3, 4), 3: Fr(2)}
print(" C2(SU(4)):", {k: str(v) for k, v in C4.items()}, " C2(SU(2)):", {k: str(v) for k, v in C2.items()})
# checks of the Casimirs from dim*C2 = dim(adj)*T : T(4)=1/2,T(6)=1,T(10)=3,T(15)=4
for nm, d, T in (("4", 4, Fr(1, 2)), ("6", 6, Fr(1)), ("10", 10, Fr(3)), ("15", 15, Fr(4))):
    assert C4[nm] == 15 * T / d, nm
chan = [
    # name, fields, SU(4) channel, SU(2)_L dims (r1,r2,R), SU(2)_R dims, symmetry of (colour, isospin) -> family symmetry, what it breaks
    ("Q Qc -> (1,2,2)", "1", (2, 1, 2), (1, 2, 2), "any family matrix", "SU(2)_L x SU(2)_R -> SU(2)_V; SU(4) kept (QCD-like)"),
    ("Q Qc -> (15,2,2)", "15", (2, 1, 2), (1, 2, 2), "any", "SU(4) and both SU(2)"),
    ("Qc Qc -> (6,1,1)", "6", (1, 1, 1), (2, 2, 1), "colour A, isospin A -> family S", "SU(4) -> Sp(4) or SU(2)xSU(2) type; colour broken"),
    ("Qc Qc -> (6,1,3)", "6", (1, 1, 1), (2, 2, 3), "colour A, isospin S -> family A", "colour and SU(2)_R"),
    ("Qc Qc -> (10b,1,3)", "10", (1, 1, 1), (2, 2, 3), "colour S, isospin S -> family S", "contains THE SM singlet, B-L = 2"),
    ("Qc Qc -> (10b,1,1)", "10", (1, 1, 1), (2, 2, 1), "colour S, isospin A -> family A", "colour singlet has Y = 1: breaks U(1)_Y"),
    ("Q Q  -> (6,1,1)", "6", (2, 2, 1), (1, 1, 1), "family S", "colour broken"),
    ("Q Q  -> (10,3,1)", "10", (2, 2, 3), (1, 1, 1), "family S", "SU(2)_L triplet, B-L = -2"),
]
print(f" {'channel':20s} {'k4':>6s} {'kL':>6s} {'kR':>6s}   V ~ k4 g4^2 + kL gL^2 + kR gR^2 (negative attractive)")
res = {}
for nm, r4, (l1, l2, lR), (s1, s2, sR), fam, what in chan:
    k4 = C4[r4] - 2 * C4["4"]
    kL = C2[lR] - C2[l1] - C2[l2]
    kR = C2[sR] - C2[s1] - C2[s2]
    res[nm] = (k4, kL, kR)
    print(f" {nm:20s} {str(k4):>6s} {str(kL):>6s} {str(kR):>6s}   {fam:34s} {what}")
k = res["Qc Qc -> (10b,1,3)"]
print("\n E3: (10b,1,3) coefficients", tuple(str(x) for x in k), ": all >= 0 and two > 0 -> repulsive for every g4^2, gR^2 > 0:",
      all(x >= 0 for x in k) and k[0] > 0 and k[2] > 0)
k6 = res["Qc Qc -> (6,1,1)"]
print(" E4: within Qc Qc, (6,1,1) has", tuple(str(x) for x in k6), ": the minimum of each coefficient separately:",
      all(k6[i] <= res[n][i] for n in res if n.startswith("Qc Qc") for i in range(3)))
kd = res["Q Qc -> (1,2,2)"]
print(" overall: Q Qc -> (1,2,2) has", tuple(str(x) for x in kd), "; it beats (6,1,1) iff (15/4) g4^2 > (5/4) g4^2 + (3/2) gR^2,"
      " i.e. gR^2/g4^2 <", Fr(5, 2) / Fr(3, 2), "(always true when SU(4) is the strong factor)")
print(" SU(4) alone is QCD with N_c = 4 and N_f = 2N = 6 Dirac flavours; 11 N_c/2 = 22 flavours lose freedom; N_f/N_c = 1.5.")
print(" Goldstones: SU(6)xSU(6) -> SU(6): 35; 3 eaten by the broken SU(2)_A combination; 32 pseudo-Goldstones.")
print("DONE")
