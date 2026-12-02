"""
4b: what fixes the phase of the RP^4 fermion weight (the label k)?
================================================================
Computes, from the RP^4 Dirac spectrum of pin_rp4_test (structure s_+: lambda_k = -(-1)^k (k+2), mult d_k,
eta = -1/4), the regulated phase of a Dirac fermion of mass m with Pauli-Villars regulator M:
    phase(m, M) = sum_k d_k [arg(i lambda_k + m) - arg(i lambda_k + M)] e^{-eps (k+2)},  eps -> 0.
K1  Dirac fermion: massless, heavy with the regulator's sign, heavy with the opposite sign.
K2  Majorana = half of Dirac (det = Pf^2). Per Majorana on s_+: massless e^{-i pi/16}, heavy opposite e^{-i pi/8}
    (the Z16 SPT value), heavy same 1.
K3  Flipping the regulator sign conjugates the massless phase, so for light fermions alone the summed weight
    Z_+ + Z_- is regulator independent.
K4  General weight in a fixed scheme: nu light Majoranas, n heavy Majoranas with mass opposite to the regulator,
    an explicit pin+ term of k SPT units:  Z_+ + Z_- = 2|Pf| cos(pi (nu + 2n + 2k)/16).
K5  Consequences: zeros, the Standard-Model-like counts, comparison with paper 1 Remark 5.
"""
import mpmath as mp
mp.mp.dps = 25
dk = lambda k: 4*(k+1)*(k+2)*(k+3)//6
lam = lambda k: -(-1)**k*(k+2)                      # structure s_+

def phase(m, M, eps):
    tot = mp.mpf(0)
    for k in range(int(60/eps)):
        l = lam(k)
        tot += dk(k)*(mp.arg(1j*l + m) - mp.arg(1j*l + M))*mp.e**(-eps*(k+2))
    return tot

print("=" * 78); print(" K1  DIRAC FERMION ON (RP^4, s_+), REGULATOR M = +50"); print("=" * 78)
M = 50.0
res = {}
for label, m in [("massless (m = 0+)", 1e-8), ("heavy, same sign (m = +500)", 500.0), ("heavy, opposite sign (m = -500)", -500.0)]:
    vals = [phase(m, M, e)/mp.pi for e in (2e-3, 1e-3)]
    res[label] = vals[-1]
    print(f"  {label:<34} phase/pi = {mp.nstr(vals[0], 7)} (eps 2e-3), {mp.nstr(vals[1], 7)} (eps 1e-3)")
print("  => massless: pi*eta/2 = -pi/8;  heavy same sign: 0;  heavy opposite sign: pi*eta = -pi/4.")

print("\n" + "=" * 78); print(" K2  PER MAJORANA (half the Dirac phase)"); print("=" * 78)
print("  massless:             e^{-i pi/16} on s_+,  e^{+i pi/16} on s_-")
print("  heavy, opposite sign: e^{-i pi/8}  on s_+,  e^{+i pi/8}  on s_-   (the Z16 topological-superconductor value)")
print("  heavy, same sign:     1")
print("  Paper 1's Remark 5 uses exp(-+2 pi i nu/16) for nu Majoranas: that is the heavy, opposite-sign value,")
print("  not the value for light fermions.")

print("\n" + "=" * 78); print(" K3  REGULATOR SIGN"); print("=" * 78)
v = phase(1e-8, -M, 1e-3)/mp.pi
print(f"  massless Dirac with regulator M = -50: phase/pi = {mp.nstr(v, 7)}  (vs {mp.nstr(res['massless (m = 0+)'], 7)} with M = +50)")
print("  The regulator flip conjugates the light-fermion phase on each structure. Since s_- is the conjugate of s_+,")
print("  Z_+ + Z_- = 2|Pf| cos(pi nu/16) is unchanged: for light fermions the weight does not depend on the regulator.")
print("  Principle N (no choice among alternatives related by a symmetry): the two regulator signs are related by the")
print("  classical chiral rotation, and the weight is the same for both. No choice is made, so none is needed.")

print("\n" + "=" * 78); print(" K4  GENERAL WEIGHT IN A FIXED SCHEME"); print("=" * 78)
print("  Phase on s_+ = -pi (nu + 2n + 2k)/16, on s_- its negative:")
print("    Z_+ + Z_- = 2|Pf| cos(pi (nu + 2n + 2k) / 16)")
print("  nu = light Majoranas, n = heavy Majoranas with mass opposite to the regulator, k = explicit pin+ term")
print("  (in SPT units). An explicit k acts exactly like k heavy opposite-sign Majoranas: it is extra content, not")
print("  a choice Principle N forbids. A relative sign between structures is k = 4 SPT units (as in 4a).")
print("  Twisted fermions (4c) enter with the opposite sign: nu -> nu_+ - nu_-.")

print("\n" + "=" * 78); print(" K5  CONSEQUENCES"); print("=" * 78)
for nu in [1, 2, 4, 8, 16, 24, 45, 48]:
    c = mp.cos(mp.pi*nu/16)
    note = "  <- RP^4 drops out" if abs(c) < 1e-20 else ("  <- negative weight" if c < 0 else "")
    print(f"  nu = {nu:2d} light Majoranas: cos(pi nu/16) = {mp.nstr(c, 5):>8}{note}")
print("  Light fermions only: RP^4 drops out iff nu = 8 mod 16 (not 4 mod 8). The weight has period 32 in nu and")
print("  changes sign every 16: nu = 16 gives -1, nu = 32 gives +1.")
print("  Naive Standard-Model counts (Weyl = Majorana; above the electroweak scale all are light): 45 and 48 both give")
print("  a negative weight. Not conclusive: SM fermions need the CPT-based Spin-Z4 structure (4e), not plain Pin+.")
