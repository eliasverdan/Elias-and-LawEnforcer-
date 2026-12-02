"""
Relative sign of the two pin+ structures on RP^4, and what the sum over them depends on.
=======================================================================================
Inputs from pin_rp4_test.py: eta(RP^4, s_+) = -1/4, eta(RP^4, s_-) = +1/4.
Fermion weight on structure s for nu Majoranas (regulator convention R0): exp(-i pi nu eta_s / 2)... written
below as Z_s = |Pf|^nu * exp(i pi nu eta_s / 2) (the overall sign convention does not affect any conclusion).

R1  The pin+ invertible terms (Omega_4^{Pin+} = Z16) are exp(i pi k eta / 2), k mod 16. Adding one multiplies
    Z_s by exp(i pi k eta_s / 2). Show: a relative sign between the two structures = k = 4 (up to an overall
    phase), i.e. the 'cos vs sin' question and the counterterm question are the same question.
R2  General weight with counterterm k: Z_+ + Z_- = 2|Pf|^nu cos(pi (nu + k) / 8). Zeros at nu + k = 4 mod 8.
R3  Which k leave the zero set nu = 4 mod 8 unchanged: k = 0, 8 (the k fixed by k -> -k, i.e. a real term).
R4  Twisted fermions: nu_+ fermions on s, nu_- on s (x) epsilon (the twist). Weight depends on nu_+ - nu_-.
R5  Boundary data: H^1(RP^4;Z2) -> H^1(RP^3;Z2) is an isomorphism (RP^3 is the 3-skeleton), so the two bulk
    structures induce DIFFERENT spin structures on an RP^3 slice. If the amplitude fixes the slice's spin
    structure, only one bulk structure contributes and no interference occurs.
"""
import numpy as np
eta = {'+': -0.25, '-': +0.25}
def Z(nu, s, k=0, absPf=1.0):
    # nu Majoranas on structure s, times the invertible term exp(i pi k eta/2)
    return absPf**nu * np.exp(1j*np.pi*nu*eta[s]/2) * np.exp(1j*np.pi*k*eta[s]/2)

print("=" * 78); print(" R1  RELATIVE SIGN = COUNTERTERM k = 4"); print("=" * 78)
for k in range(16):
    r = np.exp(1j*np.pi*k*eta['+']/2) / np.exp(1j*np.pi*k*eta['-']/2)
    tag = "  <- relative sign -1" if np.isclose(r, -1) else ("  <- no relative phase" if np.isclose(r, 1) else "")
    print(f"  k = {k:2d}: ratio of factors on (s_+, s_-) = {np.round(r, 4):>16}{tag}")
print("  A pure relative sign (Z_+ - Z_-) is k = 4 or 12 times an overall phase. So the two caveats in the memo")
print("  (relative sign; counterterm convention) are one question: the value of k.")

print("\n" + "=" * 78); print(" R2  WEIGHT WITH COUNTERTERM k"); print("=" * 78)
ok = True
for nu in range(16):
    for k in range(16):
        tot = Z(nu, '+', k) + Z(nu, '-', k)
        ok &= np.isclose(tot, 2*np.cos(np.pi*(nu + k)/8))
print(f"  Z_+ + Z_- = 2|Pf|^nu cos(pi(nu+k)/8) for all nu, k mod 16: {ok}")
print("  Only nu + k mod 16 is physical. nu alone depends on the regulator (the Pauli-Villars mass sign), which is")
print("  itself a shift of k. So 'nu = 4 mod 8' is not a statement about the fermion content by itself.")

print("\n" + "=" * 78); print(" R3  WHICH k ARE REAL / INVARIANT UNDER k -> -k"); print("=" * 78)
for k in range(16):
    if (-k) % 16 == k:
        print(f"  k = {k}: exp(i pi k eta/2) on (s_+, s_-) = {np.round(np.exp(1j*np.pi*k*eta['+']/2),4)}, {np.round(np.exp(1j*np.pi*k*eta['-']/2),4)} (real)")
print("  Only k = 0, 8 are fixed by k -> -k (complex conjugation of the weight, the antiunitary CRT map).")
print("  They give +-cos(pi nu/8): the zero set nu = 4 mod 8 is unchanged. Any other k moves it.")
print("  OPEN: whether Principle N (or reality of the RP^4 weight) actually requires k in {0, 8}.")

print("\n" + "=" * 78); print(" R4  TWISTED FERMIONS"); print("=" * 78)
ok = True
for nup in range(8):
    for num in range(8):
        tot = Z(nup, '+')*Z(num, '-') + Z(nup, '-')*Z(num, '+')
        ok &= np.isclose(tot, 2*np.cos(np.pi*(nup - num)/8))
print(f"  nu_+ untwisted + nu_- twisted fermions: weight 2cos(pi(nu_+ - nu_-)/8): {ok}")
print("  Twisting a fermion reverses its contribution: the twist enters the fermion weight directly.")

print("\n" + "=" * 78); print(" R5  BOUNDARY DATA ON AN RP^3 SLICE"); print("=" * 78)
print("  Cellular cohomology: RP^4 has one cell in each dimension 0..4; RP^3 is its 3-skeleton. The inclusion")
print("  induces isomorphisms on H^j(.;Z2) for j <= 3, in particular H^1(RP^4;Z2) = Z2 -> H^1(RP^3;Z2) = Z2.")
print("  So the twist bundle restricts to the non-trivial bundle on RP^3, and the two pin+ structures of RP^4")
print("  restrict to the two different spin structures of RP^3.")
print("  Consequence: if the no-boundary amplitude carries the slice's spin structure as data, each value picks")
print("  ONE bulk structure; |Z| is the same for both and there is no cos(pi nu/8) interference. The interference")
print("  arises only if the weight sums over the slice's spin structures as well.")
