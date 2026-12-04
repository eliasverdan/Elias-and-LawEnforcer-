"""One-loop check of the Pati-Salam scale fixed by the gauge couplings (QG boundary scoping, 10 Oct 2026).

With g_L = g_R and alpha_4 = alpha_3 at m_R, hypercharge matching in GUT normalisation reads
    1/alpha_1(m_R) = (3/5) 1/alpha_R(m_R) + (2/5) 1/alpha_4(m_R) = (3/5) 1/alpha_2(m_R) + (2/5) 1/alpha_3(m_R),
with Standard Model running below m_R. The scale depends only on the gauge data, not on the scalar content above m_R.
The record (24 Sep adjoint and parity tests) has m_R = 4.52e13 GeV at higher order.

Also prints the Coleman-Weinberg scale for a quartic that vanishes at k_tr and runs negative just below it:
V = (beta/4) phi^4 log(phi/k_tr) has its minimum at phi = k_tr exp(-1/4).
"""
import math

ALPHA_EM_INV = 127.95      # MS-bar, at M_Z
SIN2W = 0.23122            # MS-bar, at M_Z
ALPHA_S = 0.1180
MZ = 91.1876

a2 = ALPHA_EM_INV * SIN2W
aY = ALPHA_EM_INV * (1.0 - SIN2W)
a1 = 0.6 * aY
a3 = 1.0 / ALPHA_S
b1, b2, b3 = 41.0 / 10.0, -19.0 / 6.0, -7.0

F0 = a1 - 0.6 * a2 - 0.4 * a3
dF = (-b1 + 0.6 * b2 + 0.4 * b3) / (2.0 * math.pi)
t = -F0 / dF
mR = MZ * math.exp(t)
print(f"1/alpha_1 = {a1:.3f}, 1/alpha_2 = {a2:.3f}, 1/alpha_3 = {a3:.3f} at M_Z")
print(f"one-loop matching scale m_R = {mR:.3e} GeV (log10 = {math.log10(mR):.2f}); record: 4.52e13 GeV")

KTR = 1.2209e19            # P' central k_tr = M_Pl
w_cw = KTR * math.exp(-0.25)
print(f"Coleman-Weinberg minimum for a quartic vanishing at k_tr = {KTR:.3e}: w = {w_cw:.3e} GeV")
print(f"ratio w / m_R = {w_cw / mR:.2e} (log10 = {math.log10(w_cw / mR):.2f})")
