"""Check of the hand-coded Chevalley-twisted SU(3)_1 data in hl_realisations.py (16 Oct 2026). Exact integer series.

The reflection X -> -X of the A2 lattice twists two chiral bosons: half-integer modes, ground energy 2 x 1/16 = 1/8.
With ground degeneracy d, the twisted character is d q^{1/8 - c/24} prod_{n>=1} (1 - q^{n-1/2})^{-2}, c = 2.
Claim used in HR: as an SU(2)_4 module this is j = 1/2 (h = 1/8) + j = 3/2 (h = 5/8), with d = 2.
SU(2)_k characters at z = 1 (Weyl-Kac): q^{-(h_j - c/24)} chi_j = sum_n (2j+1 + 2n(k+2)) q^{(k+2) n^2 + (2j+1) n}
divided by prod_{m>=1} (1 - q^m)^3. In t = q^{1/2} the claim is
  2 prod (1 - t^{2n-1})^{-2}  =  [ sum (2+12n) t^{12n^2+4n} + t sum (4+12n) t^{12n^2+8n} ] / prod (1 - t^{2m})^3.
Run:  python -I -B hl_twisted_check.py > hl_twisted_check_run1_output.txt
"""
import sys

sys.stdout.reconfigure(newline="\n")
N = 40   # compare coefficients of t^0 .. t^(N-1)


def mul(a, b):
    out = [0] * N
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[:N - i]):
                out[i + j] += x * y
    return out


def inv_factor(power, mult):
    """Series of (1 - t^power)^(-mult)."""
    s = [1] + [0] * (N - 1)
    geo = [1 if i % power == 0 else 0 for i in range(N)]
    for _ in range(mult):
        s = mul(s, geo)
    return s


lhs = [2] + [0] * (N - 1)
for n in range(1, N):
    if 2 * n - 1 < N:
        lhs = mul(lhs, inv_factor(2 * n - 1, 2))
num = [0] * N
for n in range(-6, 7):
    e = 12 * n * n + 4 * n
    if 0 <= e < N:
        num[e] += 2 + 12 * n
    e2 = 12 * n * n + 8 * n + 1
    if 0 <= e2 < N:
        num[e2] += 4 + 12 * n
rhs = num
for m in range(1, N):
    if 2 * m < N:
        rhs = mul(rhs, inv_factor(2 * m, 3))
print("hl_twisted_check.py -- Chevalley-twisted SU(3)_1 = SU(2)_4 (j=1/2) + (j=3/2), d = 2")
print("  twisted bosons :", lhs[:16])
print("  SU(2)_4 chars  :", rhs[:16])
ok = lhs == rhs
print(f"  [{'PASS' if ok else 'FAIL'}] coefficients agree through t^{N - 1} (t = q^(1/2))")
print("  => lowest states: j = 1/2 at h = 1/8 (2 states), j = 3/2 at h = 5/8. Integer spins cannot occur: their")
print("     SU(2)_4 weights are 0 or 1/3 mod 1, while every twisted weight is 1/8 mod 1/2.")
print(f"SUMMARY: {'ALL PASS' if ok else 'FAIL'}")
