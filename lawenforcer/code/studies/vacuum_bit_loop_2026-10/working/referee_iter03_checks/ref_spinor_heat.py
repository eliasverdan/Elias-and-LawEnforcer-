"""Referee check (iteration 3): the spin-1/2 twist coefficient on L(3,1) by the heat-kernel IMAGE sum on S^3,
independent of s3b_spinor_twist.py (no quasi-polynomials, no Hurwitz zetas, no Richardson).

Spinor on S^3 (radius 1): D^2 eigenvalues N^2, N = 3/2, 5/2, ...; at level n = N - 3/2 the blocks ((n+1)/2, n/2) and
(n/2, (n+1)/2). The deck generator g = left translation by diag(e^{i th}, e^{-i th}), th = 2 pi/3, acts on one label.
Trace on level N (both blocks):  tr_N = [(n+2) sin((n+1)th) + (n+1) sin((n+2)th)] / sin th
                                     = [2N sin(N th) cos(th/2) - cos(N th) sin(th/2)] / sin th.
Twisted minus untwisted heat trace: K_tw - K_un = - sum_N tr_N e^{-t(N^2 + a)}.
Poisson over N in Z + 1/2 (the summand is even in N and vanishes at N = 1/2):
  sum_{N>=3/2} tr_N e^{-t N^2} = sqrt(pi)/(2 sin th) sum_k (-1)^k e^{-y_k^2/4t} [cos(th/2) y_k t^{-3/2} - sin(th/2) t^{-1/2}],
  y_k = th + 2 pi k.
zeta_diff(s) = (1/Gamma(s)) int t^{s-1} (K_tw - K_un) dt is entire; zeta_diff'(-2) = 2 I, I = int_0^inf t^{-3} (K_tw - K_un).
Per real on-shell d.o.f. of a 7D Dirac fermion (8 per complex internal component; each 3D mode is a 4D Dirac fermion
with 4): Delta_F = +zeta_diff'(-2)/(2 * 64 pi^2) = I/(64 pi^2).
Scalar control (NGE's tower nu^2 - 1 + a, nu >= 1, trace nu sin(nu th)/sin th):
  sum_nu tr e^{-t nu^2} = sqrt(pi)/(4 sin th t^{3/2}) sum_k y_k e^{-y_k^2/4t};  Delta_S = -zeta_diff'(-2)/(64 pi^2) = -I_S/(32 pi^2),
  valid term by term for a >= 1 (b = a - 1 >= 0).
J(p, b, c) = int_0^inf t^{-p} e^{-b t - c/t} dt = Gamma(p-1) c^{1-p} (b = 0), 2 (b/c)^{(p-1)/2} K_{p-1}(2 sqrt(bc)) (b > 0).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import mpmath as mp

mp.mp.dps = 40
TH = 2 * mp.pi / 3


def J(p, b, c):
    p, b, c = mp.mpf(p), mp.mpf(b), mp.mpf(c)
    if b == 0:
        return mp.gamma(p - 1) * mp.power(c, 1 - p)
    return 2 * mp.power(b / c, (p - 1) / 2) * mp.besselk(p - 1, 2 * mp.sqrt(b * c))


def I_F(a, K=3000):
    tot = mp.mpf(0)
    for k in range(-K, K + 1):
        y = TH + 2 * mp.pi * k
        c = y * y / 4
        tot += (-1) ** k * (mp.cos(TH / 2) * y * J(4.5, a, c) - mp.sin(TH / 2) * J(3.5, a, c))
    return -mp.sqrt(mp.pi) / (2 * mp.sin(TH)) * tot


def I_S(a, K=3000):
    tot = mp.mpf(0)
    for k in range(-K, K + 1):
        y = TH + 2 * mp.pi * k
        tot += y * J(4.5, a - 1, y * y / 4)
    return -mp.sqrt(mp.pi) / (4 * mp.sin(TH)) * tot


# ---- (1) the trace formula against a direct weight count, and the no-zero-mode claim
def chi(twoj, th):
    return sum(mp.e ** (1j * m * th) for m in range(-twoj, twoj + 1, 2))


ok = True
for n in range(0, 40):
    N = n + mp.mpf(3) / 2
    direct = (n + 2) * chi(n, TH) + (n + 1) * chi(n + 1, TH)
    closed = (2 * N * mp.sin(N * TH) * mp.cos(TH / 2) - mp.cos(N * TH) * mp.sin(TH / 2)) / mp.sin(TH)
    ok &= abs(direct - closed) < mp.mpf('1e-25')
print("trace formula tr_N (direct weights vs closed form), n = 0..39:", ok)
# multiplicities per Z3 character; every |mu| >= 3/2 (no zero modes) in every sector
mult = []
for n in range(0, 6):
    dim = 2 * (n + 1) * (n + 2)
    tr = (n + 2) * chi(n, TH) + (n + 1) * chi(n + 1, TH)
    d0 = (dim + 2 * mp.re(tr)) / 3
    d1 = (dim - mp.re(tr)) / 3
    mult.append((int(mp.nint(d0)), int(mp.nint(d1))))
print("Dirac level n = 0..5 (|mu| = n + 3/2): (untwisted, twisted) =", mult)
print("lowest |mu| = 3/2 has untwisted multiplicity", mult[0][0], "and twisted", mult[0][1],
      "-> no zero modes in any flat sector (spectrum is a subset of S^3's, |mu| >= 3/2)")

# ---- (2) the scalar control (term-by-term image integral valid for a >= 1)
NGE_S = {1.0: mp.mpf('0.008039174093'), 4.0: mp.mpf('0.002832507242'), 16.0: mp.mpf('0.0001739735315')}
print("\nscalar control, Delta_S(a) = -I_S/(32 pi^2):")
for a, ref in NGE_S.items():
    v = -I_S(a) / (32 * mp.pi ** 2)
    print(f"   a = {a:5.2f}: image sum {mp.nstr(v, 13)}   NGE/s3b log {mp.nstr(ref, 13)}   diff {mp.nstr(v - ref, 3)}")

# ---- (3) the spinor coefficient
LOG_F = {0.0: mp.mpf('-0.002711403687'), 0.25: mp.mpf('-0.002485928768'), 1.0: mp.mpf('-0.001939034821'),
         4.0: mp.mpf('-0.0008126977031'), 16.0: mp.mpf('-6.080322256e-5')}
print("\nspinor, Delta_F(a) = I_F/(64 pi^2) per real on-shell d.o.f. of a 7D Dirac fermion (units R^-4):")
DF = {}
for a, ref in LOG_F.items():
    v = I_F(a) / (64 * mp.pi ** 2)
    DF[a] = v
    print(f"   a = {a:5.2f}: image sum {mp.nstr(v, 13)}   s3b log {mp.nstr(ref, 13)}   diff {mp.nstr(v - ref, 3)}")
# convergence in K (power-law tail at a = 0)
v1, v2 = I_F(0.0, 1500) / (64 * mp.pi ** 2), I_F(0.0, 3000) / (64 * mp.pi ** 2)
print(f"   a = 0 truncation check: K = 1500 vs 3000 differ by {mp.nstr(v1 - v2, 3)}")
dS0 = mp.mpf('0.01299472145')
print(f"\n8 Delta_F(0) / (2 Delta_S(0)) = {mp.nstr(8 * DF[0.0] / (2 * dS0), 6)}  (ITER_03: about -0.83)")
# large-mass check: ratio -> -cos(th/2) = -1/2 as a -> infinity (k = 0 image dominates)
for a in (64.0, 256.0, 1024.0):
    r = (I_F(a, 50) / (64 * mp.pi ** 2)) / (-I_S(a, 50) / (32 * mp.pi ** 2))
    print(f"   Delta_F/Delta_S at a = {a:6.0f}: {mp.nstr(r, 6)}  (expected to approach -cos(pi/3) = -0.5)")
