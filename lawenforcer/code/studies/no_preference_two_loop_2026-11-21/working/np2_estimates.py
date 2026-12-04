"""Scoping NP2 (brief ../BRIEF_NP2.txt, frozen 2026-11-21T12:50Z): closed-form estimates, no engine.

E1  Large-N size of the two-loop term of the norm coupling. At the start the scalar self-interaction is norm-only, i.e.
    O(N)-symmetric with N = 248 real components. With V = (lam/4!)(phi.phi)^2 the textbook O(N) beta function is
      beta(lam) = b1 lam^2 - b2 lam^3,  b1 = (N+8)/3/(16 pi^2),  b2 = (3N+14)/3/(16 pi^2)^2,
    and the singlet-channel s-wave amplitude is |a0| = (N+2) lam/(96 pi). So the ratio two-loop/one-loop is
    R = (b2/b1) lam, a fixed multiple of a0. Also: the one-loop pole trajectory a0(t), t = ln(Lambda/mu), compared with
    the record's a0 (MP-SC dispositions R2c: 0.556-0.573 at mu_m, ~1 at 5 mu_m, ~2 at 11 mu_m; Lambda*/mu_m taken from
    Test MP as Lb/m_R = 21-27), and the shift in the effective start that the two-loop term builds up between a
    handover coupling and mu_m.
E2  Scheme of "equal couplings": MS-bar -> DR-bar shifts 1/alpha by -C_A/(12 pi); SU(4) and SU(2) differ by 2/(12 pi).
    Converted with the record's own slopes (MP-SC S3: 0.62-0.66 in ln rho' per unit of 1/alpha_L - 1/alpha_4 at the
    start; R3: d ln rho'/d alpha_s = 40).

EXPECTED OUTCOME (written before the first run):
  E1: b1 = 0.540, b2/b1 = 0.0188, a0 = 0.829 lam, R = 0.0226 a0: R = 0.013 at a0 = 0.56, 0.023 at 1, 0.045 at 2;
      R reaches 0.1 at a0 ~ 4.4 (mu ~ 0.71 Lambda), 0.3 at a0 ~ 13 (0.89 Lambda), 1 at a0 ~ 44 (0.97 Lambda; the
      spurious two-loop zero). Pole trajectory a0 = 1.53/t: a0(mu_m) ~ 0.47-0.50 (record 0.556-0.573: about 10-20 %
      higher, plausibly the gauge terms), a0(5 mu_m) ~ 0.9-1.1, a0(11 mu_m) ~ 1.7-2.4 (record ~1, ~2). Two-loop shift
      in effective start between a handover at R = 0.1 and mu_m: ~0.07 e-fold.
  E2: 0.053 in 1/alpha_L - 1/alpha_4, i.e. 0.033-0.035 in ln rho', 0.0008-0.0009 in alpha_s.
"""
import math
import sys

sys.stdout.reconfigure(encoding='utf-8')
N = 248
P16 = 16 * math.pi ** 2

# ------------------------------------------------------------------ E1
b1 = (N + 8) / 3 / P16
b2 = (3 * N + 14) / 3 / P16 ** 2
r = b2 / b1                      # R = r * lam
k = (N + 2) / (96 * math.pi)     # a0 = k * lam
print('E1  large-N O(N) model, N =', N)
print(f'    b1 = {b1:.4f}   b2 = {b2:.3e}   r = b2/b1 = {r:.5f}   a0/lam = {k:.4f}   R/a0 = {r / k:.5f}')
for a0 in (0.5, 0.56, 0.573, 1.0, 2.0, 4.0):
    print(f'    a0 = {a0:5.3f}: lam = {a0 / k:6.3f}, R = two-loop/one-loop = {r * a0 / k:.4f}')
print('    one-loop pole trajectory: a0(t) = k/(b1 t) = %.4f / t' % (k / b1))
for R in (0.1, 0.3, 1.0):
    a0 = R * k / r
    t = k / (b1 * a0)
    print(f'    R = {R:3.1f} at a0 = {a0:6.2f}, t = {t:.4f} e-fold below the pole, mu/Lambda = {math.exp(-t):.3f}')
print('    record comparison (Lambda*/mu_m = 21-27 from Test MP):')
for ratio in (21.0, 23.0, 27.0):
    t_m = math.log(ratio)
    vals = []
    for f in (1.0, 5.0, 11.0):
        t = math.log(ratio / f)
        vals.append(k / (b1 * t))
    print(f'      Lambda*/mu_m = {ratio:4.1f}: a0(mu_m) = {vals[0]:.3f}  a0(5 mu_m) = {vals[1]:.3f}  '
          f'a0(11 mu_m) = {vals[2]:.3f}   (record: 0.556-0.573, ~1, ~2)')
lam_m = 0.565 / k
for Rh in (0.1, 0.3):
    lam_h = Rh / r
    dt = (r / b1) * (math.log(lam_h / lam_m) - math.log(1 - r * lam_h) + math.log(1 - r * lam_m))
    print(f'    two-loop shift of the effective start between handover R = {Rh} (lam = {lam_h:.2f}) and mu_m '
          f'(lam = {lam_m:.3f}): dt = {dt:.4f} e-fold')

# ------------------------------------------------------------------ E2
dinv = (4 - 2) / (12 * math.pi)
print('E2  scheme of equal couplings (MS-bar vs DR-bar):')
print(f'    shift in 1/alpha_L - 1/alpha_4 at the start: {dinv:.4f}')
for s in (0.62, 0.66):
    dl = s * dinv
    print(f'    slope {s}: d ln rho\' = {dl:.4f}, d alpha_s = {dl / 40:.5f}')
