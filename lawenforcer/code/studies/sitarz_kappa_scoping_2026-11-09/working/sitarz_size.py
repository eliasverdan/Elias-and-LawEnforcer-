"""Size of Sitarz's four-fermion exchange term against the bosonic single trace, with the record's normalisation.

R = (exchange single-trace coefficient) / (bosonic single-trace coefficient f0/(2 pi^2))
  = k kF / (64 f2^2)                                  (referee MM-1 / Z5: c = 2 pi^2 k f0 / (f2^2 Lambda^4))
f2 from Newton's constant (crux rem num:rem:tunings, citing CC2007; CCM's Einstein-Hilbert coefficient 96 f2 Lambda^2 /
(24 pi^2) = 1/(16 pi G) = Mbar^2/2, so f2 = (pi^2/8)(Mbar/Lambda)^2; the factor is from memory, O(1) uncertain).
Li's window (rank one the bounded fixed-norm minimum): net single trace l1 = R - 1 > 0 and double trace l2 = (kH/kF) R
> l1, i.e. 1 < R < kF/(kF - kH). The Hartree/exchange ratio kH/kF is taken in [1/8, 1/2] (not computed here).
Run: py -3.11 -B sitarz_size.py > sitarz_size_output.txt
"""
import math

MBAR = 2.435e18          # reduced Planck mass, GeV
LAMBDA_REC = 1.2e15      # the record's spectral cutoff from unification (crux l.3074)
out = []


def f2_of(lam):
    return (math.pi ** 2 / 8.0) * (MBAR / lam) ** 2


def R_of(lam, k, kF):
    return k * kF / (64.0 * f2_of(lam) ** 2)


out.append("f2 from Newton's constant: f2 = (pi^2/8)(Mbar/Lambda)^2")
for lam in (LAMBDA_REC, 1e16, 1e17, 1e18, MBAR):
    out.append(f"  Lambda = {lam:.3e} GeV: f2 = {f2_of(lam):.4g}")
out.append("")
out.append("R = k kF/(64 f2^2) = (k kF/64)(8/pi^2)^2 (Lambda/Mbar)^4, for k in {2,3}, kF in {4,8}")
for lam in (LAMBDA_REC, 1e16, 1e17, 1e18, MBAR):
    vals = [R_of(lam, k, kF) for k in (2, 3) for kF in (4, 8)]
    out.append(f"  Lambda = {lam:.3e} GeV: R in [{min(vals):.3e}, {max(vals):.3e}]")
out.append("")
out.append("Lambda where R = 1 (the exchange cancels the bosonic single trace), and Li's window in Lambda")
for k in (2, 3):
    for kF in (4, 8):
        a = k * kF / 64.0 * (8 / math.pi ** 2) ** 2          # R = a (Lambda/Mbar)^4
        lam1 = MBAR * a ** -0.25
        for ratio in (1 / 8, 1 / 2):                          # kH/kF
            Rmax = 1.0 / (1.0 - ratio)
            lam2 = lam1 * Rmax ** 0.25
            out.append(f"  k={k}, kF={kF}, kH/kF={ratio:.3f}: R=1 at Lambda = {lam1:.3e} GeV = {lam1 / MBAR:.3f} Mbar;"
                       f" window up to {lam2:.3e} GeV (width {100 * (lam2 / lam1 - 1):.1f} % in Lambda)")
out.append("")
out.append(f"At the record's Lambda = {LAMBDA_REC:.2e} GeV: (Lambda/Mbar)^4 = {(LAMBDA_REC / MBAR) ** 4:.3e}")
print("\n".join(out))
