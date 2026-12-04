"""Referee check of the numbers in section 2 of the Planck-line scoping note. Arithmetic only."""
import math

Mbar = 2.435e18   # reduced Planck mass, GeV (QG EFT REPORT table)
MPl = 1.221e19
Lb = 1.5e15       # boundary scale of the benchmark
mR = 4.518e13

print("Mbar/Lambda_b                 =", Mbar / Lb)
print("G_N Lb^2 = Lb^2/(8 pi Mbar^2) =", Lb**2 / (8 * math.pi * Mbar**2))
print("G_N Lb^2 = Lb^2/MPl^2         =", Lb**2 / MPl**2)
eps = Lb**2 / (16 * math.pi**2 * Mbar**2)
print("loop factor eps at Lb         =", eps, "  x386 =", 386 * eps)
print("Robinson-Wilczek 3/pi G Lb^2  =", 3 / math.pi * Lb**2 / MPl**2)
sp = Mbar / math.sqrt(386)
print("species scale Mbar/sqrt(386)  =", sp, " log10 =", math.log10(sp), " /Lb =", sp / Lb)
print("decades Mbar/Lb, Mbar/mR      =", math.log10(Mbar / Lb), math.log10(Mbar / mR))
print("log10 mR, log10 Lb            =", math.log10(mR), math.log10(Lb))
print("10^13.7, 10^15.2              =", 10**13.7, 10**15.2)
print("10^16.12, 10^17.77            =", 10**16.12, 10**17.77)
print("species needed (Mbar/L)^2: L=1e16 ->", (Mbar / 1e16)**2,
      "; L=1.5e15 ->", (Mbar / 1.5e15)**2,
      "; L=1.52e15 ->", (Mbar / 1.52e15)**2, "; L=2.52e15 ->", (Mbar / 2.52e15)**2)
print("Lb / meeting scale            =", Lb / 1.0756e15, Lb / 1.00e15)
print("M-Sigma window 10^15.25       =", 10**15.25, " (GL window 1.52-2.52e15)")
print("9.5e18 / mR                   =", 9.5e18 / mR)
print("gravity scale for B1 'wrong by 10-100': 3e16/Lb, Mbar/3e16 =", 3e16 / Lb, Mbar / 3e16,
      "; species scale/GL window =", 1.24e17 / 2.52e15, 1.24e17 / 1.52e15)
