"""Second referee, Scoping PL (18 Nov 2026): the species counts of section 2.
Definition used by the note (table: 'species scale, 386 states: 1.2e17'):  Lambda_sp = Mbar_Pl / sqrt(N),
so the number of states needed to bring gravity's cutoff to Lambda is  N = (Mbar_Pl / Lambda)^2.
Run: py -3.11 ref2_pl_species.py > ref2_pl_species_output.txt
"""
import math

Mbar = 2.435e18          # reduced Planck mass, GeV
MPl = 1.2209e19          # unreduced
Lb = 1.5e15              # benchmark boundary scale

print("Mbar/Lb = %.1f ; G_N Lb^2 = 1/(8 pi (Mbar/Lb)^2) = %.3e" % (Mbar / Lb, 1 / (8 * math.pi * (Mbar / Lb) ** 2)))
print("species scale for N = 386: Mbar/sqrt(N) = %.3e GeV (note: 1.2e17)" % (Mbar / math.sqrt(386)))
for N in (144, 412):
    s = Mbar / math.sqrt(N)
    print("species scale for N = %d: %.3e = 10^%.2f" % (N, s, math.log10(s)))
print()
print("N = (Mbar/Lambda)^2, reduced Planck mass (the note's definition):")
for name, L in (("1e16 GeV", 1e16), ("Lambda_b = 1.5e15", 1.5e15), ("window low 1.52e15", 1.52e15),
                ("window high 2.52e15", 2.52e15)):
    print("   Lambda = %-20s N = %.3e" % (name, (Mbar / L) ** 2))
print()
print("Sensitivity to the convention (NOT the note's definition; for the limits section):")
for name, L in (("1e16 GeV", 1e16), ("Lambda_b = 1.5e15", 1.5e15)):
    print("   Lambda = %-18s unreduced M_Pl: N = %.2e ;  Lambda^2 = 16 pi^2 Mbar^2 / N: N = %.2e ;"
          "  Lambda^2 = 12 pi Mbar^2/N ... N = %.2e" % (name, (MPl / L) ** 2, 16 * math.pi ** 2 * (Mbar / L) ** 2,
                                                       12 * math.pi * (Mbar / L) ** 2))
print()
print("species scale / window: %.1f (high end 2.52e15) to %.1f (1.5e15)" % (
    Mbar / math.sqrt(386) / 2.52e15, Mbar / math.sqrt(386) / 1.5e15))
print("decades Mbar/Lb = %.2f ; Mbar/m_R (4.5e13) = %.2f" % (math.log10(Mbar / Lb), math.log10(Mbar / 4.5e13)))
print("10^13.7 = %.2e ; 10^15.2 = %.2e ; window top 2.5e15 = 10^%.2f" % (10 ** 13.7, 10 ** 15.2, math.log10(2.5e15)))
