# I2 decisive check: can the bidoublet mass form (NAS c1 T6) supply a stopping term that
# distinguishes D5 from E? Values from nonadditive_spectral_2026-10/NOTE.md l.70-71.
d5 = [-28.22]*4 + [-32.00]*4
e  = [-30.11]*8
for k in (1, 2, 3, 4):
    s5 = sum(x**k for x in d5); se = sum(x**k for x in e)
    print(f"tr M^{2*k}-moment k={k}: D5 {s5:.3f}  E {se:.3f}  D5-E {s5-se:+.3f}")
m5 = sum(d5)/8; var5 = sum((x-m5)**2 for x in d5)/8
print(f"mean D5 {m5:.3f} = mean E {sum(e)/8:.3f}; variance D5 {var5:.4f}, E 0")
print("Linear (U(8)-trace) backreaction cannot tell D5 from E; first difference is quadratic,")
print("proportional to the variance, with the sign of a declared coefficient.")
