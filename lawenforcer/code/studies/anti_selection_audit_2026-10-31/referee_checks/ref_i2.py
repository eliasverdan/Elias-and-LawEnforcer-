# Referee check of early_universe I2: bidoublet mass-form moments at D5 vs E (values NAS l.70-71).
import numpy as np
d5 = np.array([-28.22]*4 + [-32.00]*4); e = np.array([-30.11]*8)
print("means", d5.mean(), e.mean())
for k in range(2, 7):
    print(f"central moment k={k}: D5 {np.sum((d5-d5.mean())**k):.4f}  E {np.sum((e-e.mean())**k):.4f}")
# any strictly convex F: sum F(m) larger at D5 (E's spectrum majorised by D5's); test several
for name, F in [("m^2", lambda m: m**2), ("m^4", lambda m: m**4), ("exp(m/10)", lambda m: np.exp(m/10)), ("(m+40)^3 (convex on range)", lambda m: (m+40)**3), ("m^3 (concave for m<0)", lambda m: m**3)]:
    print(f"{name:28s} D5-E = {F(d5).sum()-F(e).sum():+.4f}")
