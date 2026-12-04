"""Print the item-5 saddle table (markdown) from out/ST08_saddles.json."""
import json
import math

from st_common import OUT

d = json.loads((OUT / "ST08_saddles.json").read_text())
V0 = float(d["V0_55"])
rows = sorted((v for k, v in d.items() if k.startswith("N") and isinstance(v, dict)), key=lambda r: r["N"])
print(f"V0 (A_s = 2.1e-9 at N* = 55) = {V0:.5e} Mbar^4;  scalaron mass M = {math.sqrt(4 * V0 / 3):.5e} Mbar\n")
print("| N | dps | Re φ_SP | Im φ_SP | v | Re I (rescaled) | −12π²/V(Re φ_SP) | ln\\|Ψ\\|² = −2 Re I/V₀ | 0-form | 1 − A | Newton residual | constraint | time |")
print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in rows:
    lnpsi = -2 * float(r["ReI"]) / V0
    print(f"| {r['N']} | {r['dps']} | {float(r['phi0_re']):.6f} | {float(r['phi0_im']):.6f} | "
          f"{float(r['v_re']):.4f} + {float(r['v_im']):.4f} i | {float(r['ReI']):.4f} | {float(r['SR_ReI']):.4f} | "
          f"{lnpsi:.4e} | {float(r['ReF_norm']):.5f} | {float(r['one_minus_A']):.5f} | {r['residual']} | "
          f"{r['constraint']} | {r['seconds']} s |")
ns = [r["N"] for r in rows]
if 60 in ns:
    r60 = next(r for r in rows if r["N"] == 60)
    for lo in (1, 2):
        if lo in ns:
            rlo = next(r for r in rows if r["N"] == lo)
            dl = -2 * (float(rlo["ReI"]) - float(r60["ReI"])) / V0
            print(f"\nln|Psi(N={lo})|^2 - ln|Psi(N=60)|^2 = {dl:.4e}")
