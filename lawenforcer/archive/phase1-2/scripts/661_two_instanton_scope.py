#!/usr/bin/env python3
"""Gate 661: two-instanton scope check.  Registered in
TWO_INSTANTON_SCOPE_GATE_v94.md."""
import hashlib, json, sys, os
from pathlib import Path
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
ROOT = Path(__file__).resolve().parents[1]
G = ROOT / "gates" / "600-699"
NOTE = G / "TWO_INSTANTON_SCOPE_GATE_v94.md"
TEX = ROOT / "paper" / "sm_from_lorentzian_metrics_standalone_clean.tex"
LED = ROOT / "canon" / "PREDICTIONS_LEDGER_v94.md"
N656 = G / "PREL_W1_SIZE_CENSUS_GATE_v94.md"
CHECKS = []
def check(t, n, c, d=""):
    ok = bool(c); CHECKS.append((t, n, ok, d))
    print(f"[{'PASS' if ok else 'FAIL'}] {t}: {n}" + (f" -- {d}" if d else ""))
    return ok
def flat(p): return " ".join(p.read_text(encoding="utf-8", errors="replace").split())
def main():
    tex, led, n656 = flat(TEX), flat(LED), flat(N656)
    check("P", "inputs exist; registration frozen; 656 retains EXIT N and its excluded diagnostic",
          all(p.is_file() for p in (NOTE, TEX, LED, N656))
          and "Everything above this line was frozen" in flat(NOTE)
          and "EXIT N -- NO MATCH" in n656 and "post-hoc combinations" in n656)
    f1 = "Local anomaly ratio" in tex and "trace pole" in tex
    check("O", "FACT (i): 57/4 is classified as local-anomaly-ratio/trace-pole in the "
               "scale ledger -- NOT an instanton action", f1)
    f2 = ("places the two-instanton system outside the dilute regime" in tex
          and "4S_{" + chr(92) + "mathrm{frac}}" + chr(92) + "approx 38.5" in tex)
    check("O", "FACT (ii): the committed two-instanton system lives in the FLAVOUR "
               "sector with action 4 S_frac ~ 38.5 (S_frac != 57/4) and is OUTSIDE "
               "the dilute regime", f2)
    f3 = "U(1)^2 selection theorem gives m12^2 = 0 exactly in every committed channel" in led
    check("O", "FACT (iii): the EW quadratic channel census is exhaustively zero "
               "(g.444) -- no committed instanton-to-quadratic coupling", f3)
    covered = f1 and f2 and f3
    check("S", "ADJUDICATION: 2x(57/4)+25/106 has NO committed derivation channel -- "
               "wrong object (i), wrong action and regime (ii), no coupling (iii): "
               "the structural-sum door closes at the committed level", covered)
    if covered and all(ok for _, _, ok, _ in CHECKS):
        ex, code = ("EXIT K -- NO COMMITTED MECHANISM: the sum could only enter as "
                    "new declared physics, never as a derivation", 0)
    elif not covered:
        ex, code = "EXIT O -- MECHANISM CLASS EXISTS (register premises for 662)", 1
    else:
        ex, code = "EXIT H/P -- FAILURE", 2
    payload = {"gate": 661, "facts": [f1, f2, f3],
               "consumes": "sc656-3062451d95dc612ca183", "exit": ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print("-" * 78)
    print(f"{sum(1 for c in CHECKS if c[2])}/{len(CHECKS)} checks passed")
    print(ex); print(f"COMMON_ID=sc661-{ph[:20]}"); print(f"PAYLOAD_SHA256={ph}")
    return code
if __name__ == "__main__":
    raise SystemExit(main())
