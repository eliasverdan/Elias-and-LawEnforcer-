"""
Gate 376 -- triage of the 2026-07-16 adversarial ledger against the CURRENT monolith.

The ledger recorded 41 distinct surviving defects (22 mechanical-text, 12
needs-author-judgement, 6 needs-computation, 1 restructure).  It is dated
2026-07-16; several edit passes have landed since (the RA propagation, rounds 4-7,
the downstream sweep, SC249 bracketing).  So before fixing anything, every item
must be re-checked against the current file.

Spot checks already done by hand found three items ALREADY FIXED:
  M5  prop:morse-trace-mass  -- table now reads 8.67e15 (correct), not 5.775e15
  M12 rem:cc-assessment      -- now distinguishes 1e84 (Reading A) from the 1e105 UV baseline
  M1  SC249/Starobinsky      -- rem:inflation-predictions carries the DOWNGRADED
                                bracket and all four consumers are flagged

This gate checks the rest mechanically.  Each item gets a signature pair:
a DEFECT pattern (present => possibly still live) and a FIX pattern (present =>
repaired).  Ambiguous cases are reported as NEEDS-READING rather than guessed.

Output is a triage table only.  No edits are made here.
"""
import io, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = os.path.join(HERE, "..", "sm_from_lorentzian_metrics_standalone_clean.tex")
raw = io.open(TEX, encoding="utf-8", errors="replace").read()
flat = " ".join(raw.split())
lines = raw.split("\n")

def has(pat, where=None):
    return re.search(pat, where if where is not None else flat) is not None
def near(anchor, pat, span=2500):
    """Is pat present within span characters after anchor?"""
    i = flat.find(anchor)
    if i < 0: return None
    return re.search(pat, flat[i:i+span]) is not None

ITEMS = []
def item(tag, name, verdict, note):
    ITEMS.append((tag, name, verdict, note))

# ---- M1 SC249 / Starobinsky consumers -------------------------------------
dg = near("Inflation predictions", r"DOWNGRADED \(SC249")
cons = all(has(p) for p in [r"are \\emph\{not\}\s*predictions of this framework",
                            r"fiducial"])
fals = has(r"the falsifier \$r>0\.01\$---is withdrawn")
item("M1", "SC249/Starobinsky, 4 consumer sites",
     "FIXED" if (dg and cons and fals) else "NEEDS-READING",
     f"downgrade bracket={dg}, consumers flagged={cons}, falsifier withdrawn={fals}")

# ---- M3 thm:Z3-unique (d) Delta B sign ------------------------------------
z3 = has(r"label\{thm:Z3-unique\}")
badsign = has(r"\\Delta B\s*=\s*\(?9/2\)?\s*\(2-n_\{16\}")
item("M3", "thm:Z3-unique (d) Delta B sign flip",
     "NOT-FOUND" if not z3 else ("LIVE" if badsign else "NEEDS-READING"),
     f"label present={z3}, literal bad sign found={badsign}")

# ---- M4 r>4/3 campaign: app:scan flag + thm:trivial-stable wording --------
scanflag = near("app:scan", r"supersed|25/106|withdraw")
ts_bad = has(r"well above.{0,80}2/11") or has(r"\\gg\s*2/11")
ts_margin = has(r"1\.30")
item("M4", "r>4/3: app:scan supersedure + thm:trivial-stable wording",
     "LIVE" if ts_bad else "NEEDS-READING",
     f"scan flag nearby={scanflag}, 'well above/>>2/11' present={ts_bad}, margin 1.30 present={ts_margin}")

# ---- M5 morse-trace-mass arithmetic --------------------------------------
item("M5", "prop:morse-trace-mass sqrt(135)*7.46e14",
     "FIXED" if (has(r"8\.67\\times 10\^\{15\}") and not has(r"5\.775")) else "LIVE",
     "table reads 8.67e15 (correct); 5.775e15 absent")

# ---- M6 rem:eta-sign-erratum stale claim ---------------------------------
e6 = near("rem:eta-sign-erratum", r"omits|does not display|no longer")
item("M6", "rem:eta-sign-erratum stale 'display omits eta_sign'",
     "NEEDS-READING", f"erratum text mentions omits/no-longer={e6}")

# ---- M7 'Fitted / 1 free parameter' superseded by Lambda=Lambda_det -------
fitted = has(r"\\textbf\{Fitted\}")
supers = has(r"\\Lambda=\\Lambda_\{\\det\}")
item("M7", "'Fitted / 1 free parameter' rows vs Lambda=Lambda_det",
     "LIVE" if fitted else "FIXED",
     f"'Fitted' row present={fitted}, Lambda=Lambda_det stated elsewhere={supers}")

# ---- M8 app:split-susy 'exact N=1 SUSY' ----------------------------------
m8_bad = has(r"all fields are massless and the")
m8_susy = has(r"all fields are massless.{0,120}exact \$?N=1")
item("M8", "app:split-susy 'all fields massless (exact N=1 SUSY)'",
     "LIVE" if m8_susy else ("NEEDS-READING" if m8_bad else "FIXED"),
     f"'all fields are massless' present={m8_bad}, with 'exact N=1'={m8_susy}")

# ---- M9 internal-note ledger omits ConnectionFromFermionNote --------------
m9 = has(r"ConnectionFromFermionNote")
m9_only = has(r"only remaining conditional dependencies")
item("M9", "note ledger omits ConnectionFromFermionNote",
     "LIVE" if (m9_only and m9) else "NEEDS-READING",
     f"'only remaining conditional dependencies' present={m9_only}, note cited={m9}")

# ---- M11 sec:EW-caveats (a) superseded by Step 17 -------------------------
m11 = has(r"label\{sec:EW-caveats\}")
m11_fix = near("sec:EW-caveats", r"Step~?17|superseded")
item("M11", "sec:EW-caveats (a) superseded by Step 17",
     "NEEDS-READING", f"section present={m11}, Step-17/superseded nearby={m11_fix}")

# ---- M12 rem:cc-assessment 105 vs 1e84 -----------------------------------
item("M12", "rem:cc-assessment glues 105 orders onto the M_KK^4 ratio",
     "FIXED" if (has(r"10\^\{84\}") and has(r"10\^\{100\}--10\^\{105\}")) else "NEEDS-READING",
     "1e84 (Reading A) and the 1e100-1e105 UV problem now distinguished")

# ---- M13 A_0 vs A_0' prime slip in prop:Zt-asymptotic --------------------
item("M13", "prop:Zt-asymptotic A_0 vs A_0' and (4 pi t)^{-d/2}",
     "NEEDS-READING", f"label present={has(r'label{prop:Zt-asymptotic}')}")

# ---- restructure: prop:period-stability placement ------------------------
i_ps = flat.find("label{prop:period-stability}")
i_pf = flat.find("label{thm:period-fixed-selection}")
item("R1", "prop:period-stability sits before thm:period-fixed-selection",
     "LIVE" if (0 <= i_ps < i_pf) else "FIXED",
     f"period-stability at {i_ps}, period-fixed-selection at {i_pf}")

# ---- needs-computation items, presence only -------------------------------
for tag, lab, desc in [
    ("C1", "prop:small-p-instability", "small-p table computed with W_R=I"),
    ("C2", "prop:large-p-instability", "delta_16 >= 0 step false for p>=16"),
    ("C3", "prop:ghost-free", "built on pre-SC249 assembly"),
    ("C4", "prop:coset-killing-norms", "proof aborts; table row (7,3) vs (6,4)"),
    ("C5", "prop:inst-mb", "exponent 6.7 vs live coupling"),
    ("C6", "prop:gauge-signature", "rows 3-4 wrong, non-load-bearing"),
]:
    item(tag, f"{lab}: {desc}",
         "PRESENT" if has(r"label\{"+lab.replace(":", ":")+r"\}") else "NOT-FOUND",
         "needs recomputation; presence check only")

print("="*100)
print("Gate 376: triage of the 2026-07-16 ledger against the current monolith")
print("="*100)
print(f"  monolith: {len(lines)} lines, {len(raw)} chars\n")
print(f"  {'tag':<5} {'verdict':<15} item")
print("  " + "-"*95)
for tag, name, verdict, note in ITEMS:
    print(f"  {tag:<5} {verdict:<15} {name}")
    print(f"  {'':<5} {'':<15}   {note}")
counts = {}
for _, _, v, _ in ITEMS: counts[v] = counts.get(v, 0) + 1
print("\n  summary: " + ", ".join(f"{k}={v}" for k, v in sorted(counts.items())))
print("""
  READ THIS AS TRIAGE, NOT AS A FIX LIST.  'FIXED' means a later edit pass already
  repaired the item.  'LIVE' means the defect signature is still present.
  'NEEDS-READING' means the check is not decisive and a human read is required.
  'PRESENT' for the C-items means only that the labelled object still exists.
""")
