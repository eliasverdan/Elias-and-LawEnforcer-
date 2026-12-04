"""Screen HP, two-line checks of BRIEF_HP section 2 and of the premise estimates (H5, H9, H10, H19, H20).

Read-only on the record: it reads the stored solution records of Test GL-HS and Test HSM and recomputes
arithmetic from them. It runs no engine. Run: py -3.11 hp_numbers.py > hp_numbers_run1_output.txt
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
N = os.path.normpath(os.path.join(HERE, "..", "..", ".."))  # spectral_route_2026-09/notes
GLHS = os.path.join(N, "gl_mechanisms_2026-11-06", "glhs", "out")
HSM = os.path.join(N, "higgs_meeting_point_2026-11-21", "working", "out")

LAM_125 = -0.0092   # DISPOSITIONS_HSM R1(a): M_h = 125 GeV needs lambda(mu_m) = -0.0092
LAM_VAC = -0.1219   # DISPOSITIONS_HSM R1(a): any vacuum needs lambda(mu_m) > -0.1219
LOOP = 64.0 * math.pi ** 2


def load(path):
    out = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            rec = json.loads(line)
            out.append(rec)
    return out


def solutions(files):
    rows = []
    settings = {}
    for f in files:
        for rec in load(f):
            if rec.get("kind") == "setting":
                settings[rec["setting"]] = rec
            if rec.get("kind") != "solution" or not rec.get("self_consistent"):
                continue
            m = rec.get("match")
            if not m or "lam_mR" not in m or "Lam_h" not in m or not rec.get("GW"):
                # run 1 failed here: some self-consistent records stop before the matching (no GW point or band)
                continue
            rows.append({
                "file": os.path.basename(f),
                "setting": rec.get("setting"),
                "point": rec.get("point"),
                "sig": rec.get("sig"), "model": rec.get("model"), "tanb": rec.get("tanb"),
                "y": rec.get("y"), "s": rec.get("s"), "E": rec.get("Enorm"),
                "band": rec.get("band"), "order": (rec.get("ORDER") or {}).get("ok"),
                "Lam": m["Lam_h"], "K": m["K"], "B": rec["GW"]["B"],
                "dl_mf": m.get("dl_mf", 0.0), "dl_1": m.get("dl_1loop", 0.0),
                "two": m["two_field"], "lam": m["lam_mR"],
                "mt": rec["masses_GeV"]["mt"], "mb": rec["masses_GeV"]["mb"], "mtau": rec["masses_GeV"]["mtau"],
            })
    return rows, settings


def rng(vals):
    return "%.4f to %.4f" % (min(vals), max(vals))


def report(tag, rows):
    print("=" * 100)
    print(tag, "| self-consistent solutions with a match record:", len(rows))
    if not rows:
        return
    adm = [r for r in rows if r["band"] and r["order"]]
    print("  of which band and ORDER pass:", len(adm))
    for label, sel in (("all", rows), ("band+ORDER", adm)):
        if not sel:
            continue
        lam = [r["Lam"] for r in sel]
        K = [r["K"] for r in sel]
        B = [r["B"] for r in sel]
        x = [r["K"] ** 2 / (4 * r["B"]) for r in sel]
        print("  [%s] Lam_h %s | K %s | B %s | K^2/4B %s" % (label, rng(lam), rng(K), rng(B), rng(x)))
        print("  [%s] two-field %s | dl_1loop %s | lambda(m_R) %s" % (
            label, rng([r["two"] for r in sel]), rng([r["dl_1"] for r in sel]), rng([r["lam"] for r in sel])))
        # identity checks
        d1 = max(abs(r["two"] - 4 * (r["Lam"] - r["K"] ** 2 / (4 * r["B"]))) for r in sel)
        d2 = max(abs(r["lam"] - (r["two"] + r["dl_mf"] + r["dl_1"])) for r in sel)
        print("  [%s] max |two - 4(Lam - K^2/4B)| = %.2e ; max |lam - (two + dl_mf + dl_1loop)| = %.2e" % (label, d1, d2))
        # factor needed, solution by solution (per-solution dl)
        f125 = []
        fvac = []
        fbrief = []
        Kneed = []
        Bneed = []
        Lneed = []
        for r in sel:
            dl = r["dl_mf"] + r["dl_1"]
            x = r["K"] ** 2 / (4 * r["B"])
            t125 = r["Lam"] + (dl - LAM_125) / 4.0
            tvac = r["Lam"] + (dl - LAM_VAC) / 4.0
            f125.append(x / t125)
            fvac.append(x / tvac)
            fbrief.append(x / (r["Lam"] + 0.002))
            Kneed.append(r["K"] / math.sqrt(4 * r["B"] * t125))
            Bneed.append(r["K"] ** 2 / (4 * t125) / r["B"])
            Lneed.append((x - (dl - LAM_125) / 4.0) / r["Lam"])
        print("  [%s] factor by which K^2/4B must fall for 125 GeV (per-solution dl): %s" % (label, rng(f125)))
        print("  [%s]   the same with the brief's rule 'below Lam_h + 0.002': %s" % (label, rng(fbrief)))
        print("  [%s]   factor for any EW vacuum (lambda > -0.1219): %s" % (label, rng(fvac)))
        print("  [%s]   equivalently: K must fall by %s (L1), or B rise by %s (L2), or Lam_h rise by %s (L3)" % (
            label, rng(Kneed), rng(Bneed), rng(Lneed)))
        # H10: degeneracy of D5 and the doublet point in the tree two-field potential (DISPOSITIONS_GLJN l.60-63)
        two_lam = [2 * r["Lam"] for r in sel]
        k2b = [r["K"] ** 2 / r["B"] for r in sel]
        depth = [(r["K"] ** 2 / (4 * r["Lam"])) / (r["B"] / 2) for r in sel]
        print("  [%s] H10: at degeneracy lambda_tree(m_R) = 2 Lam_h = K^2/B. Holding K,B (Lam_h moves): K^2/B %s;"
              " holding Lam_h (K or B moves): 2 Lam_h %s" % (label, rng(k2b), rng(two_lam)))
        print("  [%s] H10: doublet-point depth / D5 depth now = K^2/(4 Lam_h) / (B/2): %s" % (label, rng(depth)))
        # H5: sextets
        for m2 in (0.06, 0.09, 0.15):
            dB = [24 * m2 ** 2 / LOOP / r["B"] for r in sel]
            print("  [%s] H5: 24 real sextet scalars at m^2/v^2 = %.2f raise B by %s (fraction)" % (label, m2, rng(dB)))
        m2need = [math.sqrt(2 * r["B"] * LOOP / 24.0) for r in sel]
        print("  [%s] H5: m^2/v^2 the 24 sextet scalars would need to triple B: %s" % (label, rng(m2need)))
        # H19, H20 data at m_R
        print("  [%s] m_t/m_b at m_R %s ; m_b/m_tau at m_R %s" % (
            label, rng([r["mt"] / r["mb"] for r in sel]), rng([r["mb"] / r["mtau"] for r in sel])))


def gauge(settings):
    print("=" * 100)
    print("H9: gauge-fixed quartics at m_R, in the record's units Lam_h = lambda_SM/4 (lambda(m_R) = 4 Lam_h at K = 0)")
    for name, s in sorted(settings.items()):
        g = s.get("g0")
        if not g:
            continue
        gL, gR, g4 = g["L"], g["R"], g["4"]
        dterm = (gL ** 2 + gR ** 2) / 32.0   # LR D-term: lambda_SM = (gL^2 + gR^2)/8 cos^2 2b, at cos 2b = 1
        six_d = gL ** 2 / 8.0                # 6D gauge-Higgs: lambda_SM = g^2/2
        print("  %-22s g4 %.4f gL %.4f gR %.4f | LR D-term Lam_h %.4f | 6D commutator Lam_h %.4f" % (
            name, g4, gL, gR, dterm, six_d))


def main():
    glhs_files = [os.path.join(GLHS, f) for f in ("B1_w0.jsonl", "B1_w1.jsonl")]
    pocket_files = [os.path.join(GLHS, f) for f in ("POCKET_w0.jsonl", "POCKET_w1.jsonl")]
    hsm_files = sorted(os.path.join(HSM, f) for f in os.listdir(HSM) if f.endswith(".jsonl") and f != "control.jsonl")
    r1, s1 = solutions(glhs_files)
    r2, s2 = solutions(pocket_files)
    r3, s3 = solutions(hsm_files)
    report("GL-HS frozen grid (glhs/out/B1_w*.jsonl)", r1)
    report("GL-HS exploratory pockets (glhs/out/POCKET_w*.jsonl; D3, cannot change a verdict)", r2)
    report("Test HSM, six settings (higgs_meeting_point_2026-11-21/working/out/*.jsonl)", r3)
    for tag, sel in (("HSM t0 = 0", [r for r in r3 if r["setting"].endswith("t0")]),
                     ("HSM t0*", [r for r in r3 if r["setting"].endswith("t1")])):
        if sel:
            print("  %s: Lam_h %s | K %s | B %s | lambda(m_R) %s (n = %d)" % (
                tag, rng([r["Lam"] for r in sel]), rng([r["K"] for r in sel]), rng([r["B"] for r in sel]),
                rng([r["lam"] for r in sel]), len(sel)))
    allrows = r1 + r3
    report("GL-HS grid + HSM together", allrows)
    st = {}
    st.update(s1)
    st.update(s3)
    gauge(st)
    print("=" * 100)
    print("H11/H12 (record numbers, not recomputed here): GL-O C-SM4 lambda_SM(m_R) = -0.00855 for M_h = 125.20 GeV,")
    print("slope 0.0032 per GeV (SCOPING_GLI_GLO.txt l.79); so lambda_SM(m_R) = 0 <-> M_h = %.1f GeV (linear)."
          % (125.20 + 0.00855 / 0.0032))
    for lam in (0.034, 0.046, 0.185, 0.285):
        print("  linear map: lambda(m_R) = %+.3f -> M_h ~ %.1f GeV (an overestimate at large lambda: the record's"
              " formal M_h is 156.0 at +0.149 and 159.0 at +0.174, DISPOSITIONS_SO l.42-51)" % (
                  lam, 125.20 + (lam + 0.00855) / 0.0032))


if __name__ == "__main__":
    main()
