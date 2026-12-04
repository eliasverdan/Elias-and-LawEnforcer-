"""Check H8T: formats the tower table of REPORT_H8T.txt section 2 from h8t_towers.json (no computation)."""
import json
import pathlib
import sys

sys.stdout.reconfigure(newline="\n")
d = json.loads((pathlib.Path(__file__).resolve().parent / "h8t_towers.json").read_text(encoding="utf-8"))
sg = [c["sgn16"] for c in d["chambers"]]
print("  id   q    l_0                    H               R  n  lam s  PC   bottom layer    C_K    chambers")
for t in d["towers"]:
    H = "(" + ",".join(t["H"][:3]) + ";" + ",".join(t["H"][3:]) + ")"
    lam = "a" if t["lam"][2] == "1/2" else "b"
    assert t["lam"] == (["1/2"] * 5 if lam == "a" else ["1/2", "1/2", "-1/2", "1/2", "-1/2"])
    sup = [i for i in range(20) if t["index"][i]]
    s = (-1) ** t["R"]
    assert all(t["index"][i] == s * sg[i] for i in sup) and len(sup) == t["w1"]
    lt = t["ltype"].replace(" + ", "+").replace("u(1)^1", "u(1)")
    line = (f"  T{t['mid']:03d} q{t['q']:03d} {lt:22s} {H:15s} {t['R']:2d} {t['w1']:2d}  {lam}  {'+' if s > 0 else '-'}  "
            f"T{t['pc']:03d} {t['mu0_label']:15s} {t['ck']:>5s}  {','.join(map(str, sup))}")
    assert len(line) <= 118, len(line)
    print(line)
