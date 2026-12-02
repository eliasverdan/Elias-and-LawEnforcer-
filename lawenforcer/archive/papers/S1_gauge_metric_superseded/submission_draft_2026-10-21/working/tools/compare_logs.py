"""Compare the new ancillary log with the committed one.

The committed log's check names are renamed the same way the script was (labels -> printed numbers, identity (*),
mu^n); then every one of its 134 check lines must appear, in the same order, as the first 134 check lines of the new
log. Prints the extra lines of the new log and both summary lines.

Usage: python compare_logs.py OLD_LOG NEW_LOG PAPER.aux"""
import re
import sys
from pathlib import Path

old = Path(sys.argv[1]).read_text(encoding="utf-8").split("\n")
new = Path(sys.argv[2]).read_text(encoding="utf-8").split("\n")
labels = dict(re.findall(r"\\newlabel\{([a-z]+:[A-Za-z0-9]+)\}\{\{([^}]*)\}", Path(sys.argv[3]).read_text(encoding="utf-8")))


def rename(line):
    line = re.sub(r"\b(?:thm|prop|rem|cor|lem|sec|def|app):[A-Za-z0-9]+", lambda m: labels.get(m.group(0), m.group(0)), line)
    return line.replace("identity (**)", "identity (*)").replace("Lambda^n log r", "mu^n log r")


old_checks = [rename(l) for l in old if l.startswith("[")]
new_checks = [l for l in new if l.startswith("[")]
print("header old:", old[0])
print("header new:", new[0])
print(f"check lines: old {len(old_checks)}, new {len(new_checks)}")
same = old_checks == new_checks[: len(old_checks)]
print("first", len(old_checks), "new lines identical to the renamed old ones:", same)
if not same:
    for i, (a, b) in enumerate(zip(old_checks, new_checks)):
        if a != b:
            print(f"first difference at check {i + 1}:\n  old: {a[:200]}\n  new: {b[:200]}")
            break
print("new checks:")
for l in new_checks[len(old_checks):]:
    print("  ", l[:160])
print("FAIL lines in new log:", sum(1 for l in new_checks if l.startswith("[FAIL]")))
print("summary old:", [l for l in old if "checks passed" in l or "sections 1-14" in l])
print("summary new:", [l for l in new if "checks passed" in l or "sections 1-14" in l])
