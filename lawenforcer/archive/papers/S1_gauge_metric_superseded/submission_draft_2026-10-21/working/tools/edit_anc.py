"""Package edits for the ancillary script of the gauge-metric submission draft.

Usage: python edit_anc.py SCRIPT.py PAPER.aux NEWSECTION.txt
Only names, comments, the docstring and the summary line change in the existing checks; one new section (22) is
appended, run on its own random stream after all the others so that the earlier output is unchanged."""
import re
import sys
from pathlib import Path

script, aux, newsec = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
src = script.read_bytes().decode("utf-8")


def sub_once(old, new):
    global src
    n = src.count(old)
    assert n == 1, f"expected one occurrence, found {n}: {old[:70]!r}"
    src = src.replace(old, new)


# 1. docstring: no version history, no internal file names; the run time of the log
sub_once('''"""Computer checks for "Which metric on the space of metrics? One gauge principle, and what follows from it"
(draft, fourth version, 15 October 2026). Sections 10-14 were added for the third version (12 October 2026) and
sections 15-21 for the fourth. Sections 15-21 are ported from the script of the extension study of 15 October 2026
(gm_extension_checks.py, its sections A, B, C, E and F), with the same exactness conventions.
''', '''"""Computer checks for "Which metric on the space of metrics? One gauge principle, and what follows from it"
by L. McCurrach: the ancillary file of the paper. Appendix A of the paper lists what each check covers; the check
names below use the paper's numbering.
''')
sub_once("The full run takes a few minutes.", "The full run takes about thirteen minutes.")

# 2. version-history comments
sub_once('''# ================================================================ fourth version (15 October 2026): sections 15-21
# Ported from the extension study's script, sections A, B, C, E and F. A second random stream is used (see main), so
# the output of sections 1-14 is unchanged.
''', '''# ================================================================ sections 15-22
# Sections 15-21 use a second random stream and section 22 a third (see main), so that the output of each earlier
# section does not depend on the later ones.
''')
sub_once("    rng2 = random.Random(20261015)                     # sections 15-21 (fourth version)\n",
         "    rng2 = random.Random(20261015)                     # sections 15-21\n")

# 3. one summary line
sub_once("    n_old = len(RESULTS)\n", "")
sub_once('''    print(f"\\nsections 1-14: {sum(RESULTS[:n_old])}/{n_old}; sections 15-21: {sum(RESULTS[n_old:])}/{len(RESULTS) - n_old}")
    print(f"{sum(RESULTS)}/{len(RESULTS)} checks passed   ({time.time() - t0:.0f} s)")''',
         '''    print(f"\\n{sum(RESULTS)}/{len(RESULTS)} checks passed   ({time.time() - t0:.0f} s)")''')

# 4. names: the cutoff is mu in the paper; identity (*) as printed
sub_once("holding the measure term Lambda^n log r fixed", "holding the measure term mu^n log r fixed")
assert src.count("identity (**)") == 2
src = src.replace("identity (**)", "identity (*)")

# 5. LaTeX labels -> printed numbers, from the paper's .aux
labels = dict(re.findall(r"\\newlabel\{([a-z]+:[A-Za-z0-9]+)\}\{\{([^}]*)\}", aux.read_text(encoding="utf-8")))
used = set()


def to_number(m):
    key = m.group(0)
    if key in labels:
        used.add(key)
        return labels[key]
    return key


src = re.sub(r"\b(?:thm|prop|rem|cor|lem|sec|def|app):[A-Za-z0-9]+", to_number, src)
left = re.findall(r"\b(?:thm|prop|rem|cor|lem|sec|def|app):[A-Za-z0-9]+", src)
assert not left, f"unmapped labels: {left}"
print("labels mapped:", ", ".join(f"{k} -> {labels[k]}" for k in sorted(used)))

# 6. section 22: insert before main(), call it last
section = newsec.read_bytes().decode("utf-8").replace("\r\n", "\n")
sub_once("def main():\n", section + "def main():\n")
sub_once("    check_flow_locality(rng2)\n",
         "    check_flow_locality(rng2)\n    rng3 = random.Random(20261021)                     # section 22\n"
         "    check_full_diffeo_and_volume_mode(rng3)\n")

script.write_bytes(src.encode("utf-8"))
print("written", script)
