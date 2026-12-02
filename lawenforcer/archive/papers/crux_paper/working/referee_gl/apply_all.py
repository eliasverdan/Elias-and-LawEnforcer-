"""Apply every OLD -> NEW pair of the referee report to a copy of crux.tex (referee scratch use only).

Usage: python -B apply_all.py <crux_copy_in> <crux_fixed_out> <report>
Uses tools/referee_fixes.py's own parser, so the pairs are read exactly as the main session's tool reads them.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import referee_fixes  # noqa: E402


def main():
    src_path, out_path, report = sys.argv[1], sys.argv[2], sys.argv[3]
    src = open(src_path, encoding="utf-8", newline="").read()
    pairs = referee_fixes.pairs(report)
    for pid, grade, old, new in pairs:
        n = src.count(old)
        if n != 1:
            sys.exit("%s: OLD occurs %d times at application; stopped" % (pid, n))
        src = src.replace(old, new)
        print("applied", pid.split(":")[-1], grade)
    open(out_path, "w", encoding="utf-8", newline="").write(src)
    print("pairs applied:", len(pairs))


if __name__ == "__main__":
    main()
