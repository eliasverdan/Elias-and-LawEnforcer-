"""ref_a4_sign.py -- REFEREE: which positive-cutoff configurations of ref_a4.py have c > 0 (bidoublet pushing away
from rank one)? Re-runs the double-precision part for C01, C02 only and prints every row. Output ref_a4_sign_output.txt"""
import sys, math
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R, ref_cutoffs as RC
import importlib.util
spec = importlib.util.spec_from_file_location("a4", "ref_a4.py")
src = open("ref_a4.py", encoding="utf-8").read().split("cuts = [RC.named()")[0]
ns = {}
exec(compile(src, "ref_a4_head", "exec"), ns)
out = []
def P(s):
    print(s); out.append(s)
Vdiff = ns["Vdiff"]; ph_list = ns["ph_list"]; Y_list = ns["Y_list"]; F = ns["F"]
for C in [RC.named()[0], RC.named()[1]]:
    for M1 in (0.01, 0.1, 1.0):
        for phl, ph in ph_list:
            for Yl, Y in Y_list:
                D0 = Vdiff(C, 0.0, M1, F, ph, Y)
                r3 = (Vdiff(C, 1e-3, M1, F, ph, Y) - D0) / D0
                r4 = (Vdiff(C, 3e-4, M1, F, ph, Y) - D0) / D0
                P("%-22s M1=%-5g %-16s %-30s c(1e-3)=%+.5e c(3e-4)=%+.5e" % (C.name[:22], M1, phl, Yl, r3 / 1e-6, r4 / 9e-8))
open("ref_a4_sign_output.txt", "w").write("\n".join(out) + "\n")
