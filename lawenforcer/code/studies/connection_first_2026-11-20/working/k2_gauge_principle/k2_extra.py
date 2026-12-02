"""K2 script 3 (Scoping CF2, 20 Nov 2026): follow-up to k2_groups_euclid.py, written AFTER its first run.
Run: py -3.11 k2_extra.py     (writes out_k2_extra.txt)

WHY. In case D- of script 2 (so(7)+so(9), diagonal so(3), kappa weights (+1,-1)) the form kappa vanishes on the
diagonal gravitational su(2), so Q vanishes on the metric variations: the case is degenerate for gravity. This script
reruns it with unequal weights, where kappa(T,T) = alpha + beta is not zero. (Recorded as CHOICE C6 in the report.)
It reuses the function `analyse` of script 2 by executing that file's text up to its "groups" marker.

EXPECTED OUTCOME (written before the first run):
 Y1  weights (+2,-1): metric variations (1,9); scalar blocks (0;0) (x) (2,2): (4,0) and (0;0) (x) 6: (0,6): a
     10-dimensional H-vector space of signature (4,6).
 Y2  weights (-1,+2): metric variations (1,9); scalar blocks (0,4) and (6,0): signature (6,4), with H = SO(4) x SO(6)
     compact acting as on (1,4) + (6,1). In both cases kappa is indefinite on g and has opposite signs on so(4) and
     so(6).
"""
import os
here = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(here, "k2_groups_euclid.py"), encoding="utf-8").read()
head = src.split("# ---------------------------------------------------------------- groups")[0]
head = head.replace("out_k2_groups_euclid.txt", "out_k2_extra.txt")
exec(compile(head, "k2_groups_euclid_head", "exec"))

B, f = so_basis(16, [range(7), range(7, 16)])
Td = [a + b for a, b in zip(so3_at(16, [0, 1, 2]), so3_at(16, [7, 8, 9]))]
Hd = {"so4": sub(16, range(3, 7)), "so6": sub(16, range(10, 16))}
analyse("D(2,-1). g = so(7)+so(9), diagonal so(3); H = so(4)+so(6); kappa weights (+2,-1)", B, Td, Hd, weights=[2, -1], fac=f)
analyse("D(-1,2). the same with kappa weights (-1,+2)", B, Td, Hd, weights=[-1, 2], fac=f)
out.close()
