# Scoping SQO: is the square a distinguished locus of the working surface? Arithmetic on Test PM's stored table only
# (start_map_pm_2026-11-30/working/pm_table.txt at 15:32 local, and DEVIATIONS_PM D1). No pipeline point is run.
# H_b on the square: M_h(dK1) 124.94 (table dM_h = 0), standing margin +0.17 (DISPOSITIONS_WR), ORDER gap not in PM's
# table at H_b itself; neighbours on the square have +4.1e-3..+4.6e-3 (scan A, the tie): taken as +4.4e-3 [E].
import numpy as np
M0=124.94
scan={'sAF':{0.80:136.785,0.90:139.681,0.95:134.823,1.05:108.897,1.10:87.310},
      'sAS':{0.80:140.587,0.90:140.421,0.95:136.110,1.05:112.626,1.10:108.916},
      'sFS':{0.90:100.563,0.95:115.603,1.05:129.272,1.10:129.066,1.20:110.283}}
print("1. One-sided slopes of M_h at the square (GeV per unit portal) and second difference at h = 0.05")
g={}
for k,d in scan.items():
    lo=(M0-d[0.95])/0.05; hi=(d[1.05]-M0)/0.05; cen=(d[1.05]-d[0.95])/0.10; curv=(d[1.05]-2*M0+d[0.95])/0.05**2
    g[k]=cen
    print(f"  {k}: below {lo:+7.1f}  above {hi:+7.1f}  central {cen:+7.1f}  second difference {curv:+8.0f} per unit^2"
          f"  -> stationary at 1? {'no' if lo*hi>0 else 'sign change'}")
print("  M_h is monotonic through 1 in sAF and sAS; in sFS it rises through 1 and peaks near 1.05-1.10.")
gv=np.array([g['sAF'],g['sAS'],g['sFS']]); print("  central gradient",gv.round(1),"|grad|",np.linalg.norm(gv).round(1))
print("  window half-width 3 GeV / |grad| = %.4f : thickness of the M_h slab along its normal"%(3/np.linalg.norm(gv)))
print("  (the slab is 2-dimensional in portal space: thin in one direction, not in three)")
print("\n2. Valley points: linear + diagonal-quadratic prediction from the single-portal scans vs the run")
val=[((0.98,1,0.98),127.32),((1.015,1,1.05),126.60),((0.95,1,0.95),130.65),((1.045,0.95,1),134.34),((1,0.95,0.94),134.79),((0.9,1,0.93),138.38)]
keys=['sAF','sAS','sFS']
def one(k,s):
    xs=np.array(sorted(list(scan[k].keys())+[1.0])); ys=np.array([scan[k].get(x,M0) for x in xs]); return np.interp(s,xs,ys)-M0
for p,m in val:
    add=M0+sum(one(k,s) for k,s in zip(keys,p)); lin=M0+sum(gv[i]*(p[i]-1) for i in range(3))
    print(f"  {p}: run {m:7.2f}  additive (interpolated scans) {add:7.2f}  linear {lin:7.2f}  cross term needed {m-add:+6.2f}")
print("\n3. Along the surviving direction (the two Phi portals), the three scores at three points [R: PM, WR]")
rows=[("(0.98,1,0.98)",127.32,-2.22,+7.2e-3),("(1,1,1) H_b",124.94,+0.17,+4.4e-3),("(1.015,1,1.05)",126.60,+0.54,-1.7e-4)]
for r in rows: print("  %-16s M_h %7.2f  standing margin %+5.2f  ORDER gap %+8.1e"%r)
print("  standing margin: -2.22 -> +0.17 -> +0.54 : monotonic, NOT maximal at the square")
print("  ORDER gap      : +7.2e-3 -> ~+4.4e-3 -> -1.7e-4 : monotonic the other way, NOT maximal at the square")
t_m=0.17/(0.17+2.22); print("  margin zero (linear, towards (0.98,1,0.98)): %.2f of the step = portals %.4f"%(t_m,1-0.02*t_m))
t_o=4.4e-3/(4.4e-3+1.7e-4); print("  ORDER zero (linear, towards (1.015,1,1.05)): %.2f of the step = (%.4f, 1, %.4f)"%(t_o,1+0.015*t_o,1+0.05*t_o))
print("  -> on this (bent) line the all-three interval runs from about 0.15 % below the square to 1.4 % / 4.8 % above it:")
print("     the square is inside it, near its lower end, and no score is stationary there. Three points, two different")
print("     rays, linear interpolation: an estimate [E], not a measurement.")
