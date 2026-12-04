for h in 0.28 0.35 0.38 0.42 0.46; do py -3.11 -B ref_q3.py k1_$h RI_k1 $h; done
for h in 0.35 0.42; do py -3.11 -B ref_q3.py k2_$h RI_k2 $h; py -3.11 -B ref_q3.py ih_$h IH_fixed $h; done
# sensitivity: IH-R F2 +0.01 in xi_eff
for h in 0.28 0.35 0.38 0.42 0.46; do py -3.11 -B ref_q3.py k1_${h}_dxi RI_k1 $h 0.01; done
# K1's T_RH (washout-limited) at k = 2
for h in 0.35 0.42; do py -3.11 -B ref_q3.py k2_${h}_TRHK1 RI_k2 $h 0 TRH=5.617e8; done
# T_max not capped at 1.1e12 (only T_sp): T_max = 3e12, 1e13
for h in 0.35 0.42; do py -3.11 -B ref_q3.py k1_${h}_T3e12 RI_k1 $h 0 Tmax=3e12; py -3.11 -B ref_q3.py k1_${h}_T1e13 RI_k1 $h 0 Tmax=1e13; done
# no thermal mass (delayed thermalisation bound)
for h in 0.35 0.42; do py -3.11 -B ref_q3.py k2_${h}_noT RI_k2 $h 0 Tmax=1.1e12 nothermal; py -3.11 -B ref_q3.py k1_${h}_noT RI_k1 $h 0 Tmax=1.1e12 nothermal; done
