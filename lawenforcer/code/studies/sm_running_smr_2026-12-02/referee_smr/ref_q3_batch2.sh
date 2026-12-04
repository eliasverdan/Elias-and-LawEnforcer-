# beyond the EFT edge (couplings clamped at mu_m): readings only
for h in 0.35 0.38 0.42; do py -3.11 -B ref_q3.py k1_${h}_dxi_ext RI_k1 $h 0.01 Tmax=1.1e12 th 1.5; done
for h in 0.35 0.42; do py -3.11 -B ref_q3.py k1_${h}_T1e13_ext RI_k1 $h 0 Tmax=1e13 th 1.5; py -3.11 -B ref_q3.py k1_${h}_T3e12_ext RI_k1 $h 0 Tmax=3e12 th 1.5; py -3.11 -B ref_q3.py k1_${h}_ext RI_k1 $h 0 Tmax=1.1e12 th 1.5; done
for h in 0.35 0.42; do py -3.11 -B ref_q3.py k1_${h}_TRHK1 RI_k1 $h 0 TRH=5.617e8; done
