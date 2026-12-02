"""r2b_cert_more.py -- referee 3: exact crossing matrices for six more certificates with the tensor machinery of r2_cert.py
(importing r2_cert re-runs its parts 1 and 2 first)."""
import r2_cert as r

print('PART 3: further exact crossing matrices')
r.exact_case('SU4 15', 'su', 4)
r.exact_case('SU6 35', 'su', 6)
r.exact_case('SU4 20p', 'so_sym', 6)      # (0,2,0) of SU(4) = symmetric traceless tensor of SO(6)
r.exact_case('Sp4 14', 'so_sym', 5)       # (0,2) of Sp(4) = symmetric traceless tensor of SO(5)
r.exact_case('SO7 27', 'so_sym', 7)
r.exact_case('SO8 35s', 'so_sym', 8)      # 35_s = 35_v by triality
