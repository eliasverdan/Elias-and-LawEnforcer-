"""r_jor_misc.py -- closed-form check of two JOR-3 shape values (31 Oct 2026): with f = e^-u, F(m) = e^-m and
V_red = sum_k [F(m_k) - F(0) - F'(0) m_k]; D5 has one weight M, S8 eight weights M/8. Writes r_jor_misc_output.txt."""
import math, os
HERE = os.path.dirname(os.path.abspath(__file__))
M = 1e-2
d5 = (math.exp(-M) - 1 + M) / M ** 2
s8 = 8 * (math.exp(-M / 8) - 1 + M / 8) / M ** 2
out = f'M = 1e-2, f = e^-u: V_red/M^2 at D5 = {d5:.6f}, at S8 = {s8:.6f} (JOR/jor3_action_output.txt l.11: 0.498337, 0.062474)\n'
open(os.path.join(HERE, 'r_jor_misc_output.txt'), 'w', encoding='utf-8').write(out)
print(out)
