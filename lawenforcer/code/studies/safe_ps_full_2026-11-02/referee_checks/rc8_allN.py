"""rc8_allN.py -- REPORT sec. 0 and 9.1 say B0 + any single class V1-V5 is certified 'at every multiplicity from 1 to
64'; K_A1 contains only N in {1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64}. This runs the referee's LP (rc2_lp) for every
N = 1..64 and every class V1-V5 on B0 (320 contents), with exact dual certificates (rc6_dual) for each.
Run:  python -u rc8_allN.py > rc8_allN_out.txt
"""
import rc2_lp as R2
import rc6_dual as R6

bad = []
summary = {}
for cls in ('V1', 'V2', 'V3', 'V4', 'V5'):
    zs = []
    for N in range(1, 65):
        c = R2.Content('B0', ((cls, N),))
        st, z, al, a0 = R2.lp(c)
        ok = st == 0 and z < -1e-6 and a0 == 2
        zc, cert = None, False
        if ok:
            _, zc, cert, _, _ = R6.certify(c)
            cert = cert and zc < 0
        if not (ok and cert):
            bad.append((cls, N, st, z, a0, cert))
        zs.append((N, z))
    mx = max(zs, key=lambda t: t[1])
    nonmono = [N for (N, z), (N2, z2) in zip(zs, zs[1:]) if z2 > z + 1e-9]
    summary[cls] = (mx, nonmono)
    print(f'{cls}: all 64 certified with exact dual certificates: {not [b for b in bad if b[0] == cls]}; '
          f'least negative z* {mx[1]:.4f} at N = {mx[0]}; N where z*(N+1) > z*(N): {nonmono}')
print('failures:', bad if bad else 'none')
