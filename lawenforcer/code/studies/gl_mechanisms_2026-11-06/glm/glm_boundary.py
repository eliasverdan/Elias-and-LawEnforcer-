"""GL-M information addition (deviation D1; cannot change a verdict): GL-C's boundary-region (BR) estimate redone for
the norm coupling of n = 248 real scalars (B2 + Sigma) beside n = 128 (B2, GL-C's control).
The O(n) beta function through five loops (Kleinert, Neu, Schulte-Frohlinde, Chetyrkin, Larin, hep-th/9503230,
eq. (analbeta)), coefficients copied from glc/c2_boundary.py; W1's normalisation d lambda_N/dt = sum b_k lambda^(k+1).
Reported: UV fixed points per truncation; T(inf -> 1), the RG time from the pole to lambda_N = 1, for the pole-type
truncations (1, 3, 5 loops) and the leading large-n (bubble-chain) flow; the spread in e-folds and exp(spread).
This is GL-C's indicator of how uncertain Lambda_b (the one-loop pole) is relative to a compositeness scale.
Usage: python glm_boundary.py > glm_boundary_run1_output.txt"""
import sys, math, json, hashlib, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.integrate import quad
HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'working' / 'GLM_PROTOCOL.txt'
WIT = HERE.parent / 'working' / 'GLM_FREEZE_WITNESS.txt'
_b = PROTO.read_bytes(); _mk = b'----- marker: everything above this line is frozen -----'
H = hashlib.sha256(_b[:_b.index(_mk) + len(_mk)]).hexdigest()
assert H in WIT.read_text(encoding='utf-8'), 'GLM protocol prefix does not match the freeze witness'
z3, z4, z5, z6, z7 = 1.2020569031595943, 1.0823232337111382, 1.0369277551433699, 1.0173430619844491, 1.0083492773819228
K = 16 * math.pi ** 2


def coeffs(n):                      # copied from glc/c2_boundary.py
    c1 = (n + 8) / 6
    c2 = -(3 * n + 14) / 6
    c3 = (33 * n ** 2 + 922 * n + 2960 + 96 * z3 * (5 * n + 22)) / 432
    c4 = -(-5 * n ** 3 + 6320 * n ** 2 + 80456 * n + 196648 + 96 * z3 * (63 * n ** 2 + 764 * n + 2332)
           - 288 * z4 * (5 * n + 22) * (n + 8) + 1920 * z5 * (2 * n ** 2 + 55 * n + 186)) / 7776
    c5 = (13 * n ** 4 + 12578 * n ** 3 + 808496 * n ** 2 + 6646336 * n + 13177344
          + 16 * z3 * (-9 * n ** 4 + 1248 * n ** 3 + 67640 * n ** 2 + 552280 * n + 1314336)
          + 768 * z3 ** 2 * (-6 * n ** 3 - 59 * n ** 2 + 446 * n + 3264)
          - 288 * z4 * (63 * n ** 3 + 1388 * n ** 2 + 9532 * n + 21120)
          + 256 * z5 * (305 * n ** 3 + 7466 * n ** 2 + 66986 * n + 165084)
          - 9600 * z6 * (n + 8) * (2 * n ** 2 + 55 * n + 186)
          + 112896 * z7 * (14 * n ** 2 + 189 * n + 526)) / 124416
    return [c1, c2, c3, c4, c5]


out = dict(protocol_sha256=H)
for n in (128, 248):
    b = [ck * 6 ** (k + 2) / (3 * K ** (k + 1)) for k, ck in enumerate(coeffs(n))]
    beta = lambda lam, k: sum(b[j] * lam ** (j + 2) for j in range(k))
    rows = []
    for k in range(1, 6):
        poly = np.array([b[j] for j in range(k)][::-1])
        roots = np.roots(poly) if k > 1 else np.array([])
        pos = sorted(r.real for r in roots if abs(r.imag) < 1e-10 and r.real > 0)
        if pos:
            T = None
        else:
            T = quad(lambda x: 1 / beta(x, k), 1.0, 50.0, limit=200)[0] + \
                quad(lambda y: 1 / (beta(1 / y, k) * y * y), 1e-12, 1 / 50.0, limit=200)[0]
        rows.append(dict(k=k, fixed_points=pos, T_inf_to_1=T))
    TLO = 8 * math.pi ** 2 / n
    Ts = [r['T_inf_to_1'] for r in rows if r['T_inf_to_1'] is not None] + [TLO]
    spread = max(Ts) - min(Ts)
    T1 = rows[0]['T_inf_to_1']
    # signed reading: a flow that agrees with one loop below lambda_N = 1 and has its own pole after T_k puts that pole
    # (a compositeness scale Lambda_c) at Lambda_c/Lambda_b = exp(T_k - T_1) relative to the one-loop pole Lambda_b
    shifts = {f'k={r["k"]}': (math.exp(r['T_inf_to_1'] - T1) if r['T_inf_to_1'] is not None else None) for r in rows}
    shifts['large-n'] = math.exp(TLO - T1)
    out[n] = dict(b=b, truncations=rows, T_largeN=TLO, spread=spread, factor=math.exp(spread),
                  Lambda_c_over_Lambda_b=shifts)
    print(f'n = {n}: b_k = ' + ', '.join(f'{x:+.5e}' for x in b))
    for r in rows:
        fp = ', '.join(f'{p:.4f}' for p in r['fixed_points']) or 'none'
        T = 'undefined (UV fixed point)' if r['T_inf_to_1'] is None else f"{r['T_inf_to_1']:.5f}"
        print(f'   k = {r["k"]}: UV fixed points {fp}; T(inf -> 1) = {T} e-folds')
    print(f'   leading large-n flow: T(inf -> 1) = {TLO:.5f}; spread of the defined T over truncations and large n: '
          f'{spread:.5f} e-fold, factor exp(spread) = {math.exp(spread):.3f}')
    print('   pole of each flow relative to the one-loop pole, Lambda_c/Lambda_b = exp(T_k - T_1): ' +
          ', '.join(f'{k} {("%.4f" % v) if v is not None else "none (fixed point)"}' for k, v in shifts.items()))
    print(f'   relative k-loop terms at lambda_N = 1: ' + ', '.join(f'{b[j] / b[0]:+.4f}' for j in range(5)))
json.dump(out, open(HERE / 'glm_boundary_output.json', 'w'), indent=1, default=float)
