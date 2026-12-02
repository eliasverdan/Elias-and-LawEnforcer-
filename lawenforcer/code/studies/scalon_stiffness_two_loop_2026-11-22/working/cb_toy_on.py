"""Computation CB, control V2 (PROTOCOL_CB.txt s.1.7): the order-hbar^2 RG relation in an O(N) toy, built with the same
two-loop scalar assembly (cb_lib.v_sss, cb_lib.v_ss, cb_lib.rotate3) and the loop-function library.

Toy: N = 8 real scalars, V0 = (lam/24)(phi.phi)^2 + (m2/2)(phi.phi). Martin's normalisation:
V = V0 + V1/(16 pi^2) + V2/(16 pi^2)^2.
Known O(N) results (MS-bar):
 - beta_lam = (N+8)/3 lam^2 k - (3N+14)/3 lam^3 k^2;
 - beta_m2 = (N+2)/3 lam m2 k - 5(N+2)/18 lam^2 m2 k^2;
 - gamma = (N+2)/36 lam^2 k^2, with k = 1/(16 pi^2).
Relation at order k^2 (differences of field points, so that the vacuum energy drops out):
   R2 = mu d_mu V2 + beta1.d_c V1 + beta2.d_c V0 - gamma2 phi.d_phi V0 = 0,
with beta1 = ((N+8)/3 lam^2, (N+2)/3 lam m2), beta2 = (-(3N+14)/3 lam^3, -5(N+2)/18 lam^2 m2), gamma2 = (N+2)/36 lam^2.
Also the order-k relation: R1 = mu d_mu V1 + beta1.d_c V0 = 0.

EXPECTED OUTCOME (written before the first run):
 - R1 vanishes to 1e-10 relative at three field-point pairs;
 - R2 vanishes to 1e-6 of |mu d_mu V2| at three field-point pairs (lam = 0.7, m2 = 0.3; field values 0.5-2 mu).
 - If R2 fails, the failing piece (SSS or SS) is identified by running with lam's terms separately.
"""
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import twoloop_funcs as TF   # noqa: E402
import cb_lib as L   # noqa: E402

N = 8
out = []


def log(s):
    print(s, flush=True); out.append(s)


def masses(phi, lam, m2):
    p2 = float(phi @ phi)
    H = (lam / 6) * (p2 * np.eye(N) + 2 * np.outer(phi, phi)) + m2 * np.eye(N)
    return np.linalg.eigh(H)


def T_of(phi, lam):
    I = np.eye(N)
    return (lam / 3) * (np.einsum('ab,k->abk', I, phi) + np.einsum('ak,b->abk', I, phi) + np.einsum('bk,a->abk', I, phi))


def Q_of(lam):
    return lambda A1, A2: (lam / 3) * (np.trace(A1) * np.trace(A2) + 2 * np.trace(A1 @ A2))


def V0(phi, lam, m2):
    p2 = float(phi @ phi)
    return lam / 24 * p2 * p2 + m2 / 2 * p2


def V1(phi, lam, m2, Q2=1.0):
    w, _ = masses(phi, lam, m2)
    return 0.25 * float(np.sum(w ** 2 * (np.log(w / Q2) - 1.5)))


def V2(phi, lam, m2, Q2=1.0):
    """V2 at scale Q2 by dimensional rescaling to Q2 = 1: masses / Q2, cubic couplings / sqrt(Q2), result * Q2^2."""
    w, O = masses(phi, lam, m2)
    T = T_of(phi, lam)
    lam3 = L.rotate3(T, O) / math.sqrt(Q2)
    sss = L.v_sss(w / Q2, lam3, None)
    ss = L.v_ss(w / Q2, O, Q_of(lam), None)
    return (sss + ss) * Q2 ** 2, sss * Q2 ** 2, ss * Q2 ** 2


def dmu(fun, phi, lam, m2, eps=1e-4):
    return (fun(phi, lam, m2, Q2=math.exp(2 * eps)) - fun(phi, lam, m2, Q2=math.exp(-2 * eps))) / (2 * eps)


lam, m2 = 0.7, 0.3
b1 = ((N + 8) / 3 * lam ** 2, (N + 2) / 3 * lam * m2)
b2 = (-(3 * N + 14) / 3 * lam ** 3, -5 * (N + 2) / 18 * lam ** 2 * m2)
g2 = (N + 2) / 36 * lam ** 2
rng = np.random.default_rng(8)
pts = []
for sc in (0.5, 1.0, 2.0):
    v = rng.normal(size=N); v *= sc / np.linalg.norm(v); pts.append(v)
pairs = [(0, 1), (1, 2), (0, 2)]


def R1(phi):
    dV1 = dmu(lambda p, l, m, Q2=1.0: V1(p, l, m, Q2), phi, lam, m2)
    p2 = float(phi @ phi)
    return dV1 + b1[0] * p2 * p2 / 24 + b1[1] * p2 / 2


def parts2(phi):
    dV2 = dmu(lambda p, l, m, Q2=1.0: V2(p, l, m, Q2)[0], phi, lam, m2)
    h = 1e-6
    dV1_dlam = (V1(phi, lam + h, m2) - V1(phi, lam - h, m2)) / (2 * h)
    dV1_dm2 = (V1(phi, lam, m2 + h) - V1(phi, lam, m2 - h)) / (2 * h)
    p2 = float(phi @ phi)
    b2dV0 = b2[0] * p2 * p2 / 24 + b2[1] * p2 / 2
    gdV0 = g2 * (lam * p2 * p2 / 6 + m2 * p2)
    return dV2, b1[0] * dV1_dlam + b1[1] * dV1_dm2, b2dV0, gdV0


log(f'O(N) toy: N = {N}, lam = {lam}, m2 = {m2}; field norms 0.5, 1, 2')
for a, b in pairs:
    r1 = R1(pts[a]) - R1(pts[b])
    d1 = dmu(lambda p, l, m, Q2=1.0: V1(p, l, m, Q2), pts[a], lam, m2) - dmu(lambda p, l, m, Q2=1.0: V1(p, l, m, Q2), pts[b], lam, m2)
    log(f'  R1 pair {a}-{b}: {r1:+.3e} (|mu d V1| difference {abs(d1):.3e}; rel {abs(r1) / abs(d1):.2e})')
for a, b in pairs:
    pa = parts2(pts[a]); pb = parts2(pts[b])
    d = [x - y for x, y in zip(pa, pb)]
    r2 = d[0] + d[1] + d[2] - d[3]
    log(f'  R2 pair {a}-{b}: mu dV2 {d[0]:+.6e}  beta1.dV1 {d[1]:+.6e}  beta2.dV0 {d[2]:+.6e}  -gamma2.phi dV0 {-d[3]:+.6e}'
        f'  -> R2 {r2:+.3e} (rel to |mu dV2| {abs(r2) / abs(d[0]):.2e})')
(HERE / 'cb_toy_on_output.txt').write_text('\n'.join(out) + '\n', encoding='utf-8', newline='\n')
