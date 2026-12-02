"""Referee check of GL-O's Standard-Model side (6 Nov 2026).

S1  Source identity: the functions GL-O copied into scope/glo_sm.py (block A) against pt_engine.py, compared as parsed
    syntax trees (ast.dump), without importing either file.
S2  Own two-loop SM RGEs, written here in terms of the couplings themselves (t = ln mu), with the Buttazzo et al.
    (arXiv:1307.3536) eqs. (55), (57)-(60) initial values retyped here. Target lambda(m_R) for M_h = 122.2/125.2/128.2.
S3  The no-electroweak-vacuum threshold: lambda(m_R) for lambda(M_t) = 1e-4 (GL-O's lower bracket), and for 0.
S4  M_h for reading T4 (lambda(m_R) = 0.0701-0.0767), by own inversion; and the M_h that GL-O's primary lambda_match
    would need (none).
S5  Sanity: lambda, y_t at M_Pl = 1.22e19 against Buttazzo eq. (61) (their NNLO fit; two loops differ by ~1e-3).
Usage: python ref_sm.py (from working/referee_scope/)."""
import ast, math, pathlib, sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
GLO_SM = NOTES / 'gl_mechanisms_2026-11-06' / 'scope' / 'glo_sm.py'
PT = NOTES.parent / 'scripts' / 'pt_engine.py'

# ---------------- S1 ----------------
def defs(path):
    tree = ast.parse(path.read_text(encoding='utf-8'))
    out = {}
    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            out[node.name] = ast.dump(node, include_attributes=False)
        elif isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            out[node.targets[0].id] = ast.dump(node.value, include_attributes=False)
    return out
a, b = defs(GLO_SM), defs(PT)
names = ['K1', 'INPUTS', 'buttazzo_couplings', 'invert_pole', 'buttazzo_61', 'buttazzo_64', 'sm_beta_sq', 'sm_rhs']
for nm in names:
    print(f'S1 {nm:20s} identical syntax tree: {a.get(nm) == b.get(nm)}')
print('S1 note: pt_engine.K1 is an expression of PI; both files define PI = math.pi.')

# ---------------- S2: own RGEs ----------------
k = 1.0 / (16 * math.pi ** 2)


def beta(t, y, loops=2):
    g1, g2, g3, yt, lam = y          # g1 GUT-normalised; V = lam |H|^4
    g12, g22, g32, yt2 = g1 * g1, g2 * g2, g3 * g3, yt * yt
    gp2 = 0.6 * g12                  # hypercharge g'^2
    b1 = 41 / 10 * g1 ** 3
    b2 = -19 / 6 * g2 ** 3
    b3 = -7 * g3 ** 3
    byt = yt * (4.5 * yt2 - 8 * g32 - 2.25 * g22 - 17 / 12 * gp2)
    blam = 24 * lam ** 2 - 6 * yt2 ** 2 + 12 * lam * yt2 - 9 * lam * g22 - 3 * lam * gp2 \
        + 3 / 8 * (2 * g22 ** 2 + (g22 + gp2) ** 2)
    out = [k * b1, k * b2, k * b3, k * byt, k * blam]
    if loops >= 2:
        k2 = k * k
        b1_2 = g1 ** 3 * (199 / 50 * g12 + 27 / 10 * g22 + 44 / 5 * g32 - 17 / 10 * yt2)
        b2_2 = g2 ** 3 * (9 / 10 * g12 + 35 / 6 * g22 + 12 * g32 - 3 / 2 * yt2)
        b3_2 = g3 ** 3 * (11 / 10 * g12 + 9 / 2 * g22 - 26 * g32 - 2 * yt2)
        byt_2 = yt * (-12 * yt2 ** 2 + yt2 * (131 / 16 * gp2 + 225 / 16 * g22 + 36 * g32 - 12 * lam) + 6 * lam ** 2
                      + 1187 / 216 * gp2 ** 2 - 3 / 4 * gp2 * g22 + 19 / 9 * gp2 * g32 - 23 / 4 * g22 ** 2
                      + 9 * g22 * g32 - 108 * g32 ** 2)
        blam_2 = (-312 * lam ** 3 - 144 * lam ** 2 * yt2 + 36 * lam ** 2 * (3 * g22 + gp2) - 3 * lam * yt2 ** 2
                  + 80 * lam * g32 * yt2 + lam * yt2 * (45 / 2 * g22 + 85 / 6 * gp2)
                  + lam * (-73 / 8 * g22 ** 2 + 39 / 4 * g22 * gp2 + 629 / 24 * gp2 ** 2)
                  + 30 * yt2 ** 3 - 32 * g32 * yt2 ** 2 - 8 / 3 * gp2 * yt2 ** 2
                  + yt2 * (-9 / 4 * g22 ** 2 + 21 / 2 * g22 * gp2 - 19 / 4 * gp2 ** 2)
                  + 305 / 16 * g22 ** 3 - 289 / 48 * g22 ** 2 * gp2 - 559 / 48 * g22 * gp2 ** 2 - 379 / 48 * gp2 ** 3)
        out = [out[0] + k2 * b1_2, out[1] + k2 * b2_2, out[2] + k2 * b3_2, out[3] + k2 * byt_2, out[4] + k2 * blam_2]
    return out


def init(Mt=172.57, Mh=125.20, als=0.1180, MW=80.3692, lam=None):
    l0 = 0.12604 + 0.00206 * (Mh - 125.15) - 0.00004 * (Mt - 173.34)
    yt = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
    g2 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
    gY = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
    g3 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
    return [math.sqrt(5 / 3) * gY, g2, g3, yt, l0 if lam is None else lam]


def run(y0, mu0, mu1, loops=2):
    s = solve_ivp(lambda t, y: beta(t, y, loops), (math.log(mu0), math.log(mu1)), y0, method='DOP853', rtol=1e-11, atol=1e-14)
    return s.y[:, -1]


MR = 4.518e13
print('\nS2 own two-loop running, M_t 172.57, alpha_s 0.1180, M_W 80.3692')
lams = {}
for Mh in (122.2, 125.2, 128.2):
    lams[Mh] = run(init(Mh=Mh), 172.57, MR)[4]
    print(f'   M_h {Mh}: lambda(m_R) = {lams[Mh]:+.5f}')
print(f'   d lambda(m_R)/d M_h = {(lams[128.2] - lams[122.2]) / 6:.5f} per GeV  (GL-O C-SM4: -0.01790 / -0.00855 / +0.00150; 0.00323)')
yR = run(init(), 172.57, MR)
print(f'   couplings at m_R (M_h 125.2): g1 {yR[0]:.6f} g2 {yR[1]:.6f} g3 {yR[2]:.6f} y_t {yR[3]:.6f} (W1: 0.540755, 0.568090, 0.458480)')
# crossing and minimum
ts = np.linspace(math.log(172.57), math.log(1.22e19), 4001)
s = solve_ivp(lambda t, y: beta(t, y), (ts[0], ts[-1]), init(), method='DOP853', rtol=1e-11, atol=1e-14, t_eval=ts)
lm = s.y[4]; kz = np.where(lm < 0)[0][0]; kmin = int(np.argmin(lm))
print(f'   SM alone: lambda = 0 near {math.exp(ts[kz]):.3e} GeV; minimum {lm[kmin]:+.5f} at {math.exp(ts[kmin]):.2e} GeV; '
      f'lambda(1.22e19) = {lm[-1]:+.5f}; y_t(1.22e19) = {s.y[3][-1]:.4f}')
lam61 = -0.0143 - 0.0066 * (172.57 - 173.34) + 0.0018 * (0.1180 - 0.1184) / 0.0007 + 0.0029 * (125.20 - 125.15)
yt61 = 0.3825 + 0.0051 * (172.57 - 173.34) - 0.0021 * (0.1180 - 0.1184) / 0.0007
print(f'S5 Buttazzo eq. (61) (NNLO): lambda(M_Pl) {lam61:+.5f}, y_t(M_Pl) {yt61:.4f}')

# ---------------- S3 ----------------
for lMt in (1e-4, 0.0, 0.02):
    print(f'S3 lambda(M_t) = {lMt:g}: lambda(m_R) = {run(init(lam=lMt), 172.57, MR)[4]:+.5f}')
print('   (GL-O primary lambda_match -0.316 to -0.373 lies far below: no lambda(M_t) > 1e-4 reaches it)')

# ---------------- S4 ----------------
def Mh_for(lam_mR, Mt=172.57, als=0.1180):
    f = lambda l: run(init(Mt=Mt, als=als, lam=l), Mt, MR)[4] - lam_mR
    l = brentq(f, 1e-4, 0.4, xtol=1e-13)
    return 125.15 + (l - 0.12604 + 0.00004 * (Mt - 173.34)) / 0.00206, l
for lam_mR in (0.0701, 0.07023, 0.07110, 0.07176, 0.07498, 0.07670, 0.0767):
    Mh, l = Mh_for(lam_mR)
    print(f'S4 lambda(m_R) = {lam_mR:.5f}: lambda(M_t) = {l:.5f}, M_h = {Mh:.2f} GeV')
for lm_ in (-0.0179, 0.0015):
    Mh, l = Mh_for(lm_)
    print(f'S4 band edge lambda(m_R) = {lm_:+.4f}: M_h = {Mh:.2f} GeV')
