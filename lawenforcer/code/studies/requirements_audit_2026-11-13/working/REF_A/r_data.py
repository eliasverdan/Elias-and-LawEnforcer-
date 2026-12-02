"""r_data.py -- referee's data (Test Y data vector at m_R, read at source:
N/test_y_2026-10-11/dry/ty_controls_run2_output.txt l.147-160; g_R(m_R) = 0.540761338 at l.20).
Own CKM construction (PDG parametrisation) and own random draws (seeds differ from A's)."""
import math
import numpy as np

VH = 246.22 / math.sqrt(2.0)
MASS = dict(u=5.174857e-04, c=2.608468e-01, t=7.903453e+01, d=1.152690e-03, s=2.294566e-02, b=1.099884e+00,
            e=4.751287e-04, mu=1.000930e-01, tau=1.700188e+00)
S12, S23, S13, DEL = 2.250410e-01, 4.661964e-02, 4.159359e-03, 1.146958e+00
G_R = 0.540761338153
YT = MASS['t'] / VH


def ckm():
    c12, c23, c13 = (math.sqrt(1 - x * x) for x in (S12, S23, S13))
    R23 = np.array([[1, 0, 0], [0, c23, S23], [0, -S23, c23]], complex)
    U13 = np.array([[c13, 0, S13 * np.exp(-1j * DEL)], [0, 1, 0], [-S13 * np.exp(1j * DEL), 0, c13]], complex)
    R12 = np.array([[c12, S12, 0], [-S12, c12, 0], [0, 0, 1]], complex)
    return R23 @ U13 @ R12


VCKM = ckm()


def base_yukawas(Ue=None):
    Ue = np.eye(3) if Ue is None else Ue
    Yu = np.diag([MASS['u'], MASS['c'], MASS['t']]).astype(complex) / VH
    Yd = VCKM @ np.diag([MASS['d'], MASS['s'], MASS['b']]).astype(complex) @ VCKM.conj().T / VH
    Ye = Ue @ np.diag([MASS['e'], MASS['mu'], MASS['tau']]).astype(complex) @ Ue.conj().T / VH
    return Yu, Yd, Ye


def rand_herm(rng, norm):
    A = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
    H = (A + A.conj().T) / 2
    return H * norm / np.linalg.norm(H)


def textures(seed=4242):
    Yu, Yd, Ye = base_yukawas()
    rng = np.random.default_rng(seed)
    return [('T0', Yu.copy()), ('r=0.3', 0.3 * Yu), ('r=0.01', 0.01 * Yu),
            ('generic#1', rand_herm(rng, np.linalg.norm(Ye))), ('generic#2', rand_herm(rng, np.linalg.norm(Ye))),
            ('Ynu=0', np.zeros((3, 3), complex))]
