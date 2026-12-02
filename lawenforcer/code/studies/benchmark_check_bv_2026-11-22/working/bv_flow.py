"""Check BV: the record's one-loop flow and anomalous dimensions on GL-HE's 191 model, and the full one-loop potential
(machinery). Copies of computation CB's cb_beta2.flow / gammas / gamma_vector / V1_full with the model passed in (the 191
hs, whose FastBeta runs the PQ-charged couplings too)."""
import math

import numpy as np

K16 = 16 * math.pi ** 2


def flow(hs, c, v):
    """one-loop d/dt of (c, v), v = [g4, gL, gR, fam couplings], as the record's run_down / run_up."""
    dc = hs.FB.beta(c, v)
    g = v[:3]; bv = np.array([hs.b['4'], hs.b['L'], hs.b['R']])
    dg = -bv * g ** 3 / K16
    fams = v[3:].reshape(3, -1)
    dy = (hs.PY.beta16(fams, g * g) / K16).reshape(-1)
    return dc, np.concatenate([dg, dy])


def gamma_vector(hs, v):
    S = hs.S; C = hs.C
    assert list(S.groups) == [f for f, _ in C.fields]
    g2 = v[:3] ** 2
    Y = v[3:].reshape(3, hs.FB.ns)
    gam = dict(zip(S.groups, (hs.FB.Y2m @ (Y ** 2).sum(axis=0) - 3.0 * (hs.FB.C2m @ g2)) / K16))
    Gam = np.zeros(C.n)
    for name, _ in C.fields:
        Gam[C.off[name]:C.off[name] + 2 * C.nc[name]] = gam[name]
    return Gam, gam


def strM4(hs, c, g, fam, phi):
    S = hs.S; C = hs.C
    Hs = np.tensordot(c, np.array(S.M.B.hess(phi)), axes=1)
    Mv = C.mass2(phi, {0: g['4'], 1: g['L'], 2: g['R']})
    tot = float(np.sum(Hs * Hs)) + 3.0 * float(np.sum(Mv * Mv))
    for cpf in fam:
        MF = sum(cpf[k] * S.M.ys[k](phi) for k in S.names)
        A = MF @ MF.conj().T
        tot -= 2.0 * float(np.real(np.trace(A @ A)))
    return tot


def V1_full(hs, c, g, fam, phi):
    """the full one-loop potential (every state; m_t^2 = 0, no declared E), units of mu (Q = 1)."""
    S = hs.S; C = hs.C
    Hs = np.tensordot(c, np.array(S.M.B.hess(phi)), axes=1)
    ms = np.linalg.eigvalsh(Hs)
    mv = np.linalg.eigvalsh(C.mass2(phi, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cpf in fam:
        MF = sum(cpf[k] * S.M.ys[k](phi) for k in S.names)
        mf += list(np.linalg.eigvalsh(MF @ MF.conj().T))
    mf = np.array(mf)

    def part(m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-30]
        return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst)) if len(m2) else 0.0
    return (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(mf, 1.5, -2)) / (4 * K16)
