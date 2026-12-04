"""Referee 3 (PT-A3): shared helpers. Read-only use of the author's modules."""
import sys, json, math, pathlib, itertools
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
import pta3_run as P          # engine first
import numpy as np
R, A, T = P.R, P.A, P.T
F0, S0 = T.F0, T.S0
IH, IF, IG, IR, IS, ITU, ITE, ITD, IV, IVT = P.IH, P.IF, P.IG, P.IR, P.IS, P.ITU, P.ITE, P.ITD, P.IV, P.IVT
C13 = IH + IF + IG + [IR, IS, ITU, ITE]         # the 13 charged coordinates
NU3 = [ITD, IV, IVT]
CH = list(range(13))                             # charged observables


def jl(name):
    return [json.loads(l) for l in open(W / name, encoding='utf-8')]


def datas():
    data = {o: T.data_at(T.MR, o, 'SK', None, True) for o in ('NO', 'IO')}
    dch = dict(data['NO']); dch['sig'] = data['NO']['sig'].copy()
    nu = [i for i, n in enumerate(T.OBS_NAMES) if n in ('s12sq', 's13sq', 's23sq', 'dm21', 'dm3l')]
    dch['sig'][nu] *= 1e6
    return data, dch


PAIRS = [(0, 1), (0, 2), (1, 2)]


def canon(x, sig):
    """Canonical representative of the charged coordinates under family relabelling (all 6 for +++, swap of 0,1 for
    ++-), family sign flips (G'_ij -> p_i p_j G'_ij) and t_e -> -t_e. Returns 13-vector (h3,f3,g3,r,s,tu,|te|)."""
    x = np.asarray(x, float)
    h, f, g = x[IH].copy(), x[IF].copy(), x[IG].copy()
    Gm = np.zeros((3, 3)); 
    for k, (i, j) in enumerate(PAIRS):
        Gm[i, j] = g[k]; Gm[j, i] = -g[k]
    if sig == 0:
        perm = list(np.argsort(h))
    else:
        perm = list(np.argsort(h[:2])) + [2]
    h, f = h[perm], f[perm]; Gm = Gm[np.ix_(perm, perm)]
    p = np.array([1.0, np.sign(Gm[0, 1]) or 1.0, np.sign(Gm[0, 2]) or 1.0])
    Gm = Gm * p[:, None] * p[None, :]
    g = np.array([Gm[i, j] for i, j in PAIRS])
    return np.concatenate([h, f, g, [x[IR], x[IS], x[ITU], abs(x[ITE])]])


def cluster(vecs, tol):
    """greedy clustering by max-abs distance; returns list of (rep index, [member indices])."""
    reps = []
    for i, v in enumerate(vecs):
        for rep in reps:
            if np.abs(vecs[rep[0]] - v).max() < tol:
                rep[1].append(i); break
        else:
            reps.append((i, [i]))
    return reps


def jac13(model, x, dch):
    J = T.jacobian(model, np.asarray(x, float), dch)
    return J[:13][:, C13], J
