"""Constrained flavour models for Tests PT-M and PT-CP (protocol ../PROTOCOL_PT.txt). Subclasses of Test Y's Model;
ty_common is imported read-only. Importable by pool workers (keep at module level)."""
import sys, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = HERE.parents[2] / 'scripts'
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
import ty_common as T          # first: it puts the vendored numpy and scipy on the path
import numpy as np

# coordinates of X in form V2 (ty_common.Model.matrices):
#  0-2 ln h ; 3-14 F as (re, im) of entries (0,0),(0,1),(0,2),(1,1),(1,2),(2,2) through F0 sinh ;
#  15,16 r ; 17,18 s ; 19 v126 ; 20 v_t ; 21-26 G (re, im) of (0,1),(0,2),(1,2) ; 27-32 t_u, t_e, t_D (re, im)
F_RE = [3, 5, 7, 9, 11, 13]
F_IM = [4, 6, 8, 10, 12, 14]
G_IM = [22, 24, 26]
F0 = T.F0


class PTModel(T.Model):
    """premise: 'Mb' (F = f exp(iA)), 'Ma' (F = f 1), 'CP' (real H, F, G), 'CPth' (CP with theta_tree -> 0)."""

    def __init__(self, premise='CP', **kw):
        super().__init__(**kw)
        self.premise = premise
        self.cfg = dict(self.cfg, premise=premise)

    def _constrain(self, X):
        X = np.array(np.atleast_2d(X), float, copy=True)
        p = self.premise
        if p == 'Ma':
            for col in (5, 6, 7, 8, 11, 12):          # off-diagonal entries of F
                X[:, col] = 0.0
            X[:, 9], X[:, 10] = X[:, 3], X[:, 4]       # F_11 = F_00
            X[:, 13], X[:, 14] = X[:, 3], X[:, 4]      # F_22 = F_00
        elif p in ('CP', 'CPth'):
            X[:, F_IM] = 0.0
            X[:, G_IM] = 0.0
        elif p in ('H', 'HA', 'HZ'):
            # Test PT-H: H, F real; G = i x real antisymmetric; r, s, t_u, t_e, t_D real (r > 0)
            X[:, F_IM] = 0.0
            X[:, [21, 23, 25]] = 0.0          # Re G
            X[:, 16] = 0.0                    # arg r
            X[:, 18] = 0.0                    # Im s
            X[:, [28, 30, 32]] = 0.0          # Im t_u, t_e, t_D
            if p == 'HA':                     # Test PT-A: F diagonal in the basis where H is diagonal
                X[:, [5, 7, 11]] = 0.0
            if p == 'HZ':                     # Test PT-Z: I0 = Tr(F^2 [H, G']) = 0, solved for G'_01
                h = np.exp(X[:, 0:3])
                fr = F0 * np.sinh(X[:, F_RE])
                Fm = np.zeros((X.shape[0], 3, 3))
                Fm[:, T._SI, T._SJ] = fr
                Fm[:, T._SJ, T._SI] = fr
                F2 = Fm @ Fm
                a01 = F2[:, 0, 1] * (h[:, 1] - h[:, 0])
                a02 = F2[:, 0, 2] * (h[:, 2] - h[:, 0])
                a12 = F2[:, 1, 2] * (h[:, 2] - h[:, 1])
                g02 = F0 * np.sinh(X[:, 24])
                g12 = F0 * np.sinh(X[:, 26])
                safe = np.where(np.abs(a01) > 1e-300, a01, 1e-300)
                g01 = -(a02 * g02 + a12 * g12) / safe
                X[:, 22] = np.clip(np.arcsinh(g01 / F0), self.lb[22], self.ub[22])
        return X

    def matrices(self, X):
        Xc = self._constrain(X)
        if self.premise in ('CPx0', 'CPx1', 'CPx2'):
            # POST-HOC (not in the frozen protocol): theta_tree = 0 imposed exactly by solving for the phase of r.
            # det M_u = r^3 det(H + s F + t_u G) and det M_d is real, so arg r = -(arg det(M_u / r) + arg det M_d)/3
            # + 2 pi k/3; the three branches k differ in the phase of the type-I term, which goes as r^2.
            Xc[:, F_IM] = 0.0
            Xc[:, G_IM] = 0.0
            Xc[:, 16] = 0.0
            m0 = T.Model.matrices(self, Xc)
            base = np.angle(np.linalg.det(m0['Mu'])) + np.angle(np.linalg.det(m0['Md']).real + 0j)
            k = int(self.premise[-1])
            ph = -base / 3.0 + 2.0 * math.pi * k / 3.0
            Xc[:, 16] = (ph + math.pi) % (2.0 * math.pi) - math.pi
            mm = T.Model.matrices(self, Xc)
        elif self.premise != 'Mb':
            mm = super().matrices(Xc)
        else:
            # F = f exp(iA): f from coordinates 3, 4 ; A real symmetric from coordinates 5, 7, 9, 11, 13 and 6
            # (entries (0,0),(0,1),(0,2),(1,1),(1,2),(2,2) of A, in radians). Coordinates 8, 10, 12, 14 are flat.
            B = Xc.shape[0]
            f = F0 * (np.sinh(Xc[:, 3]) + 1j * np.sinh(Xc[:, 4]))
            a = Xc[:, [6, 5, 7, 9, 11, 13]]
            A = np.zeros((B, 3, 3))
            A[:, T._SI, T._SJ] = a
            A[:, T._SJ, T._SI] = a
            lam, V = np.linalg.eigh(A)
            S = (V * np.exp(1j * lam)[:, None, :]) @ np.swapaxes(V, -1, -2)
            Ftar = f[:, None, None] * S
            # write Ftar back into the engine's coordinates, then let the engine build everything from them
            fc = Ftar[:, T._SI, T._SJ]
            Xc[:, F_RE] = np.arcsinh(fc.real / F0)
            Xc[:, F_IM] = np.arcsinh(fc.imag / F0)
            Xc = np.clip(Xc, self.lb, self.ub)
            mm = super().matrices(Xc)
        if self.premise == 'CPth':
            th = np.angle(np.linalg.det(mm['Mu']) * np.linalg.det(mm['Md']))
            mm['theta_tree'] = th
            mm['viol'] = mm['viol'] + 1000.0 * np.abs(th)
        else:
            mm['theta_tree'] = np.angle(np.linalg.det(mm['Mu']) * np.linalg.det(mm['Md']))
        return mm


def _fit_task(args):
    cfg, data, x0s, target, max_nfev = args
    model = PTModel(**cfg)
    out = []
    for x0 in x0s:
        rec = T.fit_one(model, data, x0, target, max_nfev)
        rec['x'] = rec['x'].tolist()
        out.append(rec)
    return out


def fit_many(pool, model, data, x0s, target=None, max_nfev=600, chunk=4):
    tasks = [(model.cfg, data, [np.asarray(x) for x in x0s[i:i + chunk]], target, max_nfev)
             for i in range(0, len(x0s), chunk)]
    res = pool.map(_fit_task, tasks, T._failed_task) if pool is not None else [_fit_task(t) for t in tasks]
    out = [r for part in res for r in part]
    for r in out:
        r['x'] = np.array(r['x'])
    return out
