"""Test PT-A2 (protocol ../PROTOCOL_PTA2.txt): the Hermitian forms with a sign pattern on the diagonal of H.
The engine has h = exp(x) > 0. Here H = diag(sg_i h_i) and every matrix that contains H is rebuilt from the engine's
pieces. The type-II sign sII is the engine's own option and travels in cfg. Importable by pool workers."""
import sys, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pt_models as P          # imports ty_common first
import numpy as np
T = P.T


class SignModel(P.PTModel):
    def __init__(self, signs=(1.0, 1.0, 1.0), **kw):
        super().__init__(**kw)
        assert self.premise in ('H', 'HA', 'HZ')
        self.signs = tuple(float(s) for s in signs)
        self.cfg = dict(self.cfg, signs=self.signs)

    def matrices(self, X):
        mm = super().matrices(X)
        sg = np.array(self.signs)
        e3 = (slice(None), None, None)
        H = mm['H'] * sg[None, None, :]            # H is diagonal: scales column i by sg_i
        F, G = mm['F'], mm['G']
        r, s = mm['r'][e3], mm['s'][e3]
        mm['H'] = H
        mm['Md'] = H + F + G
        mm['Mu'] = r * (H + s * F + mm['tu'][e3] * G)
        mm['Me'] = H - 3 * F + mm['te'][e3] * G
        mm['MD'] = r * (H - 3 * s * F + mm['tD'][e3] * G)
        if self.typeI:
            try:
                Finv = np.linalg.inv(F)
            except np.linalg.LinAlgError:
                Finv = np.stack([np.linalg.pinv(f) for f in F])
            mm['mI'] = -mm['cI'][e3] * (mm['MD'] @ Finv @ np.swapaxes(mm['MD'], -1, -2))
        mm['mlight'] = mm['mL'] + mm['mI']
        mm['theta_tree'] = np.angle(np.linalg.det(mm['Mu']) * np.linalg.det(mm['Md']))
        return mm


def _fit_task(args):
    cfg, data, x0s, target, max_nfev = args
    model = SignModel(**cfg)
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
