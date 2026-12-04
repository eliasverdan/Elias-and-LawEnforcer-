"""Referee: PT-H / PT-A with a sign pattern on the eigenvalues of H (the engine has h = exp(.) > 0 only)."""
import sys, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import pt_models as P
import numpy as np
T = P.T


class SignModel(P.PTModel):
    def __init__(self, signs=(1.0, 1.0, 1.0), **kw):
        super().__init__(**kw)
        self.signs = tuple(float(s) for s in signs)
        self.cfg = dict(self.cfg, signs=self.signs)

    def matrices(self, X):
        mm = super().matrices(X)
        if all(s == 1.0 for s in self.signs):
            return mm
        assert self.premise in ('H', 'HA')
        sg = np.array(self.signs)
        dH = mm['H'] * (sg - 1.0)[None, None, :]          # H is diagonal
        e3 = (slice(None), None, None)
        mm['H'] = mm['H'] + dH
        mm['Md'] = mm['Md'] + dH
        mm['Me'] = mm['Me'] + dH
        mm['Mu'] = mm['Mu'] + mm['r'][e3] * dH
        mm['MD'] = mm['MD'] + mm['r'][e3] * dH
        if self.typeI:
            try:
                Finv = np.linalg.inv(mm['F'])
            except np.linalg.LinAlgError:
                Finv = np.stack([np.linalg.pinv(f) for f in mm['F']])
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
