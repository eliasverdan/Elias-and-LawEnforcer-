"""Test GL-J0 (the cheap first step of GL-J): machinery. Reads GL-HE's engine and point A read-only.
Point A: GL-HE out/A.json (L1 boundary idx 134 with the PQ-charged couplings b; y, s fixed at A's values)."""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
GLMF = HERE.parents[1] / 'gl_mechanisms_2026-11-06'
sys.path.insert(0, str(GLMF / 'glhe'))
import glhe_lib as HE                    # noqa: E402 (read-only)
gr = HE.gr


class GJ:
    def __init__(self):
        self.R = HE.make_HR('191'); R = self.R; self.S = R.S; self.C = R.C; S = self.S; C = self.C
        A = json.load(open(GLMF / 'glhe' / 'out' / 'A.json')); self.A = A
        b = np.zeros(HE.KTOT - HE.NN)
        for k, v in A['b_nonzero'].items():
            b[int(k) - HE.NN if int(k) >= HE.NN else int(k)] = v
        self.b = b; self.y, self.s = A['y'], A['s']
        self.cA = HE.c0_L1(R, HE.P134, b)
        self.sl = {nm: slice(C.off[nm], C.off[nm] + 2 * C.nc[nm]) for nm in ('R', 'L', 'P', 'S')}
        # which neutral invariants are of type (Delta_R)^2 (Delta_L)^2: degree 2 in R, 2 in L, 0 in P and S
        rng = np.random.default_rng(3); p = rng.normal(size=C.n); val = S.M.B.val
        def scaled(nm, t):
            q = p.copy(); q[self.sl[nm]] *= t; return np.asarray(val(q))
        v0 = np.asarray(val(p)); deg = {}
        for nm in ('R', 'L', 'P', 'S'):
            v2 = scaled(nm, 2.0)
            with np.errstate(divide='ignore', invalid='ignore'):
                deg[nm] = np.where(np.abs(v0) > 1e-12, np.log2(np.abs(v2 / v0)), np.nan)
        self.deg = deg
        self.rrll = np.array([k for k in range(HE.NN) if abs(deg['R'][k] - 2) < 1e-6 and abs(deg['L'][k] - 2) < 1e-6
                              and abs(deg['P'][k]) < 1e-6 and abs(deg['S'][k]) < 1e-6])

    def run(self, c0, nrand=16, order=True):
        """GW point, the Delta_L masses at D5 (tree, per v^2, at the GW scale), M_WR, ORDER."""
        r = HE.evaluate(self.R, c0, self.y, self.s, want_gw=True)
        if not r['adm']:
            return dict(adm=False, runaway=bool(r.get('runaway', False)))
        gw = r['gw']; S = self.S
        out = dict(adm=True, B=float(gw['B']), v=gw['v'], MWR=gw['MWR'], mu_e=gw['mu_e'], conv=bool(gw['conv']))
        if not (gw['B'] > 0 and gw['MWR']):
            return out
        ce = np.asarray(gw['c_e']); Vpp = np.tensordot(ce, S.H_D5, axes=1)
        VL = Vpp[self.sl['L'], self.sl['L']]; w, U = np.linalg.eigh(0.5 * (VL + VL.T))
        out['L_eigs'] = w.tolist(); out['_U'] = U; out['_ce'] = ce
        out['MWR_over_mR'] = gw['MWR'] / HE.MR; out['band'] = bool(HE.BAND[0] <= gw['MWR'] <= HE.BAND[1])
        out['v_over_MWR'] = gw['v'] / gw['MWR']
        # all non-doublet heavy scalars: lowest eigenvalue of the full Hessian off the L block is not needed here
        if order:
            ff, _ = gr.flat_first(S, ce, nrand=nrand, seed=77)
            out['ORDER'] = dict(minV=float(ff['minV']), isD5=bool(ff['isD5']), second=ff['second'],
                                info={k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in ff['info'].items()
                                      if isinstance(v, (int, float, np.floating, str, bool))})
        return out


def clusters(w, tol=1e-6):
    """group sorted eigenvalues into (value, multiplicity)."""
    out = []
    for x in w:
        if out and abs(x - out[-1][0]) <= tol * max(1.0, abs(x)):
            out[-1][1] += 1
        else:
            out.append([float(x), 1])
    return [(a, n) for a, n in out]
