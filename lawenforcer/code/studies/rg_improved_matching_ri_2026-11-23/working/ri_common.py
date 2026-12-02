"""Check RI: shared setup (machinery only; PROTOCOL_RI.txt, frozen 2026-11-23T10:51:11Z, prefix sha256 0f5afcb8...426f).

The 191 engine and K1 as GL-JN4's margin job (read-only imports, as Check BV's bv_common); couplings at any scale
tau = ln(mu / m_R) (the engine's down/up runs above m_R, GL-JN's referee run_below below, x_min 0.2); a fast plane
(computation CB's PlanePotential pieces, rebuilt from the couplings at tau with the basis Hessians computed once); the
RG-improved potential V_k(s, h) of PROTOCOL_RI s.2.1-2.2 with a tunable m_t^2, usable by Check BV's bv_lib functions
(computation CB's vacuum, tuning and formula (b), copied unchanged). Fields and scales in units of m_R.
"""
import hashlib
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
MARK = b'----- marker: everything above this line is frozen -----'
OWN_PREFIX = '0f5afcb8d0c6131b5caa12de1fd84c743ee6985ac5f40c978c89fab0ef46426f'
_b = (HERE.parent / 'PROTOCOL_RI.txt').read_bytes()
assert hashlib.sha256(_b[:_b.index(MARK)]).hexdigest() == OWN_PREFIX, 'PROTOCOL_RI prefix changed'
assert OWN_PREFIX in (HERE.parent / 'FREEZE_WITNESS_RI.txt').read_text(encoding='utf-8')

J1 = NOTES / 'gl_joint_nt_2026-11-10'; J2 = NOTES / 'gl_joint_nt2_2026-11-11'; J3 = NOTES / 'gl_joint_nt3_2026-11-11'
J4 = NOTES / 'gl_joint_nt4_2026-11-11'; GLMF = NOTES / 'gl_mechanisms_2026-11-06'
CBW = NOTES / 'scalon_stiffness_two_loop_2026-11-22' / 'working'
BVW = NOTES / 'benchmark_check_bv_2026-11-22' / 'working'
for p in (J1 / 'working' / 'referee_gljn', J1 / 'gljn', J2 / 'gljn2', J2 / 'working' / 'referee_gljn2',
          J3 / 'working' / 'referee_gljn3', GLMF / 'glhe', J4 / 'gljn4', CBW, BVW):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import numpy as np   # noqa: E402
from scipy.optimize import brentq   # noqa: E402

_t0 = time.time()
import glhe_lib as HE   # noqa: E402
R = HE.make_HR('191')
import gljn4_common as C4   # noqa: E402
import gljn4_eng as E4   # noqa: E402
EN = E4.EN; RF = E4.RF; G = E4.G
hs = R.hs; S = R.S; C = R.C
MR = HE.MR; LB = HE.LB
import cb_couplings as CBc   # noqa: E402  (computation CB, read-only)
import cb_lib as CBL   # noqa: E402
import bv_lib as BL   # noqa: E402  (Check BV's copy of computation CB's functions, read-only)
cp = CBc.Couplings(hs)
K16 = 16 * math.pi ** 2
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
WINDOW = (122.2, 128.2)

# ------------------------------------------------------------------ K1 and its runs
_d = C4.load(J4 / 'gljn4' / 'out' / 'S2_c1_it1.json')
FB = E4._base_of(_d['final_boundary'])
_A = EN.point_A(R); EN.restore_setting(); EN.set_majorana(_d['f_in'])
SIG = _A['sig']
C0 = E4.c0_of(R, FB)
RUN = HE.evaluate(R, C0, FB['y'], FB['s'], want_gw=True)
BELOW = RF.run_below(R, RUN, x_min=0.2)
TAU_MIN, TAU_MAX = math.log(0.2), math.log(LB / MR)
_om = RF.own_matching(R, RUN, t=math.log(MR), modes=('proj',))
RDIR = np.asarray(_om['_rdir'], float)
SETUP_SEC = round(time.time() - _t0, 1)


def couplings(tau):
    """(c, g, fam) at mu = m_R e^tau."""
    assert TAU_MIN - 1e-12 <= tau <= TAU_MAX + 1e-12, tau
    t = math.log(MR) + tau
    if tau < 0:
        c = np.asarray(BELOW[1].sol(t), float); v = BELOW[0].sol(t)
    else:
        c = np.asarray(RUN['sd'].sol(t), float); v = RUN['su'].sol(t)
    g, fam = hs.unpack(v)
    return c, g, fam


class FastPlane:
    """computation CB's PlanePotential at one loop, with the couplings set at any tau from basis tensors built once."""

    def __init__(self, r=RDIR):
        B = S.M.B
        n = np.array(S.nD5, float); n /= np.linalg.norm(n); self.n = n; self.r = np.asarray(r, float)
        pts = [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (2, 1), (1, -2)]
        self.Bv = np.array([B.val(a * n + b * self.r) for a, b in pts])
        Mm = np.array([[a ** 4, a ** 3 * b, a * a * b * b, a * b ** 3, b ** 4] for a, b in pts], float)
        self.Mpinv = np.linalg.pinv(Mm)
        self.HD5 = np.array(S.H_D5)
        self.Bhr = np.array(B.hess(self.r)); self.Bhs = np.array(B.hess(n + self.r))
        self.PD = np.zeros(C.n); self.PD[hs.H.DOUB] = 1.0
        self.ysn = {k: S.M.ys[k](n) for k in S.names}; self.ysr = {k: S.M.ys[k](self.r) for k in S.names}
        Tn = C.t @ n
        U, sv, _ = np.linalg.svd(Tn, full_matrices=True)
        rank = int((sv > 1e-9 * sv.max()).sum())
        Tu = np.einsum('ga,gij->aij', U[:, rank:], C.t)
        ew = np.array([Tu[a] @ self.r for a in range(Tu.shape[0])])
        L = np.concatenate([Tn.T, n[:, None], self.r[:, None], ew.T], axis=1)
        UL, sL, _ = np.linalg.svd(L, full_matrices=False)
        UL = UL[:, sL > 1e-9 * sL.max()]
        w, V = np.linalg.eigh(np.eye(C.n) - UL @ UL.T)
        self.Qs = V[:, w > 0.5]
        self._cache = {}

    def at(self, tau):
        key = round(float(tau), 13)
        if key in self._cache:
            return self._cache[key]
        c, g, fam = couplings(tau)
        snap = dict(tau=tau, c=c, g=g, fam=fam, v4=self.Mpinv @ (self.Bv @ c))
        Hn = np.tensordot(c, self.HD5, axes=1); Hr = np.tensordot(c, self.Bhr, axes=1)
        snap.update(Hn=Hn, Hr=Hr, Hx=0.5 * (np.tensordot(c, self.Bhs, axes=1) - Hn - Hr))
        gg = {0: g['4'], 1: g['L'], 2: g['R']}
        Vn = C.mass2(self.n, gg); Vr = C.mass2(self.r, gg); Vs = C.mass2(self.n + self.r, gg)
        snap.update(Vn=Vn, Vr=Vr, Vx=0.5 * (Vs - Vn - Vr))
        wv, Uv = np.linalg.eigh(Vn); snap['Qv'] = Uv[:, wv > 1e-8 * wv.max()]
        Fn = [sum(cpf[k] * self.ysn[k] for k in S.names) for cpf in fam]
        Fr = [sum(cpf[k] * self.ysr[k] for k in S.names) for cpf in fam]
        Qf = []
        for F in Fn:
            A = F @ F.conj().T; wf, Uf = np.linalg.eigh(A)
            Qf.append(Uf[:, wf > 1e-8 * max(wf.max(), 1e-300)])
        snap.update(Fn=Fn, Fr=Fr, Qf=Qf)
        if len(self._cache) > 4000:
            self._cache.clear()
        self._cache[key] = snap
        return snap

    @staticmethod
    def V0(snap, s, h, mt2):
        a = snap['v4']
        return (a[0] * s ** 4 + a[1] * s ** 3 * h + a[2] * s * s * h * h + a[3] * s * h ** 3 + a[4] * h ** 4
                + 0.5 * mt2 * h * h)

    def V1mu(self, snap, s, h, mt2):
        """the heavy-only V1 in units of mu^4, with s, h, mt2 in units of mu (computation CB's V1)."""
        Ms = s * s * snap['Hn'] + h * h * snap['Hr'] + 2 * s * h * snap['Hx']
        Ms[np.diag_indices_from(Ms)] += mt2 * self.PD
        ms = np.linalg.eigvalsh(self.Qs.T @ Ms @ self.Qs)
        Mv = s * s * snap['Vn'] + h * h * snap['Vr'] + 2 * s * h * snap['Vx']
        mv = np.linalg.eigvalsh(snap['Qv'].T @ Mv @ snap['Qv'])
        mf = []
        for Fn, Fr, Q in zip(snap['Fn'], snap['Fr'], snap['Qf']):
            if Q.shape[1]:
                MF = s * Fn + h * Fr
                mf += list(np.linalg.eigvalsh(Q.conj().T @ (MF @ MF.conj().T) @ Q))
        mf = np.array(mf)

        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-30]
            return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst)) if len(m2) else 0.0
        return (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(mf, 1.5, -2)) / (4 * K16)

    def V1(self, s, h, mt2, tau):
        """V1h at the scale m_R e^tau, in units of m_R^4 (s, h, mt2 in units of m_R)."""
        snap = self.at(tau); e = math.exp(-tau)
        return self.V1mu(snap, s * e, h * e, mt2 * e * e) * math.exp(4 * tau)


class RGIPotential:
    """V_k(s, h) of PROTOCOL_RI s.2.1-2.2 (units of m_R), for bv_lib's functions: attributes mt2, state, v4, eE; methods
    V(s, h, two), set_vacuum(s0). mode='rgi': tau = tau*(phi) + ln k; mode='fixed': tau = tau_fixed everywhere."""

    def __init__(self, fp, k=1.0, mode='rgi', tau_fixed=0.0):
        self.fp = fp; self.lnk = math.log(k); self.mode = mode; self.tau_fixed = tau_fixed
        self.mt2 = 0.0; self.state = 0; self.eE = 0.0; self.v4 = fp.at(0.0)['v4']; self.P2 = None; self.tau2 = None
        self._last = 0.0
        self.n_clamped = 0; self.clamped_at = []

    def _clamp(self, t, s, h):
        self.n_clamped += 1
        if len(self.clamped_at) < 50:
            self.clamped_at.append((float(s), float(h), float(t)))
        return min(max(t, TAU_MIN), TAU_MAX)

    def tau_star(self, s, h):
        """the root of V1h(phi; tau) = 0 in [TAU_MIN, TAU_MAX] (a bracket around the last root, then brentq). If the root
        lies outside the couplings' range, the end of the range is returned and the evaluation is counted as clamped."""
        f = lambda t: self.fp.V1mu(self.fp.at(t), s * math.exp(-t), h * math.exp(-t), self.mt2 * math.exp(-2 * t))
        t0 = min(max(self._last, TAU_MIN + 0.01), TAU_MAX - 0.01)
        lo, hi = max(TAU_MIN, t0 - 0.5), min(TAU_MAX, t0 + 0.5)
        flo, fhi = f(lo), f(hi)
        while flo * fhi > 0:
            if lo <= TAU_MIN + 1e-9 and hi >= TAU_MAX - 1e-9:
                return self._clamp(TAU_MIN if flo < 0 else TAU_MAX, s, h)
            lo, hi = max(TAU_MIN, lo - 0.5), min(TAU_MAX, hi + 0.5)
            flo, fhi = f(lo), f(hi)
        t = brentq(f, lo, hi, xtol=1e-13)
        self._last = t
        return t

    def tau_of(self, s, h):
        if self.mode == 'fixed':
            return self.tau_fixed
        t = self.tau_star(s, h) + self.lnk
        if t < TAU_MIN or t > TAU_MAX:
            t = self._clamp(t, s, h)
        return t

    def V(self, s, h, two=True):
        tau = self.tau_of(s, h)
        snap = self.fp.at(tau)
        self.v4 = snap['v4']
        v = self.fp.V0(snap, s, h, self.mt2) + self.fp.V1(s, h, self.mt2, tau)
        if two and self.P2 is not None:
            e = math.exp(-tau)
            self.P2.mt2 = self.mt2 * e * e
            v += self.P2.V2g(s * e, h * e) * math.exp(4 * tau)
        return v

    def set_vacuum(self, s0):
        if self.P2 is not None:
            self.P2.set_vacuum(s0 * math.exp(-self.tau2))

    def attach_two_loop(self, tau2, s_vac):
        """V2 with its couplings frozen at tau2 (computation CB's PlanePotential, matching mode)."""
        c, g, fam = couplings(tau2)
        P2 = CBL.PlanePotential(cp, c, g, fam, self.fp.r, np.zeros((2, 2), complex), 0.0, two_loop=True)
        P2.state = 0
        self.P2 = P2; self.tau2 = tau2
        P2.set_vacuum(s_vac * math.exp(-tau2))
        self.state += 1


def higgs_at(lam_formula_b, tau_vac):
    """lambda (formula (b) plus the engine's tree exchange at tau_vac) and M_h = mh_of(lambda, m_R e^tau_vac)."""
    t = math.log(MR) + tau_vac
    om = RF.own_matching(R, RUN, t=t, below=BELOW if tau_vac < 0 else None, modes=('proj',))
    Z = np.zeros((C.n, C.n))
    dl_mf, _, _ = G.tree_multifield_E(hs, om['_c'], om['_rdir'], om['lam_h'], Z)
    lam = lam_formula_b + float(dl_mf)
    return lam, RF.mh_of(lam, math.exp(t))[0], float(dl_mf)


def clean(x):
    return RF.clean(x)
