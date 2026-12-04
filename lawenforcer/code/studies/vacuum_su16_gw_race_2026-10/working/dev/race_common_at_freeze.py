"""The su(16) Gildener-Weinberg race on the 80 fields (RACE_FROZEN.txt): common module.

Import-safe apart from one check: once PREFIX_SHA is pinned, importing verifies the frozen prefix's sha256 and refuses
to continue on a mismatch. Nothing heavy is built on import.

The flow, the crossings and the case-(a) analysis are the bidoublet test's (bd_common, unchanged); the tree tensor at
mu0 is lam_spec + kappa lam_X16, with lam_X16 from the su(16) check (su16_check.su16_exchange, unchanged); no tree masses
(RACE_FROZEN R1-R2).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import time
import pathlib
import hashlib
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
for _p in (NOTES / 'vacuum_su16_exchange_2026-10' / 'working', NOTES / 'vacuum_gw_bidoublet_2026-10' / 'working'):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))
os.environ.setdefault('GW_SCRATCH', str(_REPO / "scratch/race_tensors"))
import su16_check as S16  # noqa: E402  (unchanged; verifies SU16_FROZEN and, through its imports, the other prefixes)
import numpy as np  # noqa: E402
BC, GC, EC, FD = S16.BC, S16.GC, S16.EC, S16.FD
BC.SCR.mkdir(parents=True, exist_ok=True)

PROTOCOL = HERE / 'RACE_FROZEN.txt'
PREFIX_SHA = 'ecc337e5df61ce36b9561816bb3a8a9fb897cae1ea4ce1b34d8a74be0941c355'
MARKER = b'\n=== END OF FROZEN PREFIX ===\n'


def protocol_sha():
    b = PROTOCOL.read_bytes()
    j = b.index(MARKER) + len(MARKER)
    return hashlib.sha256(b[:j]).hexdigest()


FROZEN = PREFIX_SHA != 'PLACEHOLDER'
SHA = protocol_sha() if PROTOCOL.exists() else None
if FROZEN and SHA != PREFIX_SHA:
    raise RuntimeError(f'RACE_FROZEN.txt frozen prefix sha256 {SHA} != pinned {PREFIX_SHA}')

GRID = [1.000, 1.002, 1.005, 1.010, 1.015, 1.020, 1.025, 1.030, 1.040, 1.050, 1.060]      # R4
K_TOL = 1e-3
MAX_ROUNDS = 4
KAP_TOP = 16/15
BAND_MIN = 0.002                                                                       # R5
RG_DT = 1e-3                                                                           # R6
XD5, ND5 = BC.XD5, BC.ND5
XE, XSP = S16.XE, S16.XSP
XC4 = np.concatenate([EC.q_of_H(EC.named_points()['C4_decuplet']), np.zeros(8)])
IU = [i - 72 for i in FD.PHI_U]
ID = [i - 72 for i in FD.PHI_D]


def key(k):
    return f'{k:.6f}'


# ---------------------------------------------------------------- the flow (R1)
class Flow16(BC.Flow80):
    """bd_common.Flow80 with the tree tensor lam_spec + kappa lam_X16 and the block masses identically zero."""

    def __init__(self, E, lX16, kap):
        self.eng = E['eng']
        self.lam = E['lam_spec'] + kap*lX16
        self.Y = E['Y0'].copy()
        self.g = E['g0'].copy()
        self.m = np.zeros(3)
        self.t = 0.0
        self.offd = 0.0


# ---------------------------------------------------------------- reported quantities (R6)
def plane_ext(lam):
    p = BC.plane80(lam)
    p['margin'] = p['k']/4 - p['Q']/4 - p['d']
    return p


def portals(lam):
    s = FD.portal_summary(FD.K_phi(lam))
    s['light'] = 'up' if s['k_u'] < s['k_d'] else ('down' if s['k_d'] < s['k_u'] else 'equal')
    return s


def slice_values(lam):
    L = BC.Lmat(lam)
    return dict(R_D5=BC.R80(XD5, L), R_E=BC.R80(XE, L), R_C4=BC.R80(XC4, L), R_spread=BC.R80(XSP, L))


def rg_identity(eng, state, xhat, Y0):
    """dR/dt along the fixed unit direction xhat, by central differences of partial RK4 steps of +-RG_DT from the state
    (lam, Y, g, m, t, ...), against 2B from bd_common.gw_analytic80 (R6)."""
    lam, Y, g, m, t = state[0], state[1], state[2], state[3], state[4]
    xh = np.asarray(xhat, float)
    xh = xh/np.linalg.norm(xh)
    lp = BC.rk4m_step(eng, lam, Y, g, m, +RG_DT)[0]
    Rp = BC.R80(xh, BC.Lmat(lp))
    del lp
    lm = BC.rk4m_step(eng, lam, Y, g, m, -RG_DT)[0]
    Rm = BC.R80(xh, BC.Lmat(lm))
    del lm
    dRdt = (Rp - Rm)/(2*RG_DT)
    pot = BC.Pot80(BC.Lsparse(lam), Y, g, t, Y0)
    an = BC.gw_analytic80(pot, xh, float(np.exp(t)))
    return dict(R=BC.R80(xh, BC.Lmat(lam)), dRdt=dRdt, two_B=2*an['B'],
                rel=abs(dRdt - 2*an['B'])/max(abs(2*an['B']), 1e-300))


def vacuum_extras(cur, x_vac, Y0):
    """At the vacuum of the first flat direction (R6): the phi Hessian of V_eff and its up/down composition (the scales
    are analyse_a's vacuum['scales'])."""
    lam, Y, g, t = cur[0], cur[1], cur[2], cur[4]
    pot = BC.Pot80(BC.Lsparse(lam), Y, g, t, Y0)
    Hp = BC.hess80(pot, x_vac, BC.PHI_IDX)
    w, U = np.linalg.eigh(Hp)
    s2 = float(x_vac @ x_vac)
    return dict(phi_hess_eig=w.tolist(), phi_hess_eig_over_s2=(w/s2).tolist(),
                up_share=[float(np.sum(U[IU, j]**2)) for j in range(8)], mu1=float(np.exp(t)), s=float(np.sqrt(s2)))


# ---------------------------------------------------------------- the label (R3)
def label_of(a):
    r = a.get('reason')
    vac = (a.get('vacuum') or {}).get('label')
    if r == 'VACUUM' and vac == 'PHI0':
        return 'D5-GW'
    if r in ('VACUUM', 'NOT-GLOBAL'):
        if vac == 'PHI0':
            return 'NOT-GLOBAL'
        return {'OTHER': 'OTHER-FIRST', 'MIXED': 'MIXED-FIRST', 'PURE-PHI': 'PHI-FIRST'}.get(vac, str(vac))
    return r


# ---------------------------------------------------------------- the per-kappa task (R2)
def task_race(kap, save=False, log=BC.plog):
    """One T2 flow per kappa: nodes every H_STEP with the light 80-sphere check, the full-space crossing and case (a)
    there, then D5's crossing (reported). bd_common.task_bd's case-(a) logic, with the su(16) tree and no masses.
    save: the states at t1 and t_D5 go to the scratch directory (for the referee)."""
    t0 = time.time()
    E = BC.setup()
    eng, Y0, ker = E['eng'], E['Y0'], E['ker']
    lX = S16.su16_exchange(Y0)
    fl = Flow16(E, lX, kap)
    del E, lX
    ss = BC.sphere_starts(ker)
    ls = BC.light_starts(ss)
    out = dict(kappa=kap, nodes=[], protocol_sha256=SHA)

    def note(s):
        if log is not None:
            log(f'  k={kap}: {s} [{round(time.time() - t0)} s]')
    L = BC.Lsparse(fl.lam)
    R0 = BC.R80(XD5, L)
    scale = abs(R0) if R0 != 0 else 1.0
    first0 = BC.sphere_min80(L, ss, scale, Y0)
    out['R0_D5'] = R0
    out['first_t0'] = BC.strip({k: v for k, v in first0.items() if k != 'x'})
    a = d5 = None
    if first0['Rmin'] <= 0:
        a = dict(reason='UV')
    if R0 <= 0:
        d5 = dict(reason='UV')
    prev = None
    xprev = first0['x']
    retry = False
    while a is None or d5 is None:
        Rd = BC.R80(XD5, L)
        lt = BC.sphere_light(L, ls + [('prev', xprev)], scale)
        node = dict(t=fl.t, F=lt[0], F_start=lt[2], F_cls=BC.classify80(lt[1], Y0), plane=plane_ext(fl.lam),
                    portals=portals(fl.lam), g=fl.g.tolist(), offd=fl.offd, **slice_values(fl.lam))
        out['nodes'].append(node)
        note(f"node t={fl.t:+.2f} R_D5={Rd:+.6e} R_C4={node['R_C4']:+.4e} F={lt[0]:+.4e} (phi share "
             f"{node['F_cls']['phi_share']:.3f}) margin={node['plane']['margin']:+.5f} k_u={node['portals']['k_u']:+.5f} "
             f"k_d={node['portals']['k_d']:+.5f}")
        if prev is not None:
            if a is None and lt[0] < -BC.FLAT_TOL:
                h = fl.t - prev[4]
                cur = BC.crossing_full(eng, prev, h, (lt[0], lt[1]), scale)
                note(f"full-space crossing t1 = {cur[4]:+.7f} ({cur[7]} secant steps), F = {cur[5]:+.2e}")
                sv = (BC.SCR/f'race_lam_t1_{kap:.6f}.npz') if save else None
                a = BC.analyse_a(cur, Y0, ker, ss, scale, log=note, save=sv)
                if a['reason'] == 'CROSSING-MISSED' and not retry:
                    retry = True
                    xm = a.pop('_missed_x')
                    Rm, _, _ = BC.polish_sphere(BC.Lsparse(prev[0]), xm, scale)
                    note(f'crossing missed: a direction is below at t1; at the previous node it has R = {Rm:+.3e}')
                    if Rm >= -BC.FLAT_TOL:
                        del cur
                        cur = BC.crossing_full(eng, prev, h, (lt[0], lt[1]), scale, warm=(xm,))
                        a2 = BC.analyse_a(cur, Y0, ker, ss, scale, log=note, save=sv)
                        a2['first_attempt'] = {k: v for k, v in a.items() if not k.startswith('_')}
                        a = a2
                if a['reason'] == 'CROSSING-MISSED':
                    a.pop('_missed_x', None)
                    a['reason'] = 'CROSSING-UNRESOLVED'
                a['slice_t1'] = slice_values(cur[0])
                a['slice_t1']['orientation_E_minus_D5'] = a['slice_t1']['R_E'] - a['slice_t1']['R_D5']
                a['portals_t1'] = portals(cur[0])
                a['plane_t1'] = plane_ext(cur[0])
                a['rg_identity_t1'] = rg_identity(eng, cur, cur[6], Y0)
                if 'x_vac' in a:
                    a['vacuum_extras'] = vacuum_extras(cur, np.asarray(a['x_vac'], float), Y0)
                del cur
                note(f"(a) reason {a['reason']} vacuum {a.get('vacuum', {}).get('label')} -> {label_of(a)}; RG identity "
                     f"rel {a['rg_identity_t1']['rel']:.1e}")
            if d5 is None and Rd <= 0:
                h = fl.t - prev[4]
                st = BC.crossing_D5(eng, prev, h, Rd)
                d5 = dict(reason='CROSSED', t_D5=st[4], R=st[5], secant_iterations=st[6], portals=portals(st[0]),
                          plane=plane_ext(st[0]), slice=slice_values(st[0]), rg_identity=rg_identity(eng, st, ND5, Y0))
                if save:
                    np.savez(BC.SCR/f'race_lam_tD5_{kap:.6f}.npz', lam=st[0], Y=st[1], g=st[2], m=st[3],
                             t=np.array(st[4]))
                del st
                note(f"D5 crossing t_D5 = {d5['t_D5']:+.7f}; RG identity rel {d5['rg_identity']['rel']:.1e}")
        if a is not None and d5 is not None:
            break
        if fl.t < BC.T_FLOOR:
            if a is None:
                a = dict(reason='NOCROSS')
            if d5 is None:
                d5 = dict(reason='NOCROSS')
            break
        prev = (fl.lam, fl.Y, fl.g, fl.m, fl.t, lt[0], lt[1], Rd)
        xprev = lt[1]
        fl.step(BC.H_STEP)
        L = BC.Lsparse(fl.lam)
    out['a'] = {k: v for k, v in a.items() if not k.startswith('_')}
    out['d5'] = d5
    out['label'] = label_of(out['a'])
    out['D5GW'] = bool(out['label'] == 'D5-GW')
    out['closure_residual_max'] = fl.offd
    out['sparse_gap'] = dict(n=len(BC.GAP_LOG), dropped_max_rel=max(i_['dropped_max_rel'] for i_ in BC.GAP_LOG),
                             kept_min_rel=min(i_['kept_min_rel'] for i_ in BC.GAP_LOG),
                             dense_fallbacks=int(sum(i_['dense'] for i_ in BC.GAP_LOG)))
    out['seconds'] = round(time.time() - t0, 1)
    note(f"done: {out['label']}")
    return BC.jsonable(out)


# ---------------------------------------------------------------- the verdict (R5)
def intervals(store):
    ks = sorted(float(k) for k in store)
    out, i = [], 0
    while i < len(ks):
        if store[key(ks[i])]['D5GW']:
            j = i
            while j + 1 < len(ks) and store[key(ks[j + 1])]['D5GW']:
                j += 1
            out.append(dict(low=ks[i], high=ks[j], width=ks[j] - ks[i],
                            below=(None if i == 0 else dict(kappa=ks[i - 1], label=store[key(ks[i - 1])]['label'])),
                            above=(None if j + 1 >= len(ks) else dict(kappa=ks[j + 1],
                                                                      label=store[key(ks[j + 1])]['label']))))
            i = j + 1
        else:
            i += 1
    return out


def verdict(store):
    iv = intervals(store)
    if any(x['width'] >= BAND_MIN - 1e-12 for x in iv):
        return 'BAND', iv
    if iv:
        return 'POINT', iv
    return 'NONE', iv
