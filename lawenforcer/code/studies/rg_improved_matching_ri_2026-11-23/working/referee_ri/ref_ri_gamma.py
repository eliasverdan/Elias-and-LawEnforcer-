"""Referee test for Check RI: the field anomalous dimension (read-only; writes only into working/referee_ri/).

Check RI's potential W(s, h) = V0(phi; c(tau)) + V1h(phi; tau) [+ V2] runs the couplings with the engine's full one-loop
beta functions, which contain the Landau-gauge anomalous-dimension terms (deg . gamma) c, but leaves the fields unscaled.
The RG-consistent single-scale improvement evaluates the potential at xi(tau) phi, xi_a = exp(-int_{tau_ref}^{tau} gamma_a):
   U(s, h) = [V0 + V1h (+ V2)](xi_n s, xi_r h; couplings and scale at tau(s, h)),   tau(s, h) as in Check RI,
with gamma_n = sum_a gamma_a n_a^2 (n lies in one field group) and gamma_r = sum_a gamma_a r_a^2 (r mixes Phi and Sigma:
the plane approximation, checked against the exact component-wise first-order term for V0), gamma_a from Check BV's
bv_flow.gamma_vector (the gamma inside the engine's beta), int gamma by the trapezoid rule; tau_ref = Check RI's tau at its
one-loop vacuum for this k (a constant: it only fixes the scale at which the fields are normalised; U = W there).
Everything else exactly as ri_run: computation CB's vacuum, tuning and formula (b) (Check BV's bv_lib), M_h =
mh_of(lambda, mu_vac) with the engine's tree exchange at tau_vac; two loops with V2 frozen at tau_k of the corrected
one-loop vacuum.

Usage: py -3.11 ref_ri_gamma.py <k> [two]   Output: stdout; out/ref_ri_gamma_k<k>.json.
"""
import os
for _k in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[_k] = '4'
import sys
sys.dont_write_bytecode = True
import json
import math
import pathlib
import time

HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE.parent
sys.path.insert(0, str(WORK))
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np   # noqa: E402

t0 = time.time()
import ri_common as RC   # noqa: E402
import bv_flow as BF   # noqa: E402  (Check BV, read-only)

BL = RC.BL; RF = RC.RF; hs = RC.hs
OUTD = HERE / 'out'; OUTD.mkdir(exist_ok=True)
k = float(sys.argv[1]); do_two = len(sys.argv) > 2 and sys.argv[2] == 'two'
fn = OUTD / f'ref_ri_gamma_k{k:g}.json'
stored = json.loads((WORK / 'out' / f'ri_run_k{k:g}.json').read_text(encoding='utf-8'))
res = dict(k=k, setup_sec=RC.SETUP_SEC)


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def save():
    fn.write_text(json.dumps(RC.clean(res), indent=1), encoding='utf-8')


def vraw(tau):
    t = math.log(RC.MR) + tau
    return np.asarray(RC.BELOW[0].sol(t) if tau < 0 else RC.RUN['su'].sol(t), float)


fp = RC.FastPlane()
_gcache = {}


def gam_at(tau):
    """(Gam per real component, gamma_n, gamma_r) at tau."""
    key = round(float(tau), 13)
    if key not in _gcache:
        if len(_gcache) > 4000:
            _gcache.clear()
        Gam = BF.gamma_vector(hs, vraw(tau))[0]
        _gcache[key] = (Gam, float(np.sum(Gam * fp.n ** 2)), float(np.sum(Gam * fp.r ** 2)))
    return _gcache[key]


class Uxi:
    """U(s, h) = W(xi_n s, xi_r h; tau(s, h)); attributes and methods as RGIPotential (for bv_lib)."""

    def __init__(self, base, tau_ref):
        self.b = base; self.tau_ref = tau_ref; self.state = 0; self.eE = 0.0
        _, self.gn0, self.gr0 = gam_at(tau_ref)

    @property
    def mt2(self):
        return self.b.mt2

    @mt2.setter
    def mt2(self, v):
        self.b.mt2 = v

    @property
    def v4(self):
        return self.b.v4

    def set_vacuum(self, s0):
        self.b.set_vacuum(s0)

    def xis(self, tau):
        _, gn, gr = gam_at(tau)
        d = tau - self.tau_ref
        return math.exp(-0.5 * (gn + self.gn0) * d), math.exp(-0.5 * (gr + self.gr0) * d)

    def V(self, s, h, two=True):
        b = self.b
        tau = b.tau_of(s, h)
        xn, xr = self.xis(tau)
        s2, h2 = s * xn, h * xr
        snap = fp.at(tau); b.v4 = snap['v4']
        v = fp.V0(snap, s2, h2, b.mt2) + fp.V1(s2, h2, b.mt2, tau)
        if two and b.P2 is not None:
            e = math.exp(-tau)
            b.P2.mt2 = b.mt2 * e * e
            v += b.P2.V2g(s2 * e, h2 * e) * math.exp(4 * tau)
        return v


base = RC.RGIPotential(fp, k=k, mode='rgi')
tau_ref = stored['one']['tau_vac']
U = Uxi(base, tau_ref)
Gam0, gn0, gr0 = gam_at(tau_ref)
groups = BF.gamma_vector(hs, vraw(tau_ref))[1]
# plane approximation for r: exact first-order sum_a gamma_a phi_a d_a V0 against (gamma_n s d_s + gamma_r h d_h) V0
snap = fp.at(tau_ref); s0 = stored['one']['s0']
chk = []
for h in (0.035 * s0, 0.1 * s0):
    phi = s0 * fp.n + h * fp.r
    H = s0 * s0 * snap['Hn'] + h * h * snap['Hr'] + 2 * s0 * h * snap['Hx']
    ex = float(np.sum(Gam0 * phi * (H @ phi))) / 3.0
    eps = 1e-5
    dVs = (fp.V0(snap, s0 * (1 + eps), h, 0.0) - fp.V0(snap, s0 * (1 - eps), h, 0.0)) / (2 * eps)
    dVh = (fp.V0(snap, s0, h * (1 + eps), 0.0) - fp.V0(snap, s0, h * (1 - eps), 0.0)) / (2 * eps)
    ex0 = gn0 * fp.V0(snap, s0, 0.0, 0.0) * 4
    ap = gn0 * dVs + gr0 * dVh
    chk.append(dict(h=h, exact=ex, plane=ap, exact_h_part=ex - ex0, plane_h_part=ap - ex0))
res['gamma'] = dict(tau_ref=tau_ref, gamma_n=gn0, gamma_r=gr0, groups=groups, plane_check=chk)
log(f'k = {k:g}: tau_ref {tau_ref:+.6f}; gamma_n {gn0:+.6f}, gamma_r {gr0:+.6f} (groups {groups}); first-order V0 term, '
    f'h-dependent part, exact vs plane: ' + '; '.join(f'h/s0 {c["h"] / s0:.3f}: {c["exact_h_part"]:+.4e} vs '
                                                     f'{c["plane_h_part"]:+.4e}' for c in chk))
log(f'stored one loop: s0 {s0:.6f}, M_h {stored["one"]["Mh"]:.4f}')
save()
BL.set_vacuum(U, s0)
s1, d2, nit = BL.vacuum_and_tuning_1(U, s0)
BL.set_vacuum(U, s1)
s1, d2, nit2 = BL.vacuum_and_tuning_1(U, s1)
fb1 = BL.formula_b(U, s1, False)
tv1 = base.tau_of(s1, 0.0)
lam1, Mh1, dl1 = RC.higgs_at(fb1['two_field_b'], tv1)
res['one'] = dict(s0=s1, tau_vac=tv1, xi=U.xis(tv1), mt2=base.mt2, d2=d2, iterations=[nit, nit2], lam=lam1, Mh=Mh1,
                  dl_mf=dl1, clamped=base.n_clamped, Mh_stored=stored['one']['Mh'], lam_stored=stored['one']['lam'], **fb1)
log(f'one loop (xi-rescaled): s0 {s1:.6f} (stored {s0:.6f}); tau {tv1:+.6f}; B {fb1["B_eff"]:.6f} '
    f'(stored {stored["one"]["B_eff"]:.6f}) K {fb1["K_eff"]:.6f} ({stored["one"]["K_eff"]:.6f}) Lam {fb1["Lam_eff"]:.6f} '
    f'({stored["one"]["Lam_eff"]:.6f}) -> lambda {lam1:+.6f} ({stored["one"]["lam"]:+.6f}); M_h {Mh1:.4f} '
    f'({stored["one"]["Mh"]:.4f}); d2 {d2:+.1e}; clamped {base.n_clamped}')
save()
if do_two:
    n0 = base.n_clamped
    base.attach_two_loop(tv1, s1)
    U.state += 1
    try:
        s2, d2b, hist = BL.vacuum_and_tuning_2(U, s1)
        fb2 = BL.formula_b(U, s2, True)
        tv2 = base.tau_of(s2, 0.0)
        lam2, Mh2, dl2 = RC.higgs_at(fb2['two_field_b'], tv2)
        res['two'] = dict(vacuum=True, s0=s2, tau_vac=tv2, xi=U.xis(tv2), mt2=base.mt2, d2=d2b, tuning=hist, lam=lam2,
                          Mh=Mh2, dl_mf=dl2, clamped=base.n_clamped - n0, Mh_stored=stored['two']['Mh'],
                          lam_stored=stored['two']['lam'], **fb2)
        log(f'two loops (xi-rescaled): s0 {s2:.6f} (stored {stored["two"]["s0"]:.6f}); tau {tv2:+.6f}; B '
            f'{fb2["B_eff"]:.6f} ({stored["two"]["B_eff"]:.6f}) K {fb2["K_eff"]:.6f} ({stored["two"]["K_eff"]:.6f}) Lam '
            f'{fb2["Lam_eff"]:.6f} ({stored["two"]["Lam_eff"]:.6f}) -> lambda {lam2:+.6f} ({stored["two"]["lam"]:+.6f}); '
            f'M_h {Mh2:.4f} ({stored["two"]["Mh"]:.4f}); clamped {base.n_clamped - n0}')
    except BL.NoVacuum as exc:
        res['two'] = dict(vacuum=False, reason=str(exc)[:2000])
        log(f'two loops (xi-rescaled): NO VACUUM ({str(exc)[:200]})')
    save()
res['sec'] = round(time.time() - t0, 1)
save()
RC.EN.restore_setting()
log('done')
