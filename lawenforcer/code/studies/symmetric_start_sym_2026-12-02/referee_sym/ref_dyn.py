"""Referee SYM, dynamics: y'' + 3 h y' + grad V_inf = 0 with an own semi-implicit damped Verlet (different dt and
friction scheme from sym.py), own noise seeds, gauge-invariant tracking (Im det Phi, A). Usage: ref_dyn.py RUN [RUN..]"""
from ref_common import *
from scipy.optimize import minimize
MRG = VC.MR
def hH(H): return H / MRG

def start(kind, sig, seed):
    rng = np.random.default_rng(seed)
    noise = rng.normal(size=DIM) * sig
    if kind == 'origin_noise':                       # (a'): isotropic noise, P-even and P-odd alike
        return noise
    if kind == 'line_min_noise':                     # the untested corner: s = s_L at the line minimum, d = 0, + noise
        y = np.zeros(DIM); y[0] = y[1] = 1.17699; return y + noise
    if kind == 'pi_plus_D5_small_d':                 # Pi+ of D5 (triplet-dominated P-even), P-even doublets 1e-2, P-odd noise
        y = np.zeros(DIM); y[0] = y[1] = s0 / 2
        de = Bp @ rng.normal(size=Bp.shape[1]); de[:2] = 0; de = Pip @ de; de *= 1e-2 / norm(de)
        return y + de + Pim @ noise
    raise ValueError(kind)

def run(name, kind, h, sig, seed, n_max, dt):
    v = np.zeros(DIM)
    if kind.endswith('_vel'):                        # EDS S-f: P-odd VELOCITY free; here along (s - s_L)/sqrt2, |v| = 0.8
        kind = kind[:-4]; v[0], v[1] = 0.8 / math.sqrt(2), -0.8 / math.sqrt(2)
    y = start(kind, sig, seed); V, g = VGinf(y, h); t = 0.0; k = 0; track = []
    maxImdet = 0.0; maxA = 0.0; t1 = time.time()
    while h * t < n_max:
        v = v - 0.5 * dt * (g + 3 * h * v)
        y = y + dt * v
        V, g = VGinf(y, h)
        v = (v - 0.5 * dt * g) / (1 + 1.5 * h * dt)
        t += dt; k += 1
        if k % 20 == 0:
            iv = invariants(y); maxImdet = max(maxImdet, abs(iv['detP'].imag)); maxA = max(maxA, abs(iv['A']))
            track.append(dict(t=t, N=h * t, V=V, KE=0.5 * float(v @ v), A=iv['A'], d=iv['d'], podd=iv['podd'],
                              detP=iv['detP'], trPP=iv['trPP'], s=float(y[0]), sL=float(y[1])))
            if k % 200 == 0:
                log(f'{name} t {t:7.1f} N {h*t:.3f} V/Vfv {VF(y)/V_fv:+.4f} KE {0.5*v@v:.2e} A {iv["A"]:+.3e} |d| {iv["d"]:.3f} '
                    f'detP {iv["detP"].real:+.4f}{iv["detP"].imag:+.2e}i |Pi-| {iv["podd"]:.2e}')
    pre = invariants(y)
    yq = minimize(lambda z: VGinf(z, h), y, jac=True, method='BFGS', options=dict(gtol=1e-9, maxiter=600)).x
    end = invariants(yq); gq = float(np.abs(VGinf(yq, h)[1]).max())
    log(f'{name} END (t {t:.1f}, {k} steps, {(time.time()-t1)/k*1e3:.0f} ms/step) pre-quench {fmt_inv(pre)}')
    log(f'{name} QUENCHED (move {norm(yq-y):.2e}, |grad| {gq:.1e}) {fmt_inv(end)}; max|Im detP| {maxImdet:.3e} max|A| {maxA:.3e}')
    return dict(name=name, kind=kind, h=h, sigma=sig, seed=seed, t=t, steps=k, pre=pre, end=end, quench_move=float(norm(yq - y)),
                grad_end=gq, maxImdet=maxImdet, maxA=maxA, track=track)

RUNS = {
    'ap_h0221_s3e9': ('origin_noise', hH(1e12), hH(3e9) / (2 * math.pi), 777, 2.0, 0.05),
    'line_h0221_s1e12': ('line_min_noise', hH(1e12), hH(1e12) / (2 * math.pi), 778, 2.0, 0.05),
    'line_h0221_s1e10': ('line_min_noise', hH(1e12), hH(1e10) / (2 * math.pi), 779, 2.0, 0.05),
    'line_h0221_s1e10b': ('line_min_noise', hH(1e12), hH(1e10) / (2 * math.pi), 781, 2.0, 0.05),
    'ap_h005_s3e9': ('origin_noise', 0.005, hH(3e9) / (2 * math.pi), 777, 1.5, 0.1),
    'ap_vel_h0221_s1e10': ('origin_noise_vel', hH(1e12), hH(1e10) / (2 * math.pi), 782, 2.0, 0.05),
    'D5plus_vel_h0221_s1e10': ('pi_plus_D5_small_d_vel', hH(1e12), hH(1e10) / (2 * math.pi), 783, 2.0, 0.05),
    'D5plus_h0221_s1e10':('pi_plus_D5_small_d', hH(1e12), hH(1e10) / (2 * math.pi), 780, 2.0, 0.05),
}
res = {}
for nm in sys.argv[1:]:
    res[nm] = run(nm, *RUNS[nm])
    jdump(f'ref_dyn_{"_".join(sys.argv[1:])[:60]}.json', res)
log('dyn done')
VC.EN.restore_setting()
