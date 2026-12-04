"""Referee: properties of the aligned-form fits found in the (+,+,-) sign class (ref8 cases A, B)."""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_models as R
import numpy as np
T = R.T
LOG = 3.503 / (16 * math.pi ** 2)
data = T.data_at(T.MR, 'NO', 'SK', None, True)
X = lambda Hf, A, B: float(np.imag(np.trace(Hf @ A @ B)))
sv = lambda M: float(np.linalg.svd(M, compute_uv=False)[0])


def coeffs(f, D):
    Hf = f.conj().T @ f
    Y, Yt, S, St = D
    c = {12: -8 * X(Hf, Y, S) - 8 * X(Hf, Yt, St), 10: 8 * X(Hf, Yt, St), 87: 4 * X(Hf, Y, Yt),
         88: 8 * X(Hf, Y, St), 89: 8 * X(Hf, Y, St) + 8 * X(Hf, Yt, S), 92: -8 * X(Hf, S, St)}
    return {k: v * LOG for k, v in c.items()}


def shift(D, f, rng):
    new = []
    for a in range(4):
        d = np.zeros((3, 3), complex)
        for b in range(4):
            w1, w2, w3 = rng.uniform(0.5, 2.0, 3) * np.where(rng.uniform(size=3) < 0.25, -1.0, 1.0)
            Yb, Ya = D[b], D[a]
            d += w1 * 0.5 * (Yb @ Yb @ Ya + Ya @ Yb @ Yb) + w2 * 2 * (Yb @ Ya @ Yb) + w3 * Yb * np.real(np.trace(Yb @ Ya))
        ff = f.conj().T @ f
        d += rng.uniform(0.5, 2.0) * 0.5 * (ff @ D[a] + D[a] @ ff)
        new.append(D[a] + LOG * d)
    df = np.zeros((3, 3), complex)
    for b in range(4):
        Mb = D[b] @ D[b]
        df += rng.uniform(0.5, 2.0) * (Mb.T @ f + f @ Mb)
    return new, f + LOG * df


for l in open(HERE / 'ref8_polish_jobs.jsonl'):
    q = json.loads(l)
    if q['premise'] != 'HA':
        continue
    model = R.SignModel(premise='HA', form='V2', signs=q['signs'], scales=q['scales'])
    x = np.asarray(q['x'])
    obs, ext = model.observables(x[None, :], 'NO')
    pull = (obs[0] - data['vals']) / data['sig']
    k = T.K_CKM_DELTA
    pull[k] = ((obs[0, k] - data['vals'][k] + math.pi) % (2 * math.pi) - math.pi) / data['sig'][k]
    mm = ext['mm']
    g = {a: mm[a][0] for a in ('Mu', 'Md', 'Me', 'MD', 'H', 'F', 'G')}
    RK = data['run']['R_kappa']
    herm = max(np.abs(g[a] - g[a].conj().T).max() / np.abs(g[a]).max() for a in ('Mu', 'Md', 'Me', 'MD'))
    Hm, Fm, Gp = g['H'].real, g['F'].real, g['G'].imag
    print(f"case {q['case']}")
    print(f"   chi2 stored {q['chi2']:.5f}, own driver {np.sum(pull ** 2):.5f}; label {T.fit_label(float(np.sum(pull ** 2)), float(np.abs(pull).max()))}; "
          f"pulls > 0.3: {[(n, round(float(p), 2)) for n, p in zip(T.OBS_NAMES, pull) if abs(p) > 0.3]}")
    print(f"   non-Hermiticity {herm:.1e}; max |Im H|, |Im F|, |Re G| {np.abs(g['H'].imag).max():.1e} {np.abs(g['F'].imag).max():.1e} "
          f"{np.abs(g['G'].real).max():.1e}; |[H,F]| {np.abs(Hm @ Fm - Fm @ Hm).max():.1e}; theta_tree "
          f"{float(np.angle(np.linalg.det(g['Mu']) * np.linalg.det(g['Md']))):.3f}; viol {float(ext['viol'][0]):.1e}")
    print(f"   diag H {np.diag(Hm).tolist()}\n   diag F {np.diag(Fm).tolist()}\n   G' (01, 02, 12) {[Gp[0, 1], Gp[0, 2], Gp[1, 2]]}")
    rr, ss, v126 = float(mm['r'][0].real), float(mm['s'][0].real), float(mm['v126'][0])
    print(f"   r {rr:.2f}, s {ss:.4g}, t_u {mm['tu'][0].real:.4g}, t_e {mm['te'][0].real:.4g}, t_D {mm['tD'][0].real:.4g}, v126 {v126:.4g} "
          f"(window {float(mm['vmin'][0]):.3g}-{float(mm['vmax'][0]):.3g}), v_t {float(mm['vt'][0]):.4g} (band {T.VT_BAND[0]:.3g}-{T.VT_BAND[1]:.3g}), "
          f"cI {float(mm['cI'][0]):.3g}, cII {float(mm['cII'][0]):.3g}")
    sm = T.summary(model, x, data)
    dl = math.degrees(ext['dpmns'][0]) % 360
    ml = float(np.min(ext['mnu'][0]) / RK * 1e9)
    print(f"   delta_PMNS {dl:.1f} deg (NuFIT 6.0 3 sigma 124-364: {'in' if 124 <= dl <= 364 or dl + 360 <= 364 else 'OUT'}); "
          f"m_lightest {ml:.3e} eV (bound 0.023); m_bb {ext['mbb'][0] / RK * 1e9:.2e} eV; heavy {['%.2e' % m for m in sm['heavy_masses_GeV']]}; "
          f"type-II share {sm['typeII_share']:.2f}; basis stability {sm['basis_stability']:.1e}")
    Ad, Bd = (3 * g['Md'] + g['Me']) / 4, (g['Md'] - g['Me']) / 4
    Au, Bu = (3 * g['Mu'] + g['MD']) / 4, (g['Mu'] - g['MD']) / 4
    room = T.VH ** 2 - v126 ** 2 * (1 + (rr * ss) ** 2)
    kd = math.sqrt(room / (1 + rr ** 2)); ku = rr * kd; sd = v126; su = rr * ss * v126
    f = g['F'] / v126
    Dn = [Ad / kd, Au / abs(ku), Bd / sd, Bu / abs(su)]
    Db = [(ku * Au - kd * Ad) / (ku ** 2 - kd ** 2), (ku * Ad - kd * Au) / (ku ** 2 - kd ** 2),
          (su * Bu - sd * Bd) / (su ** 2 - sd ** 2), (su * Bd - sd * Bu) / (su ** 2 - sd ** 2)]
    for nm, D in (("note's mapping", Dn), ('one-bidoublet mapping', Db)):
        c0 = coeffs(f, D)
        rng = np.random.default_rng(5)
        th, c12, c87 = [], [], []
        for _ in range(3000):
            D2, f2 = shift(D, f, rng)
            c = coeffs(f2, D2)
            th.append(32 * abs(c[12]) + 3.4e3 * abs(c[87])); c12.append(abs(c[12])); c87.append(abs(c[87]))
        print(f"   [{nm}] largest Yukawas {[round(sv(M), 3) for M in D]}, f {sv(f):.3f} (sqrt(4 pi) = 3.54, f_max = 1.588); leading-log |c| max "
              f"{max(abs(v) for v in c0.values()):.1e}; after the cubic shift: |c12| med {np.median(c12):.1e}, |c87| med {np.median(c87):.1e}, "
              f"theta 10/50/90 % {np.percentile(th, 10):.1e} / {np.median(th):.1e} / {np.percentile(th, 90):.1e}")
    # local rank and the lepton mirror
    free = [0, 1, 2, 3, 9, 13, 15, 17, 19, 20, 22, 24, 26, 27, 29, 31]
    pl = lambda xx: T.residuals_batch(model, xx[None, :], data)[0][:T.NOBS]
    J = []
    for i in free:
        h = 1e-6 * max(1.0, abs(x[i])); e = np.zeros_like(x); e[i] = h
        J.append((pl(x + e) - pl(x - e)) / (2 * h))
    s = np.linalg.svd(np.array(J).T, compute_uv=False)
    xm = x.copy(); xm[29] = -xm[29]; xm[31] = -xm[31]
    om, em = model.observables(xm[None, :], 'NO')
    pm = (om[0] - data['vals']) / data['sig']; pm[k] = ((om[0, k] - data['vals'][k] + math.pi) % (2 * math.pi) - math.pi) / data['sig'][k]
    print(f"   Jacobian (16 free coordinates): singular values {s[0]:.2e} ... {s[-3]:.2e} {s[-2]:.2e} {s[-1]:.2e}; "
          f"lepton mirror: chi2 {np.sum(pm ** 2):.4f}, delta {math.degrees(em['dpmns'][0]) % 360:.1f}")
