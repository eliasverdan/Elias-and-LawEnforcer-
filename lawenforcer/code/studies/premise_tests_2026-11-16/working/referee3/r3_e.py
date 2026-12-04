"""Referee 3: the stage-C end points (pulls, edges), the 7.381 neighbour, d chi2/d(window coordinates)."""
import r3_common as C
import numpy as np, json, math
P, R, A, T = C.P, C.R, C.A, C.T
np.set_printoptions(linewidth=220, precision=4)
data, dch = C.datas()
SB = C.jl('pta3_stageB.jsonl'); SC = C.jl('pta3_stageC.jsonl')
def phys(model, x):
    mm = model.matrices(np.asarray(x)[None])
    return dict(h=np.diag(mm['H'][0]).real, f=np.diag(mm['F'][0]).real, g=np.array([mm['G'][0].imag[i, j] for i, j in C.PAIRS]),
                r=mm['r'][0].real, s=mm['s'][0].real, tu=mm['tu'][0].real, te=mm['te'][0].real, tD=mm['tD'][0].real,
                v126=mm['v126'][0], vt=mm['vt'][0], vmin=mm['vmin'][0], vmax=mm['vmax'][0])
def show(ci, o, x, tag):
    model = R.mk(ci); x = np.asarray(x, float)
    sm = T.summary(model, x, data[o]); ph = phys(model, x)
    pl = sorted(sm['pulls'].items(), key=lambda kv: -abs(kv[1]))
    r = T.residuals_batch(model, x[None], data[o])[0]
    J = T.jacobian(model, x, data[o])
    grad = 2 * J[:18].T @ r[:18]
    zt = x[C.IVT]; zv = x[C.IV]
    sg = lambda z: 0.5 * (1 + math.tanh(0.5 * z))
    print(f'-- {tag} {R.cname(ci)} {o}: chi2 {sm["chi2"]:.3f} (charged {np.sum(r[:13]**2):.2f}, nu {np.sum(r[13:18]**2):.2f}); m_light {sm["m_lightest_low_eV"]:.3e}; delta {sm["delta_pmns_deg"]:.1f}; typeII share {sm["typeII_share"]:.3f}')
    print('   pulls:', ', '.join(f'{k} {v:+.2f}' for k, v in pl[:9]))
    print(f'   h {ph["h"]}, f {ph["f"]}, g {ph["g"]}, r {ph["r"]:.4g}, s {ph["s"]:.4g}, tu {ph["tu"]:.4g}, te {ph["te"]:.4g}, tD {ph["tD"]:.4g}')
    print(f'   v126 {ph["v126"]:.4g} in [{ph["vmin"]:.4g}, {ph["vmax"]:.4g}] (window fraction {sg(zv):.3g}); v_t band fraction {sg(zt):.3g} (z_t {zt:.2f}); dchi2/dz_v {grad[C.IV]:.2e}, dchi2/dz_t {grad[C.IVT]:.2e}')
    # derivative of chi2 wrt ln v_t and ln v126 at fixed other parameters, by rebuilding with a wide band
    wide = A.SignModel(premise='HA', form='V2', signs=R.CLASSES[ci][0], sII=R.CLASSES[ci][1], vt_band=(1e-13, 1e-8))
    lo, hi = math.log(1e-13), math.log(1e-8)
    def chi_vt(lnvt):
        y = x.copy(); u = (lnvt - lo) / (hi - lo); y[C.IVT] = math.log(u / (1 - u))
        rr = T.residuals_batch(wide, y[None], data[o])[0]; return float(np.sum(rr[:18] ** 2))
    l0 = math.log(ph['vt'])
    print(f'   chi2 at v_t x (1/10, 1/3, 1/1.2, 1, 1.2, 3, 10), others fixed: {[round(chi_vt(l0 + math.log(k)), 2) for k in (0.1, 1/3, 1/1.2, 1, 1.2, 3, 10)]}')
    return sm, ph
for q in SC:
    if q['chi2'] is not None:
        show(q['cls'], q['ordering'], q['x'], 'stage C best')
print('\n== (+++) NO: distinct stage-B end points (by m_light 5 %, delta mirror 5 deg) among the stored 400, chi2 <= 60')
mir = lambda d: min(d % 360, (360 - d) % 360)
for ci in (0, 2):
    model = R.mk(ci); seen = []
    for q in [q for q in SB if not q.get('summary') and q['cls'] == ci and q['ordering'] == 'NO' and q['chi2'] <= 60]:
        sm = T.summary(model, np.asarray(q['x']), data['NO'])
        key = (sm['m_lightest_low_eV'], mir(sm['delta_pmns_deg']))
        for s_ in seen:
            if abs(key[0] / s_[0][0] - 1) < 0.05 and abs(key[1] - s_[0][1]) < 5:
                s_[2] += 1; break
        else:
            seen.append([key, sm['chi2'], 1, sm['max_pull']])
    print(f'  {R.cname(ci)}:', [(round(c, 2), f'{k[0]:.2e}', round(k[1], 1), n, round(mp, 2)) for k, c, n, mp in seen])
print('\n== the sII = +1 neighbour 7.381 and the sII = -1 neighbour 6.417, against the best points')
for ci in (1, 3):
    q = [q for q in SC if q['cls'] == ci and q['ordering'] == 'NO'][0]
    best = np.asarray(q['x'])
    for pp in q['polished'][:5]:
        xx = np.asarray(pp['x'])
        d = np.abs(C.canon(xx, 1) - C.canon(best, 1))
        sm = T.summary(R.mk(ci), xx, data['NO'])
        ph = phys(R.mk(ci), xx)
        print(f'  {R.cname(ci)} polished chi2 {pp["chi2"]:.4f}: max canonical charged-coordinate distance to best {d.max():.4f} (coord {int(d.argmax())}); m_light {sm["m_lightest_low_eV"]:.4e}; delta {sm["delta_pmns_deg"]:.1f}; '
              f'label {T.fit_label(sm["chi2"], sm["max_pull"])}; tD {ph["tD"]:.3f}, te {ph["te"]:.2f}, v126 {ph["v126"]:.3f}, vt-fraction z {xx[C.IVT]:.1f}; rel. param diff max {max(np.abs(ph[k]/phys(R.mk(ci),best)[k]-1).max() for k in ("h","f","r","s","tu")):.4f}; g {ph["g"]}')
