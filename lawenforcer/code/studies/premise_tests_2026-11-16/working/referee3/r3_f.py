"""Referee 3, POST HOC experiments (not in the frozen protocol):
 F1  (+++) classes, normal ordering: release the v_t band (wide band 1e-13..1e-8) and, separately, free scales;
     reduced basin hopping (3 rounds, k 6, p 12) from each distinct stage-B basin with chi2 <= 60.
 F2  inverted ordering: continue the hops from the stage-C best in two classes (4 rounds, k 8, p 15)."""
import r3_common as C
import numpy as np, json, math, time
P, R, A, T = C.P, C.R, C.A, C.T
mir = lambda d: min(d % 360, (360 - d) % 360)
def to_wide(model, x):
    mm = model.matrices(np.asarray(x)[None]); vt = float(mm['vt'][0])
    lo, hi = math.log(T.VT_WIDE[0]), math.log(T.VT_WIDE[1])
    y = np.array(x, float); y[C.IVT] = R.logit((math.log(vt) - lo) / (hi - lo)); return y
def main():
    data, dch = C.datas()
    pool = T.make_pool(11)
    SB = C.jl('pta3_stageB.jsonl'); SC = C.jl('pta3_stageC.jsonl')
    for ci in (0, 2):
        model = R.mk(ci); seen = []
        for q in [q for q in SB if not q.get('summary') and q['cls'] == ci and q['ordering'] == 'NO' and q['chi2'] <= 60]:
            sm = T.summary(model, np.asarray(q['x']), data['NO'])
            key = (sm['m_lightest_low_eV'], mir(sm['delta_pmns_deg']))
            if not any(abs(key[0] / k[0] - 1) < 0.05 and abs(key[1] - k[1]) < 5 for k, _ in seen):
                seen.append((key, q))
        for key, q in seen[:3]:
            for tag in ('wide v_t band', 'free scales'):
                t0 = time.time()
                if tag == 'wide v_t band':
                    m2 = A.SignModel(premise='HA', form='V2', signs=R.CLASSES[ci][0], sII=R.CLASSES[ci][1], vt_band=T.VT_WIDE)
                    x0 = to_wide(model, q['x'])
                else:
                    m2 = R.mk(ci, 'free'); x0 = R.to_free(model, q['x'])
                keep, hist = R.hop(pool, m2, data['NO'], x0, rounds=3, k=6, p=12)
                sm = T.summary(m2, keep[0]['x'], data['NO'])
                pl = sorted(sm['pulls'].items(), key=lambda kv: -abs(kv[1]))[:5]
                print(f'F1 {R.cname(ci)} NO from stage-B basin chi2 {q["chi2"]:.2f}, {tag}: history {[round(h, 2) for h in hist]}; best {sm["chi2"]:.3f} max pull {sm["max_pull"]:.2f} '
                      f'label {T.fit_label(sm["chi2"], sm["max_pull"])}; v_t {sm["vt"]:.3e} (record band {T.VT_BAND[0]:.3e}..{T.VT_BAND[1]:.3e}); v126 {sm["v126"]:.4g}; m_light {sm["m_lightest_low_eV"]:.3e}; '
                      f'pulls {[(k, round(v, 2)) for k, v in pl]} ({time.time() - t0:.0f} s)', flush=True)
    for ci in (1, 0):
        q = [q for q in SC if q['cls'] == ci and q['ordering'] == 'IO'][0]
        t0 = time.time()
        keep, hist = R.hop(pool, R.mk(ci), data['IO'], np.asarray(q['x']), rounds=4, k=8, p=15)
        print(f'F2 {R.cname(ci)} IO continued hop from {q["chi2"]:.2f}: history {[round(h, 2) for h in hist]}; final {keep[0]["chi2"]:.2f} ({time.time() - t0:.0f} s)', flush=True)
    pool.shutdown()
if __name__ == '__main__':
    main()
