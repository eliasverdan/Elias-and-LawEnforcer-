"""Test PT-A3: the runs (protocol ../PROTOCOL_PTA3.txt, frozen). Usage (engine's interpreter, thread pins set):
  python -u pta3_run.py > pta3_run_run1_output.txt
Stage files (resume: a finished stage file is reused): pta3_stageA.jsonl, pta3_stageB.jsonl, pta3_stageC.jsonl."""
import sys, json, math, time, hashlib, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pta2_run as R
import numpy as np
A = R.A
T = A.T
F0, S0 = T.F0, T.S0
IH, IF, IG, IR, IS, ITU, ITE, ITD, IV, IVT = [0, 1, 2], [3, 9, 13], [22, 24, 26], 15, 17, 27, 29, 31, 19, 20
SIGS = {0: (1, 1, 1), 1: (1, 1, -1)}                  # signature index -> signs of H
KEYC = IH + IF + IG + [IR, IS, ITU]
NA, CAP, KB = 8000, 1500, 12
KNOWN_M = 3.62e-3


def lu(rng, lo, hi, n=None):
    return np.exp(rng.uniform(math.log(lo), math.log(hi), n))


def starts_A(sig, seed, vals):
    mt, md, me = vals[2], vals[3:6], vals[6:9]
    signs = np.array(SIGS[sig], float)
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < NA:
        informed = len(out) < NA // 2
        if informed:
            a = md * rng.choice([-1.0, 1.0], 3); b = me * rng.choice([-1.0, 1.0], 3)
            h = (3 * a + b) / 4 * np.exp(0.3 * rng.normal(size=3)); f = (a - b) / 4 * np.exp(0.3 * rng.normal(size=3))
            perm = rng.permutation(3); h, f = h[perm], f[perm]
            if (h < 0).sum() >= 2:
                h, f = -h, -f
            neg = int((h < 0).sum())
            if neg != (1 if sig == 1 else 0):
                continue
            if sig == 1:
                k = int(np.where(h < 0)[0][0]); order = [i for i in range(3) if i != k] + [k]
                h, f = h[order], f[order]
        else:
            h = lu(rng, 1e-4, 3.0, 3) * signs
            f = lu(rng, 1e-4, 3.0, 3) * rng.choice([-1.0, 1.0], 3)
        s = lu(rng, 0.05, 20.0) * rng.choice([-1.0, 1.0])
        r = min(max(mt / max(np.max(np.abs(h + s * f)), 1e-12), 1e-2), 1e4)
        g = lu(rng, 1e-5, 0.1, 3) * rng.choice([-1.0, 1.0], 3)
        t = lu(rng, 0.1, 100.0, 3) * rng.choice([-1.0, 1.0], 3)
        x = np.zeros(33)
        x[IH] = np.log(np.abs(h)); x[IF] = np.arcsinh(f / F0); x[IG] = np.arcsinh(g / F0)
        x[IR] = math.log(r); x[IS] = math.asinh(s / S0)
        x[ITU], x[ITE], x[ITD] = np.arcsinh(t / S0)
        x[IV] = rng.normal(0, 2.0); x[IVT] = rng.choice([-10.0, 0.0, 10.0]) + rng.normal(0, 1.0)
        out.append(x)
    return out


def ckey(x):
    x = np.asarray(x)
    return tuple(np.round(np.concatenate([x[KEYC], [abs(x[ITE])]]) / 0.05).astype(int).tolist())


def starts_B(x, rng):
    out = []
    for sg in (-1.0, 1.0):
        for _ in range(KB // 2):
            y = np.array(x, float)
            y[ITD] = sg * math.asinh(lu(rng, 0.1, 1000.0) / S0)
            y[IV] = rng.uniform(-6, 6)
            u = rng.uniform()
            y[IVT] = rng.uniform(-6, 6) if u < 0.5 else (-20.0 if u < 0.75 else 20.0)
            out.append(y)
    return out


def jl(path):
    return [json.loads(l) for l in open(path, encoding='utf-8')] if path.exists() else []


def put(path, rec):
    with open(path, 'a', encoding='utf-8') as fh:
        fh.write(json.dumps(T._jsonable(rec)) + '\n')


def main():
    proto = (HERE.parent / 'PROTOCOL_PTA3.txt').read_bytes()
    ph = hashlib.sha256(proto[:proto.index(b'----- marker: everything above this line is frozen -----')]).hexdigest()
    print('PT-A3 protocol prefix sha256', ph, flush=True)
    rt = T.runtime_check()
    print('runtime pins pass:', rt['pass'], flush=True)
    if not rt['pass']:
        raise SystemExit('runtime pins fail')
    T.fit_many = A.fit_many
    pool = T.make_pool(T.N_WORKERS)
    data = {o: T.data_at(T.MR, o, 'SK', None, True) for o in ('NO', 'IO')}
    dch = dict(data['NO']); dch['sig'] = data['NO']['sig'].copy()
    nu = [i for i, n in enumerate(T.OBS_NAMES) if n in ('s12sq', 's13sq', 's23sq', 'dm21', 'dm3l')]
    dch['sig'][nu] *= 1e6
    t00 = time.time()

    # ---- stage A
    FA = HERE / 'pta3_stageA.jsonl'
    doneA = {q['sig'] for q in jl(FA) if q.get('summary')}
    for sig in (0, 1):
        if sig in doneA:
            continue
        model = R.mk(sig)                                  # class index 0 / 1 has signature +++ / ++- (sII unused here)
        t0 = time.time()
        res = A.fit_many(pool, model, dch, starts_A(sig, 30001 + sig, data['NO']['vals']), None, 600, chunk=16)
        ok = sorted([r for r in res if T.admissible(r) and r['chi2'] <= 9], key=lambda r: r['chi2'])
        nex = sum(1 for r in ok if r['chi2'] <= 1e-3)
        seen, keep = set(), []
        for r in ok:
            k = ckey(r['x'])
            if k not in seen:
                seen.add(k); keep.append(r)
        capped = len(keep) > CAP
        for r in keep[:CAP]:
            put(FA, dict(sig=sig, chi2c=float(r['chi2']), x=np.asarray(r['x']).tolist()))
        put(FA, dict(sig=sig, summary=True, n_start=NA, n_ok=len(ok), n_exact=nex, n_distinct=len(keep), capped=capped,
                     n_distinct_exact=sum(1 for r in keep if r['chi2'] <= 1e-3)))
        print(f"stage A signature {''.join('+' if s > 0 else '-' for s in SIGS[sig])}: {len(ok)} admissible with charged "
              f"chi2 <= 9 ({nex} <= 1e-3) of {NA}; distinct {len(keep)}; cap reached {capped} ({time.time() - t0:.0f} s)",
              flush=True)
    sols = {sig: [q for q in jl(FA) if q['sig'] == sig and not q.get('summary')] for sig in (0, 1)}

    # ---- stage B
    FB = HERE / 'pta3_stageB.jsonl'
    doneB = {(q['cls'], q['ordering']) for q in jl(FB) if q.get('summary')}
    for ci in range(4):
        sig = ci % 2
        for oi, ordr in enumerate(('NO', 'IO')):
            if (ci, ordr) in doneB:
                continue
            model = R.mk(ci)
            rng = np.random.default_rng(31000 + 10 * ci + oi)
            x0s = [y for q in sols[sig] for y in starts_B(q['x'], rng)]
            t0 = time.time()
            res = [r for r in A.fit_many(pool, model, data[ordr], x0s, None, 600, chunk=16) if T.admissible(r)]
            res.sort(key=lambda r: r['chi2'])
            c = np.array([r['chi2'] for r in res])
            for r in res[:400]:
                put(FB, dict(cls=ci, ordering=ordr, chi2=float(r['chi2']), max_pull=float(r['max_pull']),
                             x=np.asarray(r['x']).tolist()))
            put(FB, dict(cls=ci, ordering=ordr, summary=True, n_start=len(x0s), n_adm=len(res),
                         n_le9=int((c <= 9).sum()), n_le30=int((c <= 30).sum()), best=float(c[0]) if len(c) else None))
            print(f"stage B {R.cname(ci)} {ordr}: {len(x0s)} starts, {len(res)} admissible; best {c[0] if len(c) else None}; "
                  f"<= 9: {int((c <= 9).sum())}; <= 30: {int((c <= 30).sum())} ({time.time() - t0:.0f} s)", flush=True)

    # ---- stage C
    FC = HERE / 'pta3_stageC.jsonl'
    doneC = {(q['cls'], q['ordering']) for q in jl(FC)}
    allB = [q for q in jl(FB) if not q.get('summary')]
    for ci in range(4):
        for ordr in ('NO', 'IO'):
            if (ci, ordr) in doneC:
                continue
            model = R.mk(ci)
            cand = [dict(chi2=q['chi2'], x=np.asarray(q['x'])) for q in allB if q['cls'] == ci and q['ordering'] == ordr]
            if not cand:
                put(FC, dict(cls=ci, cname=R.cname(ci), ordering=ordr, label='POOR', chi2=None)); continue
            t0 = time.time()
            top = T.distinct_best(cand, 20, key='chi2')
            pol = [r for r in A.fit_many(pool, model, data[ordr], [r['x'] for r in top], None, 3000) if T.admissible(r)]
            pol = T.distinct_best(pol + top, 20, key='chi2')
            keep, hist = R.hop(pool, model, data[ordr], pol[0]['x'])
            rec = dict(cls=ci, cname=R.cname(ci), ordering=ordr, protocol_sha256=ph, history=hist,
                       polished=[dict(chi2=float(r['chi2']), x=np.asarray(r['x']).tolist()) for r in pol],
                       others=[dict(chi2=float(r['chi2']), x=np.asarray(r['x']).tolist()) for r in keep[1:10]])
            rec.update(R.row(model, keep[0]['x'], data[ordr]))
            put(FC, rec)
            print(f"stage C {R.cname(ci)} {ordr}: {rec['label']} chi2 {rec['chi2']:.4f} max pull {rec['max_pull']:.2f}; "
                  f"m_light {rec['m_lightest_eV']:.3e}; delta {rec['delta_pmns_deg']:.1f}; polished head "
                  f"{[round(float(r['chi2']), 3) for r in pol[:6]]}; history {[round(v, 3) for v in hist]} "
                  f"({time.time() - t0:.0f} s)", flush=True)
    pool.shutdown()
    print(f'done in {time.time() - t00:.0f} s', flush=True)


if __name__ == '__main__':
    main()
