"""Test PT-L: one-loop regeneration of the CP-odd couplings at the PT-H fits (protocol ../PROTOCOL_PTL.txt, frozen).
Usage (engine's interpreter, thread pins set): python ptl_loop.py > ptl_loop_output.txt"""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pt_models as P
import numpy as np
T = P.T
LOG = 3.503 / (16 * math.pi ** 2)
VH = T.VH
model = P.PTModel(premise='H', form='V2')
imtr = lambda *Ms: float(np.imag(np.trace(np.linalg.multi_dot(Ms))))
sv = lambda M: float(np.linalg.svd(M, compute_uv=False)[0])

jobs = [json.loads(l) for l in open(HERE / 'pth_jobs.jsonl', encoding='utf-8')]
summary = {}
for q in jobs:
    rows = []
    for r in q['top']:
        if not (r['chi2'] <= 9 and r['max_pull'] < 3):
            continue
        mm = model.matrices(np.asarray(r['x'])[None, :])
        g = {k: mm[k][0] for k in ('Mu', 'Md', 'Me', 'MD', 'H', 'F', 'G')}
        rr, ss, v126 = float(np.real(mm['r'][0])), float(np.real(mm['s'][0])), float(mm['v126'][0])
        Ad, Bd = (3 * g['Md'] + g['Me']) / 4, (g['Md'] - g['Me']) / 4
        Au, Bu = (3 * g['Mu'] + g['MD']) / 4, (g['Mu'] - g['MD']) / 4
        for M in (Ad, Bd, Au, Bu):
            assert np.abs(M - M.conj().T).max() < 1e-9 * max(1e-30, np.abs(M).max())
        f = g['F'] / v126
        Hf = f.conj().T @ f
        sd, su = v126, abs(rr * ss) * v126
        kmin = float(np.max(np.abs(np.diag(g['H'])))) / T.YUK_PERT
        room = VH ** 2 - v126 ** 2 * (1 + (rr * ss) ** 2)
        if room <= 0:
            continue
        kmax = math.sqrt(room / (1 + rr ** 2))
        if kmax < kmin:
            continue
        out = dict(chi2=r['chi2'], m_light=r['m_lightest_eV'], fmax=sv(f))
        for tag, kd in (('max', kmax), ('geo', math.sqrt(kmin * kmax))):
            ku = abs(rr) * kd
            Y, Yt, S, St = Ad / kd, Au / ku, Bd / sd, Bu / su
            c = {12: -8 * imtr(Hf, Y, S) - 8 * imtr(Hf, Yt, St), 10: 8 * imtr(Hf, Yt, St), 87: 4 * imtr(Hf, Y, Yt),
                 88: 8 * imtr(Hf, Y, St), 89: 8 * imtr(Hf, Y, St) + 8 * imtr(Hf, Yt, S), 92: -8 * imtr(Hf, S, St)}
            ck = {k: v * LOG for k, v in c.items()}
            out[tag] = dict(c=ck, th=32 * abs(ck[12]) + 3.4e3 * abs(ck[87]), lit=abs(imtr(Hf, Y, Yt)),
                            ymax=[sv(Y), sv(Yt), sv(S), sv(St)], kd=kd, ku=ku, sd=sd, su=su)
        Gp = g['G'].imag
        i0 = float(np.trace(g['F'] @ g['F'] @ (g['H'] @ Gp - Gp @ g['H'])))
        out['I0_norm'] = i0 / (sv(g['F']) ** 2 * sv(g['H']) * max(sv(Gp), 1e-300))
        # proportionality check: every trace over I0 x its predicted coefficient is not computed in closed form; the
        # check is that all six vanish together when I0 does not, i.e. their ratios to I0 are finite
        out['ratio87'] = out['max']['c'][87] / (i0 if i0 else float('nan'))
        rows.append(out)
    key = (q['ordering'], q['seed'])
    summary[key] = rows
    print(f"job H-{q['ordering']} seed {q['seed']}: {len(rows)} fits with an admissible VEV completion "
          f"(of {len(q['top'])})")
    if not rows:
        continue
    for tag in ('max', 'geo'):
        th = np.array([o[tag]['th'] for o in rows])
        lit = np.array([o[tag]['lit'] for o in rows])
        ym = np.array([max(o[tag]['ymax']) for o in rows])
        print(f"   completion k_d = {tag}: theta-bar estimate min {th.min():.2e}, median {np.median(th):.2e}, "
              f"max {th.max():.2e}; |Im Tr(Hf Y Yt)| median {np.median(lit):.2e} (bounds 3e-11, 1e-11); "
              f"largest Dirac Yukawa median {np.median(ym):.2f}")
        for k in (12, 10, 87, 88, 89, 92):
            v = np.array([abs(o[tag]['c'][k]) for o in rows])
            print(f"      |c_{k}(m_R)|: min {v.min():.2e}, median {np.median(v):.2e}, max {v.max():.2e}")
    i0 = np.array([abs(o['I0_norm']) for o in rows])
    print(f"   normalised |Tr(F^2 [H, G'])|: min {i0.min():.2e}, median {np.median(i0):.2e}, max {i0.max():.2e}; "
          f"largest Majorana Yukawa median {np.median([o['fmax'] for o in rows]):.2f}")

print()
for ordr in ('NO', 'IO'):
    rows = [o for (o_, s_), rs in summary.items() if o_ == ordr for o in rs]
    if not rows:
        print(f"{ordr}: no fit with an admissible completion"); continue
    med = float(np.median([o['max']['th'] for o in rows]))
    word = 'LOOP-SAFE' if med < 1e-10 else ('LOOP-TENSION' if med > 1e-9 else 'LOOP-MARGINAL')
    print(f"{ordr}: median theta-bar estimate (max-k_d completion, {len(rows)} fits) {med:.2e} -> {word}; "
          f"minimum {min(o['max']['th'] for o in rows):.2e}")

# the structural claim: with f real symmetric, do the traces vanish when [H, G'] is removed?
rng = np.random.default_rng(7)
worst = 0.0
for _ in range(2000):
    A = rng.normal(size=(3, 3)); Fm = A + A.T
    h = np.diag(rng.normal(size=3)); B = rng.normal(size=(3, 3)); Gp = B - B.T
    a, b, c2, d2 = rng.normal(size=4)
    Y, S = h + 1j * a * Gp, Fm + 1j * b * Gp
    lhs = imtr(Fm @ Fm, Y, S)
    rhs = 0.5 * b * float(np.trace(Fm @ Fm @ (h @ Gp - Gp @ h)))
    worst = max(worst, abs(lhs - rhs) / (abs(lhs) + 1e-12))
print(f"\nidentity check, Im Tr(F^2 (H + i a G')(F + i b G')) = (b/2) Tr(F^2 [H, G']): max rel dev {worst:.1e}")
