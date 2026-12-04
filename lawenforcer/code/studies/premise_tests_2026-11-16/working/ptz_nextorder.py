"""Item 2 of NOTE section 9: how large is the regeneration at the NEXT order at the tuned Hermitian point?
ORDER-OF-MAGNITUDE ESTIMATE, no frozen word. The tuned point has Tr(F^2 [H, G']) = 0, so the leading-log one-loop
regeneration vanishes. But the Yukawa matrices run, and their one-loop running is cubic in the matrices, so after the
3.5 e-folds the invariant is no longer zero. Here each matrix is shifted by (ln/16 pi^2) x (cubic terms of the general
one-loop Yukawa beta function, Machacek-Vaughn structure: {Y_b^2, Y_a}/2, 2 Y_b Y_a Y_b, Y_b Tr(Y_b Y_a)), with the
group-theory weights replaced by random numbers of order one, and the six regeneration traces are recomputed. Gauge
terms are multiples of the matrix itself and do not misalign anything, so they are left out.
Usage (engine's interpreter, thread pins set): python ptz_nextorder.py > ptz_nextorder_output.txt"""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pt_models as P
import numpy as np
T = P.T
LOG = 3.503 / (16 * math.pi ** 2)
imtr = lambda *Ms: float(np.imag(np.trace(np.linalg.multi_dot(Ms))))
sv = lambda M: float(np.linalg.svd(M, compute_uv=False)[0])
rng = np.random.default_rng(2026111606)


def coeffs(Hf, Y, Yt, S, St):
    c = {12: -8 * imtr(Hf, Y, S) - 8 * imtr(Hf, Yt, St), 10: 8 * imtr(Hf, Yt, St), 87: 4 * imtr(Hf, Y, Yt),
         88: 8 * imtr(Hf, Y, St), 89: 8 * imtr(Hf, Y, St) + 8 * imtr(Hf, Yt, S), 92: -8 * imtr(Hf, S, St)}
    return {k: v * LOG for k, v in c.items()}


def point(x, premise):
    model = P.PTModel(premise=premise, form='V2')
    mm = model.matrices(np.asarray(x)[None, :])
    g = {k: mm[k][0] for k in ('Mu', 'Md', 'Me', 'MD', 'H', 'F', 'G')}
    rr, ss, v126 = float(np.real(mm['r'][0])), float(np.real(mm['s'][0])), float(mm['v126'][0])
    Ad, Bd = (3 * g['Md'] + g['Me']) / 4, (g['Md'] - g['Me']) / 4
    Au, Bu = (3 * g['Mu'] + g['MD']) / 4, (g['Mu'] - g['MD']) / 4
    kd = math.sqrt((T.VH ** 2 - v126 ** 2 * (1 + (rr * ss) ** 2)) / (1 + rr ** 2))
    return dict(Y=Ad / kd, Yt=Au / (abs(rr) * kd), S=Bd / v126, St=Bu / (abs(rr * ss) * v126), f=g['F'] / v126, g=g)


def study(name, x, premise, n=4000):
    p = point(x, premise)
    D = [p['Y'], p['Yt'], p['S'], p['St']]
    f = p['f']
    c0 = coeffs(f.conj().T @ f, *D)
    print(f"{name}: largest Yukawa couplings Y {sv(D[0]):.2f}, Yt {sv(D[1]):.2f}, S {sv(D[2]):.2f}, St {sv(D[3]):.2f}, "
          f"f {sv(f):.2f}")
    print("   leading-log coefficients at the point: " + ", ".join(f"c_{k} {v:+.1e}" for k, v in c0.items()))
    # natural (untuned) size: the same traces with the sign of G'_01 flipped in every Dirac matrix
    Gp = p['g']['G'].imag
    flip = np.ones((3, 3)); flip[0, 1] = flip[1, 0] = -1
    def flipG(M):
        return M.real + 1j * (M.imag * flip)
    cn = coeffs(f.conj().T @ f, *[flipG(M) for M in D])
    print("   untuned comparison (G'_01 sign flipped): " + ", ".join(f"c_{k} {v:+.1e}" for k, v in cn.items())
          + f"; theta estimate {32 * abs(cn[12]) + 3.4e3 * abs(cn[87]):.1e}")
    th, c12, c87 = [], [], []
    for _ in range(n):
        new = []
        for a in range(4):
            d = np.zeros((3, 3), complex)
            for b in range(4):
                w1, w2, w3 = rng.uniform(0.5, 2.0, 3) * rng.choice([1.0, 1.0, 1.0, -1.0], 3)
                Yb, Ya = D[b], D[a]
                d += w1 * 0.5 * (Yb @ Yb @ Ya + Ya @ Yb @ Yb) + w2 * 2 * (Yb @ Ya @ Yb) \
                    + w3 * Yb * np.real(np.trace(Yb @ Ya))
            wf = rng.uniform(0.5, 2.0)
            ff = f.conj().T @ f
            d += wf * 0.5 * (ff @ D[a] + D[a] @ ff)
            new.append(D[a] + LOG * d)
        df = np.zeros((3, 3), complex)
        for b in range(4):
            w = rng.uniform(0.5, 2.0)
            Mb = D[b] @ D[b]
            df += w * (Mb.T @ f + f @ Mb)
        f2 = f + LOG * df
        c = coeffs(f2.conj().T @ f2, *new)
        c12.append(abs(c[12])); c87.append(abs(c[87])); th.append(32 * abs(c[12]) + 3.4e3 * abs(c[87]))
    q = lambda v: (np.percentile(v, 10), np.median(v), np.percentile(v, 90))
    print("   after one-loop-sized cubic shifts of the matrices (random order-one weights, %d draws):" % n)
    print("      |c_12|: 10%% %.1e, median %.1e, 90%% %.1e" % q(c12))
    print("      |c_87|: 10%% %.1e, median %.1e, 90%% %.1e" % q(c87))
    print("      theta-bar estimate: 10%% %.1e, median %.1e, 90%% %.1e   (bound 1e-10)" % q(th))
    return np.median(th)


jobs = [json.loads(l) for l in open(HERE / 'pta_jobs.jsonl', encoding='utf-8')]
z = next(q for q in jobs if q['premise'] == 'HZ' and q['label'] == 'GOOD')
study('tuned point (PT-Z, seed %d, best fit)' % z['seed'], z['top'][0]['x'], 'HZ')
a = next(q for q in jobs if q['premise'] == 'HA' and q['ordering'] == 'NO')
print()
study('aligned point (PT-A, NO, chi2 49: does not fit; for comparison)', a['top'][0]['x'], 'HA')
