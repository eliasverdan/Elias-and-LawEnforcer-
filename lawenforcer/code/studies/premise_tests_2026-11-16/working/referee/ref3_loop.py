"""Referee script 3: algebra (claims 3a, 3b, identity of claim 4, c_92), the PT-L numbers under the note's mapping and
under the one-bidoublet mapping of the theta-bar scoping (its section 3.1), and the section 10.2 estimate."""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
import pt_models as P
import numpy as np
T = P.T
LOG = 3.503 / (16 * math.pi ** 2)
rng = np.random.default_rng(4242)
X = lambda Hf, A, B: float(np.imag(np.trace(Hf @ A @ B)))
sv = lambda M: float(np.linalg.svd(M, compute_uv=False)[0])
sym = lambda: (lambda a: a + a.T)(rng.normal(size=(3, 3)))
asy = lambda: (lambda a: a - a.T)(rng.normal(size=(3, 3)))

print('=== 1. algebra ===')
# 3b: det(S + zA) = det S + z^2 q  (odd terms vanish, det A = 0 for 3x3): fit the polynomial in z
w = 0.0
for _ in range(2000):
    S, A = sym(), asy()
    zs = np.array([-2, -1, 0, 1, 2.0, 3.0])
    co = np.polyfit(zs, [np.linalg.det(S + z * A) for z in zs], 3)          # z^3, z^2, z, 1
    w = max(w, abs(co[0]) / (abs(co[1]) + abs(co[3])), abs(co[2]) / (abs(co[1]) + abs(co[3])))
print(f'  det(S+zA): relative size of the z and z^3 coefficients, max over 2000: {w:.1e}  (so det = det S + z^2 q)')
# hence arg det(S + e^{ip}A) = arg(det S + e^{2ip} q): coupling-independent iff e^{2ip} real
# 3a with the note's own form, one type: Md = H + F, Mu = r (H + s F), real symmetric H, F
cnt = {}
for name, argr, args in (('r, s real', 0.0, 0.0), ('arg r = pi/3, s real', math.pi / 3, 0.0),
                         ('arg r = 0.4, s real', 0.4, 0.0), ('r real, arg s = 0.4', 0.0, 0.4),
                         ('r real, arg s = pi/2', 0.0, math.pi / 2)):
    th, jj = [], []
    for _ in range(3000):
        H, F = sym(), sym()
        r = 1.7 * np.exp(1j * argr); s = 0.6 * np.exp(1j * args)
        Md, Mu = H + F, r * (H + s * F)
        t = np.angle(np.linalg.det(Mu) * np.linalg.det(Md))
        th.append(min(abs(t), abs(abs(t) - math.pi)))
        Hu, Hd = Mu @ Mu.conj().T, Md @ Md.conj().T
        jj.append(abs(np.linalg.det(Hu @ Hd - Hd @ Hu).imag) / (np.linalg.norm(Mu) ** 6 * np.linalg.norm(Md) ** 6))
    print(f'  one type, {name:22s}: max dist(theta_tree, {{0,pi}}) {max(th):.1e}; max normalised |J| {max(jj):.1e}')
# identity and its general form
wid = wgen = w92 = 0.0
for _ in range(5000):
    H, F, G = sym(), sym(), asy()
    a = rng.normal(size=6); b = rng.normal(size=6)
    A = a[0] * H + a[1] * F + 1j * a[2] * G
    B = b[0] * H + b[1] * F + 1j * b[2] * G
    I0 = float(np.trace(F @ F @ (H @ G - G @ H)))
    lhs = X(F @ F, A, B)
    rhs = 0.5 * (a[0] * b[2] - a[2] * b[0]) * I0
    wgen = max(wgen, abs(lhs - rhs) / (abs(I0) + 1e-12))
    lhs2 = X(F @ F, H + 1j * a[3] * G, F + 1j * b[3] * G)
    wid = max(wid, abs(lhs2 - 0.5 * b[3] * I0) / (abs(I0) + 1e-12))
    w92 = max(w92, abs(X(F @ F, a[1] * F + 1j * a[2] * G, b[1] * F + 1j * b[2] * G)) / (abs(I0) + 1e-12))
print(f'  identity Im Tr(F^2 (H+iaG)(F+ibG)) = (b/2) I0: max dev / |I0| {wid:.1e}')
print(f'  general: Im Tr(F^2 A B) = (a_H b_G - a_G b_H)/2 * I0 for A, B in span(H, F, iG): max dev {wgen:.1e}')
print(f'  c_92-type trace (no H in either factor): max / |I0| {w92:.1e}')
# other CP-odd invariants do not vanish when I0 = 0: impose I0 = 0 by solving G01, then evaluate a few
vals = {k: [] for k in ('Tr([F,H]G)', 'Tr(F^4[H,G])', 'Tr(F^2[H^3,G])', 'Tr(F^2[H,G^3])', 'Tr(F^2 H F H G)-type', 'J_CKM-like')}
for _ in range(2000):
    H, F, G = np.diag(rng.normal(size=3)), sym(), asy()
    F2 = F @ F
    C = F2 @ H - H @ F2          # I0 = Tr([F^2,H] G) = sum C_ji G_ij ... solve linear in G01
    def I0f(Gm): return float(np.trace(F2 @ (H @ Gm - Gm @ H)))
    E = np.zeros((3, 3)); E[0, 1], E[1, 0] = 1, -1
    G0 = G.copy(); G0[0, 1] = G0[1, 0] = 0
    G = G0 + (-I0f(G0) / I0f(E)) * E
    nrm = sv(F) ** 2 * sv(H) * sv(G)
    assert abs(I0f(G)) < 1e-9 * nrm
    com = lambda A, B: A @ B - B @ A
    vals['Tr([F,H]G)'].append(abs(np.trace(com(F, H) @ G)) / (sv(F) * sv(H) * sv(G)))
    vals['Tr(F^4[H,G])'].append(abs(np.trace(F2 @ F2 @ com(H, G))) / (sv(F) ** 4 * sv(H) * sv(G)))
    vals['Tr(F^2[H^3,G])'].append(abs(np.trace(F2 @ com(H @ H @ H, G))) / (sv(F) ** 2 * sv(H) ** 3 * sv(G)))
    vals['Tr(F^2[H,G^3])'].append(abs(np.trace(F2 @ com(H, G @ G @ G))) / (sv(F) ** 2 * sv(H) * sv(G) ** 3))
    vals['Tr(F^2 H F H G)-type'].append(abs(np.trace(F2 @ H @ F @ H @ G)) / (sv(F) ** 3 * sv(H) ** 2 * sv(G)))
    Mu, Md = H + 0.3 * F + 0.7j * G, H + F + 1j * G
    vals['J_CKM-like'].append(abs(np.linalg.det(com(Mu @ Mu.conj().T, Md @ Md.conj().T)).imag) /
                              (np.linalg.norm(Mu) ** 6 * np.linalg.norm(Md) ** 6))
print('  with I0 = 0 imposed (random H, F, G otherwise), medians of other normalised CP-odd invariants:')
for k, v in vals.items():
    print(f'      {k:24s} median {np.median(v):.2e}')


def parts(model, x):
    mm = model.matrices(np.asarray(x, float)[None, :])
    g = {k: mm[k][0] for k in ('Mu', 'Md', 'Me', 'MD', 'H', 'F', 'G')}
    rr, ss, v126 = float(np.real(mm['r'][0])), float(np.real(mm['s'][0])), float(mm['v126'][0])
    Ad, Bd = (3 * g['Md'] + g['Me']) / 4, (g['Md'] - g['Me']) / 4
    Au, Bu = (3 * g['Mu'] + g['MD']) / 4, (g['Mu'] - g['MD']) / 4
    room = T.VH ** 2 - v126 ** 2 * (1 + (rr * ss) ** 2)
    kd = math.sqrt(room / (1 + rr ** 2)) if room > 0 else float('nan')
    return dict(Ad=Ad, Bd=Bd, Au=Au, Bu=Bu, f=g['F'] / v126, rr=rr, ss=ss, v126=v126, kd=kd, g=g)


def note_map(p):
    """the note's completion (ptl_loop.py): Y = A_d/k_d, Yt = A_u/k_u, S = B_d/s_d, St = B_u/s_u"""
    kd, ku, sd, su = p['kd'], abs(p['rr']) * p['kd'], p['v126'], abs(p['rr'] * p['ss']) * p['v126']
    return [p['Ad'] / kd, p['Au'] / ku, p['Bd'] / sd, p['Bu'] / su]


def bidoublet_map(p, tb_phi=None, tb_sig=None):
    """the scoping's content (its sec. 3.1): ONE bidoublet with Hermitian Y, Yt and real vevs (k_u, k_d),
    A_u = k_u Y + k_d Yt, A_d = k_d Y + k_u Yt; one (15,2,2) likewise with (s_u, s_d). Default vev ratios:
    k_u/k_d = r, s_u/s_d = r s (the engine's own vevs). kq is absorbed in the normalisation of S, as in the note."""
    kd = p['kd']; ku = (p['rr'] if tb_phi is None else tb_phi) * kd
    sd = p['v126']; su = (p['rr'] * p['ss'] if tb_sig is None else tb_sig) * sd
    Y = (ku * p['Au'] - kd * p['Ad']) / (ku ** 2 - kd ** 2)
    Yt = (ku * p['Ad'] - kd * p['Au']) / (ku ** 2 - kd ** 2)
    S = (su * p['Bu'] - sd * p['Bd']) / (su ** 2 - sd ** 2)
    St = (su * p['Bd'] - sd * p['Bu']) / (su ** 2 - sd ** 2)
    assert np.abs(ku * Y + kd * Yt - p['Au']).max() < 1e-9 * np.abs(p['Au']).max()
    assert np.abs(kd * Y + ku * Yt - p['Ad']).max() < 1e-9 * np.abs(p['Ad']).max()
    return [Y, Yt, S, St]


def coeffs(f, D):
    Hf = f.conj().T @ f
    Y, Yt, S, St = D
    c = {12: -8 * X(Hf, Y, S) - 8 * X(Hf, Yt, St), 10: 8 * X(Hf, Yt, St), 87: 4 * X(Hf, Y, Yt),
         88: 8 * X(Hf, Y, St), 89: 8 * X(Hf, Y, St) + 8 * X(Hf, Yt, S), 92: -8 * X(Hf, S, St)}
    return {k: v * LOG for k, v in c.items()}


th_of = lambda c: 32 * abs(c[12]) + 3.4e3 * abs(c[87])

print()
print('=== 2. PT-L recomputed at the PT-H fits: the note\'s mapping and the one-bidoublet mapping ===')
jobs = [json.loads(l) for l in open(W / 'pth_jobs.jsonl', encoding='utf-8')]
model = P.PTModel(premise='H', form='V2')
agg = {}
for q in jobs:
    rows = []
    for r in q['top']:
        p = parts(model, r['x'])
        if not np.isfinite(p['kd']):
            continue
        Dn, Db = note_map(p), bidoublet_map(p)
        cn, cb = coeffs(p['f'], Dn), coeffs(p['f'], Db)
        rows.append(dict(thn=th_of(cn), thb=th_of(cb), c87n=abs(cn[87]), c87b=abs(cb[87]), c12n=abs(cn[12]),
                         c12b=abs(cb[12]), r=p['rr'], yn=max(sv(M) for M in Dn), yb=max(sv(M) for M in Db),
                         fmax=sv(p['f']), c92=max(abs(cn[92]), abs(cb[92]))))
    med = lambda k: float(np.median([o[k] for o in rows]))
    mn = lambda k: float(np.min([o[k] for o in rows]))
    print(f"  H-{q['ordering']} seed {q['seed']} ({len(rows)} fits): r median {med('r'):.0f}; f_max median {med('fmax'):.2f}")
    print(f"     note's mapping:       |c12| med {med('c12n'):.2e}, |c87| med {med('c87n'):.2e}, theta med {med('thn'):.2e}, "
          f"min {mn('thn'):.2e}; largest Dirac Yukawa med {med('yn'):.2f}")
    print(f"     one-bidoublet mapping: |c12| med {med('c12b'):.2e}, |c87| med {med('c87b'):.2e}, theta med {med('thb'):.2e}, "
          f"min {mn('thb'):.2e}; largest Dirac Yukawa med {med('yb'):.2f};  max |c92| {max(o['c92'] for o in rows):.1e}")
    agg.setdefault(q['ordering'], []).extend(rows)
for o, rows in agg.items():
    print(f"  {o}: median theta, note's mapping {np.median([x['thn'] for x in rows]):.2e} (min {min(x['thn'] for x in rows):.2e}); "
          f"one-bidoublet mapping {np.median([x['thb'] for x in rows]):.2e} (min {min(x['thb'] for x in rows):.2e}); "
          f"ratio of medians c87 {np.median([x['c87b'] for x in rows]) / np.median([x['c87n'] for x in rows]):.2e}")

print()
print('=== 3. section 10.2: the next-order estimate at the tuned point (own implementation) ===')
jz = [json.loads(l) for l in open(W / 'pta_jobs.jsonl', encoding='utf-8')]
z = next(q for q in jz if q['premise'] == 'HZ' and q['label'] == 'GOOD')
mz = P.PTModel(premise='HZ', form='V2')
p = parts(mz, z['top'][0]['x'])
print(f"  tuned point seed {z['seed']}: r {p['rr']:.1f}, s {p['ss']:.3g}, v126 {p['v126']:.3g}, k_d {p['kd']:.3g}")
g = p['g']; Gp = g['G'].imag; Hm = g['H'].real; Fm = g['F'].real
com = lambda A, B: A @ B - B @ A
print('  normalised invariants at the tuned point: I0 %.1e; Tr([F,H]G\') %.2e; Tr(F^4[H,G\']) %.2e; Tr(F^2[H^3,G\']) %.2e'
      % (np.trace(Fm @ Fm @ com(Hm, Gp)) / (sv(Fm) ** 2 * sv(Hm) * sv(Gp)),
         np.trace(com(Fm, Hm) @ Gp) / (sv(Fm) * sv(Hm) * sv(Gp)),
         np.trace(Fm @ Fm @ Fm @ Fm @ com(Hm, Gp)) / (sv(Fm) ** 4 * sv(Hm) * sv(Gp)),
         np.trace(Fm @ Fm @ com(Hm @ Hm @ Hm, Gp)) / (sv(Fm) ** 2 * sv(Hm) ** 3 * sv(Gp))))


def shift(D, f, rng, terms=('anti', 'sand', 'tr', 'ff', 'df'), wlo=0.5, whi=2.0, neg=0.25, scale=1.0):
    new = []
    for a in range(4):
        d = np.zeros((3, 3), complex)
        for b in range(4):
            w1, w2, w3 = rng.uniform(wlo, whi, 3) * np.where(rng.uniform(size=3) < neg, -1.0, 1.0)
            Yb, Ya = D[b], D[a]
            if 'anti' in terms:
                d += w1 * 0.5 * (Yb @ Yb @ Ya + Ya @ Yb @ Yb)
            if 'sand' in terms:
                d += w2 * 2 * (Yb @ Ya @ Yb)
            if 'tr' in terms:
                d += w3 * Yb * np.real(np.trace(Yb @ Ya))
        if 'ff' in terms:
            ff = f.conj().T @ f
            d += rng.uniform(wlo, whi) * 0.5 * (ff @ D[a] + D[a] @ ff)
        new.append(D[a] + scale * LOG * d)
    df = np.zeros((3, 3), complex)
    if 'df' in terms:
        for b in range(4):
            Mb = D[b] @ D[b]
            df += rng.uniform(wlo, whi) * (Mb.T @ f + f @ Mb)
    return new, f + scale * LOG * df


def study(D, f, label, n=3000, **kw):
    r2 = np.random.default_rng(99)
    th, c12, c87 = [], [], []
    for _ in range(n):
        Dn, fn = shift(D, f, r2, **kw)
        c = coeffs(fn, Dn)
        th.append(th_of(c)); c12.append(abs(c[12])); c87.append(abs(c[87]))
    print(f"     {label:58s} |c12| med {np.median(c12):.1e}  |c87| med {np.median(c87):.1e}  theta 10/50/90 % "
          f"{np.percentile(th, 10):.1e} / {np.median(th):.1e} / {np.percentile(th, 90):.1e}")
    return float(np.median(c12)), float(np.median(c87)), float(np.median(th))


for name, D in (("note's mapping", note_map(p)), ('one-bidoublet mapping', bidoublet_map(p))):
    f = p['f']
    c0 = coeffs(f, D)
    print(f"  [{name}] largest Yukawas: " + ', '.join(f'{sv(M):.3f}' for M in D) + f"; f {sv(f):.2f}; leading-log c: "
          + ', '.join(f'c{k} {v:+.1e}' for k, v in c0.items()))
    flip = np.ones((3, 3)); flip[0, 1] = flip[1, 0] = -1
    cu = coeffs(f, [M.real + 1j * M.imag * flip for M in D])
    print(f"     untuned comparison (G'_01 flipped): c12 {cu[12]:+.1e}, c87 {cu[87]:+.1e}, theta {th_of(cu):.1e}")
    base = study(D, f, 'all terms, weights U(0.5,2), 25 % negative (the note\'s choice)')
    study(D, f, 'all terms, all weights positive', neg=0.0)
    study(D, f, 'all terms, weights U(0.1,1)', wlo=0.1, whi=1.0)
    study(D, f, 'all terms, weights U(1,6)', wlo=1.0, whi=6.0)
    study(D, f, 'all terms, half the shift (integrated running)', scale=0.5)
    study(D, f, 'trace terms only (mix the matrices among themselves)', terms=('tr',))
    study(D, f, 'anticommutator terms {Yb^2, Ya} only', terms=('anti',))
    study(D, f, 'sandwich terms Yb Ya Yb only', terms=('sand',))
    study(D, f, 'f^dag f terms on the Dirac matrices only', terms=('ff',))
    study(D, f, 'Dirac terms on f only', terms=('df',))
    c12, c87, th = base
    print(f"     theta with other response factors: (1, 1): {c12 + c87:.1e}; (32, 100): {32 * c12 + 100 * c87:.1e}; "
          f"(32, 3.4e3): {th:.1e}; (32, 1e4): {32 * c12 + 1e4 * c87:.1e}")
