"""Referee checks on TIED.md: alpha scan to -2, inertia of Q_s and G_s, joint (field, gauge) refinement."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import os, sys, io, contextlib
import numpy as np
import scipy.linalg as sla
D = str(_REPO / "code/studies/index_theorem_scoping_2026-11-11")
sys.path.insert(0, D)
os.chdir(D)
with contextlib.redirect_stdout(io.StringIO()):
    import tied_check as tc


def lms2(sy, vecs, n0, alpha, tied=True):
    Q, G, tie, ch = sy.forms(vecs, alpha / 2)
    Gm = G(alpha / 2)
    Wi = np.arange(n0, len(vecs))
    G0 = G(0.0)
    w, U = np.linalg.eigh(G0[np.ix_(Wi, Wi)])
    keep = w > 1e-11 * w.max()
    Tm = np.zeros((len(vecs), int(keep.sum())))
    Tm[Wi] = U[:, keep] / np.sqrt(w[keep])
    Eb = np.zeros((len(vecs), n0 + Tm.shape[1]))
    Eb[:n0, :n0] = np.eye(n0)
    Eb[:, n0:] = Tm
    Q, Gm, tie = Eb.T @ Q @ Eb, Eb.T @ Gm @ Eb, tie @ Eb
    Tm = np.vstack([np.zeros((n0, Tm.shape[1])), np.eye(Tm.shape[1])])
    gg = np.linalg.eigvalsh(Tm.T @ Gm @ Tm)
    rows = [Tm.T @ Gm]
    if tied:
        rows.append(tie[None, :])
    Sb = sla.null_space(np.vstack(rows), rcond=1e-12)
    Qs, Gs = Sb.T @ Q @ Sb, Sb.T @ Gm @ Sb
    Qs = (Qs + Qs.T) / 2; Gs = (Gs + Gs.T) / 2
    mu = sla.eigvals(Qs, Gs)
    mu = mu[np.isfinite(mu)] * 16 / sy.P
    sc = np.median(np.abs(mu))
    bad = mu[mu.real <= 1e-9 * sc]
    wq = np.linalg.eigvalsh(Qs); wg = np.linalg.eigvalsh(Gs)
    tq = 1e-12 * np.abs(wq).max(); tg = 1e-12 * np.abs(wg).max()
    ncx = int(np.sum(np.abs(mu.imag) > 1e-7 * np.abs(mu)))
    return dict(bad=bad, nQ=int(np.sum(wq < -tq)), nG=int(np.sum(wg < -tg)), dim=Sb.shape[1],
                gmin=gg.min() / gg.max(), ncx=ncx, mumax=np.max(np.abs(mu)),
                pos=np.sort(mu.real[(mu.real > 0) & (np.abs(mu.imag) < 1e-7 * np.abs(mu))])[:3])


def fmt(o):
    b = ' '.join('%.4g' % x.real for x in np.sort(o['bad'].real)) if len(o['bad']) else '-'
    return 'bad[%s] nQ-=%d nG-=%d dim=%d cx=%d gaugeGram min/max %.0e low3 %s' % (
        b, o['nQ'], o['nG'], o['dim'], o['ncx'], o['gmin'], ' '.join('%.5f' % p for p in o['pos']))


geo = sys.argv[1] if len(sys.argv) > 1 else 'flat'
s, rh, R = (1, 1.0, 4.0) if geo == 'ads' else (0, 1.0, 1.2)
sy = tc.Sys(s, rh, R)
alphas = [-1.80, -1.85, -1.88, -1.90, -1.93, -1.95, -1.97, -1.98, -1.99, -1.995, -1.999]
cases = [(6, 60), (12, 60), (20, 60), (30, 60), (6, 20), (12, 30), (20, 40), (30, 60), (20, 120), (30, 120), (40, 120)]
print('geometry', geo, s, rh, R)
for npoly, M in cases:
    vecs, n0, nS = tc.family(sy, npoly, [1e-2, 1e-3], M)
    print('P_%d + 2 exp, M = %d' % (npoly, M))
    for al in alphas:
        print('   alpha %.3f: %s' % (al, fmt(lms2(sy, vecs, n0, al))))
    sys.stdout.flush()
# fine scan near the onset for the referee's case: is mu ~ C/(alpha - alpha*)?
print('onset scan, P_6 + 2 exp, M = 60')
vecs, n0, nS = tc.family(sy, 6, [1e-2, 1e-3], 60)
for al in np.linspace(-1.80, -1.92, 25):
    o = lms2(sy, vecs, n0, al)
    print('   alpha %.4f: %s' % (al, fmt(o)))
# untied for comparison, referee case
print('untied, P_6 + 2 exp, M = 60')
for al in (-1.5, -1.8, -1.9, -1.97):
    print('   alpha %.3f: %s' % (al, fmt(lms2(sy, vecs, n0, al, tied=False))))
