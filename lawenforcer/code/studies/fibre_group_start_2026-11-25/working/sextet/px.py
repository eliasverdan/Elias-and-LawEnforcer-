# Precompute (per content): invariant basis, projected one-loop beta tensors, Yukawa beta fit, validations.
# usage: set SX_CONTENT=B2|S2|S1 ; py -3.11 px.py
import numpy as np, pickle, time, sys
import mx as m
t0 = time.time()
C = m.CONTENT
print("CONTENT", C, "NX", m.NX, flush=True)
basis, rep = m.build_basis()
NB = len(basis)
print("basis size", NB, "%.0fs" % (time.time()-t0), flush=True)
pickle.dump([I.spec() for I in basis], open('basis_%s.pkl' % C, 'wb'))
rng = np.random.default_rng(3)
# --- gauge invariance of every invariant: grad I . theta_A x = 0
xs = rng.normal(size=(4, m.NX)); worst = 0
for I in basis:
    v, g = I.valgrad(xs)
    for th in m.THETAS:
        worst = max(worst, np.max(np.abs(np.sum(g*(xs @ th.T), axis=1)))/max(1e-30, np.max(np.abs(v))+1))
print("gauge invariance: max |grad I . theta x| (rel) = %.2e" % worst, flush=True)

NP = NB+40
xs = rng.normal(size=(NP, m.NX))
E = np.eye(m.NX)
gE = [I.valgrad(E)[1] for I in basis]
Imat = np.zeros((NP, NB)); T = np.zeros((NP, NB, NB))
grp = np.array(m.GROUPS)
pairs = ['44', 'LL', 'RR', '4L', '4R', 'LR']
Gt = {p: np.zeros(NP) for p in pairs}
MONS = [(4, 0, 0), (3, 1, 0), (2, 2, 0), (1, 3, 0), (0, 4, 0), (2, 0, 2), (1, 1, 2), (0, 2, 2), (0, 0, 4)]
FM = np.zeros((NP, len(MONS)))
abc = rng.normal(size=(20, 3))
Mmat = np.array([[a**i*b**j*c**k for (i, j, k) in MONS] for a, b, c in abc])
Ys_T = m.Ys_of([1, 0, 0], [0, 0, 0], 0.0); Ys_S = m.Ys_of([0, 0, 0], [1, 0, 0], 0.0); Ys_y = m.Ys_of([0, 0, 0], [0, 0, 0], 1.0)
Gam = {'T': np.real(np.einsum('iab,jab->ij', Ys_T.conj(), Ys_T)), 'S': np.real(np.einsum('iab,jab->ij', Ys_S.conj(), Ys_S)),
       'y': np.real(np.einsum('iab,jab->ij', Ys_y.conj(), Ys_y))}
for g in '4LR':
    Gam[g] = 3*sum(th @ th for th, gg in zip(m.THETAS, m.GROUPS) if gg == g)
for k, v in Gam.items():
    d = np.diag(v)
    print("Gamma[%s]: diag first R %.4f, R-sext %s, L %.4f, Phi %.4f, S1-sext %s ; offdiag max %.1e" % (
        k, d[m.OR], ('%.4f' % d[m.OR+60]) if m.CONTENT == 'S2' else '-', d[m.OL], d[m.OF],
        ('%.4f' % d[m.OS]) if m.NS else '-', np.max(np.abs(v-np.diag(d)))), flush=True)
W = {c: np.zeros((NP, NB)) for c in Gam}
def trF(M):
    MM = M @ M.conj().T; return np.real(np.trace(MM @ MM))
fres = 0
for p in range(NP):
    x = xs[p]
    Hs = np.zeros((NB, m.NX, m.NX))
    xp = np.vstack([x+E, x-E])
    for k, I in enumerate(basis):
        v, g = I.valgrad(xp)
        Hs[k] = ((g[:m.NX]-g[m.NX:])/2 - gE[k]).T
        v0, g0 = I.valgrad(x)
        Imat[p, k] = v0[0]
        for c in Gam: W[c][p, k] = x @ Gam[c] @ g0[0]
    Hs = 0.5*(Hs+Hs.transpose(0, 2, 1))
    T[p] = 0.5*np.einsum('mij,nij->mn', Hs, Hs)
    V = np.array([th @ x for th in m.THETAS]); M2 = V @ V.T
    for pr in pairs:
        a, b = pr
        blk = M2[np.ix_(grp == a, grp == b)]
        Gt[pr][p] = np.sum(blk**2)*(1 if a == b else 2)
    AT, AS, B = m.MF_blocks(x)
    vals = np.array([trF(a*AT+b*AS+c*B) for a, b, c in abc])
    co, *_ = np.linalg.lstsq(Mmat, vals, rcond=None)
    fres = max(fres, np.max(np.abs(Mmat @ co-vals))/np.max(np.abs(vals)))
    FM[p] = co
    if p % 20 == 0: print("point", p, "/", NP, "%.0fs" % (time.time()-t0), flush=True)
print("fermion monomial fit residual %.1e" % fres)
def proj(target):
    co, *_ = np.linalg.lstsq(Imat, target, rcond=None)
    res = np.max(np.abs(Imat @ co-target))/max(np.max(np.abs(target)), 1e-300)
    return co, res
out = {}
co, *_ = np.linalg.lstsq(Imat, T.reshape(NP, -1), rcond=None)
res = np.max(np.abs(Imat @ co-T.reshape(NP, -1)))/np.max(np.abs(T))
out['A3'] = co.reshape(NB, NB, NB)
print("scalar piece residual off the basis: %.2e" % res)
for pr in pairs:
    out['G'+pr], r = proj(Gt[pr]); print("vector piece %s residual %.2e" % (pr, r))
for j, mon in enumerate(MONS):
    out['FM%d%d%d' % mon], r = proj(FM[:, j]); print("fermion monomial fT^%d fS^%d y^%d: residual %.2e, norm %.3e" % (*mon, r, np.linalg.norm(out['FM%d%d%d' % mon])))
for c in Gam:
    co, *_ = np.linalg.lstsq(Imat, W[c], rcond=None)
    r = np.max(np.abs(Imat @ co-W[c]))/np.max(np.abs(W[c]))
    out['D'+c] = co
    print("anomalous-dim piece %s residual %.2e" % (c, r))
N2 = (0.5*np.sum(xs**2, axis=1))**2
out['cN'], r = proj(N2); print("norm^2 in basis residual %.2e" % r)
out['Imat'] = Imat; out['xs'] = xs
# symmetry actions on the basis: I(Px) = sum_k AP[k,m] I_m(x)
for nm, Mt in [('AP', m.PMAT), ('ACP', m.CPMAT)]:
    IPx = np.array([I.val(xs @ Mt.T) for I in basis]).T
    co, *_ = np.linalg.lstsq(Imat, IPx, rcond=None)
    print("%s closure residual %.1e" % (nm, np.max(np.abs(Imat @ co-IPx))/np.max(np.abs(IPx))))
    out[nm] = co
np.savez('engine_%s.npz' % C, **out)
print("saved engine_%s.npz  %.0fs" % (C, time.time()-t0), flush=True)
import os
if os.environ.get('SKIPY'): sys.exit(0)

# ---------------- Yukawa betas ----------------
def beta_Y_fast(Ys, thetas, gs, tF):
    Yd = Ys.conj().transpose(0, 2, 1)
    Y2a = np.einsum('bij,bjk->ik', Ys, Yd); Y2b = np.einsum('bij,bjk->ik', Yd, Ys)
    Y2S = np.real(np.einsum('aij,bji->ab', Yd, Ys))
    C2F = sum((g**2)*(t @ t) for t, g in zip(tF, gs))
    o = 0.5*(np.einsum('ij,ajk->aik', Y2a, Ys)+np.einsum('aij,jk->aik', Ys, Y2b))
    Tt = np.einsum('bij,bkl->ijkl', Ys, Ys)
    o = o+2*np.einsum('ijkl,akj->ail', Tt, Ys.conj())
    o = o+np.einsum('ab,bij->aij', Y2S, Ys)
    o = o-3*(np.einsum('ij,ajk->aik', C2F.T, Ys)+np.einsum('aij,jk->aik', Ys, C2F))
    return o
from generic_copy import beta_Y
nY = 7 if C == 'S2' else 4
def unpack(u):
    if C == 'S2': return u[0:3], u[3:6], u[6]
    return u[0:3], np.zeros(3), u[3]
dirs = []
for k in range(nY):
    e = np.zeros(nY); e[k] = 1; dirs.append(m.Ys_of(*unpack(e)))
Dall = np.array(dirs).reshape(nY, -1)
# check fast beta against the generic one
u = rng.uniform(0.2, 1.0, nY); g4, g2 = 0.6, 0.55; gs = [g4]*15+[g2]*6
Ys = m.Ys_of(*unpack(u))
b1 = beta_Y_fast(Ys, m.THETAS, gs, m.TF)
if C != 'S2':
    b0 = beta_Y(Ys, m.THETAS, gs, m.TF)
    print("fast vs generic beta_Y: %.1e" % (np.max(np.abs(b1-b0))/np.max(np.abs(b0))), flush=True)
mon3 = [c for c in itertools_comb(nY)] if False else None
import itertools
mon3 = list(itertools.combinations_with_replacement(range(nY), 3))
def feats(u, g4, g2):
    return np.array([np.prod([u[i] for i in mm]) for mm in mon3]+list(g4**2*u)+list(g2**2*u))
NF = len(mon3)+2*nY
rows = []; tgt = []; offres = 0
npts = NF+30
for trial in range(npts):
    u = rng.uniform(-1.0, 1.0, nY); g4, g2 = rng.uniform(0.3, 1.0, 2); gs = [g4]*15+[g2]*6
    bY = beta_Y_fast(m.Ys_of(*unpack(u)), m.THETAS, gs, m.TF).reshape(-1)
    co, *_ = np.linalg.lstsq(Dall.T, bY, rcond=None)
    offres = max(offres, np.linalg.norm(Dall.T @ co-bY)/np.linalg.norm(bY))
    rows.append(feats(u, g4, g2)); tgt.append(co.real)
    if trial % 25 == 0: print("yukawa pt", trial, "/", npts, "%.0fs" % (time.time()-t0), flush=True)
rows = np.array(rows); tgt = np.array(tgt)
coef, *_ = np.linalg.lstsq(rows, tgt, rcond=None)
coef[np.abs(coef) < 1e-9] = 0
print("Yukawa ansatz off-ansatz residual (closure) %.1e ; polynomial fit residual %.1e" % (offres, np.max(np.abs(rows @ coef-tgt))))
names = (['fT1', 'fT2', 'fT3', 'fS1', 'fS2', 'fS3', 'y'] if C == 'S2' else ['f1', 'f2', 'f3', 'y'])
fn = ['*'.join(names[i] for i in mm) for mm in mon3]+['g4^2*'+n for n in names]+['g2^2*'+n for n in names]
for k in range(nY):
    terms = ["%+.4f %s" % (coef[j, k], fn[j]) for j in range(NF) if coef[j, k] != 0]
    print("16pi^2 beta(%s) = %s" % (names[k], ' '.join(terms)))
np.savez('yukawa_%s.npz' % C, coef=coef, mon3=np.array(mon3), nY=nY)
print("done %.0fs" % (time.time()-t0))
