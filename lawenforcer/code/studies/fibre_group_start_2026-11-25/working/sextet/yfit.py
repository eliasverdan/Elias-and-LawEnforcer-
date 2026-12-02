# Yukawa beta functions: generic one-loop formula evaluated with family-block structure, projected on the ansatz
# (fT_i, fS_i, y), fitted to polynomials.  Validated against generic_copy.beta_Y.
import numpy as np, time, itertools
import mx as m
from generic_copy import beta_Y
t0 = time.time(); C = m.CONTENT
rng = np.random.default_rng(17)
def to_blocks(Ys):
    return np.stack([Ys[:, 16*f:16*f+16, 16*f:16*f+16] for f in range(3)], axis=1)
def from_blocks(Yb):
    out = np.zeros((Yb.shape[0], 48, 48), complex)
    for f in range(3): out[:, 16*f:16*f+16, 16*f:16*f+16] = Yb[:, f]
    return out
TFb = [to_blocks(np.array([t]))[0] for t in m.TF]
for t in m.TF:
    assert np.allclose(from_blocks(to_blocks(np.array([t]))), t)
def beta_Y_blocks(Ys, gs):
    Yb = to_blocks(Ys); assert np.allclose(from_blocks(Yb), Ys)
    Ybd = Yb.conj().transpose(0, 1, 3, 2)
    Y2a = np.einsum('bfij,bfjk->fik', Yb, Ybd); Y2b = np.einsum('bfij,bfjk->fik', Ybd, Yb)
    Y2S = np.real(np.einsum('afij,bfji->ab', Ybd, Yb))
    C2 = sum((g**2)*np.einsum('fij,fjk->fik', t, t) for t, g in zip(TFb, gs))
    o = 0.5*(np.einsum('fij,afjk->afik', Y2a, Yb)+np.einsum('afij,fjk->afik', Yb, Y2b))
    for f in range(3):
        T = np.tensordot(Yb[:, f], Yb[:, f], axes=([0], [0]))       # ijkl
        o[:, f] += 2*np.einsum('ijkl,akj->ail', T, Yb[:, f].conj())
    o = o+np.einsum('ab,bfij->afij', Y2S, Yb)
    o = o-3*(np.einsum('fji,afjk->afik', C2, Yb)+np.einsum('afij,fjk->afik', Yb, C2))
    return from_blocks(o)
nY = 7 if C == 'S2' else 4
def unpack(u):
    if C == 'S2': return u[0:3], u[3:6], u[6]
    return u[0:3], np.zeros(3), u[3]
u = rng.uniform(0.2, 1.0, nY); gs = [0.6]*15+[0.5]*6
Ys = m.Ys_of(*unpack(u))
b1 = beta_Y_blocks(Ys, gs); b0 = beta_Y(Ys, m.THETAS, gs, m.TF)
print("block beta_Y vs generic: rel diff %.1e (%.0fs)" % (np.max(np.abs(b1-b0))/np.max(np.abs(b0)), time.time()-t0), flush=True)
dirs = []
for k in range(nY):
    e = np.zeros(nY); e[k] = 1; dirs.append(m.Ys_of(*unpack(e)))
Dall = np.array(dirs).reshape(nY, -1)
mon3 = list(itertools.combinations_with_replacement(range(nY), 3))
def feats(u, g4, g2):
    return np.array([np.prod([u[i] for i in mm]) for mm in mon3]+list(g4**2*u)+list(g2**2*u))
NF = len(mon3)+2*nY
rows = []; tgt = []; offres = 0
for trial in range(NF+30):
    u = rng.uniform(-1.0, 1.0, nY); g4, g2 = rng.uniform(0.3, 1.0, 2); gs = [g4]*15+[g2]*6
    bY = beta_Y_blocks(m.Ys_of(*unpack(u)), gs).reshape(-1)
    co, *_ = np.linalg.lstsq(Dall.T, bY, rcond=None)
    offres = max(offres, np.linalg.norm(Dall.T @ co-bY)/np.linalg.norm(bY))
    rows.append(feats(u, g4, g2)); tgt.append(co.real)
rows = np.array(rows); tgt = np.array(tgt)
coef, *_ = np.linalg.lstsq(rows, tgt, rcond=None)
coef[np.abs(coef) < 1e-9] = 0
print("off-ansatz residual (closure of the Yukawa ansatz) %.1e ; polynomial fit residual %.1e" % (offres, np.max(np.abs(rows @ coef-tgt))))
names = (['fT1', 'fT2', 'fT3', 'fS1', 'fS2', 'fS3', 'y'] if C == 'S2' else ['f1', 'f2', 'f3', 'y'])
fn = ['*'.join(names[i] for i in mm) for mm in mon3]+['g4^2*'+n for n in names]+['g2^2*'+n for n in names]
for k in range(nY):
    terms = ["%+.4f %s" % (coef[j, k], fn[j]) for j in range(NF) if coef[j, k] != 0]
    print("16pi^2 beta(%s) = %s" % (names[k], ' '.join(terms)))
np.savez('yukawa_%s.npz' % C, coef=coef, mon3=np.array(mon3), nY=nY)
print("done %.0fs" % (time.time()-t0))
