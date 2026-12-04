"""RR5 check of the ordering key (light: algebra only, no flow, no search): is a bidoublet direction, or a
Phi-Sigma mixture, more sensitive than the named dn:Phi_diag? s(xi) = (dual norm of I(xi) on the unstable space)
/ (I(xi).cN), protocol s.3.4 (a). Usage: python rr5_sens.py > rr5_sens_run1_output.txt"""
import sys
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import rr5_lib as L
from invariants import eval_pattern_batch
b = L.RR5(); S = b.S; C = S.C
d = np.load(L.HERE / 'rr5_setup.npz', allow_pickle=True); BU = d['basis_un']


def inv(X):
    X = np.atleast_2d(X); X = X / np.linalg.norm(X, axis=1, keepdims=True); out = np.zeros((len(X), S.K)); st = {}
    for f, _ in C.fields:
        T = np.array([C.tensor(p, f) for p in X]); st[(f, False)] = T; st[(f, True)] = T.conj()
    for m, (slots, spec, neps, part) in enumerate(S.M.B.terms):
        v = eval_pattern_batch(st, tuple(slots), spec, neps); out[:, m] = v.real if part == 're' else v.imag
    return out


def sens(X):
    I = inv(X); return np.linalg.norm(I @ BU.T, axis=1) / (I @ b.cN)


sp = dict(zip(b.spnames, b.LibX[:b.nsp]))
print('named:', {k: round(float(sens(sp[k])[0]), 4) for k in ('Phi_diag', 'Phi_up', 'Sig15_diag', 'Sig15_up', 'D5_R')})
th = np.linspace(0, np.pi / 2, 19)
fam = np.array([C.assemble({'P': np.array([[np.cos(t), 0], [0, np.sin(t)]], complex)}) for t in th])
print('Phi = diag(cos t, sin t), t = 0 .. pi/2 in 19 steps:', np.round(sens(fam), 3))
rng = np.random.default_rng(12)
R = np.array([C.assemble({'P': rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))}) for _ in range(3000)])
s = sens(R); print(f'3000 random pure-Phi directions: s max {s.max():.4f}, min {s.min():.4f}, median {np.median(s):.4f}')
ph = np.linspace(0, np.pi / 2, 13)
for a, c in (('Phi_diag', 'Sig15_diag'), ('Phi_up', 'Sig15_up'), ('Phi_diag', 'Sig15_up'), ('Phi_dn', 'Sig15_up'), ('Phi_up', 'Sig15_dn')):
    mix = np.array([np.cos(p) * sp[a] + np.sin(p) * sp[c] for p in ph])
    print(f'cos p {a} + sin p {c}, p = 0 .. pi/2 in 13 steps:', np.round(sens(mix), 3))
o = C.off; nP = 8
Dm = rng.normal(size=(3000, C.n)); mask = np.zeros(C.n, bool); mask[b.glw.DOUBLET] = True; Dm[:, ~mask] = 0
s = sens(Dm); print(f'3000 random directions in the colour-singlet doublet block (Phi and Sigma singlet, 16 real): s max {s.max():.4f}, median {np.median(s):.4f}')
