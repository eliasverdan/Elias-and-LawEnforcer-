"""LD_A_derive.py -- Test LD derivation stage, method A (explicit generators and Clebsch tensors).
Items (1)-(7) of the task. Controls only: no Test M refit, no M_t with the legs.
Run: python LD_A_derive.py > LD_A_derive_output.txt
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys, math, pathlib, hashlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from LD_A_common import *

SCRIPTS = pathlib.Path(str(_REPO / "code/scripts"))
sys.path.insert(1, str(SCRIPTS))
np.set_printoptions(precision=6, suppress=True, linewidth=160)
OK = {}


def say(*a):
    print(*a, flush=True)


def check(name, cond, info=''):
    OK[name] = bool(cond)
    say('  [%s] %s %s' % ('PASS' if cond else 'FAIL', name, info))


for f in (__file__, str(HERE / 'LD_A_common.py')):
    say('source_sha256', pathlib.Path(f).name, hashlib.sha256(pathlib.Path(f).read_bytes()).hexdigest())
say('numpy', np.__version__)

# =====================================================================================================================
say('\n==== (0) generators, representations, invariance ====')
M = Model(('Phi', 'DR', 'DL'))
fg = M.fg
c4 = casimir_F(fg, '4'); cL = casimir_F(fg, 'L'); cR = casimir_F(fg, 'R')
d4 = np.diag(c4).real; dL = np.diag(cL).real; dR = np.diag(cR).real
check('K0a fermion Casimirs C2(4)=15/8 on all 16, C2(L)=3/4 on F, C2(R)=3/4 on F^c',
      np.allclose(c4, 15 / 8 * np.eye(16)) and np.allclose(dL[:8], .75) and np.allclose(dL[8:], 0)
      and np.allclose(dR[8:], .75) and np.allclose(dR[:8], 0) and np.allclose(cL, np.diag(dL)) and np.allclose(cR, np.diag(dR)))
for side, gd, res in (('R', M.gR_, M.resR), ('L', M.gL_, M.resL)):
    herm = max(np.max(np.abs(t - t.conj().T)) for g in GROUPS for t in gd[g])
    cas = {g: sum(t @ t for t in gd[g]) for g in GROUPS}
    exp = {'R': (4.5, 0.0, 2.0), 'L': (4.5, 2.0, 0.0)}[side]
    dev = max(np.max(np.abs(cas[g] - e * np.eye(30))) for g, e in zip(GROUPS, exp))
    # closure [t^a, t^b] = i f^abc t^c inherited: check the algebra via the Casimir commuting with all generators
    comm = max(np.max(np.abs(cas['4'] @ t - t @ cas['4'])) for t in gd['4'])
    check('K0b Delta_%s induced generators Hermitian, closed, Casimirs (C4, CL, CR) = %s' % (side, exp),
          herm < 1e-13 and res < 1e-13 and dev < 1e-12 and comm < 1e-12,
          'herm %.1e span-res %.1e cas-dev %.1e' % (herm, res, dev))

# Yukawa invariance: sum_a Y^a R_ab + i (t^T Y^b + Y^b t) = 0
def inv_defect(Mdl, Y, groups):
    worst = 0.0
    for g in groups:
        for A in range(DIMG[g]):
            R = Mdl.rgens[g][A]; t = Mdl.fg[g][A]
            lhs = np.einsum('aij,ab->bij', Y, R) + 1j * (np.einsum('ji,bjk->bik', t, Y) + np.einsum('bij,jk->bik', Y, t))
            worst = max(worst, float(np.max(np.abs(lhs))))
    return worst

Yd = M.yukawas(f=0.7, fL=0.4)
check('K0c Delta_R, Delta_L Yukawas PS invariant', inv_defect(M, Yd, GROUPS) < 1e-13, '%.1e' % inv_defect(M, Yd, GROUPS))
Yfull = M.yukawas(yt=0.6, yn=0.6, phi_full_r=True)
check('K0d full bidoublet Yukawa y F Phi^* F^c (y_t = y_nu, both columns) PS invariant: fixes the Phi conventions',
      inv_defect(M, Yfull, GROUPS) < 1e-13, '%.1e' % inv_defect(M, Yfull, GROUPS))
Yred = M.yukawas(yt=0.6, yn=0.9)
check('K0e reduced h_u Yukawa (y_t != y_nu) SU(2)_L invariant (SU(4), SU(2)_R broken as in the engine)',
      inv_defect(M, Yred, ('L',)) < 1e-13, 'SU(2)_L %.1e, SU(4) %.2f, SU(2)_R %.2f' %
      (inv_defect(M, Yred, ('L',)), inv_defect(M, Yred, ('4',)), inv_defect(M, Yred, ('R',))))

# =====================================================================================================================
say('\n==== (1) delta^0, W_R mass, the f map ====')
i0 = M.i0R
say('  Delta_R basis: 30 components (alpha<=beta) x (i<=j); delta^0 = component %d, label %s, C = E_{nu^c nu^c}: %s'
    % (i0, M.labR[i0], bool(abs(M.CR[i0][NUC, NUC] - 1) < 1e-15 and np.count_nonzero(M.CR[i0]) == 1)))
# charges of delta^0
t15 = [t for t in M.gR_['4']][-1]; t3R = M.gR_['R'][2]
say('  delta^0: SU(4) Casimir 9/2, SU(2)_R Casimir 2; T15 = %.6f (=3/sqrt6 = %.6f in the 10), T3R = %.3f'
    % (t15[i0, i0].real, 3 / math.sqrt(6), t3R[i0, i0].real))
w = 1.0
s_idx = M.ridx('DR', i0, 'x')
phi = np.zeros(M.nS); phi[s_idx] = w
fe = 0.83
Y = M.yukawas(f=fe)
Mferm = np.einsum('aij,a->ij', Y, phi)
say('  fermion mass matrix at <s> = w = 1 with f_engine = %.2f: nonzero entries %s ; M[nu^c,nu^c] = %.12f'
    % (fe, list(zip(*np.nonzero(np.abs(Mferm) > 1e-14))), Mferm[NUC, NUC].real))
check('K1a M_N = f_engine w with s = sqrt2 Re delta^0 and f_engine = f_Delta/sqrt2', abs(Mferm[NUC, NUC] - fe) < 1e-14
      and np.count_nonzero(np.abs(Mferm) > 1e-14) == 1)


def vector_masses(Mdl, phi, g4, gL, gR):
    gl = []
    for (g, gg) in zip(GROUPS, (g4, gL, gR)):
        for R in Mdl.rgens[g]:
            gl.append((g, gg * (R @ phi)))
    V = np.array([v for (_, v) in gl])
    M2 = V @ V.T
    return M2, [g for (g, _) in gl]

g4v, gLv, gRv = 1.13, 0.61, 0.47
M2, labs = vector_masses(M, phi, g4v, gLv, gRv)
ev = np.sort(np.linalg.eigvalsh(M2))
nz = ev[ev > 1e-12]
say('  vector masses^2 at <s> = w = 1, (g4, gL, gR) = (%.2f, %.2f, %.2f): %d massless, massive: %s'
    % (g4v, gLv, gRv, int(np.sum(ev <= 1e-12)), np.round(nz, 10)))
exp_WR = gRv ** 2 / 2; exp_X = g4v ** 2 / 2; exp_Zp = gRv ** 2 + 1.5 * g4v ** 2
cnt = lambda x: int(np.sum(np.abs(nz - x) < 1e-10))
check('K1b unbroken algebra dim 12 (SM); M_WR^2 = gR^2 w^2/2 (x2), M_X^2 = g4^2 w^2/2 (x6), M_Zp^2 = w^2 (gR^2 + 3/2 g4^2)',
      int(np.sum(ev <= 1e-12)) == 12 and cnt(exp_WR) == 2 and cnt(exp_X) == 6 and cnt(exp_Zp) == 1 and len(nz) == 9,
      '-> cW = M_WR/(gR w) = %.12f (1/sqrt2 = %.12f); pt_engine heavy_spectrum("general") formulas confirmed'
      % (math.sqrt(exp_WR) / gRv, 1 / SQ2))
# hypercharge of the massless neutral combination (W_R^3, W_15)
A3, A15 = labs.index('R') + 2, labs.index('4') + 14
M2n = M2[np.ix_([A3, A15], [A3, A15])]
wv, U = np.linalg.eigh(M2n)
n0 = U[:, 0]
charge = lambda i: (gRv * n0[0] * fg['R'][2][i, i] + g4v * n0[1] * fg['4'][14][i, i]).real
Qe = charge(EC)
ratios = {nm: charge(i) / Qe for nm, i in (('Q', Q(0, 0)), ('L', Lf(0)), ('u^c', UC(0)), ('d^c', DC(0)), ('nu^c', NUC))}
gY = abs(Qe)
i1 = 0.6 / gRv ** 2 + 0.4 / g4v ** 2
say('  massless neutral combination: charges relative to e^c = %s (SM hypercharges Q 1/6? sign conv: u^c -2/3, d^c 1/3, '
    'L -1/2, nu^c 0)' % {k: round(v, 12) for k, v in ratios.items()})
check('K1c tree matching 1/g1^2 = (3/5)/gR^2 + (2/5)/g4^2 holds for the delta^0 vacuum (g1 = sqrt(5/3) gY)',
      abs(1 / ((5 / 3) * gY ** 2) - i1) < 1e-12 and abs(ratios['nu^c']) < 1e-12 and abs(ratios['u^c'] + 2 / 3) < 1e-12,
      '1/g1^2 = %.12f vs %.12f' % (1 / ((5 / 3) * gY ** 2), i1))
# control: the (4,1,2) carrier gives cW = 1/2
MX = Model(('Phi', 'X412'))
phx = np.zeros(MX.nS); phx[MX.sl['X412'][0] + 6] = 1.0          # x part of X_{alpha=3, i=0}
M2x, _ = vector_masses(MX, phx, g4v, gLv, gRv)
evx = np.sort(np.linalg.eigvalsh(M2x)); nzx = evx[evx > 1e-12]
check('K1d control: (4,1,2) nu-line vacuum gives M_WR = gR w/2, M_X = g4 w/2, M_Zp^2 = w^2(gR^2/4 + 3 g4^2/8) (engine composite)',
      int(np.sum(np.abs(nzx - gRv ** 2 / 4) < 1e-10)) == 2 and int(np.sum(np.abs(nzx - g4v ** 2 / 4) < 1e-10)) == 6
      and int(np.sum(np.abs(nzx - (gRv ** 2 / 4 + 3 * g4v ** 2 / 8)) < 1e-10)) == 1)

# =====================================================================================================================
say('\n==== (2) Y2 per component and the one-loop Yukawa betas ====')
Y2R = np.diag(Y2F(M.yukawas(f=1.0))).real
Y2L = np.diag(Y2F(M.yukawas(fL=1.0))).real
Y2D_t = np.diag(Y2F(M.yukawas(yt=1.0))).real
Y2D_n = np.diag(Y2F(M.yukawas(yn=1.0))).real
say('  Y2(F) is diagonal: offdiag max %.1e' % np.max(np.abs(Y2F(M.yukawas(f=.7, fL=.3, yt=.5, yn=.9))
                                                        - np.diag(np.diag(Y2F(M.yukawas(f=.7, fL=.3, yt=.5, yn=.9)))))))
say('  %-9s %14s %14s %10s %10s   (Y2 from Delta_R per f_eng^2 | from Delta_L per f_L^2 | Dirac per y_t^2 | per y_nu^2)'
    % ('fermion', 'Delta_R', 'Delta_L', 'y_t^2', 'y_nu^2'))
for i in range(16):
    say('  %-9s %14.12f %14.12f %10.6f %10.6f' % (FLABELS[i], Y2R[i], Y2L[i], Y2D_t[i], Y2D_n[i]))
check('K2a Y2(u^c) = Y2(nu^c) = Y2(any F^c) = 15/2 f_eng^2 = (30/8) f_Delta^2 (Schur), to 1e-12',
      np.max(np.abs(Y2R[8:] - 7.5)) < 1e-12 and np.max(np.abs(Y2R[:8])) < 1e-15,
      'max dev %.1e ; Y2(u^c) - Y2(nu^c) = %.1e' % (np.max(np.abs(Y2R[8:] - 7.5)), Y2R[UC(0)] - Y2R[NUC]))
check('K2b Delta_L: Y2(Q) = Y2(L) = 15/2 f_L^2 on all of F, 0 on F^c', np.max(np.abs(Y2L[:8] - 7.5)) < 1e-12
      and np.max(np.abs(Y2L[8:])) < 1e-15)

NAMES = ['f', 'fL', 'yt', 'yn', 'g4', 'gL', 'gR']
MONO = {'f^2': lambda v: v['f'] ** 2, 'fL^2': lambda v: v['fL'] ** 2, 'yt^2': lambda v: v['yt'] ** 2,
        'yn^2': lambda v: v['yn'] ** 2, 'f fL': lambda v: v['f'] * v['fL'], 'f yt': lambda v: v['f'] * v['yt'],
        'f yn': lambda v: v['f'] * v['yn'], 'fL yt': lambda v: v['fL'] * v['yt'], 'fL yn': lambda v: v['fL'] * v['yn'],
        'yt yn': lambda v: v['yt'] * v['yn'], 'g4^2': lambda v: v['g4'] ** 2, 'gL^2': lambda v: v['gL'] ** 2,
        'gR^2': lambda v: v['gR'] ** 2}


def coupling_defs(Mdl):
    """(real scalar index, i, j, normalisation) with coupling = norm * Y^a_ij."""
    d = {}
    k0x = Mdl.ridx('Phi', 0, 'x')
    d['yt'] = (k0x, Q(0, 0), UC(0), SQ2)
    d['yn'] = (k0x, Lf(0), NUC, SQ2)
    if 'DR' in Mdl.blocks or 'S' in Mdl.blocks or 'DR0' in Mdl.blocks:
        b = [x for x in ('DR', 'S', 'DR0') if x in Mdl.blocks][0]
        d['f'] = (Mdl.ridx(b, Mdl.i0R, 'x'), NUC, NUC, 1.0)
        if b == 'DR':
            lab = Mdl.labR
            d['f_uu'] = (Mdl.ridx('DR', lab.index(((0, 0), (0, 0))), 'x'), UC(0), UC(0), 1.0)
            d['f_dd'] = (Mdl.ridx('DR', lab.index(((0, 0), (1, 1))), 'x'), DC(0), DC(0), 1.0)
            d['f_ee'] = (Mdl.ridx('DR', lab.index(((3, 3), (1, 1))), 'x'), EC, EC, 1.0)
            d['f_unu'] = (Mdl.ridx('DR', lab.index(((0, 3), (0, 0))), 'x'), UC(0), NUC, 2.0)
    if 'DL' in Mdl.blocks:
        d['fL'] = (Mdl.ridx('DL', Mdl.i0L, 'x'), NUL, NUL, 1.0)
    return d


def beta_coeffs(blocks, use_fL):
    Mdl = Model(blocks)
    defs = coupling_defs(Mdl)
    out = {}
    for cname, (a, i, j, norm) in defs.items():
        for piece in ('legs', 'vert', 'wf', 'gauge', 'total'):
            def fun(v, a=a, i=i, j=j, norm=norm, piece=piece):
                Y = Mdl.yukawas(f=v['f'], fL=(v['fL'] if use_fL else 0.0), yt=v['yt'], yn=v['yn'])
                C2 = C2F_total(Mdl.fg, v['g4'], v['gL'], v['gR'])
                P = beta_Y_parts(Y, a, C2)
                val = (P['legs'] + P['vert'] + P['wf'] + P['gauge'])[i, j] if piece == 'total' else P[piece][i, j]
                return float(np.real(val / Y[a][i, j]))
            c, rel = fit_monomials(fun, NAMES, MONO)
            out[(cname, piece)] = ({k: v for k, v in c.items() if abs(v) > 1e-9}, rel)
    return out, Mdl


def fmt(c):
    return ' '.join('%+.10g %s' % (v, k) for k, v in c.items()) if c else '0'


VARIANTS = [('SINGLET control: Phi + real s only (the engine)', ('Phi', 'S'), False),
            ('delta^0 complex only (s + pseudoscalar)', ('Phi', 'DR0'), False),
            ('VARIANT R: Phi + Delta_R (Delta_L Yukawa-free/absent)', ('Phi', 'DR'), False),
            ('VARIANT P: Phi + Delta_R + Delta_L, f_L couples', ('Phi', 'DR', 'DL'), True)]
RES = {}
for (lab, blocks, use_fL) in VARIANTS:
    say('\n  -- %s --  (16pi^2 beta_X / X; engine units f = f_Delta/sqrt2)' % lab)
    out, Mdl = beta_coeffs(blocks, use_fL)
    RES[blocks] = out
    worst = max(r for (_, r) in out.values())
    for cname in coupling_defs(Mdl):
        say('   %-6s total: %s' % (cname, fmt(out[(cname, 'total')][0])))
        say('   %-6s   legs %s | vertex %s | wf %s | gauge %s' % ('', fmt(out[(cname, 'legs')][0]),
            fmt(out[(cname, 'vert')][0]), fmt(out[(cname, 'wf')][0]), fmt(out[(cname, 'gauge')][0])))
    say('   (max relative fit residual %.1e)' % worst)

def co(blocks, cname, mono, piece='total'):
    return RES[blocks][(cname, piece)][0].get(mono, 0.0)

S, R, P = ('Phi', 'S'), ('Phi', 'DR'), ('Phi', 'DR', 'DL')
eng_yt = {'yt^2': 4.5, 'yn^2': 1.0, 'g4^2': -45 / 4, 'gL^2': -9 / 4, 'gR^2': -9 / 4}
eng_yn = {'yn^2': 2.5, 'yt^2': 3.0, 'f^2': 0.5, 'g4^2': -45 / 4, 'gL^2': -9 / 4, 'gR^2': -9 / 4}
eng_f = {'f^2': 4.0, 'yn^2': 2.0, 'g4^2': -45 / 4, 'gR^2': -4.5}
dev = lambda got, exp: max(abs(got.get(k, 0) - exp.get(k, 0)) for k in set(got) | set(exp))
check('K2c SINGLET control reproduces the engine beta_yt, beta_ynu, beta_f exactly (4 f^2 and 1/2 f^2)',
      dev(RES[S][('yt', 'total')][0], eng_yt) < 1e-9 and dev(RES[S][('yn', 'total')][0], eng_yn) < 1e-9
      and dev(RES[S][('f', 'total')][0], eng_f) < 1e-9,
      'devs %.1e %.1e %.1e' % (dev(RES[S][('yt', 'total')][0], eng_yt), dev(RES[S][('yn', 'total')][0], eng_yn),
                               dev(RES[S][('f', 'total')][0], eng_f)))
cY = co(R, 'f', 'f^2') / 2.0
check('K2d critic c_Y = 4.25 (beta_{f_Delta} self term in f_Delta units) = engine-unit self coefficient 8.5 / 2',
      abs(cY - 4.25) < 1e-9, 'c_Y = %.12f ; engine f^2 coefficient %.12f' % (cY, co(R, 'f', 'f^2')))
say('\n  COVARIANT REPLACEMENTS (engine units, 16pi^2 beta / coupling), read off the fits above:')
for (lab, blk_) in (('R', R), ('P', P)):
    say('   variant %s: beta_yt  f^2: %+.10g  fL^2: %+.10g   (engine: 0)' % (lab, co(blk_, 'yt', 'f^2'), co(blk_, 'yt', 'fL^2')))
    say('   variant %s: beta_ynu f^2: %+.10g  fL^2: %+.10g   (engine: +0.5 f^2)' % (lab, co(blk_, 'yn', 'f^2'), co(blk_, 'yn', 'fL^2')))
    say('   variant %s: beta_f   f^2: %+.10g  yn^2: %+.10g  (engine: +4 f^2, +2 yn^2)' % (lab, co(blk_, 'f', 'f^2'), co(blk_, 'f', 'yn^2')))
say('   variant P: beta_fL  fL^2: %+.10g  yn^2: %+.10g  yt^2: %+.10g  g4^2: %+.6g gL^2: %+.6g gR^2: %+.6g'
    % tuple(co(P, 'fL', m) for m in ('fL^2', 'yn^2', 'yt^2', 'g4^2', 'gL^2', 'gR^2')))

# splitting of the Delta_R component couplings by the non-covariant Dirac sector, at the covariant point
say('\n  Non-universality induced by the reduced Dirac sector (at a PS-covariant point, one loop):')
for (lab, blocks, use_fL) in VARIANTS[2:]:
    Mdl = Model(blocks)
    idxD = [Mdl.sl[b] for b in ('DR', 'DL') if b in Mdl.blocks]

    def rate(v, i, j, Mdl=Mdl, use_fL=use_fL, which='DR'):
        Y = Mdl.yukawas(f=v['f'], fL=(v['fL'] if use_fL else 0.0), yt=v['yt'], yn=v['yn'])
        C2 = C2F_total(Mdl.fg, v['g4'], v['gL'], v['gR'])
        s0, s1, _, _ = Mdl.sl[which]
        Yb = Y[s0:s1]
        dY = np.array([sum(beta_Y_parts(Y, a, C2).values()) for a in range(s0, s1)])
        Y2 = np.einsum('aji,ajk->ik', Yb.conj(), Yb)
        dY2 = np.einsum('aji,ajk->ik', dY.conj(), Yb) + np.einsum('aji,ajk->ik', Yb.conj(), dY)
        return float(np.real(dY2[i, i] / Y2[i, i] - dY2[j, j] / Y2[j, j]))
    c1, r1 = fit_monomials(lambda v: rate(v, UC(0), NUC), NAMES, MONO, npts=26)
    say('   %s: 16pi^2 d/dt ln[Y2_DR(u^c)/Y2_DR(nu^c)] = %s   (res %.1e)' % (lab[:9], fmt({k: v for k, v in c1.items() if abs(v) > 1e-9}), r1))
    c2, r2 = fit_monomials(lambda v: rate(v, DC(0), NUC), NAMES, MONO, npts=26)
    say('   %s: 16pi^2 d/dt ln[Y2_DR(d^c)/Y2_DR(nu^c)] = %s   (res %.1e)' % (lab[:9], fmt({k: v for k, v in c2.items() if abs(v) > 1e-9}), r2))
    if 'DL' in blocks:
        c3, r3 = fit_monomials(lambda v: rate(v, Q(0, 0), NUL, which='DL'), NAMES, MONO, npts=26)
        say('   %s: 16pi^2 d/dt ln[Y2_DL(Q)/Y2_DL(nu_L)]   = %s   (res %.1e)' % (lab[:9], fmt({k: v for k, v in c3.items() if abs(v) > 1e-9}), r3))

# =====================================================================================================================
say('\n==== (3) the f-dependent terms of the quartic betas ====')
for (lab, blocks) in (('SINGLET', ('Phi', 'S')), ('VARIANT R', ('Phi', 'DR')), ('VARIANT P', ('Phi', 'DR', 'DL'))):
    Mdl = Model(blocks)
    b = [x for x in ('S', 'DR') if x in blocks][0]
    s = Mdl.ridx(b, Mdl.i0R, 'x')
    kx = [Mdl.ridx('Phi', c, 'x') for c in (0, 2)] + [Mdl.ridx('Phi', c, 'y') for c in (0, 2)]
    fv, ytv, ynv, fLv = 0.9, 0.55, 0.8, (0.9 if 'DL' in blocks else 0.0)
    Y = Mdl.yukawas(f=fv, fL=fLv, yt=ytv, yn=ynv)
    Y2s = Y2S(Y)
    off = float(np.max(np.abs(np.delete(Y2s[s], s))))
    Hssss = H_elem(Y, s, s, s, s)
    Hsskk = [H_elem(Y, s, s, k, k) for k in kx]
    Hkkkk = H_elem(Y, kx[0], kx[0], kx[0], kx[0])
    say('  %-9s 2kY2(S)_ss = %.12f (f^2 = %.12f), max offdiag %.1e ; 2kY2(S)_hh = %.12f (3yt^2+yn^2 = %.12f)'
        % (lab, Y2s[s, s], fv ** 2, off, Y2s[kx[0], kx[0]], 3 * ytv ** 2 + ynv ** 2))
    say('  %-9s -8k H_ssss/6 = %.12f (-4 f^4 = %.12f) ; -8k H_sskk/2 = %s (-4 f^2 yn^2 = %.12f) ; -8k H_kkkk/6 = %.12f '
        '(-6yt^4 - 2yn^4 = %.12f)' % (lab, -4 * Hssss / 6, -4 * fv ** 4, np.round([-4 * h / 2 for h in Hsskk], 12),
                                      -4 * fv ** 2 * ynv ** 2, -4 * Hkkkk / 6, -6 * ytv ** 4 - 2 * ynv ** 4))
    OK['K3 %s' % lab] = bool(abs(Y2s[s, s] - fv ** 2) < 1e-12 and off < 1e-14 and abs(-4 * Hssss / 6 + 4 * fv ** 4) < 1e-12
                             and max(abs(-2 * h + 4 * fv ** 2 * ynv ** 2) for h in Hsskk) < 1e-12
                             and abs(-4 * Hkkkk / 6 + 6 * ytv ** 4 + 2 * ynv ** 4) < 1e-12)
    say('  [%s] K3 %s: ls*4f^2, lhs*2f^2 (legs), -4f^4, -4f^2yn^2 (boxes), h terms: engine values' %
        ('PASS' if OK['K3 %s' % lab] else 'FAIL', lab))

# =====================================================================================================================
say('\n==== (4) two-loop gauge-beta Yukawa trace (1/d(G_a)) Tr[C2_a(F) sum_b Y^b Y^b+] ====')
MN4 = {'f^2': MONO['f^2'], 'fL^2': MONO['fL^2'], 'yt^2': MONO['yt^2'], 'yn^2': MONO['yn^2'], 'f fL': MONO['f fL']}
TR = {}
for (lab, blocks, use_fL) in [VARIANTS[0], VARIANTS[2], VARIANTS[3]]:
    Mdl = Model(blocks)
    row = []
    for g in GROUPS:
        c, rel = fit_monomials(lambda v, g=g: two_loop_trace(Mdl.yukawas(f=v['f'], fL=(v['fL'] if use_fL else 0),
                                                                          yt=v['yt'], yn=v['yn']), Mdl.fg, g),
                               ['f', 'fL', 'yt', 'yn'], MN4, npts=20)
        row.append({k: v for k, v in c.items() if abs(v) > 1e-10})
        TR[(blocks, g)] = row[-1]
    say('  %-50s SU(4): %s | SU(2)_L: %s | SU(2)_R: %s' % (lab, fmt(row[0]), fmt(row[1]), fmt(row[2])))
check('K4a Dirac part = engine PS_YUK2 (3/2 yt^2 + 1/2 yn^2 in every factor)',
      all(abs(TR[(('Phi', 'S'), g)].get('yt^2', 0) - 1.5) < 1e-10 and abs(TR[(('Phi', 'S'), g)].get('yn^2', 0) - 0.5) < 1e-10
          for g in GROUPS))
check('K4b singlet f part = engine yuk2_f (F/8, 0, F/4)', abs(TR[(S, '4')].get('f^2', 0) - 1 / 8) < 1e-10
      and abs(TR[(S, 'L')].get('f^2', 0)) < 1e-10 and abs(TR[(S, 'R')].get('f^2', 0) - 1 / 4) < 1e-10)

# =====================================================================================================================
say('\n==== (5) gauge data of the radial mode: C2(s), boxes a44, a4R, aRR (16pi^2 beta_lam_s), hRR (beta_lam_hs) ====')


def radial_data(blocks, carrier, s_comp, part_idx=None):
    Mdl = Model(blocks)
    rg = Mdl.rgens
    s = Mdl.ridx(carrier, s_comp, 'x') if part_idx is None else Mdl.sl[carrier][0] + part_idx
    ks = [Mdl.ridx('Phi', c, p) for c in (0, 2) for p in ('x', 'y')]
    d = dict(c4s=casimir_S(rg, '4', s), cRs=casimir_S(rg, 'R', s), cLs=casimir_S(rg, 'L', s))
    d['a44'] = box_elem(rg, [('4', '4')], s, s, s, s) / 6
    d['a4R'] = box_elem(rg, [('4', 'R'), ('R', '4')], s, s, s, s) / 6
    d['aRR'] = box_elem(rg, [('R', 'R')], s, s, s, s) / 6
    d['other_s4'] = sum(abs(box_elem(rg, [pg], s, s, s, s)) for pg in [('L', 'L'), ('4', 'L'), ('L', '4'), ('L', 'R'), ('R', 'L')])
    hh = [box_elem(rg, [('R', 'R')], s, s, k, k) / 2 for k in ks]
    d['hRR'] = hh[0]; d['hRR_spread'] = max(hh) - min(hh)
    d['h_other'] = sum(abs(box_elem(rg, [pg], s, s, ks[0], ks[0])) for pg in
                       [('4', '4'), ('L', 'L'), ('4', 'R'), ('R', '4'), ('L', 'R'), ('R', 'L'), ('4', 'L'), ('L', '4')])
    k = ks[0]
    d['boxh_LL'] = box_elem(rg, [('L', 'L')], k, k, k, k) / 6
    d['boxh_RR'] = box_elem(rg, [('R', 'R')], k, k, k, k) / 6
    d['boxh_LR'] = box_elem(rg, [('L', 'R'), ('R', 'L')], k, k, k, k) / 6
    return d, Mdl, s

comp, _, _ = radial_data(('Phi', 'X412'), 'X412', None, part_idx=6)
gen, Mg, sg = radial_data(('Phi', 'DR'), 'DR', M.i0R)
genL, MgL, sgL = radial_data(('Phi', 'DR', 'DL'), 'DR', M.i0R)
for (lab, d) in (('(4,1,2) composite', comp), ('(10,1,3) Delta_R', gen), ('(10,1,3) with Delta_L present', genL)):
    say('  %-30s c4s %.10f cRs %.10f cLs %.1g | a44 %.10f a4R %.10f aRR %.10f (other %.1e) | hRR %.10f (spread %.1e, '
        'other %.1e) | box_h LL %.6f RR %.6f LR %.6f' % (lab, d['c4s'], d['cRs'], d['cLs'], d['a44'], d['a4R'], d['aRR'],
                                                        d['other_s4'], d['hRR'], d['hRR_spread'], d['h_other'],
                                                        d['boxh_LL'], d['boxh_RR'], d['boxh_LR']))
import pt_engine as E        # scripts/ on sys.path below; startup() is NOT called
EC_ = E.CONTENTS
keys = ('c4s', 'cRs', 'a44', 'a4R', 'aRR', 'hRR')
dcomp = max(abs(comp[k] - EC_['composite'][k]) for k in keys)
dgen = max(abs(gen[k] - EC_['general'][k]) for k in keys)
dgenL = max(abs(genL[k] - gen[k]) for k in keys)
check('K5a control: (4,1,2) radial data = engine CONTENTS["composite"] (15/8, 3/4, 99/32, 9/8, 9/8, 9/8)', dcomp < 1e-10,
      'max dev %.1e' % dcomp)
check('K5b (10,1,3) delta^0 radial data = engine CONTENTS["general"] (4.5, 2, 45/2, 18, 9, 3)', dgen < 1e-10,
      'max dev %.1e' % dgen)
check('K5c Delta_L present changes none of them', dgenL < 1e-12, 'max dev %.1e' % dgenL)
check('K5d engine box_h = 3/8[2gL^4 + 2gR^4 + (gL^2+gR^2)^2] = 9/8 gL^4 + 9/8 gR^4 + 3/4 gL^2 gR^2 from the bidoublet',
      abs(gen['boxh_LL'] - 9 / 8) < 1e-10 and abs(gen['boxh_RR'] - 9 / 8) < 1e-10 and abs(gen['boxh_LR'] - 3 / 4) < 1e-10)
# info: the Delta_R - Delta_L portal box (absent from the engine's reduced scalar sector, as X_L's was in Test M)
ell = MgL.ridx('DL', MgL.i0L, 'x')
portal = {pg: box_elem(MgL.rgens, [pg], sgL, sgL, ell, ell) / 2 for pg in [('4', '4')]}
say('  info: 3A(s,s,l,l)/2 with l = sqrt2 Re delta_L^0 (the coefficient of g4^4 in 16pi^2 beta of a portal '
    '(lam_sl/2) s^2 l^2): %.10f' % portal[('4', '4')])

# =====================================================================================================================
say('\n==== (6) one-loop and two-loop b coefficients from pt_engine.ps_gauge_coeffs ====')
LD = [('1', '2', '2', 1), ('10', '1', '3', 1), ('10', '3', '1', 1), ('1', '1', '3', 0.5), ('1', '3', '1', 0.5)]
LD0 = [('1', '2', '2', 1), ('10', '1', '3', 1), ('10', '3', '1', 1)]
LRT = [('1', '2', '2', 1), ('4', '1', '2', 1), ('4', '2', '1', 1), ('1', '1', '3', 0.5), ('1', '3', '1', 0.5)]
for (lab, sc) in (('LD', LD), ('LD0', LD0), ('LRT (Test M)', LRT)):
    b, bab = E.ps_gauge_coeffs(E.FERMIONS_PS, sc)
    say('  %-13s b = %s   b_ab =\n%s' % (lab, np.array2string(b, precision=12), np.array2string(bab, precision=10)))
    if lab == 'LD':
        check('K6a LD one-loop b = (-14/3, 4, 4)', np.max(np.abs(b - np.array([-14 / 3, 4, 4]))) < 1e-12)
        symLD = max(abs(bab[1, 1] - bab[2, 2]), abs(bab[1, 0] - bab[2, 0]), abs(bab[0, 1] - bab[0, 2]), abs(bab[1, 2] - bab[2, 1]))
        check('K6b LD two-loop L/R symmetric (parity keeps gL = gR)', symLD < 1e-12, '%.1e' % symLD)
    if lab == 'LD0':
        check('K6c LD0 one-loop b = (-14/3, 11/3, 11/3)', np.max(np.abs(b - np.array([-14 / 3, 11 / 3, 11 / 3]))) < 1e-12)
    if lab.startswith('LRT'):
        check('K6d LRT one-loop b = (-10, -2, -2) (K-M3)', np.max(np.abs(b - np.array([-10, -2, -2]))) < 1e-12)

# =====================================================================================================================
say('\n==== (7) what the Test M code path takes from CONTENTS["composite"] under jl_common.swap_content ====')
import jl_common as J        # imports pl_common (which rebinds E.upper_start in THIS process only); no startup() called
with J.swap_content(LD) as nl:
    say('  inside swap_content(LD): scalars %s ; b %s' % (nl['scalars'], np.round(nl['b'], 10)))
    say('  carried over unchanged from the (4,1,2) entry: ' + ', '.join('%s=%s' % (k, nl[k]) for k in
                                                                        ('s_rep', 'cW', 'c4s', 'cRs', 'a44', 'a4R', 'aRR', 'hRR')))
    check('K7 swap_content replaces only scalars/b/bab: the (4,1,2) carrier data survive (must be rebound by Test LD)',
          nl['cW'] == 0.5 and nl['s_rep'] == ('4', '1', '2') and nl['a44'] == 99 / 32)

say('\nSUMMARY: %d checks, %d pass, failing: %s' % (len(OK), sum(OK.values()), [k for k, v in OK.items() if not v]))
