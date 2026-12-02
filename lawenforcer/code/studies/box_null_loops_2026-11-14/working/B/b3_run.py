"""b3_run.py -- Test BNL, Agent B: boundary one-loop betas of the D5-induced masses on the whole Dirac arena (F or V)
at three families, by the block engine (b_engine.py, validated in b2_controls.py). Saves raw matrices per case to
working/B/b3_cases/<arena>_<texture>_<majorana>.npz and a summary json. No analysis of orderings here
(b3_analyse.py does that from the saved matrices).
usage: python -B b3_run.py ARENA TEX1,TEX2,... MAJ1,MAJ2,...   (ARENA in F, V; MAJ in M1, M2, M3)"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, json, time, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import b_engine as BE
AUD_REF = pathlib.Path(str(_REPO / "code/studies/requirements_audit_2026-11-13/working/REF_A"))
sys.path.insert(0, str(AUD_REF))
import r_data as Dt

CASEDIR = HERE / 'b3_cases'
CASEDIR.mkdir(exist_ok=True)


def majorana(name):
    if name == 'M1':
        return np.diag([0.01, 0.1, 1.0]).astype(complex)
    if name == 'M2':
        return (np.ones((3, 3)) / 3 + np.diag([0.01, 0.02, 0.03])).astype(complex)
    if name == 'M3':           # REFEREE_A r2_box.py l.20-24, verbatim recipe
        rngF = np.random.default_rng(777)
        Zr = rngF.standard_normal((3, 3)) + 1j * rngF.standard_normal((3, 3))
        Qh, Rh = np.linalg.qr(Zr)
        Wh = Qh * (np.diag(Rh) / np.abs(np.diag(Rh)))
        return Wh @ np.diag([0.03, 0.2, 0.9]) @ Wh.T
    raise ValueError(name)


def closed_box_LO(Kc, Fmat):
    U, s, Vh = np.linalg.svd(Fmat)
    P = Vh.conj().T
    rows = [BE.kidx(3, 0, f, 3) for f in range(3)]
    B = np.zeros((len(Kc), len(Kc)))
    for k in range(3):
        v = np.array([P[:, k].conj() @ K[rows, :] for K in Kc])
        B += s[k] ** 2 * np.real(v.conj() @ v.T)
    return B


def p15(K, nf=3):
    """su(4)-traceless colour part (r4_iv_free.p15 in this index order): subtract the colour average from each
    colour-diagonal block."""
    m = 2 * nf
    B = K.reshape(4, m, 4, m).transpose(0, 2, 1, 3).copy()
    avg = sum(B[c, c] for c in range(4)) / 4
    for c in range(4):
        B[c, c] = B[c, c] - avg
    return B.transpose(0, 2, 1, 3).reshape(4 * m, 4 * m)


def run_case(arena, tname, mname, scheme='CCM'):
    t0 = time.time()
    Yu, Yd, Ye = Dt.base_yukawas()
    Ynu = dict(Dt.textures())[tname]
    Kb = BE.arena_F(Yu, Yd, Ynu, Ye) if arena == 'F' else BE.arena_V(Yu, Yd, Ynu, Ye)
    Fm = majorana(mname)
    g = Dt.G_R
    if scheme == 'CCM':
        m = BE.Model(Kb, Fm, 3, g, cK=math.sqrt(2) * g, cM=math.sqrt(8) * g)
    elif scheme == 'P2norm':
        g = math.sqrt(0.28)
        m = BE.Model(Kb, Fm, 3, g, cK=g, cM=math.sqrt(8) * g)
    else:
        raise ValueError(scheme)
    sec = BE.sector_bases(Kb, 3)
    rows = np.vstack([sec['singlet'], sec['octet'], sec['lq76'], sec['lq16']])
    labels = (['S'] * len(sec['singlet']) + ['O'] * len(sec['octet']) + ['T7'] * len(sec['lq76'])
              + ['T1'] * len(sec['lq16']))
    assert rows.shape[0] == m.nD, (rows.shape, m.nD)
    orth = float(np.max(np.abs(rows @ rows.T - np.eye(m.nD))))
    DE = np.zeros((m.nD, m.nS)); DE[:, 72:] = rows
    chk = dict(invariance=float(m.invariance(np.random.default_rng(5))), closure=float(m.closure_residual()),
               GammaY_dev=float(np.max(np.abs(m.GammaY() / (4 * m.g2) - np.eye(m.nS)))), rows_orth=orth)
    res = BE.beta_block(m, DE, verbose=True)
    # tree on the singlets against the LO closed box (conj(F) convention check, matters for complex F)
    nSg = len(sec['singlet'])
    Kc = np.tensordot(sec['singlet'], Kb, axes=1)
    Blo = closed_box_LO(Kc, Fm)
    Mt = res['tree'][:nSg, :nSg]
    chk['tree_vs_closed_LO'] = float(np.max(np.abs(Mt / np.linalg.eigvalsh(Mt).max() - Blo / np.linalg.eigvalsh(Blo).max())))
    # G15 form on the arena (sector basis)
    KE = np.tensordot(rows, Kb, axes=1)
    P15 = np.array([p15(k) for k in KE])
    G15 = np.real(np.einsum('aij,bij->ab', P15.conj(), P15))
    fname = CASEDIR / ('%s_%s_%s%s.npz' % (arena, tname.replace('=', '').replace('#', 'n').replace('.', 'p'), mname,
                                           '' if scheme == 'CCM' else '_' + scheme))
    np.savez_compressed(fname, Kb=Kb, rows=rows, labels=np.array(labels), tree=res['tree'], scal=res['scal'],
                        scal_part1=res['scal_part1'], scal_part2=res['scal_part2'], vec=res['vec'], ferm=res['ferm'],
                        legs=res['legs'], total=res['total'], G15=G15, Fmat=Fm, g=g, scheme=scheme)
    chk['seconds'] = round(time.time() - t0, 1)
    chk['file'] = fname.name
    return chk


if __name__ == '__main__':
    arena = sys.argv[1]
    texs = sys.argv[2].split(',')
    majs = sys.argv[3].split(',')
    scheme = sys.argv[4] if len(sys.argv) > 4 else 'CCM'
    summ_path = HERE / ('b3_run_summary_%s_%s.json' % (arena, scheme))
    summ = json.loads(summ_path.read_text(encoding='utf-8')) if summ_path.exists() else {}
    for t in texs:
        for mj in majs:
            key = '%s|%s|%s' % (arena, t, mj)
            print('CASE', key, flush=True)
            chk = run_case(arena, t, mj, scheme)
            summ[key] = chk
            print('DONE', key, json.dumps(chk), flush=True)
            summ_path.write_text(json.dumps(summ, indent=1), encoding='utf-8')
    print('ALL DONE', flush=True)
