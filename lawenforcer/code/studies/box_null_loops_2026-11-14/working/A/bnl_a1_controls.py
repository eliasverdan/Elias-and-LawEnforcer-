"""bnl_a1_controls.py -- Test BNL, Agent A, item A1 (controls, before the decisive run).
Part 1: one-family limit: the leading-log coefficients of P2's loop table (P2_qft.md l.243-254; ST2/p2_t3_ew_output.txt
        l.17-23), computed from the ln mu^2 coefficient of my CW Hessian (+ Landau-gauge legs), in P2's arena (H + the
        complex colour-singlet bidoublet, one family) and P2's normalisation (g^2 = 0.28, c_D = g, y_M = sqrt8 g,
        phi_w = |qH| = sqrt2); then the same arena in the universal (CCM) normalisation c_D = sqrt2 g.
Part 2: II-3F's tree results in F for T0 and Y_nu = 0 (REF_A r4_iv_free_run1_output.txt l.5, l.12): levels and
        couplings of the colour-singlet doublets, exact heat-kernel box (w/Lambda = 0.1, F = seesaw) and the
        leading-order box of the polynomial tree (the one the loop uses).
Part 3: the exact degeneracy in V: box-null space, D1_q and D2_q inside it, gap 0, six textures."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import bnl_lib as L
import bnl_common as C

t0 = time.time()
OUT = {}


def show(k, v):
    OUT[k] = v
    print(k, '=', json.dumps(v, default=float), flush=True)
    (HERE / 'bnl_a1_controls.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')


# ---------------- Part 1 ----------------
bid, tags = [], []
for a in range(2):
    for al in range(2):
        for ph in (1, 1j):
            Cm = np.zeros((2, 2), complex); Cm[a, al] = ph
            bid.append(np.kron(L.I4, Cm) / 2); tags.append(a)
bid = np.array(bid)
up = np.array([i for i, a in enumerate(tags) if a == 0]); dn = np.array([i for i, a in enumerate(tags) if a == 1])
P2_TABLE = dict(scal=(37.1616, 10.5056), vec=(0.4704, 0.4704), ferm=(-1.2544, 0.0), legs=(-5.6448, 0.0),
                total=(30.7328, 10.976), tree=(0.56, 0.0))
for label, cDfac in (('P2 normalisation (c_D = g)', 1.0), ('universal/CCM normalisation (c_D = sqrt2 g)', math.sqrt(2))):
    g = math.sqrt(0.28)
    mod = L.Model(bid, np.eye(1), 1, g, cDfac * g, math.sqrt(8) * g, phi_w=math.sqrt(2))
    beta = mod.beta_LL()
    beta['total'] = beta['scal'] + beta['vec'] + beta['ferm'] + beta['legs']
    beta['tree'] = mod.B
    res = {}
    for k_ in ('tree', 'scal', 'vec', 'ferm', 'legs', 'total'):
        Mx = beta[k_]
        eu = np.linalg.eigvalsh(Mx[np.ix_(up, up)]); ed = np.linalg.eigvalsh(Mx[np.ix_(dn, dn)])
        cross = float(np.max(np.abs(Mx[np.ix_(up, dn)])))
        res[k_] = dict(up=[float(eu.min()), float(eu.max())], down=[float(ed.min()), float(ed.max())], cross_max=cross)
        if cDfac == 1.0:
            ref = P2_TABLE[k_]
            dev = []
            for got, r_ in ((eu, ref[0]), (ed, ref[1])):
                dev.append(float(np.max(np.abs(got - r_))) / max(abs(r_), 1e-12) if abs(r_) > 1e-12 else float(np.max(np.abs(got))))
            res[k_]['P2'] = ref
            res[k_]['max_rel_dev_vs_P2 (abs if P2 = 0)'] = dev
    res['scal split (s-channel lam.M0, t/u-channel T.T)'] = dict(
        up=[float(np.mean(np.linalg.eigvalsh(beta['scal_s'][np.ix_(up, up)]))), float(np.mean(np.linalg.eigvalsh(beta['scal_t'][np.ix_(up, up)])))],
        down=[float(np.mean(np.linalg.eigvalsh(beta['scal_s'][np.ix_(dn, dn)]))), float(np.mean(np.linalg.eigvalsh(beta['scal_t'][np.ix_(dn, dn)])))])
    res['gamma_D (16pi^2), gamma_w'] = [float(np.mean(np.diag(mod.gamD))), mod.gamw]
    res['vector masses^2 (distinct)'] = sorted(set(np.round(mod.vector_masses(), 6)))
    show('Part1 ' + label, res)

# ---------------- Part 2 ----------------
Yu, Yd, Ye = C.base_yukawas()
tex = dict(C.textures())
Fs = np.diag([0.01, 0.1, 1.0]).astype(complex)
REF = {'T0': [-1.601e-14, 3.582e-09, 0.001361, 1.0], 'Ynu=0': [-1.746e-14, 4.758e-09, 4.138e-07, 1.0]}
REFC = {'T0': [(0.0, 0.30463, 0.92289), (0.00398, 0.53957, 0.54075), (0.62209, 0.00347, 0.00346), (0.0065, 0.0, 1e-05)],
        'Ynu=0': [(0.62431, 0.00869, 0.01343), (0.00874, 0.62296, 0.00948), (0.00768, 0.00557, 1.08139), (0, 0, 0)]}
for tname in ('T0', 'Ynu=0'):
    KB = L.orthoK(L.arena_F_mats(Yu, Yd, tex[tname], Ye))
    sec = C.sectors(KB)
    Bh, H0 = C.heat_box(KB, Fs)
    mod = L.Model(KB, Fs, 3, C.Dt.G_R, math.sqrt(2) * C.Dt.G_R, math.sqrt(8) * C.Dt.G_R)
    res = dict(dimF=len(KB), dims={k: len(v) for k, v in sec.items() if k != 'casimir_values'},
               a2_part_is_minus_2_over_pi2_G=float(np.max(np.abs(H0 + 2 / math.pi ** 2 * np.eye(len(KB))))))
    for bname, Bm in (('exact heat-kernel box', Bh), ('LO box of V_tree (loop tree)', mod.B)):
        cs = sec['singlet']
        lmax = float(np.linalg.eigvalsh(cs @ Bm @ cs.T).max())
        lv = C.levels(Bm / lmax, KB, cs, tol=1e-10)
        res[bname] = [dict(level=float('%.4g' % x['level']), mult=x['mult'], ytt=round(x['ytt'], 5), ybb=round(x['ybb'], 5),
                           ytautau=round(x['ytautau'], 5)) for x in lv]
    res['REF_A levels (r4 l.5/l.12)'] = REF[tname]
    res['REF_A couplings'] = REFC[tname]
    show('Part2 F tree ' + tname, res)

# ---------------- Part 3 ----------------
for tname, Ynu in C.textures():
    KB = L.orthoK(L.arena_V_mats(Yu, Yd, Ynu, Ye))
    mod = L.Model(KB, Fs, 3, C.Dt.G_R, math.sqrt(2) * C.Dt.G_R, math.sqrt(8) * C.Dt.G_R)
    sec = C.sectors(KB)
    ev, Z = np.linalg.eigh(mod.B)
    cs = sec['singlet']
    lmax = float(np.linalg.eigvalsh(cs @ mod.B @ cs.T).max())
    null = ev <= 1e-10 * lmax
    QN = Z[:, null]
    Ya, Yb = Yu - Ynu, Yd - Ye
    D1 = np.kron(L.P_Q, np.kron(L.E_UP, Ya) + np.kron(L.E_DN, Yb))
    D2 = np.kron(L.P_Q, np.kron(L.E_UP, Yb) + np.kron(L.E_DN, Ya))
    r = dict(dimV=len(KB), null_real_dim=int(null.sum()))
    for nm, Dq in (('D1q', D1), ('D2q', D2)):
        if np.linalg.norm(Dq) < 1e-14:
            r[nm] = 'zero'; continue
        Dn = Dq / np.linalg.norm(Dq)
        c = L.gram(KB, Dn[None])[:, 0]
        inV = float(np.linalg.norm(np.tensordot(c, KB, axes=1) - Dn))
        outN = float(np.linalg.norm(c - QN @ (QN.T @ c)))
        r[nm] = dict(outside_V=inV, outside_null=outN, box_value=float(c @ mod.B @ c / lmax), couplings=[round(abs(x), 5) for x in C.couplings_of(Dn)])
    # colour-singlet null levels and gap
    lv = C.levels(mod.B / lmax, KB, cs, tol=1e-10)
    r['singlet levels'] = [(float('%.3g' % x['level']), x['mult'], round(x['ytt'], 4), round(x['ybb'], 4)) for x in lv]
    for s_ in ('octet', 'lq76'):
        cc = sec[s_]
        e2 = np.linalg.eigvalsh(cc @ mod.B @ cc.T) / lmax
        r[s_ + ' null dim / dim'] = [int(np.sum(e2 <= 1e-10)), len(cc)]
    show('Part3 V ' + tname, r)
print('DONE %.0f s' % (time.time() - t0), flush=True)
