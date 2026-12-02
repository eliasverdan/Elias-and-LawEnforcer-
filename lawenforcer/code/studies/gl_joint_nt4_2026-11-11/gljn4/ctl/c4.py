# Control C4 (before the freeze): the four parity relations (and their inverses) and V o P = V for TIED boundaries,
# with the engine's parity map and with the GL-JN3 referee's own map (rf3_lib.own_parity_matrix); the same for
# opposite-sign partners under the referee's P_(pi/2). Tied boundaries used: point A's stored direction completed,
# and three boundaries with RANDOM coefficients on the four tied vectors (so the statement does not depend on the
# direction). The rule's direction is NOT computed here.
import importlib, time, math
import gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra
for m in (gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra):
    importlib.reload(m)
C4 = gljn4_common; E4 = gljn4_eng; EN = E4.EN; HE = E4.HE; F3 = E4.F3
CODE = C4.code_hashes(); log('code', CODE)
C4.check_sources(C4.ENGINE_SOURCES)
S = R.S; C = S.C; B = S.M.B; NN = E4.NN
out = dict(utc=C4.utc(), code=CODE, seed=C4.CTL_SEED); t0 = time.time()
rng = np.random.default_rng(C4.CTL_SEED)
NP = 120
pts = rng.normal(size=(NP, C.n))
Pown = F3.own_parity_matrix(C); U = F3.pq_matrix(C, math.pi / 2)
img = dict(engine=np.array([C.parity(p) for p in pts]), own=pts @ Pown.T, half=pts @ (Pown @ U).T)
out['map_engine_minus_own'] = float(np.abs(img['engine'] - img['own']).max())
val = lambda X: np.array([B.val(p) for p in X])
V0 = val(pts); VT = {k: val(v) for k, v in img.items()}
log(f"C4: {NP} points; engine parity map minus the referee's own map on the coordinates "
    f"{out['map_engine_minus_own']:.1e}; invariants evaluated [{time.time() - t0:.0f} s]")


def relations(VP, sg):
    rel = {
        '84': ('I_84 o T = %+.1f I_125' % (0.5 * sg), VP[:, 84] - sg * 0.5 * V0[:, 125], VP[:, 84]),
        '85': ('I_85 o T = %+.0f (I_127 - I_128)' % sg, VP[:, 85] - sg * (V0[:, 127] - V0[:, 128]), VP[:, 85]),
        '86': ('I_86 o T = %+.0f I_127' % sg, VP[:, 86] - sg * V0[:, 127], VP[:, 86]),
        '93': ('I_93 o T = %+.0f I_136' % sg, VP[:, 93] - sg * V0[:, 136], VP[:, 93]),
        '125': ('I_125 o T = %+.0f I_84' % (2 * sg), VP[:, 125] - sg * 2 * V0[:, 84], VP[:, 125]),
        '127': ('I_127 o T = %+.0f I_86' % sg, VP[:, 127] - sg * V0[:, 86], VP[:, 127]),
        '128': ('I_128 o T = %+.0f (I_86 - I_85)' % sg, VP[:, 128] - sg * (V0[:, 86] - V0[:, 85]), VP[:, 128]),
        '136': ('I_136 o T = %+.0f I_93' % sg, VP[:, 136] - sg * V0[:, 93], VP[:, 136]),
    }
    return {k: dict(text=t, residual=float(np.abs(dd).max() / np.abs(ref).max())) for k, (t, dd, ref) in rel.items()}


out['relations'] = dict(engine=relations(VT['engine'], 1.0), own=relations(VT['own'], 1.0),
                        half=relations(VT['half'], -1.0))
for mp, rr in out['relations'].items():
    log(f"   relations under the {mp} map: " + '; '.join(f"{v['text']}: {v['residual']:.1e}" for v in rr.values()))
out['relations_ok'] = bool(all(v['residual'] < 1e-10 for rr in out['relations'].values() for v in rr.values()))
# the tied vectors: u_vec against complete, entry by entry
A = EN.point_A(R); p = dict(A['p']); bA = np.array(A['bhat'], float); aA = float(A['a'])
uv = 0.0
for sg in (1.0, -1.0):
    tot = sum(bA[j - NN] * E4.u_vec(j, sg) for j in C4.SRC)
    uv = max(uv, float(np.abs(tot - E4.complete(bA, sg)).max()))
out['u_vec_minus_complete'] = uv
nrm4 = np.linalg.norm(pts, axis=1) ** 4


def inv(c):
    c = np.asarray(c, float); v0 = V0 @ c
    return {k: float(np.abs((VT[k] @ c - v0) / nrm4).max()) for k in VT}


bounds = {}
cn = HE.c0_L1(R, p, None)
bounds['neutral part alone'] = dict(inv=inv(cn), tool=E4.par_res(R, CTX, cn, 1.0))
srcs = [('A direction', aA * bA)]
scale = np.array([abs(aA * bA[j - NN]) for j in C4.SRC])
for i in range(3):
    b = np.zeros(HE.KTOT - NN)
    for j, sc in zip(C4.SRC, scale):
        b[j - NN] = sc * rng.normal()
    srcs.append((f'random coefficients {i}', b))
oks = []
for name, b in srcs:
    ent = dict(b_src=E4.nonzero(b))
    for tag, bb, sg in (('untied', b, 1.0), ('tied', E4.complete(b, 1.0), 1.0), ('opposite', E4.complete(b, -1.0), -1.0)):
        c = HE.c0_L1(R, p, bb)
        ent[tag] = dict(b=E4.nonzero(bb), inv=inv(c), tool=E4.par_res(R, CTX, c, sg))
    ok = bool(ent['tied']['inv']['engine'] < 1e-12 and ent['tied']['inv']['own'] < 1e-12
              and ent['tied']['tool']['dV_max'] < 1e-12 and ent['opposite']['inv']['half'] < 1e-12
              and ent['opposite']['tool']['dV_max'] < 1e-12 and ent['untied']['inv']['engine'] > 1e-8
              and ent['opposite']['inv']['engine'] > 1e-8 and ent['tied']['inv']['half'] > 1e-8
              and sorted(int(k) for k in ent['tied']['b']) == sorted(C4.SRC + C4.PART))
    ent['ok'] = ok; oks.append(ok); bounds[name] = ent
    log(f"   {name}: max |V(T phi) - V(phi)| on the unit sphere (engine P, own P, P_(pi/2)): untied "
        f"{ent['untied']['inv']}; tied {ent['tied']['inv']}; opposite {ent['opposite']['inv']}; the record's tool "
        f"(60 points): tied {ent['tied']['tool']['dV_max']:.2e}, opposite under P_(pi/2) "
        f"{ent['opposite']['tool']['dV_max']:.2e} -> {'PASS' if ok else 'FAIL'}")
out['boundaries'] = bounds
okn = bool(max(bounds['neutral part alone']['inv'].values()) < 1e-12)
out['ok'] = bool(out['relations_ok'] and all(oks) and okn and uv < 1e-15 and out['map_engine_minus_own'] < 1e-12)
out['sec'] = round(time.time() - t0, 1)
log(f"C4: relations {out['relations_ok']}; boundaries {oks}; neutral part {okn}; u_vec against complete {uv:.1e} -> "
    f"CONTROL C4: {'PASS' if out['ok'] else 'FAIL'} [{out['sec']} s]")
C4.dump(C4.OUT / f'C4_run{RUN}.json', out)
