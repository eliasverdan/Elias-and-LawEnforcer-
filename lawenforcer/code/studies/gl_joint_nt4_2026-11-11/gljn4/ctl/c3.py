# Control C3 (before the freeze): GL-HE's rule with its ORIGINAL (untied) columns reproduces point A's stored J
# (4 x 7), E_R6 and direction b_R6 (N/gl_mechanisms_2026-11-06/glhe/out/A.json) to 1e-8 relative. Twice: with the
# response on GL-HE's seven columns, and through gljn4_rule.rule(tied=False), the function the decisive job calls.
# NO tied column is evaluated here.
import importlib, time
import gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra
for m in (gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra):
    importlib.reload(m)
C4 = gljn4_common; E4 = gljn4_eng; RU = gljn4_rule; EN = E4.EN
CODE = C4.code_hashes(); log('code', CODE)
C4.check_sources(C4.ENGINE_SOURCES)
NN = E4.NN
out = dict(utc=C4.utc(), code=CODE); t0 = time.time()
A = C4.load(C4.GLMF / 'glhe' / 'out' / 'A.json')
try:
    setg = RU.ghe_setting(); p = setg['p']
    assert A['JSET'] == RU.JSET
    cols = [E4.u_vec(j, tied=False) for j in RU.JSET]
    rsp = RU.response(R, p, setg['y'], setg['s'], cols)
    ER6 = RU.r6_target(R, p)
    J = rsp['J']; Jst = np.array(A['J'], float); Est = np.array(A['ER6'], float)
    rel = lambda x, y: float(np.abs(np.asarray(x) - np.asarray(y)).max() / np.abs(np.asarray(y)).max())
    idx = [RU.JSET.index(j) for j in RU.SUB]
    b, sv4, rank4, res = RU.solve_direction(J[:, idx], ER6)
    bst = np.array([A['b_R6'][j - NN] for j in RU.SUB])
    sv7 = np.linalg.svd(J, compute_uv=False)
    dev = dict(J=rel(J, Jst), ER6=rel(ER6, Est), b=rel(b, bst), sv7=rel(sv7, A['J_sv']), lin=rsp['lin'] - A['lin'],
               residual=res, residual_stored=A['lstsq_res'])
    log(f"C3: seven columns: |J - J_A| / |J_A| {dev['J']:.2e}; E_R6 {dev['ER6']:.2e}; direction {dev['b']:.2e}; "
        f"singular values (4 x 7) {sv7.tolist()} against {A['J_sv']} ({dev['sv7']:.2e}); linearity {rsp['lin']:.6e} "
        f"against {A['lin']:.6e}; residual {res:.2e}; 4 x 4 block: singular values {sv4.tolist()} rank {rank4} "
        f"[{time.time() - t0:.0f} s]")
    ru = RU.rule(R, sign=1.0, tied=False, log=log)
    dev2 = dict(b=rel(ru['b'], bst), ratio_minus_1=float(np.abs(np.array(ru['ratio_to_A']) - 1).max()),
                J=rel(ru['J'], Jst[:, idx]), ER6=rel(ru['E_R6'], Est), cos_minus_1=ru['cos_angle_to_A'] - 1)
    ok = bool(dev['J'] < 1e-8 and dev['ER6'] < 1e-8 and dev['b'] < 1e-8 and dev['sv7'] < 1e-8 and rank4 == 4
              and res < 1e-12 and abs(dev['lin']) < 1e-8 and dev2['b'] < 1e-8 and dev2['J'] < 1e-8
              and dev2['ER6'] < 1e-8 and ru['ok'] and ru['J_rank'] == 4)
    out.update(setting=setg, J=J.tolist(), ER6=np.asarray(ER6).tolist(), b=b.tolist(), b_stored=bst.tolist(),
               sv7=sv7.tolist(), sv4=sv4.tolist(), rank4=rank4, lin=rsp['lin'], dev=dev, rule_untied=ru,
               dev_rule_untied=dev2, ok=ok)
    log(f"C3: through rule(tied=False): {dev2} -> CONTROL C3: {'PASS' if ok else 'FAIL'} [{time.time() - t0:.0f} s]")
finally:
    EN.restore_setting()
out['sec'] = round(time.time() - t0, 1)
C4.dump(C4.OUT / f'C3_run{RUN}.json', out)
