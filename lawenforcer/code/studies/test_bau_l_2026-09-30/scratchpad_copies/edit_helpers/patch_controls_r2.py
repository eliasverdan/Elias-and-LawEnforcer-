"""Round-2 fixes to baul_controls.py: C1 (d) (ii) records that i P_total anticommutes with J (the J-compatible lift is
unique up to sign); C5 (b) rewritten for the pooled labels (L-II + L-II-U + L-II-Y; V3-L, V-capG, V6-L pooled), TUNE-EDGE,
the Delta <= 5 count, the doublet-content flags and best R_pass."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import pathlib

p = pathlib.Path(str(_REPO / "code/scripts/baul_controls.py"))
s = p.read_text(encoding='utf-8')


def rep(old, new):
    global s
    assert s.count(old) == 1, old[:100]
    s = s.replace(old, new)


# ---- C1 (d) (ii) ------------------------------------------------------------------------------------------------------
rep("""        js.append(dict(uniform=bool(uniform), J2=j2.real, J2res=j2res,
                       JG=bool(np.allclose(Cm @ Gt.conj() @ Ci, Gt)), JP=bool(np.allclose(Cm @ Pt.conj() @ Ci, Pt))))
    okj = any(x['uniform'] and abs(x['J2'] - 1) <= 1e-12 and x['J2res'] <= 1e-12 and x['JG'] and x['JP'] for x in js)""",
    """        js.append(dict(uniform=bool(uniform), J2=j2.real, J2res=j2res,
                       JG=bool(np.allclose(Cm @ Gt.conj() @ Ci, Gt)), JP=bool(np.allclose(Cm @ Pt.conj() @ Ci, Pt)),
                       JiP=bool(np.allclose(Cm @ (1j * Pt).conj() @ Ci, -(1j * Pt)))))
    okj = any(x['uniform'] and abs(x['J2'] - 1) <= 1e-12 and x['J2res'] <= 1e-12 and x['JG'] and x['JP'] and x['JiP']
              for x in js)""")
rep("""        '(g1 g2 g3) Gb = (%+.0f%+.0fi) g0 ; fibre-only lift (g6 g7 g8)^2 = %+.0f ; real structures (J^2, [J, Gamma] = 0, '
        '[J, P_total] = 0): %s -> %s'
        % (acdev, p2.real, p2res, comm, lam.real, lam.imag, ph2.real,
           [(round(x['J2']), x['JG'], x['JP']) for x in js], 'PASS' if okii else 'FAIL'))""",
    """        '(g1 g2 g3) Gb = (%+.0f%+.0fi) g0 ; fibre-only lift (g6 g7 g8)^2 = %+.0f ; real structures (J^2, [J, Gamma] = 0, '
        '[J, P_total] = 0, {J, i P_total} = 0, i.e. the J-compatible lift is unique up to sign and P^2 = -1 is forced): '
        '%s -> %s'
        % (acdev, p2.real, p2res, comm, lam.real, lam.imag, ph2.real,
           [(round(x['J2']), x['JG'], x['JP'], x['JiP']) for x in js], 'PASS' if okii else 'FAIL'))""")

# ---- C5 (b) -----------------------------------------------------------------------------------------------------------
NEW_C5B = '''def c5b():
    """C5 (b): the label logic on hand-made exact records (referee r1 finding 14; r2 findings 1-3, 5 and 8)."""
    checks = []
    Tc = {h: B.HISTORIES[h]['T_c'] for h in ('H1', 'H2')}

    def both(*comps):
        return {'H1': list(comps), 'H2': list(comps)}
    # EW-DOMINATED and CEILING (a card's own labels)
    pa = [_fake(5, 9, 0.6), _fake(5, 9, 0.7)]
    pb = [_fake(5, 9, 0.6), _fake(5, 9, 0.3)]
    pc = [_fake(5, 9, 0.96), _fake(5, 9, 0.9 * L.VT_CEIL / L.VT_EW + 1e-6)]
    va = L.card_verdict('X', _fake_job('PASS', pa), _fake_job('PASS', pa))
    vb = L.card_verdict('X', _fake_job('PASS', pb), _fake_job('FAIL', [_fake(0.01, 0.02, 0.5)]))
    vc = L.card_verdict('X', _fake_job('PASS', pc), _fake_job('PASS', pc))
    checks.append(('EW-DOMINATED true', va['ew_dominated'] is True))
    checks.append(('EW-DOMINATED false (mixed)', vb['ew_dominated'] is False))
    checks.append(('CEILING true (y_t > 2 or |vt| >= 0.9 vt_ceil)', vc['ceiling'] is True))
    checks.append(('CEILING false (interior pass)', va['ceiling'] is False))
    # TUNE-EDGE and the Delta <= 5 count (r2 finding 3)
    pe = [_fake(5, 9, 0.4, Delta=9.5), _fake(5, 9, 0.5, Delta=9.99)]
    pf = [_fake(5, 9, 0.4, Delta=9.5), _fake(5, 9, 0.5, Delta=4.0)]
    ve = L.card_verdict('X', _fake_job('PASS', pe), _fake_job('PASS', pe))
    vf = L.card_verdict('X', _fake_job('PASS', pf), _fake_job('PASS', pe))
    checks.append(('TUNE-EDGE true (every strict pass has Delta > 9)', ve['tune_edge'] is True))
    checks.append(('TUNE-EDGE false (a strict pass with Delta <= 9)', vf['tune_edge'] is False))
    checks.append(('count of strict passes with Delta <= 5', vf['strict']['H1']['n_delta_le_5'] == 1 and
                   ve['strict']['H1']['n_delta_le_5'] == 0 and ve['strict']['H1']['n_tune_edge'] == 2))
    # MARGINAL over two PASS histories
    vm1 = L.card_verdict('X', _fake_job('PASS', pa, marginal=True), _fake_job('PASS', pa, marginal=True))
    vm2 = L.card_verdict('X', _fake_job('PASS', pa, marginal=True), _fake_job('PASS', pa, marginal=False))
    checks.append(('MARGINAL when both PASS histories are marginal', vm1['marginal'] is True))
    checks.append(('not MARGINAL when one PASS history is not', vm2['marginal'] is False))
    # RV-YT1 of a card
    lab, dg, rs = L.label_yt1(dict(exact=[_fake(5, 9, 0.9)], stats=[]))
    checks.append(('RV-YT1 THEORY-LIMITED with yt first, no near-miss', lab == 'THEORY-LIMITED' and rs[:1] == ['yt']
                   and 'near-miss' not in rs))
    lab2, dg2, rs2 = L.label_yt1(dict(exact=[_fake(5, 9, 0.5)], stats=[]))
    checks.append(('RV-YT1 PASS at y_t^PS <= 1', lab2 == 'PASS'))
    # the L-II union: L-II + L-II-U + L-II-Y (r2 finding 1)
    lii = _fake_job('FINE-TUNED-ONLY', [_fake(5, 9, 0.9, Delta=30.0)])
    liu = _fake_job('PASS', [_fake(3, 6, 0.4, Delta=4.0)])
    liu_f = _fake_job('FAIL', [_fake(0.01, 0.02, 0.4, Delta=4.0)])
    liy_p = _fake_job('PASS', [_fake(3, 6, 0.7, Delta=6.0)])
    liy_f = _fake_job('FAIL', [_fake(0.01, 0.02, 0.5)])
    un = L.pooled_verdict(both(('L-II', lii), ('L-II-U', liu), ('L-II-Y', liy_f)), Tc)
    checks.append(('L-II union PASS from the untuned sub-scan', un['label']['primary'] == 'PASS'))
    uy = L.pooled_verdict(both(('L-II', lii), ('L-II-U', liu_f), ('L-II-Y', liy_p)), Tc)
    checks.append(('L-II union PASS from L-II-Y alone, with RV-YT1 PASS (never better than the union)',
                   uy['label']['primary'] == 'PASS' and uy['label_RV_YT1']['primary'] == 'PASS'
                   and {r['card'] for r in uy['strict_records']['H1']} == {'L-II-Y'}))
    un2 = L.pooled_verdict({'H1': [('L-II', _fake_job('FAIL', [_fake(0.01, 0.02, 0.5)])), ('L-II-U', _fake_job('EMPTY', [])),
                                   ('L-II-Y', _fake_job('EMPTY', []))],
                            'H2': [('L-II', _fake_job('FAIL', [_fake(0.01, 0.02, 0.5)])),
                                   ('L-II-U', _fake_job('FAIL', [_fake(0.01, 0.02, 0.3)])),
                                   ('L-II-Y', _fake_job('FAIL', [_fake(0.01, 0.02, 0.2)]))]}, Tc)
    checks.append(('union FAIL from FAIL and EMPTY components', un2['label']['H1'] == 'FAIL' and
                   un2['label']['primary'] == 'FAIL'))
    # RV-YT1 over the union: THEORY-LIMITED with 'yt' first when only y_t^PS > 1 passes exist
    lii_hi = _fake_job('PASS', [_fake(5, 9, 0.9)])
    liu_hi = _fake_job('PASS', [_fake(5, 9, 0.85)])
    liy_tl = _fake_job('THEORY-LIMITED', [_fake(0.5, 2, 0.5)], reasons=['configuration'])
    ry = L.pooled_verdict(both(('L-II', lii_hi), ('L-II-U', liu_hi), ('L-II-Y', liy_tl)), Tc)
    checks.append(('RV-YT1 of the union THEORY-LIMITED with yt first, no near-miss', ry['label']['primary'] == 'PASS'
                   and ry['label_RV_YT1']['H1'] == 'THEORY-LIMITED' and ry['RV_YT1_reasons']['H1'][:1] == ['yt']
                   and 'near-miss' not in ry['RV_YT1_reasons']['H1']))
    # pooled labels (r2 finding 2): the card's own label is recorded as a component
    v3own = _fake_job('FINE-TUNED-ONLY', [_fake(5, 9, 0.6, Delta=40.0)])
    pv3 = L.pooled_verdict(both(('V3-L', v3own), ('L-II', lii), ('L-II-U', liu), ('L-II-Y', liy_f)), Tc)
    checks.append(('V3-L pooled PASS from the L-II union, own label recorded', pv3['label']['primary'] == 'PASS'
                   and pv3['components']['V3-L']['H1'] == 'FINE-TUNED-ONLY'))
    ep = _fake(4, 8, 0.3, sgn=+1, cls=9)
    ep['thvt'] = 0.0
    pv6 = L.pooled_verdict(both(('V6-L', _fake_job('FAIL', [_fake(0.01, 0.02, 0.5, sgn=0)])),
                                ('L-II', _fake_job('FAIL', [_fake(0.01, 0.02, 0.5)])), ('L-II-U', liu_f),
                                ('L-II-Y', liy_f), ('L-II+', _fake_job('PASS', [ep]))), Tc, kind='C')
    checks.append(('V6-L pooled PASS from L-II+ alone', pv6['label']['primary'] == 'PASS'
                   and {r['card'] for r in pv6['strict_records']['H2']} == {'L-II+'} and pv6['strict']['H1']['vt'] is None))
    # the doublet-content label: parity and flags (r2 finding 8 (b))
    d1 = L.doublet_content(dict(label=dict(primary='FAIL')), dict(label=dict(primary='PASS')))
    d2 = L.doublet_content(dict(label=dict(primary='PASS')), dict(label=dict(primary='THEORY-LIMITED')))
    d3 = L.doublet_content(dict(label=dict(primary='PASS')), dict(label=dict(primary='PASS')))
    checks.append(('doublet content PASS under P o Z2^L', d1['label'] == 'PASS' and d1['parity'] == L.PARITY['L-II+']))
    checks.append(('doublet content PASS under P', d2['label'] == 'PASS' and d2['parity'] == L.PARITY['L-II']))
    checks.append(('doublet content PASS under both', d3['label'] == 'PASS' and d3['parity'] == 'both'))
    d4 = L.doublet_content(vc, dict(label=dict(primary='THEORY-LIMITED')))
    d5 = L.doublet_content(vc, va)
    checks.append(('doublet-content flags: those of the card that gives it; under both, those both carry',
                   d4['ceiling'] is True and d5['ceiling'] is False and d5['parity'] == 'both'))
    # best R_pass (r2 finding 5)
    t1 = _fake(3.0, 5.0, 0.5)
    t1['R_core_lo'] = 0.01                                       # tail dominated: R_pass 0.02
    t2 = _fake(8.0, 9.0, 0.5, DL2=True)                          # DL2: excluded
    t3 = _fake(7.0, 9.0, 0.5, Delta=30.0)                        # TUNED: excluded
    t4 = _fake(9.0, 9.5, 0.5, hier=False)                        # not HIERARCHICAL: excluded
    t5 = _fake(0.7, 2.0, 0.5)                                    # R_pass 0.7
    checks.append(('best R_pass = min(R_lo, 2 R_core_lo) at accepted, non-DL2, hierarchical, untuned points',
                   abs(L.best_r_pass([t1, t2, t3, t4, t5]) - 0.7) < 1e-15 and abs(L.best_r_pass([t1]) - 0.02) < 1e-15
                   and L.best_r_pass([t2, t3, t4]) is None))

    # card F-L counts, with a non-reproduced and a not-evaluated row
    def row(inside_L, passes, strict, yt1, reproduced=True):
        d = L.doublet_of((0.9 if inside_L else 0.99) * L.VT_EW)
        return dict(evaluated=True, reproduced=reproduced, doublet=d, passes_L=passes and inside_L,
                    strict_L=strict and inside_L, passes_yt1=yt1 and passes and inside_L)
    rows = [row(True, True, True, False), row(True, True, False, False), row(False, True, True, False),
            row(True, True, True, False, reproduced=False), dict(evaluated=False)]
    cnt = L.fl_counts(rows)
    checks.append(('F-L counts', cnt == dict(n=5, not_reproduced=1, not_evaluated=1, inside_edge=3, inside_L=2, passes=2,
                                            strict=1, passes_RV_YT1=0)))
    # strict ranges of the complex card record |vt| and arg vt (r1 finding 6)
    e6 = _fake(5, 9, 0.5, sgn=0)
    e6['thvt'] = 2.9
    s6 = L.strict_ranges([e6], 1e12, 'C')
    checks.append(('complex card records |vt| and arg vt', s6['vt'] is None and s6['thvt'] == (2.9, 2.9) and
                   abs(s6['avt'][0] - e6['avt']) == 0))
    bad = [c[0] for c in checks if not c[1]]
    ok = not bad
    say('C5 (b) label logic on hand-made records (%d cases: EW-DOMINATED, CEILING, TUNE-EDGE and the Delta count, '
        'MARGINAL, RV-YT1, the L-II union with L-II-Y, RV-YT1 of the union, the pooled labels of V3-L and V6-L, the '
        'doublet-content parity and flags, best R_pass, F-L counts, the complex-card record): failures %s -> %s'
        % (len(checks), bad, 'PASS' if ok else 'FAIL'))
    return dict(pass_=bool(ok), n=len(checks), failures=bad)


'''
i0 = s.index('def c5b():')
j0 = s.index('def c5(pool):')
k0 = s.rindex('\n', 0, j0 - 1) + 1                        # the separator line before "def c5(pool):"
assert s[k0:j0].startswith('# ----') and s.count('def c5b():') == 1, s[k0:j0][:40]
s = s[:i0] + NEW_C5B + s[k0:]
p.write_bytes(s.encode('utf-8'))
print('patched', len(s))
